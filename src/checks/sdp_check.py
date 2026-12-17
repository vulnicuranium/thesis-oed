import sys, pandas as pd, numpy as np, cvxpy as cp
from scipy.optimize import least_squares
cap=pd.read_parquet(sys.argv[1]); Tref=296.15
a=cap[(cap.type=="k")&(cap.n_dis_rows>0)].copy(); a["soc"]=a.soc_max_tp.round(2)
reg=a[a.kind.isin(["CU","exCU"])&a.days.notna()].sort_values(["cell_id","days"]).copy()
et=a[a.kind=="ET_T23"].groupby("cell_id").Q_Ah.first()
reg["loss"]=1-reg.Q_Ah/reg.cell_id.map(et); reg["t"]=reg.days/365.25
reg=reg[(reg.t>0)&(reg.soc<=0.8)]
def sub(stage,samp): return reg[(reg.stage==stage)&(reg.sampling==samp)].reset_index(drop=True)
D=sub(1,"FF")
def f(p,T,soc,t): return np.exp(p[0])*np.exp(-p[1]*(1/(T+273.15)-1/Tref))*(soc/0.5)**p[2]*t**p[3]
def faug(p,T,soc,t): return f(p[:4],T,soc,t)*np.exp(p[4]*(soc-0.5)**2)
th=least_squares(lambda p:f(p,D.amb_temp_tp.values,D.soc.values,D.t.values)-D.loss.values,(np.log(.02),4000,1.2,.6),x_scale=(1,1000,1,1)).x
print("theta",th.round(4))
def jac(fun,p,T,soc,t):
    p=np.asarray(p,float); J=np.zeros((len(t),len(p)))
    for j in range(len(p)):
        h=1e-6*max(1,abs(p[j])); e=np.zeros(len(p)); e[j]=h
        J[:,j]=(fun(p+e,T,soc,t)-fun(p-e,T,soc,t))/(2*h)
    return J
# sigma, tau: saturated per-condition rate, then per-cell multiplier (moment estimate)
D["cond"]=D.amb_temp_tp.astype(str)+"/"+D.soc.astype(str)
z=th[3]; mult={}; res=[]; big=[]
for c,g in D.groupby("cond"):
    k=np.sum(g.loss*g.t**z)/np.sum(g.t**(2*z))
    for cell,h in g.groupby("cell_id"):
        fb=k*h.t**z; b=np.sum(h.loss*fb)/np.sum(fb**2); mult[cell]=b; res+=list(h.loss-b*fb)
        if g.loss.max()>0.015: big.append(b)
tau=np.std(big,ddof=1); sigma=np.std(res,ddof=1)
print("moment estimates: sigma=%.5f tau=%.4f"%(sigma,tau))
def cellinfo(F,mu,s2,t2):
    G=F.T@F
    if t2==0: return G/s2
    v=F.T@mu; return (G-(t2/(s2+t2*mu@mu))*np.outer(v,v))/s2
def design_info(d,fun,p,s2,t2):
    M=np.zeros((len(p),len(p)))
    for cell,h in d.groupby("cell_id"):
        T,soc,t=h.amb_temp_tp.values.astype(float),h.soc.values,h.t.values
        M+=cellinfo(jac(fun,p,T,soc,t),fun(np.asarray(p,float),T,soc,t),s2,t2)
    return M
sched=np.sort(D[D.cell_id==D.cell_id.value_counts().index[0]].t.values)
cands=[(T,s) for T in (10,17.5,23,30,37.5,45) for s in (.05,.2,.35,.5,.65,.8)]
def cand_infos(fun,p,s2,t2):
    out=[]
    for T,s in cands:
        TT=np.full(len(sched),float(T)); ss=np.full(len(sched),s)
        out.append(cellinfo(jac(fun,p,TT,ss,sched),fun(np.asarray(p,float),TT,ss,sched),s2,t2))
    return out
N=12
def solve(Ms,M0,L,aug=None,tfloor=0):
    C=len(Ms); Mref=M0+N/C*sum(Ms); S=np.diag(1/np.sqrt(np.diag(Mref))); ref=np.trace(np.linalg.inv(Mref)@L@L.T)
    Ls=S@L/np.sqrt(ref); w=cp.Variable(C,nonneg=True); u=cp.Variable(L.shape[1])
    M=S@M0@S+N*sum(w[c]*(S@Ms[c]@S) for c in range(C)); cons=[cp.sum(w)==1]
    for k in range(L.shape[1]):
        cons.append(cp.bmat([[M,Ls[:,[k]]],[Ls[:,[k]].T,cp.reshape(u[k],(1,1),order="C")]])>>0)
    if aug is not None and tfloor>0:
        Ma,M0a=aug; Sa=np.diag(1/np.sqrt(np.diag(M0a+N/C*sum(Ma)))); q=M0a.shape[0]; E=np.zeros((q,q)); E[-1,-1]=1
        cons.append(Sa@M0a@Sa+N*sum(w[c]*(Sa@Ma[c]@Sa) for c in range(C))-tfloor*E>>0)
    cp.Problem(cp.Minimize(cp.sum(u)),cons).solve(solver=cp.CLARABEL)
    wv=np.maximum(w.value,0); wv/=wv.sum(); return wv
def crit(Ms,M0,w,L): return np.trace(np.linalg.inv(M0+N*sum(w[c]*Ms[c] for c in range(len(Ms))))@L@L.T)
def tmax(Ma,M0a):
    C=len(Ma); Sa=np.diag(1/np.sqrt(np.diag(M0a+N/C*sum(Ma)))); q=M0a.shape[0]; E=np.zeros((q,q)); E[-1,-1]=1
    w=cp.Variable(C,nonneg=True); t=cp.Variable()
    cp.Problem(cp.Maximize(t),[cp.sum(w)==1,Sa@M0a@Sa+N*sum(w[c]*(Sa@Ma[c]@Sa) for c in range(C))-t*E>>0]).solve(solver=cp.CLARABEL)
    return t.value
def show(w): return ", ".join("%gC/%.2f:%.2f"%(cands[i][0],cands[i][1],w[i]) for i in np.argsort(-w) if w[i]>0.01)
for label,t2 in (("cluster-level information",tau**2),("naive information (tau=0)",0.0)):
    s2=sigma**2; M0=design_info(D,f,th,s2,t2); Ms=cand_infos(f,th,s2,t2)
    pa=np.append(th,0.0); M0a=design_info(D,faug,pa,s2,t2); Ma=cand_infos(faug,pa,s2,t2)
    L=np.zeros((4,1)); L[1,0]=1
    print("\n==",label,"| target theta0 | SD(theta0) from S1 alone: %.1f"%np.sqrt(np.linalg.inv(M0)[1,1]))
    tm=tmax(Ma,M0a); psi0=None
    for rho in (0,0.1,0.3,0.5,0.9):
        w=solve(Ms,M0,L,(Ma,M0a),rho*tm); psi=crit(Ms,M0,w,L); psi0=psi0 or psi
        print(" rho=%.1f  SD(theta0)=%.1f  price=%.3f  support: %s"%(rho,np.sqrt(psi),psi/psi0,show(w)))
    for nm,st,sp in (("realized S2a grid",2,"FF"),("realized S2b pi-OED",2,"pi")):
        Mr=design_info(sub(st,sp),f,th,s2,t2); print(" %-20s SD(theta0)=%.1f  ratio to optimum %.3f"%(nm,np.sqrt(np.linalg.inv(M0+Mr)[1,1]),np.linalg.inv(M0+Mr)[1,1]/psi0))
    if t2>0:
        Mn0=design_info(D,f,th,s2,0.0); Mn=cand_infos(f,th,s2,0.0); wn=solve(Mn,Mn0,L)
        print(" design from naive information, scored with cluster information: price %.3f | %s"%(crit(Ms,M0,wn,L)/psi0,show(wn)))
        nv=np.linalg.inv(Mn0); cl=np.linalg.inv(M0)
        print(" D4 (naive var / cluster var) per parameter [logA, theta0, p1, theta2]:",(np.diag(nv)/np.diag(cl)).round(3))
