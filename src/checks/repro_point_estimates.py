import sys, pandas as pd, numpy as np
from scipy.optimize import least_squares
rng=np.random.default_rng(2026)
cap=pd.read_parquet(sys.argv[1]); B=int(sys.argv[2])
Tref=296.15
def prep(typ):
    a=cap[(cap.type==typ)&(cap.n_dis_rows>0)].copy()
    a["soc"]=a.soc_max_tp.round(2)
    reg=a[a.kind.isin(["CU","exCU"])].sort_values(["cell_id","days"]).copy()
    et=a[a.kind=="ET_T23"].groupby("cell_id").Q_Ah.first()
    reg["loss"]=1-reg.Q_Ah/reg.cell_id.map(et); reg["t"]=reg.days
    reg["cond"]=reg.stage.astype(str)+"_"+reg.sampling+"_"+reg.tp.astype(str)
    return reg[reg.loss.notna()]
def arms(d,a,socmax=None):
    m=np.array([(s,p) in a for s,p in zip(d.stage,d.sampling)])
    if socmax is not None: m&=(d.soc.values<=socmax)
    return d[m]
# ---------------- calendar
K=prep("k"); K=K[K.t>0]
def predk(p,d): return np.exp(p[0])*np.exp(-p[1]*(1/(d.amb_temp_tp.values+273.15)-1/Tref))*(d.soc.values/0.5)**p[2]*(d.t.values/365.25)**p[3]
def fitk(d,x0=(np.log(.02),4000,1.2,.6)):
    return least_squares(lambda p: predk(p,d)-d.loss.values,x0,x_scale=(1,1000,1,1))
def boot(d,fitf,x0,B):
    cells_by_cond=d.groupby("cond").cell_id.unique()
    rows={c:g for c,g in d.groupby("cell_id")}
    out=[]
    for _ in range(B):
        parts=[rows[c] for cells in cells_by_cond for c in rng.choice(cells,len(cells))]
        try: out.append(fitf(pd.concat(parts),x0).x)
        except Exception: pass
    return np.array(out)
cases={1:[(1,"FF")],2:[(1,"FF"),(2,"FF")],3:[(1,"FF"),(2,"pi")]}
pub={1:(4894,103.6),2:(3701,89.01),3:(3941,63.78)}
sd={}
print("CALENDAR, reference = entry test, free amplitude, cell-level bootstrap B=%d"%B)
for c in cases:
    d=arms(K,cases[c],0.8); r=fitk(d); J=r.jac; s2=np.sum(r.fun**2)/(len(d)-4)
    sef=np.sqrt(np.diag(s2*np.linalg.inv(J.T@J)))
    bs=boot(d,fitk,r.x,B); sd[c]=bs[:,1].std(ddof=1)
    print(" case %d: th0=%.0f (pub %d)  bootSD=%.1f (pub %.1f)  Fisher relSD th0=%.2f%% th1inv=%.2f%% th2=%.2f%%  th1=%.3f th2=%.3f sigma=%.5f"%(c,r.x[1],pub[c][0],sd[c],pub[c][1],100*sef[1]/r.x[1],100*sef[2]/r.x[2],100*sef[3]/r.x[3],1/r.x[2],r.x[3],np.sqrt(s2)))
print(" SD ratio case3/case2 = %.3f (pub 0.717)"%(sd[3]/sd[2]))
# ---------------- cycle
Z=prep("z"); Z=Z[(Z.EFC>1)&Z.loss.notna()]
def predz(p,d): return np.exp(p[0])*np.exp(-p[1]*(1/(d.amb_temp_tp.values+273.15)-1/Tref))*(d.soc_max_tp.values/0.5)**p[2]*(d.c_ch_tp.values/0.5)**p[3]*(d.c_dch_tp.values/1.0)**p[4]*(d.dod_tp.values/0.4)**p[5]*(d.EFC.values/1000)**p[6]
def fitz(d,x0=(np.log(.03),1300,1,.1,-.1,.5,.6)):
    return least_squares(lambda p: predz(p,d)-d.loss.values,x0,x_scale=(1,1000,1,1,1,1,1))
casez={1:[(1,"cLH")],2:[(1,"cLH"),(2,"cLH")],3:[(1,"cLH"),(2,"pi")]}
pubz={1:(1318,.94,19.05,-12.81,2.07,.60),2:(1537,1.23,9.55,-21.63,2.50,.52),3:(1115,.87,14.10,-284.6,1.50,.51)}
print("\nCYCLE, reference = entry test, free amplitude. Exponents as fitted (direct):")
print(" columns: th0 | SoC exp | Cch exp | Cdch exp | DoD exp | EFC exp | rmse | R2")
for c in casez:
    d=arms(Z,casez[c]); r=fitz(d); x=r.x
    r2=1-np.sum(r.fun**2)/np.sum((d.loss-d.loss.mean())**2)
    J=r.jac; s2=np.sum(r.fun**2)/(len(d)-7); sef=np.sqrt(np.diag(s2*np.linalg.inv(J.T@J)))
    print(" case %d n=%d cells=%d: %.0f | %.3f | %.4f | %.4f | %.3f | %.3f | %.4f | %.4f"%(c,len(d),d.cell_id.nunique(),x[1],x[2],x[3],x[4],x[5],x[6],np.sqrt(np.mean(r.fun**2)),r2))
    p=pubz[c]
    print("    published:            %d | th1=%.2f (1/th1=%.3f) | th2=%.2f (1/th2=%.4f) | th3=%.2f (1/th3=%.4f) | th4=%.2f (1/th4=%.3f) | th5=%.2f"%(p[0],p[1],1/p[1],p[2],1/p[2],p[3],1/p[3],p[4],1/p[4],p[5]))
    print("    Fisher relSD: Cch %.1f%%  Cdch %.1f%%  (pub S1: 23.8%%, 9.5%%)"%(100*abs(sef[3]/x[3]),100*abs(sef[4]/x[4])))
