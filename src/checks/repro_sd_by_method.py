import sys, pandas as pd, numpy as np
from scipy.optimize import least_squares
rng=np.random.default_rng(7)
cap=pd.read_parquet(sys.argv[1]); B=int(sys.argv[2])
Tref=296.15
def prep(typ):
    a=cap[(cap.type==typ)&(cap.n_dis_rows>0)].copy(); a["soc"]=a.soc_max_tp.round(2)
    reg=a[a.kind.isin(["CU","exCU"])].sort_values(["cell_id","days"]).copy()
    et=a[a.kind=="ET_T23"].groupby("cell_id").Q_Ah.first()
    reg["loss"]=1-reg.Q_Ah/reg.cell_id.map(et); reg["t"]=reg.days
    reg["cond"]=reg.stage.astype(str)+"_"+reg.sampling+"_"+reg.tp.astype(str)
    reg["rpt"]=reg.groupby("cell_id").cumcount()
    return reg[reg.loss.notna()]
def arms(d,a,socmax=None):
    m=np.array([(s,p) in a for s,p in zip(d.stage,d.sampling)])
    if socmax is not None: m&=(d.soc.values<=socmax)
    return d[m].reset_index(drop=True)
K=prep("k"); K=K[K.t>0]
def predk(p,T,soc,t): return np.exp(p[0])*np.exp(-p[1]*(1/(T+273.15)-1/Tref))*(soc/0.5)**p[2]*(t/365.25)**p[3]
def fitk(T,soc,t,y,x0): return least_squares(lambda p: predk(p,T,soc,t)-y,x0,x_scale=(1,1000,1,1)).x
cases={1:[(1,"FF")],2:[(1,"FF"),(2,"FF")],3:[(1,"FF"),(2,"pi")]}
pub={1:103.6,2:89.01,3:63.78}
schemes=["rows (iid)","cells, pooled","cells within condition","conditions (test points)","condition x RPT blocks","residual (iid) bootstrap"]
res={s:{} for s in schemes}; fisher={}; sand={}
for c in cases:
    d=arms(K,cases[c],0.8); T=d.amb_temp_tp.values.astype(float); soc=d.soc.values; t=d.t.values; y=d.loss.values
    x0=fitk(T,soc,t,y,(np.log(.02),4000,1.2,.6))
    r=least_squares(lambda p: predk(p,T,soc,t)-y,x0,x_scale=(1,1000,1,1)); J=r.jac; e=r.fun
    bread=np.linalg.inv(J.T@J); fisher[c]=np.sqrt(np.diag(e@e/(len(y)-4)*bread))[1]
    cell=d.cell_id.values; meat=sum(np.outer(J[cell==g].T@e[cell==g],J[cell==g].T@e[cell==g]) for g in np.unique(cell))
    G=len(np.unique(cell)); sand[c]=np.sqrt(np.diag(G/(G-1)*bread@meat@bread))[1]
    idx_cell={g:np.where(cell==g)[0] for g in np.unique(cell)}
    cond=d.cond.values; idx_cond={g:np.where(cond==g)[0] for g in np.unique(cond)}
    cells_in_cond={g:np.unique(cell[cond==g]) for g in np.unique(cond)}
    blk=(d.cond+"_"+d.rpt.astype(str)).values; idx_blk={g:np.where(blk==g)[0] for g in np.unique(blk)}
    fitted=predk(x0,T,soc,t)
    def run(sampler):
        out=[]
        for _ in range(B):
            ii,ystar=sampler()
            try: out.append(fitk(T[ii],soc[ii],t[ii],ystar,x0)[1])
            except Exception: pass
        return np.std(out,ddof=1)
    n=len(y)
    res[schemes[0]][c]=run(lambda:(lambda ii:(ii,y[ii]))(rng.integers(0,n,n)))
    cl=list(idx_cell)
    res[schemes[1]][c]=run(lambda:(lambda ii:(ii,y[ii]))(np.concatenate([idx_cell[g] for g in rng.choice(cl,len(cl))])))
    res[schemes[2]][c]=run(lambda:(lambda ii:(ii,y[ii]))(np.concatenate([idx_cell[g] for cc in cells_in_cond.values() for g in rng.choice(cc,len(cc))])))
    co=list(idx_cond)
    res[schemes[3]][c]=run(lambda:(lambda ii:(ii,y[ii]))(np.concatenate([idx_cond[g] for g in rng.choice(co,len(co))])))
    bl=list(idx_blk)
    res[schemes[4]][c]=run(lambda:(lambda ii:(ii,y[ii]))(np.concatenate([idx_blk[g] for g in rng.choice(bl,len(bl))])))
    res[schemes[5]][c]=run(lambda:(np.arange(n),fitted+rng.choice(e,n)))
print("SD of theta0 by uncertainty method (calendar, entry-test reference, B=%d)"%B)
print("%-28s %8s %8s %8s %10s"%("method","case1","case2","case3","case3/2"))
print("%-28s %8.1f %8.1f %8.1f %10.3f"%("PUBLISHED bootstrap",pub[1],pub[2],pub[3],pub[3]/pub[2]))
print("%-28s %8.1f %8.1f %8.1f %10.3f"%("Fisher",fisher[1],fisher[2],fisher[3],fisher[3]/fisher[2]))
print("%-28s %8.1f %8.1f %8.1f %10.3f"%("cluster sandwich (cells)",sand[1],sand[2],sand[3],sand[3]/sand[2]))
for s in schemes: print("%-28s %8.1f %8.1f %8.1f %10.3f"%("boot: "+s,res[s][1],res[s][2],res[s][3],res[s][3]/res[s][2]))
