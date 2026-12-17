import sys, pandas as pd, numpy as np
from scipy.optimize import least_squares
cap=pd.read_parquet(sys.argv[1])
Tref=296.15
kall=cap[(cap.type=="k")&(cap.n_dis_rows>0)].copy()
kall["soc"]=kall.soc_max_tp.round(2)
reg=kall[kall.kind.isin(["CU","exCU"])].sort_values(["cell_id","days"]).copy()
f=reg.groupby("cell_id").first()
et=kall[kall.kind=="ET_T23"].groupby("cell_id").Q_Ah.first()
# variant A: reference = first regular check-up, time since it
A=reg.copy(); A["loss"]=1-A.Q_Ah/A.cell_id.map(f.Q_Ah); A["t"]=A.days-A.cell_id.map(f.days); A=A[A.t>0]
# variant B: reference = entry test at 23 C, time since entry test (all regular check-ups kept)
B=reg.copy(); B["loss"]=1-B.Q_Ah/B.cell_id.map(et); B["t"]=B.days; B=B[B.t>0]
def arms(d,a):
    m=np.array([(s,p) in a for s,p in zip(d.stage,d.sampling)])
    return d[m&(d.soc.values<=0.8)]
cases={1:[(1,"FF")],2:[(1,"FF"),(2,"FF")],3:[(1,"FF"),(2,"pi")]}
pub={1:(4894,.84,.58),2:(3701,.80,.61),3:(3941,.82,.58)}
def pred(th,d,amp,tref): return amp*np.exp(-th[0]*(1/(d.amb_temp_tp.values+273.15)-1/Tref))*(d.soc.values/0.5)**(1/th[1])*(d.t.values/tref)**th[2]
def fit(d,amp,tref,x0=(4000,0.9,0.6)):
    r=least_squares(lambda th: pred(th,d,amp,tref)-d.loss.values, x0, x_scale=(1000,1,1), bounds=([0,0.05,0.05],[2e4,20,3]))
    return r.x, np.sqrt(np.mean(r.fun**2))
def fitfree(d):
    r=least_squares(lambda p: pred(p[1:],d,np.exp(p[0]),365.25)-d.loss.values,(np.log(.03),4000,1,.6),x_scale=(1,1000,1,1))
    return r.x, np.sqrt(np.mean(r.fun**2))
for name,D in (("A: ref first CU",A),("B: ref entry test",B)):
    print("=====",name)
    for c in cases:
        d=arms(D,cases[c]); x,rm=fitfree(d)
        print(" free amp case %d rows=%d cells=%d: A1yr=%.4f th0=%.0f th1=%.3f th2=%.3f rmse=%.5f | pub %s"%(c,len(d),d.cell_id.nunique(),np.exp(x[0]),x[1],x[2],x[3],rm,pub[c]))
    d1=arms(D,cases[1])
    for eol in (0.8,0.9):
        for tref in (231,365,520,730,1000,1500,2000,3000,5000,10000):
            x,rm=fit(d1,1-eol,tref); print("  fixed EOLC=%.1f tref=%5d -> th0=%.0f th1=%.3f th2=%.3f rmse=%.5f"%(eol,tref,*x,rm))
print("ET vs first CU capacity ratio:", (f.Q_Ah/et.reindex(f.index)).describe()[["mean","std","min","max"]].round(4).to_dict())
