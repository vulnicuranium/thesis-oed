import sys, pandas as pd, numpy as np
from scipy.optimize import least_squares
cap=pd.read_parquet(sys.argv[1]); Tref=296.15
def prep(typ):
    a=cap[(cap.type==typ)&(cap.n_dis_rows>0)].copy(); a["soc"]=a.soc_max_tp.round(2)
    reg=a[a.kind.isin(["CU","exCU"])].sort_values(["cell_id","days"]).copy()
    et=a[a.kind=="ET_T23"].groupby("cell_id").Q_Ah.first()
    reg["loss"]=1-reg.Q_Ah/reg.cell_id.map(et); reg["t"]=reg.days
    return reg[reg.loss.notna()]
def arms(d,a):
    return d[np.array([(s,p) in a for s,p in zip(d.stage,d.sampling)])].reset_index(drop=True)
K=prep("k"); K=K[(K.t>0)&(K.soc<=0.8)]; K1=arms(K,[(1,"FF")])
pk=least_squares(lambda p: np.exp(p[0])*np.exp(-p[1]*(1/(K1.amb_temp_tp+273.15)-1/Tref))*(K1.soc/0.5)**p[2]*(K1.t/365.25)**p[3]-K1.loss,(np.log(.02),4000,1.2,.6),x_scale=(1,1000,1,1)).x
def cal(T,soc,t): return np.exp(pk[0])*np.exp(-pk[1]*(1/(T+273.15)-1/Tref))*(soc/0.5)**pk[2]*(t/365.25)**pk[3]
Z=prep("z"); Z=Z[(Z.EFC>1)&Z.t.notna()]
def predz(p,d): return np.exp(p[0])*np.exp(-p[1]*(1/(d.amb_temp_tp.values+273.15)-1/Tref))*(d.soc_max_tp.values/0.5)**p[2]*(d.c_ch_tp.values/0.5)**p[3]*(d.c_dch_tp.values/1.0)**p[4]*(d.dod_tp.values/0.4)**p[5]*(d.EFC.values/1000)**p[6]
def fitz(d,y): return least_squares(lambda p: predz(p,d)-y,(np.log(.03),1300,1,.1,-.1,.5,.6),x_scale=(1,1000,1,1,1,1,1))
def show(tag,d,y):
    r=fitz(d,y); x=r.x; n=len(y); r2a=1-(np.sum(r.fun**2)/(n-7))/(np.sum((y-y.mean())**2)/(n-1))
    print(" %-44s n=%4d th0=%5.0f SoC=%.3f Cch=%+.4f Cdch=%+.4f DoD=%.3f EFC=%.3f rmse=%.4f mae=%.4f R2adj=%.4f"%(tag,n,x[1],x[2],x[3],x[4],x[5],x[6],np.sqrt(np.mean(r.fun**2)),np.mean(abs(r.fun)),r2a))
    return r
print("published S1: th0=1318 th1=0.94 th2=19.05 th3=-12.81 th4=2.07 th5=0.60 | rmse 0.0042 mae 0.0030 R2adj 0.9255 (n=915 after outliers)")
for c,a in ((1,[(1,"cLH")]),(3,[(1,"cLH"),(2,"pi")])):
    d=arms(Z,a); y=d.loss.values
    print("case",c)
    r=show("total loss",d,y)
    # robust trim: drop points beyond 3 robust SD, refit (stand-in for the paper's incident-based outlier removal)
    s=1.4826*np.median(abs(r.fun-np.median(r.fun))); keep=abs(r.fun)<3*s
    show("total loss, 3-MAD trimmed (%d dropped)"%(~keep).sum(),d[keep],y[keep])
    for nm,soc in (("SoCmax",d.soc_max_tp.values),("mean SoC",d.soc_max_tp.values-d.dod_tp.values/2)):
        yc=y-cal(d.amb_temp_tp.values,np.maximum(soc,0.02),d.t.values)
        r2=show("minus calendar part ("+nm+")",d,yc)
        s=1.4826*np.median(abs(r2.fun-np.median(r2.fun))); keep=abs(r2.fun)<3*s
        show("  same, 3-MAD trimmed (%d dropped)"%(~keep).sum(),d[keep],yc[keep])
