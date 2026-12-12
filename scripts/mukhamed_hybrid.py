"""Causal adaptive wind ensemble MPC. Requires previous mukhamed_turbulence.py."""
from pathlib import Path
import argparse,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numba import njit
import mukhamed_turbulence as t
import mukhamed_wind as wind
import mukhamed_feedback as f
import mukhamed_uncertainty as u
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/hybrid'
NOM=t.NOM.copy(); S0=t.S0.copy(); DT=t.DT; GRID=t.GRID; NGRID=t.NGRID
NAMES=t.NAMES+['MPC_hard','MPC_hybrid']; LAGS=np.array([1,2,4]); DECAY=.7; TEMP=1.
@njit
def update(k,hist,pending,loss,mats,weights,hard):
    params=np.empty((3,10)); kinds=np.empty(3,np.int64)
    for j in range(3):
        err=0.; count=0
        for q in range(3):
            lag=LAGS[q]
            if k>=lag:
                err+=(pending[k-lag,j,q]-hist[k])**2; count+=1
        if count: loss[j]=DECAY*loss[j]+(1-DECAY)*err/count
        wf,kind=t.prediction(k,hist,j+4,mats,weights); params[j]=wf; kinds[j]=kind
        for q in range(3): pending[k,j,q]=t.value((k+LAGS[q])*DT,hist,wf,kind,k*DT)
    blend=np.zeros(3)
    if hard: blend[np.argmin(loss)]=1.
    else:
        blend=np.exp(-(loss-np.min(loss))/TEMP); blend/=np.sum(blend)
    return params,kinds,blend
@njit
def fv(time,now,params,kinds,blend):
    result=0.
    for j in range(3): result+=blend[j]*t.value(time,blend,params[j],kinds[j],now)
    return result
@njit
def sim(w,y,h,noise,mats,weights,hard):
    dt=DT; n=int(round(dt/h)); h=dt/n; s=S0.copy(); now=0.; theta=7.; hist=np.zeros(100); pending=np.zeros((100,3,3)); loss=np.zeros(3); trace=np.full((100,9),np.nan); fallback=0; maxrate=0.
    for k in range(100):
        hist[k]=t.samplewind(now,y)+noise[k]
        params,kinds,blend=update(k,hist,pending,loss,mats,weights,hard)
        # Only predicted winds are passed to the MPC rollout.
        pred=np.empty(NGRID); start=max(0,int(np.floor(now/GRID))-1)
        for i in range(start,NGRID): pred[i]=fv(i*GRID,now,params,kinds,blend)
        pred[:start]=pred[start]
        r=f.tracking(now,theta,0.,dt); best=-1e10; chosen=r
        for a in np.array([r,-5.,-2.5,0.,2.5,5.]):
            a=min((40.-theta)/dt,max(-theta/dt,a)); val=t.forecast(now,s.copy(),theta,pred,NOM,0,a)
            if val>best+1e-8: best=val; chosen=a
        if best>-1e8: r=chosen
        else: fallback+=1
        maxrate=max(maxrate,abs(r)); trace[k]=np.array([now,hist[k],theta,r,blend[0],blend[1],blend[2],fv(now+.8,now,params,kinds,blend),t.samplewind(now+.8,y)])
        for _ in range(n):
            sn,elapsed,flag=t.step(now,s,h,w,theta,r,y,NOM,0,now,0)
            if flag==-1: return np.nan,maxrate,fallback,trace
            theta+=r*elapsed; now+=elapsed; s=sn
            if flag==1: return s[0],maxrate,fallback,trace
    return np.nan,maxrate,fallback,trace
@njit
def batch(ss,ys,h,noise,mats,weights,hard):
    x=np.empty(len(ss)); rates=np.empty(len(ss)); fb=np.empty(len(ss),np.int64)
    for i in range(len(ss)): x[i],rates[i],fb[i],_=sim(ss[i],ys[i],h,noise[i],mats,weights,hard)
    return x,rates,fb
@njit
def errors(ys,noise,mats,weights):
    se=np.zeros((5,3)); n=0
    for i in range(len(ys)):
        hist=np.zeros(100); pending=np.zeros((100,3,3)); loss=np.zeros(3)
        for k in range(11):
            now=k*DT; hist[k]=t.samplewind(now,ys[i])+noise[i,k]
            params,kinds,blend=update(k,hist,pending,loss,mats,weights,False)
            if k<6: continue
            n+=1
            for q in range(3):
                future=t.samplewind(now+LAGS[q]*DT,ys[i]); p=pending[k,:,q]
                for j in range(3): se[j,q]+=(p[j]-future)**2
                se[3,q]+=(p[np.argmin(loss)]-future)**2; se[4,q]+=(np.dot(p,blend)-future)**2
    return np.sqrt(se/n),n

def cases(n,seed,family):
    if family in ('OU','pulse','shift'): return t.cases(n,seed,family)[:2]
    rng=np.random.default_rng(seed); ss=u.sample(n,seed+1); time=np.arange(NGRID)*GRID
    ys=np.array([s[6]+rng.uniform(.5,4.)*np.sin(2*np.pi*time/rng.uniform(1.5,4.)+rng.uniform(0,2*np.pi)) for s in ss])
    return ss,ys

def write(name,header,rows):
    with (OUT/name).open('w',newline='') as fp:
        wr=csv.writer(fp); wr.writerow(header); wr.writerows(rows)

def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--n',type=int,default=100); args=parser.parse_args(); n=args.n
    OUT.mkdir(parents=True,exist_ok=True); mats,weights=wind.design(); refs=f.reference(); rows=[]; raw=[]; rms=[]; checks=[]; noise_rows=[]; traces=[]
    def evaluate(ss,ys,noise,h=.01): return [t.batch(ss,ys,m,h,noise,refs,mats,weights) for m in range(8)]+[batch(ss,ys,h,noise,mats,weights,hard) for hard in [True,False]]
    def summary(family,vals):
        b=vals[0][0]; c=vals[4][0]; common=np.logical_and.reduce([np.isfinite(v[0]) for v in vals]); result=[]
        for name,(x,r,fb) in zip(NAMES,vals):
            pair=np.isfinite(b)&np.isfinite(x); g=(x-b)[common]; d=(x-c)[common]; result.append([family,name,len(x),int(pair.sum()),int((~np.isfinite(x)).sum()),int(np.sum(pair&(x>b+1e-8))),int(common.sum()),np.mean(g) if len(g) else np.nan,np.min(g) if len(g) else np.nan,np.mean(d) if len(d) else np.nan,np.std(d,ddof=1)/np.sqrt(len(d)) if len(d)>1 else np.nan,np.max(r),int(fb.sum())])
        return result
    header=['family','strategy','total','paired_valid','invalid','improved','common_valid','common_mean_gain_m','common_min_gain_m','common_delta_vs_constant_m','paired_delta_se_m','max_rate_deg_s','fallbacks']
    families=['OU','pulse','shift','harmonic']; names=NAMES[4:7]+NAMES[8:]
    for i,family in enumerate(families):
        ss,ys=cases(n,20270110+100*i,family); zero=np.zeros((n,100)); vals=evaluate(ss,ys,zero); rr=summary(family,vals); rows.extend(rr); print(family,[(r[1],r[4],round(r[7],5)) for r in rr],flush=True)
        raw.extend([[family,j,*[v[0][j] for v in vals]] for j in range(n)])
        for sd in [0.,.3]:
            noise=np.random.default_rng(20270111+i).normal(size=(n,100))*sd; er,count=errors(ys,noise,mats,weights)
            rms.extend([[family,sd,name,lag*DT,count,er[j,q]] for j,name in enumerate(names) for q,lag in enumerate(LAGS)])
            if sd:
                nn=min(n,30); nv=evaluate(ss[:nn],ys[:nn],noise[:nn]); clean=[tuple(vv[:nn] for vv in v) for v in vals]; noise_rows.extend([[sd0,*r] for sd0,v in [(0.,clean),(.3,nv)] for r in summary(family,v)])
        for hard in [True,False]:
            x1,_,_,tr=sim(ss[0],ys[0],.01,zero[0],mats,weights,hard); x2,_,_,_=sim(ss[0],ys[0],.005,zero[0],mats,weights,hard); checks.append([family,NAMES[8 if hard else 9],x1,x2,x2-x1]); traces.extend([[family,NAMES[8 if hard else 9],*r] for r in tr if np.isfinite(r[0])])
    write('summary.csv',header,rows); write('test.csv',['family','id',*NAMES],raw); write('forecast_rmse.csv',['family','noise_sd','strategy','horizon_s','n','rmse_m_s'],rms); write('noise_summary.csv',['noise_sd',*header],noise_rows); write('step_check.csv',['family','strategy','h01','h005','difference'],checks); write('example_weights.csv',['family','strategy','time_s','observed_wind','theta_deg','rate_deg_s','weight_constant','weight_harmonic','weight_mean_reverting','prediction_08','actual_08'],traces)
    p=np.arange(4); width=.15
    for metric,filename,ylabel in [(0,'gain_comparison','Mean paired gain on common valid cases (m)'),(1,'forecast_rmse','Wind forecast RMSE at 0.8 s (m/s)')]:
        fig,ax=plt.subplots(figsize=(10,5))
        for j,name in enumerate(names):
            data=[next(r[7] for r in rows if r[0]==fam and r[1]==name) for fam in families] if not metric else [next(r[5] for r in rms if r[0]==fam and r[1]==0 and r[2]==name and abs(r[3]-.8)<1e-9) for fam in families]
            ax.bar(p+(j-2)*width,data,width,label=name)
        ax.set_xticks(p); ax.set_xticklabels(families); ax.set_ylabel(ylabel); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/(filename+'.png'),dpi=180); plt.close(fig)
    fig,axs=plt.subplots(2,2,figsize=(10,7),sharey=True)
    for ax,fam in zip(axs.flat,families):
        a=np.array([r[2:] for r in traces if r[0]==fam and r[1]=='MPC_hybrid']); ax.stackplot(a[:,0],a[:,4],a[:,5],a[:,6],labels=['Constant','Harmonic','Mean reverting']); ax.set(title=fam,xlabel='Time (s)',ylim=(0,1))
    axs[0,0].legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'weights.png',dpi=180); plt.close(fig)
if __name__=='__main__': main()
