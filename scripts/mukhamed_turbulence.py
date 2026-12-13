"""Nonperiodic horizontal wind; requires previous mukhamed_wind.py and dependencies."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numba import njit
import mukhamed_uncertainty as u
import mukhamed_feedback as f
import mukhamed_wind as wind
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/turbulence'; OUT.mkdir(parents=True,exist_ok=True)
GRID=.01; DT=.4; NGRID=2001
P=wind.P.copy(); PID=wind.PID.copy(); NOM=u.NOM.copy(); HX=u.HX.copy(); HY=u.HY.copy(); S0=u.S0.copy()
NAMES=['baseline','tail_rate5','P_feedback','PID_feedback','MPC_constant','MPC_harmonic','MPC_mean_reverting','MPC_oracle']
@njit
def samplewind(t,y):
    q=max(0.,min(t/GRID,len(y)-1.)); i=min(int(q),len(y)-2); return y[i]+(q-i)*(y[i+1]-y[i])
@njit
def value(t,y,wf,kind,now):
    if kind==0: return samplewind(t,y)
    if kind==1: return f.wind(t,wf)
    return wf[6]+wf[7]*np.exp(-max(t-now,0.)/wf[8])
@njit
def rhs(t,s,w,theta,y,wf,kind,now):
    ww=w.copy(); ww[6]=value(t,y,wf,kind,now); ww[7]=0.
    return f.rhs(t,s,ww,theta)
@njit
def rk(t,s,h,w,theta,r,y,wf,kind,now,policy):
    a=theta; b=theta+r*h/2; c=theta+r*h
    if policy==1: a=f.ref(t); b=f.ref(t+h/2); c=f.ref(t+h)
    k1=rhs(t,s,w,a,y,wf,kind,now); k2=rhs(t+h/2,s+h*k1/2,w,b,y,wf,kind,now); k3=rhs(t+h/2,s+h*k2/2,w,b,y,wf,kind,now); k4=rhs(t+h,s+h*k3,w,c,y,wf,kind,now)
    return s+h*(k1+2*k2+2*k3+k4)/6
@njit
def step(t,s,h,w,theta,r,y,wf,kind,now,policy):
    sn=rk(t,s,h,w,theta,r,y,wf,kind,now,policy)
    if not np.all(np.isfinite(sn)): return sn,0.,-1
    if sn[1]<=np.interp(sn[0],HX,HY):
        lo,hi=0.,h
        for _ in range(32):
            mid=(lo+hi)/2; sm=rk(t,s,mid,w,theta,r,y,wf,kind,now,policy)
            if not np.all(np.isfinite(sm)): return sm,0.,-1
            if sm[1]>np.interp(sm[0],HX,HY): lo=mid
            else: hi=mid
        return rk(t,s,lo,w,theta,r,y,wf,kind,now,policy),lo,1
    return sn,h,0
@njit
def prediction(k,hist,mode,mats,weights):
    if mode==5: return wind.predict(k,hist,NOM,1,mats,weights),1
    wf=NOM.copy(); wf[6]=hist[k]
    if mode==6 and k>=2:
        n=min(k+1,12); mean=np.sum(hist[k-n+1:k+1])/(n+2.)
        wf[6]=mean; wf[7]=hist[k]-mean; wf[8]=.8
        return wf,2
    return wf,1
@njit
def forecast(t,s,theta,y,wf,kind,first):
    now=t
    for k in range(50):
        r=first if k==0 else f.tracking(t,theta,0.,DT)
        for _ in range(5):
            sn,elapsed,flag=step(t,s,DT/5,NOM,theta,r,y,wf,kind,now,0)
            if flag==-1: return -1e9
            if flag==1: return sn[0]
            t+=elapsed; theta+=r*elapsed; s=sn
    return -1e9
@njit
def sim(w,y,mode,h,noise,refs,mats,weights):
    dt=.2 if mode in (2,3) else DT; n=int(round(dt/h)); h=dt/n
    s=S0.copy(); t=0.; theta=7.; integ=0.; olderr=0.; hist=np.zeros(100); fallback=0; maxrate=5.0000000167 if mode==1 else 0.
    for k in range(100):
        W=samplewind(t,y); hist[k]=W+noise[k]; r=0.; wf=NOM.copy(); kind=1
        if mode==1: theta=f.ref(t)
        if mode==2 or mode==3:
            p=P if mode==2 else PID; err=f.alpha(s,theta,hist[k])-refs[k]; integ=min(15.,max(-15.,integ+err*dt)); deriv=(err-olderr)/dt if k else 0.; olderr=err
            r=f.tracking(t,theta,p[0]*err+p[1]*hist[k]+p[2]*integ+p[3]*deriv,dt)
        if mode>=4:
            wf,kind=prediction(k,hist,mode,mats,weights)
            if mode==7: kind=0
            r=f.tracking(t,theta,0.,dt); best=-1e10; chosen=r
            for a in np.array([r,-5.,-2.5,0.,2.5,5.]):
                a=min((40.-theta)/dt,max(-theta/dt,a)); val=forecast(t,s.copy(),theta,y,wf,kind,a)
                if val>best+1e-8: best=val; chosen=a
            if best>-1e8: r=chosen
            else: fallback+=1
        maxrate=max(maxrate,abs(r))
        for _ in range(n):
            sn,elapsed,flag=step(t,s,h,w,theta,r,y,wf,0,t,mode if mode==1 else 0)
            if flag==-1: return np.nan,maxrate,fallback
            theta+=r*elapsed; t+=elapsed; s=sn
            if flag==1: return s[0],maxrate,fallback
    return np.nan,maxrate,fallback
@njit
def batch(ss,ys,mode,h,noise,refs,mats,weights):
    x=np.empty(len(ss)); rates=np.empty(len(ss)); fb=np.empty(len(ss),np.int64)
    for i in range(len(ss)): x[i],rates[i],fb[i]=sim(ss[i],ys[i],mode,h,noise[i],refs,mats,weights)
    return x,rates,fb
@njit
def errors(ys,noise,mats,weights):
    se=np.zeros((3,3)); n=0
    for i in range(len(ys)):
        hist=np.zeros(100)
        for k in range(11):
            t=k*DT; hist[k]=samplewind(t,ys[i])+noise[i,k]
            if k<6: continue
            n+=1
            for mode in range(4,7):
                wf,kind=prediction(k,hist,mode,mats,weights)
                for j,H in enumerate(np.array([.4,.8,1.6])): se[mode-4,j]+=(value(t+H,ys[i],wf,kind,t)-samplewind(t+H,ys[i]))**2
    return np.sqrt(se/n),n

def cases(n,seed,family):
    rng=np.random.default_rng(seed); ss=u.sample(n,seed+1); t=np.arange(NGRID)*GRID; ys=np.empty((n,NGRID)); meta=[]
    for i,s in enumerate(ss):
        mean=s[6]; amp=rng.uniform(1,3.5); tau=rng.uniform(.25,1.2); center=rng.uniform(.8,3.8); sign=rng.choice([-1.,1.]); width=rng.uniform(.2,.65)
        if family=='OU':
            a=np.exp(-GRID/tau); x=np.empty(NGRID); x[0]=rng.normal()*amp; z=rng.normal(size=NGRID-1)*amp*np.sqrt(1-a*a)
            for j in range(1,NGRID): x[j]=a*x[j-1]+z[j-1]
            ys[i]=mean+x
        elif family=='pulse': ys[i]=mean+sign*amp*np.exp(-.5*((t-center)/width)**2)
        else: ys[i]=mean+sign*amp*.5*(1+np.tanh((t-center)/width))
        meta.append([mean,amp,tau,center,sign,width])
    return ss,ys,meta

def write(name,header,rows):
    with (OUT/name).open('w',newline='') as fp:
        w=csv.writer(fp); w.writerow(header); w.writerows(rows)

def main():
    mats,weights=wind.design(); refs=f.reference(); rows=[]; raw=[]; rms=[]; checks=[]; noise_rows=[]; examples={}
    def evaluate(ss,ys,noise,h=.01): return [batch(ss,ys,m,h,noise,refs,mats,weights) for m in range(8)]
    def summarize(family,vals):
        b=vals[0][0]; c=vals[4][0]; common=np.logical_and.reduce([np.isfinite(v[0]) for v in vals]); result=[]
        for name,(x,r,fb) in zip(NAMES,vals):
            pair=np.isfinite(b)&np.isfinite(x); result.append([family,*f.stats(name,x,b,r),int(common.sum()),np.mean((x-b)[common]) if common.any() else np.nan,np.mean((x-c)[common]) if common.any() else np.nan,int(np.sum(pair&(x>b+1e-8))),len(x),int(fb.sum())])
        return result
    header=['family',*f.HEADER,'common_valid_n','common_mean_gain_m','common_delta_vs_constant_m','improved_count','total_n','fallback_decisions']
    for W in [-3.,0.,3.]:
        s=u.NOM.copy(); s[6]=W; y=np.full(NGRID,W); old=u.land(u.BASE,s,.01); new=sim(s,y,0,.01,np.zeros(100),refs,mats,weights)[0]; checks.append(['constant',W,'baseline',old,new,new-old]); assert abs(new-old)<1e-7
    for i,family in enumerate(['OU','pulse','shift']):
        ss,ys,meta=cases(200,20261231+100*i,family); zeros=np.zeros((len(ss),100)); vals=evaluate(ss,ys,zeros); rr=summarize(family,vals); rows.extend(rr); examples[family]=ys[0]
        print(family,[(r[1],r[2],r[3],round(r[5],4),round(r[12],4)) for r in rr],flush=True)
        raw.extend([[family,j,*s[:6],*meta[j],*[v[0][j] for v in vals]] for j,s in enumerate(ss)])
        for noise_sd in [0.,.3,.6]:
            eps=np.random.default_rng(20261301+i).normal(size=(len(ss),100))*noise_sd; er,n=errors(ys,eps,mats,weights)
            rms.extend([[family,noise_sd,NAMES[m+4],H,n,er[m,j]] for m in range(3) for j,H in enumerate([.4,.8,1.6])])
            if noise_sd==.3:
                nv=evaluate(ss[:60],ys[:60],eps[:60]); clean=[tuple(vv[:60] for vv in v) for v in vals]; noise_rows.extend([[sd,*r] for sd,v in [(0.,clean),(.3,nv)] for r in summarize(family,v)])
        for m in [0,4,5,6,7]:
            xx=[sim(ss[0],ys[0],m,h,zeros[0],refs,mats,weights)[0] for h in [.01,.005]]; checks.append([family,0,NAMES[m],*xx,xx[1]-xx[0]])
        write(f'wind_example_{family}.csv',['t_s','wind_m_s'],zip(np.arange(NGRID)*GRID,ys[0]))
    write('summary.csv',header,rows); write('test.csv',['family','id',*u.FIELDS[:6],'mean_wind','amp_or_sigma','tau','center','sign','width',*NAMES],raw); write('forecast_rmse.csv',['family','noise_sd','strategy','horizon_s','n','rmse_m_s'],rms); write('noise_summary.csv',['noise_sd',*header],noise_rows); write('step_check.csv',['case','id_or_wind','strategy','reference_or_h01','new_or_h005','difference'],checks)
    selected=NAMES[1:]; pos=np.arange(len(selected)); width=.25
    for col,name,ylabel in [(12,'common_gains','Mean paired gain on common valid cases (m)'),(3,'invalid','Invalid simulations (out of 200)')]:
        fig,ax=plt.subplots(figsize=(10,5))
        for i,family in enumerate(examples):
            rr=[r for r in rows if r[0]==family and r[1] in selected]; ax.bar(pos+(i-1)*width,[r[col] for r in rr],width,label=family)
        ax.set_xticks(pos); ax.set_xticklabels(selected,rotation=25,ha='right'); ax.set_ylabel(ylabel); ax.legend(); fig.tight_layout(); fig.savefig(OUT/(name+'.png'),dpi=180); plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,family in zip(axs,examples):
        for name in NAMES[4:7]:
            rr=[r for r in rms if r[0]==family and r[1]==0 and r[2]==name]; ax.plot([r[3] for r in rr],[r[5] for r in rr],'-o',label=name)
        ax.set(title=family,xlabel='Forecast horizon (s)')
    axs[0].set_ylabel('Wind RMSE (m/s)'); axs[-1].legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'forecast_rmse.png',dpi=180); plt.close(fig)
    fig,axs=plt.subplots(3,1,figsize=(8,7),sharex=True)
    for ax,(family,y) in zip(axs,examples.items()): ax.plot(np.arange(len(y))*GRID,y); ax.set_xlim(0,6); ax.set_ylabel('m/s'); ax.set_title(family)
    axs[-1].set_xlabel('Simulation time (s)'); fig.tight_layout(); fig.savefig(OUT/'wind_examples.png',dpi=180); plt.close(fig)
if __name__=='__main__': main()
