"""Sampled P/PID feedback and one-move MPC. Run from repository root.
Dependencies: numpy, scipy, matplotlib, numba, mukhamed_uncertainty.py.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numba import njit
from scipy.optimize import differential_evolution
import mukhamed_uncertainty as u
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/feedback'
OUT.mkdir(parents=True,exist_ok=True)
TAIL=np.array([7.,5.91272957,3.76987243,5.91272957,8.05558671,10.19844386,12.341301,14.48415814]+[25.]*8)
S0,NOM,HX,HY=u.S0,u.NOM,u.HX,u.HY
@njit
def wind(t,w): return w[6]+w[7]*np.sin(2*np.pi*t/w[8]+w[9])
@njit
def ref(t): return u.schedule(t,TAIL[:8])
@njit
def alpha(s,theta,W): return (s[4]-np.arctan2(s[3],s[2]-W))*180/np.pi-theta
@njit
def rhs(t,s,w,theta): return u.rhs(t,s,np.array([theta,theta,25.,25.]),w)
@njit
def rk(t,s,h,w,theta,r):
    a=rhs(t,s,w,theta); b=rhs(t+h/2,s+h*a/2,w,theta+r*h/2); c=rhs(t+h/2,s+h*b/2,w,theta+r*h/2); d=rhs(t+h,s+h*c,w,theta+r*h)
    return s+h*(a+2*b+2*c+d)/6
@njit
def step(t,s,h,w,theta,r):
    sn=rk(t,s,h,w,theta,r)
    if not np.all(np.isfinite(sn)): return sn,0.,-1
    if sn[1]<=np.interp(sn[0],HX,HY):
        lo,hi=0.,h
        for _ in range(32):
            mid=(lo+hi)/2; sm=rk(t,s,mid,w,theta,r)
            if not np.all(np.isfinite(sm)): return sm,0.,-1
            if sm[1]>np.interp(sm[0],HX,HY): lo=mid
            else: hi=mid
        return rk(t,s,lo,w,theta,r),lo,1
    return sn,h,0
@njit
def reference():
    y=S0.copy(); a=np.empty(100); t=0.
    for k in range(100):
        a[k]=alpha(y,ref(t),0.)
        for _ in range(20): y=u.rk(t,y,.01,TAIL,NOM); t+=.01
        if not np.all(np.isfinite(y)) or y[1]<=np.interp(y[0],HX,HY):
            a[k+1:]=a[k]; break
    return a
@njit
def tracking(t,theta,offset,dt): return min(5.,max(-5.,(min(40.,max(0.,ref(t+dt)+offset))-theta)/dt))
@njit
def forecast(t,s,theta,w,first,dt):
    for k in range(50):
        r=first if k==0 else tracking(t,theta,0.,dt)
        for _ in range(5):
            sn,elapsed,flag=step(t,s,dt/5,w,theta,r)
            if flag==-1: return -1e9
            if flag==1: return sn[0]
            t+=elapsed; theta+=r*elapsed; s=sn
    return -1e9
@njit
def sim(w,mode,p,refs,h,delay,noise):
    dt=.2 if mode!=3 else .4; n=int(round(dt/h)); h=dt/n
    s=S0.copy(); theta=7.; t=0.; integ=0.; olderr=0.; maxrate=0.; hist=np.zeros((100,6)); wh=np.zeros(100); th=np.zeros(100); path=np.full((100,7),np.nan)
    for k in range(100):
        hist[k]=s; wh[k]=wind(t,w); th[k]=theta
        j=max(0,k-int(round(delay/dt))); tm=j*dt; y=hist[j].copy(); measured_w=wh[j]+noise[k,1]; y[4]+=noise[k,0]*np.pi/180
        err=alpha(y,th[j],measured_w)-refs[int(round(tm/.2))]; r=tracking(t,theta,0.,dt)
        if mode==1 or mode==2:
            integ=min(15.,max(-15.,integ+err*dt)); deriv=(err-olderr)/dt if k else 0.; olderr=err
            offset=p[0]*err+p[1]*measured_w
            if mode==2: offset+=p[2]*integ+p[3]*deriv
            r=tracking(t,theta,offset,dt)
        if mode==3:
            wf=NOM.copy(); wf[6]=measured_w; yh=y.copy()
            for z in range(j,k):
                for q in range(5): yh=rk(z*dt+q*dt/5,yh,dt/5,wf,th[z]+path[z,6]*q*dt/5,path[z,6])
            best=-1e10; chosen=r
            for a in np.array([r,-5.,-2.5,0.,2.5,5.]):
                a=min((40.-theta)/dt,max(-theta/dt,a)); value=forecast(t,yh,theta,wf,a,dt)
                if value>best+1e-8: best=value; chosen=a
            if best>-1e8: r=chosen
        maxrate=max(maxrate,abs(r)); path[k]=np.array([t,s[0],s[1],theta,alpha(s,theta,wind(t,w)),wind(t,w),r])
        for _ in range(n):
            sn,elapsed,flag=step(t,s,h,w,theta,r)
            if flag==-1: return np.nan,maxrate,path
            theta+=r*elapsed; t+=elapsed; s=sn
            if flag==1: return s[0],maxrate,path
    return np.nan,maxrate,path
@njit
def batch(ss,mode,p,refs,h,delay,noises):
    x=np.empty(len(ss)); rates=np.empty(len(ss))
    for i in range(len(ss)): x[i],rates[i],_=sim(ss[i],mode,p,refs,h,delay,noises[i])
    return x,rates

def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        wr=csv.writer(f); wr.writerow(header); wr.writerows(rows)
def zero(n): return np.zeros((n,100,2))
HEADER=['strategy','paired_valid_n','invalid_n','mean_X_m','mean_gain_m','p05_gain_m','worst20pct_mean_gain_m','min_gain_m','fraction_improved','max_rate_deg_s']
def stats(name,x,b,r):
    ok=np.isfinite(x)&np.isfinite(b); gain=x[ok]-b[ok]; n=len(gain)
    return [name,n,len(x)-np.isfinite(x).sum(),np.mean(x[ok]),np.mean(gain),np.quantile(gain,.05),np.mean(np.sort(gain)[:int(np.ceil(n*.2))]),np.min(gain),np.mean(gain>1e-8),np.max(r)] if n else [name,0,len(x),*([np.nan]*7)]
def main():
    refs=reference(); train=u.sample(32,20261214); test=u.sample(1000,20261215); base_train=u.batch(u.BASE,train,.04); params={}; rng=np.random.default_rng(20261216)
    for mode,bounds in [(1,[(-2.,2.),(-3.,3.)]),(2,[(-2.,2.),(-3.,3.),(-1.,1.),(-.5,.5)])]:
        def objective(p):
            x,_=batch(train,mode,p,refs,.04,0.,zero(len(train))); gain=x-base_train
            if not np.all(np.isfinite(gain)): return 100+np.sum(~np.isfinite(gain))
            return -(np.mean(gain)+np.mean(np.sort(gain)[:7]))/2
        result=differential_evolution(objective,bounds,seed=20261214+mode,popsize=5,maxiter=8,polish=False,tol=.005,x0=np.zeros(len(bounds)))
        params[mode]=result.x; print('fit',mode,result.x,result.fun,flush=True)
    write('controller_parameters.csv',['mode','kp','kw','ki','kd'],[[mode,*p,*([0.]*(4-len(p)))] for mode,p in params.items()])
    strategies={'baseline':u.BASE,'calm_rate5':u.CALM,'tail_rate5':TAIL,'free12':u.FREE}
    policies={'sampled_tail':(0,np.zeros(4)),'P_feedback':(1,params[1]),'PID_feedback':(2,params[2]),'MPC':(3,np.zeros(4))}
    def evaluate(ss,h,delay=0.,noise=None):
        if noise is None: noise=zero(len(ss))
        values={name:(u.batch(p,ss,h),np.full(len(ss),1.5*np.max(np.abs(np.diff(p[:len(p)//2])))/(4.5/(len(p)//2-1)))) for name,p in strategies.items()}
        for name,(mode,p) in policies.items():
            values[name]=batch(ss,mode,p,refs,h,delay,noise); print('evaluated',name,len(ss),flush=True)
        return values
    vals=evaluate(test,.01); names=list(vals); b=vals['baseline'][0]; nominal=evaluate(NOM[None,:],.005)
    rows=[stats(name,vals[name][0],b,vals[name][1])+[nominal[name][0][0]] for name in names]
    write('summary.csv',HEADER+['nominal_X_m'],rows); print('summary',rows,flush=True)
    write('test.csv',['id',*u.FIELDS,*names],[[i,*s,*[vals[n][0][i] for n in names]] for i,s in enumerate(test)])
    stress=u.sample(100,20261217); eps=rng.normal(size=(len(stress),100,2)); sr=[]
    for delay,ns in [(0.,0.),(.4,0.),(0.,1.),(.4,1.)]:
        v=evaluate(stress,.02,delay,eps*np.array([.5,.3])*ns); bb=v['baseline'][0]
        sr.extend([[delay,ns,*stats(n,x,bb,r)] for n,(x,r) in v.items()]); print('sensor',delay,ns,flush=True)
    write('sensor_stress.csv',['delay_s','noise_enabled',*HEADER],sr)
    gust=[]
    for amp in [0.,1.,2.,3.,4.]:
        ss=np.tile(NOM,(16,1)); ss[:,7]=amp; ss[:,8]=2.5; ss[:,9]=np.linspace(0,2*np.pi,16,endpoint=False)
        v=evaluate(ss,.01); bb=v['baseline'][0]
        gust.extend([[amp,*stats(n,x,bb,r)] for n,(x,r) in v.items()])
    write('gust_stress.csv',['amplitude_m_s',*HEADER],gust)
    convergence=[]
    for i,s in [(-1,NOM),*list(enumerate(test[:2]))]:
        for name,(mode,p) in policies.items():
            xx=[sim(s,mode,p,refs,h,0.,zero(1)[0])[0] for h in [.02,.01,.005]]; convergence.append([i,name,*xx,xx[1]-xx[2]])
    write('step_check.csv',['scenario_id','strategy','h020','h010','h005','h010_minus_h005'],convergence)
    traces=[]; scenario=NOM.copy(); scenario[7:]=[2.,2.5,1.]
    for name,(mode,p) in policies.items():
        _,_,path=sim(scenario,mode,p,refs,.005,0.,zero(1)[0])
        for row in path[np.isfinite(path[:,0])]: traces.append([name,*row])
    write('example_trace.csv',['strategy','simulation_t_s','X_m','Y_m','theta_deg','alpha_deg','wind_m_s','rate_deg_s'],traces)
    fig,ax=plt.subplots(figsize=(9,4.8)); selected=names[1:]; ax.boxplot([(vals[n][0]-b)[np.isfinite(vals[n][0]-b)] for n in selected],showfliers=False); ax.set_xticks(np.arange(1,len(selected)+1)); ax.set_xticklabels(selected,rotation=20,ha='right'); ax.axhline(0,color='gray',ls='--'); ax.set_ylabel('Paired horizontal gain (m)'); fig.tight_layout(); fig.savefig(OUT/'gain_comparison.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.5))
    for name in policies:
        rr=np.array([r[1:] for r in traces if r[0]==name]); ax.plot(rr[:,0]+.4,rr[:,3],label=name)
    ax.set(xlabel='Time since take-off (s)',ylabel='Forward lean (deg)'); ax.legend(); fig.tight_layout(); fig.savefig(OUT/'example_controls.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.5))
    for name in ['tail_rate5',*policies]:
        rr=[r for r in gust if r[1]==name]; ax.plot([r[0] for r in rr],[r[8] for r in rr],'-o',label=name)
    ax.axhline(0,color='gray',ls='--'); ax.set(xlabel='Gust amplitude (m/s)',ylabel='Minimum paired gain (m)'); ax.legend(); fig.tight_layout(); fig.savefig(OUT/'gust_comparison.png',dpi=180); plt.close(fig)
if __name__=='__main__': main()
