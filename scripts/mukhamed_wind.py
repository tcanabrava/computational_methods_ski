"""Causal harmonic wind prediction in MPC. Requires previous feedback/uncertainty scripts."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from numba import njit
import mukhamed_feedback as f
import mukhamed_uncertainty as u
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/wind_prediction'; OUT.mkdir(parents=True,exist_ok=True)
DT=.4; PERIODS=np.linspace(1.5,4.,51); WINDOW=12; RIDGE=.02
NOM=u.NOM; S0=u.S0
P=np.array([.5571639022252013,.4874553643561472,0.,0.]); PID=np.array([.417469719691117,.3859863116311604,.04684067809429493,.0017639333005681213])
NAMES=['baseline','tail_rate5','P_feedback','PID_feedback','MPC_constant','MPC_harmonic','MPC_oracle_wind']
def design():
    mats=np.zeros((100,len(PERIODS),WINDOW,3)); weights=np.zeros((100,len(PERIODS),3,WINDOW))
    for k in range(100):
        n=min(k+1,WINDOW); t=DT*np.arange(k-n+1,k+1)
        for j,T in enumerate(PERIODS):
            X=np.column_stack([np.ones(n),np.sin(2*np.pi*t/T),np.cos(2*np.pi*t/T)])
            mats[k,j,:n]=X; weights[k,j,:,:n]=np.linalg.solve(X.T@X+np.diag([0.,RIDGE,RIDGE]),X.T)
    return mats,weights
@njit
def predict(k,history,w,mode,mats,weights):
    wf=NOM.copy(); wf[6]=history[k]
    if mode==2:
        wf[6:]=w[6:]; return wf # Oracle only; nominal physical parameters.
    if mode==0 or k<4: return wf
    n=min(k+1,WINDOW); best=1e100; period=3.; mean=0.; a=0.; b=0.
    for j in range(len(PERIODS)):
        c=np.zeros(3)
        for z in range(3):
            for i in range(n): c[z]+=weights[k,j,z,i]*history[k-n+1+i]
        if abs(c[0])>5. or np.hypot(c[1],c[2])>5.: continue
        loss=RIDGE*(c[1]**2+c[2]**2)
        for i in range(n):
            err=history[k-n+1+i]-(mats[k,j,i,0]*c[0]+mats[k,j,i,1]*c[1]+mats[k,j,i,2]*c[2]); loss+=err**2
        if loss<best: best=loss; mean=c[0]; a=c[1]; b=c[2]; period=PERIODS[j]
    if best<1e99:
        blend=min(1.,(k-3)/3.); wf[6]=(1-blend)*history[k]+blend*mean; wf[7]=blend*np.hypot(a,b); wf[8]=period; wf[9]=np.arctan2(b,a)
    return wf
@njit
def sim(w,mode,h,noise,mats,weights):
    n=int(round(DT/h)); h=DT/n; t=0.; s=S0.copy(); theta=7.; maxrate=0.; hist=np.zeros(100); trace=np.full((100,9),np.nan); fallback=0
    for k in range(100):
        hist[k]=f.wind(t,w)+noise[k]; wf=predict(k,hist,w,mode,mats,weights)
        r=f.tracking(t,theta,0.,DT); chosen=r; best=-1e10
        for a in np.array([r,-5.,-2.5,0.,2.5,5.]):
            a=min((40.-theta)/DT,max(-theta/DT,a)); value=f.forecast(t,s.copy(),theta,wf,a,DT)
            if value>best+1e-8: best=value; chosen=a
        if best>-1e8: r=chosen
        else: fallback+=1
        maxrate=max(maxrate,abs(r)); trace[k]=np.array([t,s[0],theta,f.wind(t,w),hist[k],f.wind(t+DT,wf),f.wind(t+DT,w),r,wf[8]])
        for _ in range(n):
            sn,elapsed,flag=f.step(t,s,h,w,theta,r)
            if flag==-1: return np.nan,maxrate,trace,fallback
            theta+=r*elapsed; t+=elapsed; s=sn
            if flag==1: return s[0],maxrate,trace,fallback
    return np.nan,maxrate,trace,fallback
@njit
def batch(ss,mode,h,noise,mats,weights):
    x=np.empty(len(ss)); rates=np.empty(len(ss)); fb=np.empty(len(ss),np.int64)
    for i in range(len(ss)): x[i],rates[i],_,fb[i]=sim(ss[i],mode,h,noise[i],mats,weights)
    return x,rates,fb
@njit
def errors(ss,noise,mats,weights):
    se=np.zeros((2,2,3)); count=np.zeros(2,np.int64); horizons=np.array([.4,.8,1.6]); history=np.zeros(100)
    for i in range(len(ss)):
        w=ss[i]
        for k in range(12):
            t=k*DT; history[k]=f.wind(t,w)+noise[i,k]; group=0 if k<6 else 1; count[group]+=1
            for mode in range(2):
                wf=predict(k,history,w,mode,mats,weights)
                for j in range(3): se[mode,group,j]+=(f.wind(t+horizons[j],wf)-f.wind(t+horizons[j],w))**2
    return se,count
def write(name,header,rows):
    with (OUT/name).open('w',newline='') as file:
        writer=csv.writer(file); writer.writerow(header); writer.writerows(rows)
def main():
    mats,weights=design(); refs=f.reference()
    def evaluate(ss,h=.01,noise=None):
        if noise is None: noise=np.zeros((len(ss),100))
        z=np.zeros((len(ss),100,2)); base=u.batch(u.BASE,ss,h); tail=u.batch(f.TAIL,ss,h)
        vals={'baseline':(base,np.zeros(len(ss)),np.zeros(len(ss))), 'tail_rate5':(tail,np.full(len(ss),5.0000000167),np.zeros(len(ss)))}
        if not np.any(noise):
            for name,mode,p in [('P_feedback',1,P),('PID_feedback',2,PID)]:
                x,r=f.batch(ss,mode,p,refs,h,0.,z); vals[name]=(x,r,np.zeros(len(ss)))
        for name,mode in [('MPC_constant',0),('MPC_harmonic',1),('MPC_oracle_wind',2)]: vals[name]=batch(ss,mode,h,noise,mats,weights)
        return vals
    def summary(vals):
        b=vals['baseline'][0]; c=vals['MPC_constant'][0]; rows=[]
        for name,(x,r,fb) in vals.items():
            mask=np.isfinite(x)&np.isfinite(c); d=x[mask]-c[mask]
            rows.append(f.stats(name,x,b,r)+[float(np.mean(d)) if len(d) else np.nan,float(np.sum(fb))])
        return rows
    header=f.HEADER+['mean_delta_vs_constant_MPC_m','fallback_decisions']
    ss=u.sample(1000,20261215); vals=evaluate(ss); rows=summary(vals); write('summary.csv',header,rows); print('MAIN',rows,flush=True)
    write('test.csv',['id',*u.FIELDS,*vals],[[i,*s,*[vals[n][0][i] for n in vals]] for i,s in enumerate(ss)])
    stress=[]; raw=[]
    for T in [1.5,2.5,4.]:
        for A in [0.,1.,2.,3.,4.]:
            scenarios=np.tile(u.NOM,(16,1)); scenarios[:,7]=A; scenarios[:,8]=T; scenarios[:,9]=np.linspace(0,2*np.pi,16,endpoint=False)
            v=evaluate(scenarios); stress.extend([[T,A,*r] for r in summary(v)]); raw.extend([[T,A,s[9],*[v[n][0][i] for n in NAMES]] for i,s in enumerate(scenarios)])
        print('STRESS',T,flush=True)
    write('gust_summary.csv',['period_s','amplitude_m_s',*header],stress); write('gust_cases.csv',['period_s','amplitude_m_s','phase_rad',*NAMES],raw)
    noise_ss=u.sample(100,20261217); rng=np.random.default_rng(20261222); eps=rng.normal(size=(len(noise_ss),100)); noise_rows=[]; forecast_rows=[]
    for label,scenarios,noise in [('main',ss,np.zeros((len(ss),100))),('noise_0',noise_ss,eps*0),('noise_03',noise_ss,eps*.3),('noise_06',noise_ss,eps*.6)]:
        se,c=errors(scenarios,noise,mats,weights)
        for mode in range(2):
            for group in range(2):
                for j,H in enumerate([.4,.8,1.6]): forecast_rows.append([label,NAMES[4+mode],group,H,c[group],np.sqrt(se[mode,group,j]/c[group])])
        if label!='main':
            v=evaluate(scenarios,noise=noise); noise_rows.extend([[label,*r] for r in summary(v) if r[0] in NAMES[4:]])
    write('forecast_rmse.csv',['dataset','strategy','issue_group_0_early_1_late','horizon_s','n_predictions','rmse_m_s'],forecast_rows); write('noise_summary.csv',['dataset',*header],noise_rows); print('NOISE',noise_rows,flush=True)
    convergence=[]
    for i,s in [(-1,u.NOM),*list(enumerate(ss[:2]))]:
        for mode in range(3):
            xx=[sim(s,mode,h,np.zeros(100),mats,weights)[0] for h in [.02,.01,.005]]; convergence.append([i,NAMES[4+mode],*xx,xx[1]-xx[2]])
    write('step_check.csv',['scenario_id','strategy','h020','h010','h005','h010_minus_h005'],convergence)
    ex=u.NOM.copy(); ex[7:]=[3.,2.5,1.]; traces=[]
    for mode in range(3):
        _,_,tr,_=sim(ex,mode,.01,np.zeros(100),mats,weights); traces.extend([[NAMES[4+mode],*r] for r in tr[np.isfinite(tr[:,0])]])
    write('example_trace.csv',['strategy','simulation_t_s','X_m','theta_deg','wind_true','wind_measured','wind_forecast_next','wind_true_next','rate_deg_s','estimated_period_s'],traces)
    fig,ax=plt.subplots(figsize=(9,4.5)); names=NAMES[1:]; ax.boxplot([(vals[n][0]-vals['baseline'][0])[np.isfinite(vals[n][0]-vals['baseline'][0])] for n in names],showfliers=False); ax.set_xticks(np.arange(1,len(names)+1)); ax.set_xticklabels(names,rotation=20,ha='right'); ax.set_ylabel('Paired gain in horizontal X (m)'); ax.axhline(0,color='gray',ls='--'); fig.tight_layout(); fig.savefig(OUT/'gain_comparison.png',dpi=180); plt.close(fig)
    fig,axs=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,T in zip(axs,[1.5,2.5,4.]):
        for name in ['PID_feedback',*NAMES[4:]]:
            rr=[r for r in stress if r[0]==T and r[2]==name]; ax.plot([r[1] for r in rr],[r[9] for r in rr],'-o',label=name)
        ax.set(title=f'Period {T:g} s',xlabel='Gust amplitude (m/s)'); ax.axhline(0,color='gray',ls='--')
    axs[0].set_ylabel('Minimum paired gain (m)'); axs[-1].legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'gust_minimum.png',dpi=180); plt.close(fig)
    fig,axs=plt.subplots(2,1,figsize=(8,6),sharex=True)
    for mode in range(3):
        name=NAMES[4+mode]; rr=np.array([r[1:] for r in traces if r[0]==name]); axs[0].plot(rr[:,0]+DT,rr[:,5],'-o',label=name); axs[1].plot(rr[:,0],rr[:,2],'-o',label=name)
    tt=np.linspace(0,6,300); axs[0].plot(tt,[f.wind(t,ex) for t in tt],'k--',label='true wind'); axs[0].set_ylabel('Wind forecast (m/s)'); axs[0].legend(fontsize=8); axs[1].set(xlabel='Simulation time (s)',ylabel='Forward lean (deg)'); fig.tight_layout(); fig.savefig(OUT/'wind_trace.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4.5))
    for name in NAMES[4:6]:
        for group,ls in [(0,'--'),(1,'-')]:
            rr=[r for r in forecast_rows if r[0]=='main' and r[1]==name and r[2]==group]; ax.plot([r[3] for r in rr],[r[5] for r in rr],marker='o',ls=ls,label=f'{name}, '+('early' if group==0 else 'late'))
    ax.set(xlabel='Forecast horizon (s)',ylabel='Wind RMSE (m/s)'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'forecast_rmse.png',dpi=180); plt.close(fig)
if __name__=='__main__': main()
