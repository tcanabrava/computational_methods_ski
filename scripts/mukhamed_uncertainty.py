"""Uncertainty and gusts. Run: python scripts/mukhamed_uncertainty.py.
Requires numpy, scipy, matplotlib, numba. Original solver unchanged.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import minimize, LinearConstraint
from numba import njit
import make_plots as mp
from tomaz_aerodynamics import _COEFFICIENTS, aerodynamic_forces, angle_of_attack, ground_velocity
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/uncertainty'
OUT.mkdir(parents=True,exist_ok=True)
C=np.zeros((5,3,3,3))
for ijk, v in _COEFFICIENTS: C[ijk]=v
rho,g,m,I=mp.rho,mp.g,mp.m,mp.I
HX,HY=mp.HX,mp.HY
@njit
def schedule(t,v):
    dt=4.5/(len(v)-1); k=min(int(max(t,0.)/dt),len(v)-2); q=min(max((t-k*dt)/dt,0.),1.)
    return v[k]+(v[k+1]-v[k])*q*q*(3-2*q)
@njit
def rhs(t,s,p,w):
    vx,vy,phi,omega=s[2:]; u=vx-(w[6]+w[7]*np.sin(2*np.pi*t/w[8]+w[9])); U=np.hypot(u,vy); beta=np.arctan2(vy,u); theta=schedule(t,p[:len(p)//2]); lam=schedule(t,p[len(p)//2:]); alpha=(phi-beta)*180/np.pi-theta
    if not (0<=alpha<=50 and 0<=theta<=40 and 0<=lam<=25 and U>0): return np.full(6,np.nan)
    coeff=np.zeros(3)
    for i in range(4,-1,-1):
        for z in range(3):
            v=0.
            for j in range(2,-1,-1): v=v*theta+(C[i,j,2,z]*lam+C[i,j,1,z])*lam+C[i,j,0,z]
            coeff[z]=coeff[z]*alpha+v
    D,L,M=.5*w[1]*U*U*coeff*w[3:6]
    return np.array([vx,vy,(-D*u-L*vy)/(U*w[0]),(-D*vy+L*u)/(U*w[0])-g,omega,M/w[2]])
@njit
def rk(t,s,h,p,w):
    a=rhs(t,s,p,w); b=rhs(t+h/2,s+h*a/2,p,w); c=rhs(t+h/2,s+h*b/2,p,w); d=rhs(t+h,s+h*c,p,w)
    return s+h*(a+2*b+2*c+d)/6
@njit
def fast(p,w,h,s,hy):
    t=0.
    while t<20.:
        sn=rk(t,s,h,p,w)
        if not np.all(np.isfinite(sn)): return np.nan
        if sn[1]<=np.interp(sn[0],HX,hy):
            lo,hi=0.,h
            for i in range(40):
                mid=(lo+hi)/2; sm=rk(t,s,mid,p,w)
                if not np.all(np.isfinite(sm)): return np.nan
                if sm[1]>np.interp(sm[0],HX,hy): lo=mid
                else: hi=mid
            return rk(t,s,lo,p,w)[0]
        s=sn; t+=h
    return np.nan
# Scenario: mass, density, inertia, drag/lift/moment scales, mean wind, gust amplitude, period, phase.
NOM=np.array([m,rho,I,1.,1.,1.,0.,0.,3.,0.])
FIELDS=['mass_kg','rho_kg_m3','inertia_kg_m2','drag_scale','lift_scale','moment_scale','mean_wind_m_s','gust_amp_m_s','gust_period_s','gust_phase_rad']
S0=mp.S0.copy(); S0[2:4]=[mp.S0[2]*np.cos(mp.S0[3]),mp.S0[2]*np.sin(mp.S0[3])]
BASE=np.array([7.]*8+[25.]*8)
CALM=np.array([7.,5.061033414356796,2.9181762714996533,5.061033414356795,7.2038905572139385,9.34674770007108,11.489604842928225,13.632461985785367]+[25.]*8)
OLD=np.array([7.,4.918475184171984,2.775618041314842,4.918475184171983,7.061332327029127,9.20418946988627,11.347046612743414,13.489903755600555]+[25.]*8)
FREE=np.array([5.869667538744178,6.800795698821936,3.56054393706722,1.5225858584652017,2.8386815535489895,4.946156330832301,7.28276789007147,9.215229958131182,11.264407209706638,12.133887204336329,14.22220801125827,15.237314633799134]+[25.]*12)
@njit
def land(p,s,h): return fast(p,s,h,S0,HY)
@njit
def batch(p,ss,h):
    out=np.empty(len(ss))
    for i in range(len(ss)): out[i]=land(p,ss[i],h)
    return out

def reference(p,s,h):
    def f(t,y):
        u=y[2]-(s[6]+s[7]*np.sin(2*np.pi*t/s[8]+s[9])); v=y[3]; U=np.hypot(u,v); beta=np.arctan2(v,u); n=len(p)//2
        th,la=np.radians([schedule(t,p[:n]),schedule(t,p[n:])]); F=aerodynamic_forces(U,y[4]-beta-th,th,la,air_density_kg_m3=s[1])
        D,L,M=np.array([F.drag_n,F.lift_n,F.moment_nm])*s[3:6]
        return np.array([y[2],y[3],(-D*np.cos(beta)-L*np.sin(beta))/s[0],(-D*np.sin(beta)+L*np.cos(beta))/s[0]-g,y[5],M/s[2]])
    return mp.simulate(f,S0,h,mp.hill)[1][-1,0]

def sample(n,seed):
    rng=np.random.default_rng(seed); lo=[57,1.14,9,.95,.95,.95,-3,0,1.5,0]; hi=[63,1.26,11,1.05,1.05,1.05,3,2,4,2*np.pi]; return rng.uniform(lo,hi,(n,10))
def fit(ss,mode,starts):
    base=batch(BASE,ss,.04); assert np.all(np.isfinite(base))
    A=np.zeros((14,16))
    for i in range(7): A[i,i:i+2]=[-1,1]; A[i+7,i+8:i+10]=[-1,1]
    d=5*4.5/7/1.5; cons=[LinearConstraint(A,-d,d)]
    bounds=[(7,7)]+[(0,40)]*7+[(25,25)]+[(0,25)]*7
    def obj(p):
        v=batch(p,ss,.04)-base
        if not np.all(np.isfinite(v)): return 1000+100*np.sum(~np.isfinite(v))
        return -np.mean(v if mode=='mean' else np.sort(v)[:max(1,int(np.ceil(.2*len(v))))])
    best=min(starts,key=obj).copy(); bestf=obj(best)
    for p in starts:
        r=minimize(obj,p,method='SLSQP',bounds=bounds,constraints=cons,options={'maxiter':35,'ftol':1e-8,'eps':2e-5})
        if np.max(np.abs(A@r.x))<=d+1e-7 and np.all(r.x>=np.array(bounds)[:,0]-1e-8) and np.all(r.x<=np.array(bounds)[:,1]+1e-8) and obj(r.x)<bestf: best,bestf=r.x.copy(),obj(r.x)
        print('fit',mode,r.success,r.nit,obj(r.x),flush=True)
    return best

def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f: w=csv.writer(f); w.writerow(header); w.writerows(rows)
def main():
    check=[]
    for w in [-3.,0.,3.]:
        s=NOM.copy(); s[6]=w; a=land(BASE,s,.005); b=mp.landing(W=w,h=.005); check.append([w,a,b,a-b]); assert abs(a-b)<1e-6
    write('constant_wind_check.csv',['wind_m_s','ground_solver_X_m','original_X_m','difference_m'],check); print('constant wind checks',check,flush=True)
    cases={'baseline':BASE,'calm_rate5':CALM,'previous_robust_rate5':OLD,'free12':FREE}
    sr=[]
    for j in range(6):
        frac=.1 if j==2 else .05
        for sign in [-1,0,1]:
            s=NOM.copy(); s[j]*=1+sign*frac
            a,b,c=[land(p,s,.01) for p in [BASE,CALM,FREE]]; sr.append([FIELDS[j],sign*frac,s[j],a,b,c,b-a,c-a])
    write('sensitivity.csv',['parameter','relative_change','value','baseline_X_m','calm_rate5_X_m','free12_X_m','rate5_gain_m','free12_gain_m'],sr); print('sensitivity complete',flush=True)
    train=sample(32,20261212); test=sample(1000,20261213)
    validtrain=np.isfinite(batch(BASE,train,.04)); print('train valid',sum(validtrain),flush=True); assert sum(validtrain)>=25
    mean=fit(train[validtrain],'mean',[OLD,CALM]); cases['uncertainty_mean_rate5']=mean
    tail=fit(train[validtrain],'tail',[mean,OLD]); cases['uncertainty_tail_rate5']=tail
    names=list(cases); print('optimized',mean,tail,flush=True)
    def evaluate(ss,h): return np.column_stack([batch(p,ss,h) for p in cases.values()])
    a=evaluate(train,.01); b=evaluate(test,.01)
    write('training.csv',['id',*FIELDS,*names],[[i,*s,*row] for i,(s,row) in enumerate(zip(train,a))]); write('test.csv',['id',*FIELDS,*names],[[i,*s,*row] for i,(s,row) in enumerate(zip(test,b))])
    summary=[]
    for j,name in enumerate(names):
        ok=np.isfinite(b[:,0])&np.isfinite(b[:,j]); v=b[ok,j]; gain=v-b[ok,0]; k=max(1,int(np.ceil(.2*len(v))))
        summary.append([name,len(v),len(b)-np.sum(np.isfinite(b[:,j])),np.mean(v),np.std(v,ddof=1),np.quantile(v,.05),np.mean(gain),np.quantile(gain,.05),np.mean(np.sort(gain)[:k]),np.min(gain),np.mean(gain>1e-8),land(cases[name],NOM,.005)])
    write('summary.csv',['strategy','paired_valid_n','invalid_policy_n','mean_X_m','sd_X_m','p05_X_m','mean_gain_m','p05_gain_m','worst20pct_mean_gain_m','min_gain_m','fraction_improved','nominal_X_m'],summary); print('summary',summary,flush=True)
    gr=[]
    for amp in [0.,1.,2.,3.]:
        for phase in np.linspace(0,2*np.pi,12,endpoint=False):
            s=NOM.copy(); s[7:]=[amp,2.5,phase]; gr.append([amp,phase,*[land(p,s,.01) for p in cases.values()]])
    write('gust_scan.csv',['amplitude_m_s','phase_rad',*names],gr)
    rows=[]
    for name,p in cases.items():
        n=len(p)//2
        for t,th,la in zip(np.linspace(0,4.5,n),p[:n],p[n:]): rows.append([name,t,t+mp.T0,th,la])
    write('control_nodes.csv',['strategy','simulation_t_s','time_since_takeoff_s','theta_deg','lambda_deg'],rows)
    cr=[]
    for i,s in [(-1,NOM),*list(enumerate(test[:2]))]:
        for name,p in cases.items():
            fine=land(p,s,.005); medium=land(p,s,.01); coarse=land(p,s,.02)
            if np.isfinite(fine):
                ref=reference(p,s,.005); assert abs(ref-fine)<1e-6
            else: ref=np.nan
            cr.append([i,name,coarse,medium,fine,ref,medium-fine])
    write('step_check.csv',['scenario_id','strategy','X_h020','X_h010','X_h005','reference_h005','h010_minus_h005'],cr)
    fig,ax=plt.subplots(figsize=(8,4.5)); ax.boxplot([b[np.isfinite(b[:,j])&np.isfinite(b[:,0]),j]-b[np.isfinite(b[:,j])&np.isfinite(b[:,0]),0] for j in range(1,len(names))],showfliers=False); ax.set_xticks(range(1,6)); ax.set_xticklabels(['Calm 5','Prior robust 5','Free 12','Mean robust 5','Tail robust 5']); ax.axhline(0,color='gray',ls='--'); ax.set(ylabel='Paired gain in horizontal X (m)'); ax.tick_params(axis='x',rotation=15); fig.tight_layout(); fig.savefig(OUT/'gain_distribution.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.5)); x=np.arange(6); rr=np.array([r[6] for r in sr]).reshape(6,3); ax.barh(x-.18,rr[:,0],.35,label='Lower parameter'); ax.barh(x+.18,rr[:,2],.35,label='Higher parameter'); ax.set(yticks=x,yticklabels=FIELDS[:6],xlabel='Paired gain of calm rate-5 strategy (m)'); ax.legend(); fig.tight_layout(); fig.savefig(OUT/'sensitivity.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.5)); gg=np.array(gr); sel=gg[:,0]==2
    for j in [0,1,4,5]: ax.plot(np.degrees(gg[sel,1]),gg[sel,j+2],'o-',label=names[j])
    ax.set(xlabel='Gust phase at simulation start (deg)',ylabel='Horizontal landing X (m)'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'gust_phase.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.5)); tt=np.linspace(0,5.5,350)
    for name,p in cases.items(): ax.plot(tt+mp.T0,[schedule(t,p[:len(p)//2]) for t in tt],label=name)
    ax.set(xlabel='Time since take-off (s)',ylabel='Forward lean (deg)'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'controls.png',dpi=180); plt.close(fig)
if __name__=='__main__': main()
