"""Posture resolution, rate limits, wind adaptation and hill sensitivity. Run: python scripts/mukhamed_next.py.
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
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/next_experiments'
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
    U,beta,phi,omega=s[2:]; theta=schedule(t,p[:len(p)//2]); lam=schedule(t,p[len(p)//2:]); alpha=(phi-beta)*180/np.pi-theta
    if not (0<=alpha<=50 and 0<=theta<=40 and 0<=lam<=25 and U>0): return np.full(6,np.nan)
    coeff=np.zeros(3)
    for i in range(4,-1,-1):
        for z in range(3):
            v=0.
            for j in range(2,-1,-1): v=v*theta+(C[i,j,2,z]*lam+C[i,j,1,z])*lam+C[i,j,0,z]
            coeff[z]=coeff[z]*alpha+v
    D,L,M=.5*rho*U*U*coeff
    return np.array([U*np.cos(beta)+w,U*np.sin(beta),-g*np.sin(beta)-D/m,(L/m-g*np.cos(beta))/U,omega,M/I])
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
def dist(p,w=0.,h=.04,hy=HY): return fast(np.array(p,dtype=float),w,h,mp.start_state(w),hy)
def exact(p,w=0.,h=.005,hy=HY):
    def f(t,s):
        X,Y,U,beta,phi,omega=s; th,la=np.radians([schedule(t,p[:len(p)//2]),schedule(t,p[len(p)//2:])]); F=aerodynamic_forces(U,angle_of_attack(phi,beta,th),th,la,air_density_kg_m3=mp.rho,allow_extrapolation=False); vx,vy=ground_velocity(U,beta,w)
        return np.array([vx,vy,-mp.g*np.sin(beta)-F.drag_n/mp.m,(F.lift_n/mp.m-mp.g*np.cos(beta))/U,omega,F.moment_nm/mp.I])
    return mp.simulate(f,mp.start_state(w),h,lambda x: np.interp(x,HX,hy))
PREV=np.array([6.827314831351888,1.517582964925099,9.086816365980999,14.460422179359421,25,25,25,25])
WINDS=[-3.,-1.,0.,1.,3.]
def resample(p,n):
    k=len(p)//2; t=np.linspace(0,4.5,n); return np.array([schedule(x,p[:k]) for x in t]+[schedule(x,p[k:]) for x in t])
def rate(p):
    n=len(p)//2; return 1.5*np.max(np.abs(np.diff(p[:n])))/(4.5/(n-1)),1.5*np.max(np.abs(np.diff(p[n:])))/(4.5/(n-1))
def optimize(n,starts,winds=(0.,),cap=None,anchor=False):
    bounds=[(0.,40.)]*n+[(0.,25.)]*n
    if anchor: bounds[0]=(7.,7.); bounds[n]=(25.,25.)
    A=np.zeros((2*(n-1),2*n)); j=0
    for off in [0,n]:
        for k in range(n-1): A[j,off+k]=-1; A[j,off+k+1]=1; j+=1
    delta=None if cap is None else cap*(4.5/(n-1))/1.5
    cons=[] if cap is None else [LinearConstraint(A,-delta,delta)]
    def obj(p):
        d=[dist(p,w) for w in winds]; return -np.mean(d) if np.all(np.isfinite(d)) else 10000.
    def feasible(p): return all(l-1e-7<=x<=u+1e-7 for x,(l,u) in zip(p,bounds)) and (cap is None or max(rate(p))<=cap+1e-6)
    base=np.array([7.]*n+[25.]*n); starts=[resample(p,n) for p in starts]+[base]
    best=base.copy(); bestval=obj(best)
    for p in starts:
        p=np.clip(p,*np.array(bounds).T)
        if cap is not None:
            for off in [0,n]:
                for j in range(off+1,off+n): p[j]=np.clip(p[j],p[j-1]-delta,p[j-1]+delta)
        if feasible(p) and obj(p)<bestval: best,bestval=p.copy(),obj(p)
        if cap is None:
            r=minimize(obj,p,method='L-BFGS-B',bounds=bounds,options={'maxiter':100,'ftol':1e-10,'eps':1e-5})
        else:
            r=minimize(obj,p,method='SLSQP',bounds=bounds,constraints=cons,options={'maxiter':100,'ftol':1e-8,'eps':1e-5})
        if feasible(r.x) and obj(r.x)<bestval: best,bestval=r.x.copy(),obj(r.x)
    return best

def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f: w=csv.writer(f); w.writerow(header); w.writerows(rows)
def val(p,w=0.,h=.005,hy=HY):
    t,path=exact(p,w,h,hy); x=path[-1,0]; assert abs(dist(p,w,h,hy)-x)<1e-6; return x

def main():
    base=np.array([7.]*4+[25.]*4); assert abs(dist(base,h=.01)-mp.landing(h=.01))<1e-7
    cases={'baseline':base,'previous_4':PREV}; sizes=[]; rates=[]; windrows=[]; geometry=[]; checks=[]; nodes=[]
    bx=val(base); px=val(PREV); best=PREV; bestx=px
    for n in [4,6,8,12]:
        p=optimize(n,[best]); name=f'free_{n}'; cases[name]=p; x=val(p); sizes.append([n,x,x-bx,x-px,*rate(p),min(p[n:])]); print(name,x,rate(p),flush=True)
        if x>bestx: best,bestx=p,x
    for cap in [3.,5.,8.,12.]:
        p=optimize(8,[best],cap=cap,anchor=True); name=f'rate_{cap:g}'; cases[name]=p; x=val(p); rates.append([cap,x,x-bx,x-px,*rate(p),min(p[8:])]); print(name,x,rate(p),flush=True)
    robust=optimize(8,[cases['rate_5']],winds=tuple(WINDS),cap=5.,anchor=True); cases['robust_5']=robust
    for w in WINDS:
        p=optimize(8,[cases['rate_5'],robust],winds=(w,),cap=5.,anchor=True); cases[f'adaptive_{w:g}']=p
        row=[w,*[val(q,w) for q in [base,PREV,best,cases['rate_5'],robust,p]]]; windrows.append(row); print('wind',row,flush=True)
    for end in [0.,5.,10.,15.]:
        angles=np.interp(HX,[0,35,98,118,150],np.radians([25,37,37,30,end])); hy=-3.3-np.concatenate([[0],np.cumsum(np.tan(angles[:-1])*np.diff(HX))]); hs=np.r_[0,np.cumsum(np.hypot(np.diff(HX),np.diff(hy)))]; b=val(base,hy=hy)
        for name,p in [('baseline',base),('previous_4',PREV),('best_free',best),('rate_5',cases['rate_5'])]:
            x=val(p,hy=hy); geometry.append([end,name,x,np.interp(x,HX,hs),x-b])
    for name,p in cases.items():
        n=len(p)//2
        for t,th,la in zip(np.linspace(0,4.5,n),p[:n],p[n:]): nodes.append([name,t,t+mp.T0,th,la])
        w=float(name.split('_')[1]) if name.startswith('adaptive_') else 0.
        for h in [.04,.02,.01,.005]: checks.append([name,w,h,val(p,w,h)])
    write('resolution.csv',['nodes_per_angle','X_m','gain_baseline_m','gain_previous_m','max_theta_rate_deg_s','max_lambda_rate_deg_s','min_lambda_deg'],sizes)
    write('rate_limits.csv',['limit_deg_s','X_m','gain_baseline_m','gain_previous_m','max_theta_rate_deg_s','max_lambda_rate_deg_s','min_lambda_deg'],rates)
    write('wind.csv',['W_m_s','baseline_X_m','previous_X_m','best_free_X_m','calm_rate5_X_m','robust_rate5_X_m','adaptive_rate5_X_m'],windrows)
    write('hill_sensitivity.csv',['final_slope_deg','strategy','X_m','along_hill_m','gain_baseline_X_m'],geometry)
    write('control_nodes.csv',['strategy','simulation_t_s','time_since_takeoff_s','theta_deg','lambda_deg'],nodes); write('step_check.csv',['strategy','W_m_s','h_s','X_m'],checks)
    def plot(rows,cols,labels,xlabel,ylabel,file):
        fig,ax=plt.subplots(); a=np.array(rows,dtype=float)
        for j,label in zip(cols,labels): ax.plot(a[:,0],a[:,j],'o-',label=label)
        ax.set(xlabel=xlabel,ylabel=ylabel); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/file,dpi=180); plt.close(fig)
    plot(sizes,[1],['Optimized'],'Nodes per angle','Horizontal landing X (m)','resolution.png')
    plot(rates,[1],['Rate constrained'],'Rate cap (deg/s)','Horizontal landing X (m)','rate_limits.png')
    plot(windrows,[1,3,4,5,6],['Baseline','Best free','Calm cap 5','Robust cap 5','Adaptive cap 5'],'Wind (m/s; positive = tailwind)','Horizontal landing X (m)','wind.png')
    fig,ax=plt.subplots(); tt=np.linspace(0,5.5,400)
    for name,p in [('Previous 4 nodes',PREV),('Best free',best),('Rate cap 3',cases['rate_3']),('Rate cap 5',cases['rate_5']),('Robust rate 5',robust)]: ax.plot(tt+mp.T0,[schedule(t,p[:len(p)//2]) for t in tt],label=name)
    ax.set(xlabel='Time after take-off (s)',ylabel='Forward lean theta (deg)'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'controls.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots()
    for name in ['baseline','previous_4','best_free','rate_5']:
        r=[r for r in geometry if r[1]==name]; ax.plot([x[0] for x in r],[x[2] for x in r],'o-',label=name)
    ax.set(xlabel='Hypothetical final hill slope (deg)',ylabel='Horizontal landing X (m)'); ax.legend(fontsize=8); fig.tight_layout(); fig.savefig(OUT/'hill_sensitivity.png',dpi=180); plt.close(fig)
if __name__=='__main__': main()
