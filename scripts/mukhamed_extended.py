"""Extended posture control; run: python scripts/mukhamed_extended.py.
Requires numpy, scipy, matplotlib, numba. Original solver unchanged.
"""
from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import differential_evolution, minimize
from numba import njit
import make_plots as mp
from tomaz_aerodynamics import _COEFFICIENTS, aerodynamic_forces, angle_of_attack, ground_velocity
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/extension'
OUT.mkdir(parents=True,exist_ok=True)
K=np.array([0.,1.5,3.,4.5]); C=np.zeros((5,3,3,3))
for ijk, v in _COEFFICIENTS: C[ijk]=v
rho,g,m,I=mp.rho,mp.g,mp.m,mp.I
HX,HY=mp.HX,mp.HY
@njit
def schedule(t,v):
    k=min(int(max(t,0.)/1.5),2); q=min(max((t-K[k])/1.5,0.),1.)
    return v[k]+(v[k+1]-v[k])*q*q*(3-2*q)
@njit
def rhs(t,s,p,w):
    U,beta,phi,omega=s[2:]; theta=schedule(t,p[:4]); lam=schedule(t,p[4:]); alpha=(phi-beta)*180/np.pi-theta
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
def fast(p,w,h,s):
    t=0.
    while t<20.:
        sn=rk(t,s,h,p,w)
        if not np.all(np.isfinite(sn)): return np.nan
        if sn[1]<=np.interp(sn[0],HX,HY):
            lo,hi=0.,h
            for i in range(40):
                mid=(lo+hi)/2; sm=rk(t,s,mid,p,w)
                if not np.all(np.isfinite(sm)): return np.nan
                if sm[1]>np.interp(sm[0],HX,HY): lo=mid
                else: hi=mid
            return rk(t,s,lo,p,w)[0]
        s=sn; t+=h
    return np.nan
def dist(p,w=0.,h=.04): return fast(np.array(p,dtype=float),w,h,mp.start_state(w))
def exact(p,w=0.,h=.005):
    def f(t,s):
        X,Y,U,beta,phi,omega=s; th,la=np.radians([schedule(t,p[:4]),schedule(t,p[4:])]); F=aerodynamic_forces(U,angle_of_attack(phi,beta,th),th,la,air_density_kg_m3=mp.rho,allow_extrapolation=False); vx,vy=ground_velocity(U,beta,w)
        return np.array([vx,vy,-mp.g*np.sin(beta)-F.drag_n/mp.m,(F.lift_n/mp.m-mp.g*np.cos(beta))/U,omega,F.moment_nm/mp.I])
    return mp.simulate(f,mp.start_state(w),h,mp.hill)
def opt(name,seed_p,free,bounds,seed=42,winds=(0.,)):
    seed_p=np.array(seed_p,dtype=float); free=np.array(free)
    def unpack(x):
        p=seed_p.copy(); p[free]=x; return p
    def obj(x):
        ds=[dist(unpack(x),w) for w in winds]; return -np.mean(ds) if np.all(np.isfinite(ds)) else 1e4
    r=differential_evolution(obj,bounds,seed=seed,popsize=7,maxiter=45,tol=1e-7,polish=False,x0=seed_p[free])
    local=minimize(obj,r.x,method='L-BFGS-B',bounds=bounds,options={'maxiter':150,'ftol':1e-12})
    p=unpack(min([(obj(seed_p[free]),seed_p[free]),(r.fun,r.x),(local.fun,local.x)],key=lambda a:a[0])[1]); print(name,dist(p),p,flush=True); return p
def write(name,header,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.writer(f); w.writerow(header); w.writerows(rows)
def main():
    base=np.array([7.]*4+[25.]*4); fixed=np.array([7.75]*4+[25.]*4)
    assert abs(dist(base,h=.01)-mp.landing(h=.01))<1e-8
    th=opt('dynamic_theta',fixed,range(4),[(0,40)]*4)
    la=opt('dynamic_lambda',base,range(4,8),[(0,25)]*4)
    joint=opt('joint',th,range(8),[(0,40)]*4+[(0,25)]*4)
    start=joint.copy(); start[0]=7; start[4]=25
    anchored=opt('joint_fixed_start',start,[1,2,3,5,6,7],[(0,40)]*3+[(0,25)]*3)
    cases={'baseline':base,'previous_best_fixed':fixed,'dynamic_theta':th,'dynamic_lambda':la,'joint':joint,'joint_fixed_start':anchored}
    rows=[]; checks=[]; winds=[]; paths={}; bx=exact(base)[1][-1,0]
    for name,p in cases.items():
        try: ts,path=exact(p)
        except ValueError:
            print('Rejected fine-grid candidate',name,flush=True); continue
        paths[name]=(ts,path); x=path[-1,0]; theta=np.array([schedule(t,p[:4]) for t in ts]); alpha=np.degrees(path[:,4]-path[:,3])-theta
        assert abs(dist(p,h=.005)-x)<1e-7
        rows.append([name,*p,x,x-bx,ts[-1],min(alpha),max(alpha),min(path[:,2]),max(path[:,2]),abs(path[-1,1]-mp.hill(x))])
        for h in [.04,.02,.01,.005]:
            try: xx=exact(p,h=h)[1][-1,0]
            except ValueError: xx=np.nan
            checks.append([name,h,xx])
        for w in [-3.,-1.,0.,1.,3.]:
            try: xx=exact(p,w=w,h=.01)[1][-1,0]
            except ValueError: xx=np.nan
            winds.append([name,w,xx])
    write('strategies.csv',['strategy',*[f'theta_{t:g}_deg' for t in K],*[f'lambda_{t:g}_deg' for t in K],'X_m','gain_vs_baseline_m','simulation_time_s','min_alpha_deg','max_alpha_deg','min_U_m_s','max_U_m_s','landing_residual_m'],rows)
    write('step_check.csv',['strategy','h_s','X_m'],checks); write('wind_validation.csv',['strategy','W_m_s','X_m'],winds)
    fig,ax=plt.subplots(1,2,figsize=(10,4)); tt=np.linspace(0,max(t[-1] for t,_ in paths.values()),400)
    for name in paths:
        p=cases[name]
        for a,v in zip(ax,[p[:4],p[4:]]): a.plot(tt+mp.T0,[schedule(t,v) for t in tt],label=name.replace('_',' '))
    for a,l in zip(ax,['Forward lean θ (deg)','Ski opening λ (deg)']): a.set(xlabel='Time since take-off (s)',ylabel=l); a.grid(alpha=.3)
    ax[0].legend(fontsize=7); fig.tight_layout(); fig.savefig(OUT/'controls.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4)); ax.barh([r[0].replace('_',' ') for r in rows],[r[10] for r in rows]); ax.set(xlabel='Gain over baseline horizontal distance (m)'); ax.invert_yaxis(); fig.tight_layout(); fig.savefig(OUT/'gains.png',dpi=180); plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,4.5))
    for name in paths:
        ax.plot([r[1] for r in winds if r[0]==name],[r[2] for r in winds if r[0]==name],'o-',label=name.replace('_',' '))
    ax.set(xlabel='Wind (m/s; positive = tailwind)',ylabel='Horizontal distance X (m)'); ax.legend(fontsize=7); fig.tight_layout(); fig.savefig(OUT/'wind_validation.png',dpi=180); plt.close(fig)
    print('Saved',OUT,flush=True)
if __name__=='__main__': main()
