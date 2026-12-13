"""Cross-profile experiments, using HillProfiles and previous controllers.
Run from repository root: python scripts/mukhamed_hill_integration.py --n 30
A fresh process for each hill ensures Numba compiles the corresponding ground arrays.
"""
import argparse, csv, subprocess, sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import make_plots as mp, hills
import mukhamed_next as nx, mukhamed_uncertainty as u, mukhamed_feedback as f
import mukhamed_turbulence as t, mukhamed_hybrid as hyb, mukhamed_wind as wind
from scipy.optimize import minimize, LinearConstraint, minimize_scalar
from tomaz_aerodynamics import aerodynamic_forces
OUT=Path(__file__).resolve().parents[1]/'results/mukhamed/hill_integration'
HILLS={'Okurayama':dict(K=123,HS=137,beta=34.,v0_kmh=95.),'Garmisch':dict(K=125,HS=142,beta=34.7,v0_kmh=94.3),'Planica':dict(K=200,HS=240,beta=33.2,v0_kmh=108.)}
BASE=np.array([7.]*8+[25.]*8)
FAMILIES=['OU','pulse','shift','harmonic']
NAMES=['baseline','robust','PID','MPC_constant','MPC_mean_reverting','MPC_hybrid']

def trace(p,hill,w=0.,h=.005):
    ww=u.NOM.copy(); ww[6]=w
    ts,ys=mp.simulate(lambda now,s:u.rhs(now,s,p,ww),u.S0.copy(),h,hill)
    rows=[]; n=len(p)//2
    for now,s in zip(ts,ys):
        x,y,vx,vy,phi,omega=s; th=nx.schedule(now,p[:n]); la=nx.schedule(now,p[n:]); U=np.hypot(vx-w,vy); alpha=phi-np.arctan2(vy,vx-w)-np.radians(th)
        force=aerodynamic_forces(U,alpha,np.radians(th),np.radians(la),air_density_kg_m3=mp.rho)
        rows.append([now+mp.T0,x,y,y-float(hill(x)),th,la,np.degrees(alpha),U,force.lift_n,force.drag_n,force.moment_nm,force.lift_n/force.drag_n,vx,vy])
    a=np.array(rows); assert np.isfinite(a).all(); return a

def optimize(cap):
    n=8 if cap else 12; bounds=[(0.,40.)]*n+[(0.,25.)]*n
    starts=[nx.resample(u.FREE,n),nx.resample(u.CALM,n),nx.resample(BASE,n)]
    cons=[]
    if cap:
        bounds[0]=(7.,7.); bounds[n]=(25.,25.); delta=cap*(4.5/(n-1))/1.5
        A=np.zeros((2*(n-1),2*n)); j=0
        for off in [0,n]:
            for k in range(n-1): A[j,off+k]=-1; A[j,off+k+1]=1; j+=1
        cons=[LinearConstraint(A,-delta,delta)]
    def obj(p):
        x=u.land(p,u.NOM,.025); return -x if np.isfinite(x) else 1e4
    best=None; bestval=np.inf
    for p in starts:
        p=np.clip(p,*np.array(bounds).T)
        if cap:
            for off in [0,n]:
                for j in range(off+1,off+n): p[j]=np.clip(p[j],p[j-1]-delta,p[j-1]+delta)
        r=minimize(obj,p,method='SLSQP' if cap else 'L-BFGS-B',bounds=bounds,constraints=cons,options={'maxiter':80,'ftol':1e-8,'eps':1e-5})
        for cand in [p,r.x]:
            if cap and max(nx.rate(cand))>cap+1e-6: continue
            val=obj(cand)
            if val<bestval: best,bestval=cand.copy(),val
    return best

def write(folder,name,header,rows):
    with (folder/name).open('w',newline='') as fp:
        wr=csv.writer(fp);wr.writerow(header.split(','));wr.writerows(rows)

def run(name,n):
    folder=OUT/name;folder.mkdir(parents=True,exist_ok=True)
    hill=mp.hill if name=='Original' else hills.make_hill(**hills.fis_params(**HILLS[name]))
    hx=mp.HX if name=='Original' else np.linspace(0,350,17501); hh=hill(hx)
    # Patch globals before the first Numba call (new interpreter per profile).
    for module in (u,f,t,nx): module.HX=hx; module.HY=hh
    assert u.S0[1]>hill(u.S0[0])
    results=[]; winds=[]; nodes=[]; metrics=[]; traces=[]; checks=[]; raw=[]; sums=[]
    base=trace(BASE,hill); bx=base[-1,1]; bs=hills.along_slope(hill,bx)
    def fixed(theta): return np.array([theta]*8+[25.]*8)
    def objective(theta):
        x=u.land(fixed(theta),u.NOM,.025); return -x if np.isfinite(x) else 1e4
    grid=np.linspace(0,29,59); k=int(np.argmin([objective(a) for a in grid])); opt=minimize_scalar(objective,bounds=(grid[max(0,k-1)],grid[min(len(grid)-1,k+1)]),method='bounded')
    policies={'baseline':BASE,'fixed_lean':fixed(opt.x),'transfer_free12':u.FREE,'transfer_rate5':u.CALM}
    if name!='Original': policies.update({'local_free12':optimize(None),'local_rate5':optimize(5.)})
    integrate=getattr(np,'trapezoid',None) or np.trapz
    for strategy,p in policies.items():
        a=trace(p,hill); x=a[-1,1]; sl=hills.along_slope(hill,x); results.append([name,strategy,x,sl,x-bx,sl-bs,*nx.rate(p),p[0],p[len(p)//2]])
        nodes.extend([[name,strategy,j*4.5/(len(p)//2-1),p[j],p[j+len(p)//2]] for j in range(len(p)//2)])
        metrics.append([name,strategy,a[-1,0]-.4,a[:,3].max(),a[:,7].max(),a[-1,7],integrate(a[:,8],a[:,0]),integrate(a[:,9],a[:,0]),integrate(a[:,11],a[:,0])/(a[-1,0]-a[0,0]),np.hypot(a[-1,12],a[-1,13]),a[:,6].min(),a[:,6].max()])
        if strategy in ('baseline','local_free12','local_rate5','transfer_free12'): traces.extend([[name,strategy,*row] for row in a])
        xx=[u.land(p,u.NOM,h) for h in [.01,.005]];checks.append([name,strategy,*xx,xx[1]-xx[0],xx[1]-x]); assert abs(xx[1]-x)<.002
    for W in [-1.,0.,1.]:
        a=trace(BASE,hill,W); x=a[-1,1]; winds.append([name,W,x,hills.along_slope(hill,x)])
    print(name,[(r[1],round(r[2],4),round(r[4],4)) for r in results],flush=True)
    for filename,header,rows in [
      ('posture.csv','hill,strategy,horizontal_m,along_slope_m,gain_horizontal_m,gain_slope_m,max_theta_rate_deg_s,max_lambda_rate_deg_s,theta_initial_deg,lambda_initial_deg',results),
      ('wind_sensitivity.csv','hill,wind_m_s,horizontal_m,along_slope_m',winds),
      ('control_nodes.csv','hill,strategy,simulation_time_s,theta_deg,lambda_deg',nodes),
      ('dynamics_summary.csv','hill,strategy,modelled_duration_s,max_clearance_m,max_air_speed_m_s,landing_air_speed_m_s,lift_impulse_Ns,drag_impulse_Ns,mean_lift_drag,landing_ground_speed_m_s,alpha_min_deg,alpha_max_deg',metrics),
      ('dynamics_trace.csv','hill,strategy,time_after_takeoff_s,x_m,y_m,clearance_m,theta_deg,lambda_deg,alpha_deg,air_speed_m_s,lift_N,drag_N,moment_Nm,lift_drag,vx_m_s,vy_m_s',traces),
      ('step_check.csv','hill,strategy,h01_m,h005_m,difference_m,grid_minus_exact_m',checks)]:write(folder,filename,header,rows)
    mats,weights=wind.design(); refs=f.reference()
    z=np.zeros(100); y=np.zeros(t.NGRID); b=t.sim(u.NOM,y,0,.005,z,refs,mats,weights)[0]
    assert abs(b-bx)<.002,(name,b,bx)
    for i,fam in enumerate(FAMILIES):
        ss,ys=hyb.cases(n,20271210+100*i,fam); noise=np.zeros((n,100))
        vals=[t.batch(ss,ys,mode,.01,noise,refs,mats,weights) for mode in [0,1,3,4,6]]+[hyb.batch(ss,ys,.01,noise,mats,weights,False)]
        a=np.column_stack([v[0] for v in vals]); common=np.isfinite(a).all(axis=1); b=a[:,0]
        for j,strategy in enumerate(NAMES):
            pair=np.isfinite(b)&np.isfinite(a[:,j]); gain=a[common,j]-b[common]; diff=a[common,j]-a[common,3]; slopes=np.array([hills.along_slope(hill,x) for x in a[common,j]])-np.array([hills.along_slope(hill,x) for x in b[common]])
            sums.append([name,fam,strategy,len(b),int(common.sum()),int(np.isfinite(a[:,j]).sum()),int(pair.sum()),int(np.sum(pair&(a[:,j]>b+1e-8))),np.mean(gain) if len(gain) else np.nan,np.min(gain) if len(gain) else np.nan,np.mean(slopes) if len(slopes) else np.nan,np.mean(diff) if len(diff) else np.nan,np.max(vals[j][1]),int(vals[j][2].sum())])
        raw.extend([[name,fam,i,*row] for i,row in enumerate(a)])
        print(name,fam,int(common.sum()),[(nm,round(sums[-len(NAMES)+j][8],3)) for j,nm in enumerate(NAMES)],flush=True)
        write(folder,'controller_summary.csv','hill,family,strategy,n,common_valid,valid,paired_valid,improved,common_mean_gain_m,common_min_gain_m,common_mean_slope_gain_m,common_delta_vs_constant_m,max_rate_deg_s,fallbacks',sums)
        write(folder,'controller_test.csv','hill,family,id,'+','.join(NAMES),raw)

def supplemental(name):
    folder=OUT/name; folder.mkdir(parents=True,exist_ok=True)
    hill=mp.hill if name=='Original' else hills.make_hill(**hills.fis_params(**HILLS[name]))
    hx=mp.HX if name=='Original' else np.linspace(0,350,17501); hh=hill(hx)
    for module in (u,f,t,nx): module.HX=hx; module.HY=hh
    # Sensitivity of the baseline and the previously found rate-limited trajectory.
    rows=[]
    for j,(label,span) in enumerate(zip(u.FIELDS[:6],[.05,.05,.10,.05,.05,.05])):
        for rel in [-span,0.,span]:
            w=u.NOM.copy(); w[j]*=1+rel
            bx=u.land(BASE,w,.005); dx=u.land(u.CALM,w,.005)
            rows.append([name,label,rel,w[j],bx,dx,dx-bx])
    write(folder,'parameter_sensitivity.csv','hill,parameter,relative_change,value,baseline_m,transfer_rate5_m,gain_m',rows)
    mats,weights=wind.design(); refs=f.reference(); rows=[]
    for i,fam in enumerate(FAMILIES):
        ss,ys=hyb.cases(30,20271210+100*i,fam); z=np.zeros(100)
        for mode,label in [(0,'baseline'),(4,'MPC_constant'),(9,'MPC_hybrid')]:
            xx=[(hyb.sim(ss[0],ys[0],h,z,mats,weights,False)[0] if mode==9 else t.sim(ss[0],ys[0],mode,h,z,refs,mats,weights)[0]) for h in [.01,.005]]
            rows.append([name,fam,label,*xx,xx[1]-xx[0]])
    write(folder,'controller_step_check.csv','hill,family,strategy,h01_m,h005_m,difference_m',rows)
    print(name,'supplemental checks done',flush=True)

def aggregate():
    rows=[]
    for name in ['Original',*HILLS]:
        path=OUT/name/'controller_test.csv'
        with path.open(newline='') as fp:
            data=list(csv.DictReader(fp))
        a=np.array([[float(r[k]) for k in NAMES] for r in data]); common=np.isfinite(a).all(axis=1)
        for j,k in enumerate(NAMES):
            b=a[:,0]; x=a[:,j]; pair=np.isfinite(b)&np.isfinite(x); g=x[common]-b[common]; diff=x[common]-a[common,3]
            rows.append([name,k,len(a),int(common.sum()),int(np.isfinite(x).sum()),int(pair.sum()),int(np.sum(pair&(x>b))),np.mean(g) if len(g) else np.nan,np.min(g) if len(g) else np.nan,np.mean(diff) if len(diff) else np.nan])
    write(OUT,'aggregate.csv','hill,strategy,total,common_valid,valid,paired_valid,improved,common_mean_gain_m,common_min_gain_m,common_delta_vs_constant_m',rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('--n',type=int,default=30);p.add_argument('--hill',choices=['Original',*HILLS]);p.add_argument('--checks-only',action='store_true');a=p.parse_args()
    if a.hill:
        if a.checks_only: supplemental(a.hill)
        else: run(a.hill,a.n); supplemental(a.hill)
        return
    for name in ['Original',*HILLS]: subprocess.run([sys.executable,__file__,'--hill',name,'--n',str(a.n)]+(['--checks-only'] if a.checks_only else []),check=True)
    if not a.checks_only: aggregate()
if __name__=='__main__':main()
