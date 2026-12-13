"""Recalculate saved-result statistics; does not rerun optimizers or alter prior results."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
R = ROOT / 'results/mukhamed'
OUT = R / 'final'
OUT.mkdir(parents=True, exist_ok=True)

def read(path):
    with (R/path).open(newline='', encoding='utf-8') as f:
        return list(csv.DictReader(f))

def write(path, rows):
    with (OUT/path).open('w', newline='', encoding='utf-8') as f:
        w=csv.writer(f); w.writerows(rows)

def check(a,b):
    np.testing.assert_allclose(float(a),float(b),rtol=0,atol=1e-8)

def audit():
    summary=[['stage','family','strategy','total','invalid_policy','paired_valid','improved','common_valid','paired_mean_gain_m','common_mean_gain_m','common_min_gain_m']]
    checks=[]; outputs={}
    for stage in ['uncertainty','feedback','wind_prediction','turbulence','hybrid']:
        raw=read(f'{stage}/test.csv'); ref=read(f'{stage}/summary.csv')
        names=list(raw[0]); names=names[names.index('baseline'):]
        families=sorted({r.get('family','all') for r in raw})
        a=np.array([[float(r[n]) for n in names] for r in raw]); outputs[stage]=(names,a)
        for fam in families+(['all'] if families!=['all'] else []):
            v=a if fam=='all' else a[[r['family']==fam for r in raw]]
            b=v[:,0]; common=np.isfinite(v).all(axis=1)
            for i,n in enumerate(names):
                x=v[:,i]; paired=np.isfinite(b)&np.isfinite(x); g=x[paired]-b[paired]; gc=x[common]-b[common]
                invalid=int((~np.isfinite(x)).sum()); improved=int(np.sum(g>1e-8))
                summary.append([stage,fam,n,len(v),invalid,len(g),improved,int(common.sum()),np.mean(g),np.mean(gc),np.min(gc)])
                match=[r for r in ref if r['strategy']==n and r.get('family','all')==fam]
                if match:
                    r=match[0]; check(invalid,r.get('invalid',r.get('invalid_n',r.get('invalid_policy_n')))); check(len(g),r.get('paired_valid',r.get('paired_valid_n')))
                    if 'common_mean_gain_m' in r:
                        check(np.mean(gc),r['common_mean_gain_m']); check(common.sum(),r.get('common_valid',r.get('common_valid_n')))
                    else: check(np.mean(g),r['mean_gain_m'])
                    checks.append((stage,fam,n))
    write('recomputed_statistics.csv',summary)
    names,a=outputs['hybrid']; v=a[np.isfinite(a).all(axis=1)]; delta=v[:,names.index('MPC_hybrid')]-v[:,names.index('MPC_constant')]; se=np.std(delta,ddof=1)/np.sqrt(len(delta)); avg=delta.mean()
    write('hybrid_paired_effect.csv',[['common_n','mean_difference_m','se_m','normal_approx_95_low_m','normal_approx_95_high_m'],[len(delta),avg,se,avg-1.96*se,avg+1.96*se]])
    check(len(delta),394)
    # Explicitly verify that the feedback and wind studies share the same inputs and baseline.
    a=read('feedback/test.csv'); b=read('wind_prediction/test.csv'); assert len(a)==len(b)
    fields=list(a[0])[:list(a[0]).index('baseline')+1]
    for r,s in zip(a,b):
        for f in fields: check(r[f],s[f])
    print(f'PASS: {len(checks)} saved summary rows checked; feedback/wind scenario inputs and baseline identical ({len(a)} rows).')
    print(f'Hybrid common n={len(delta)}; paired delta={avg:.9f} m; SE={se:.9f} m.')
    return outputs

def plots(outputs):
    s=read('extension/strategies.csv'); d={r['strategy']:float(r['X_m']) for r in s}; base=d['baseline']
    r=read('next_experiments/resolution.csv'); q=read('next_experiments/rate_limits.csv'); f=read('feedback/summary.csv')
    labels=['Fixed posture','4 nodes','8 nodes','12 nodes','8 nodes, 5°/s','MPC, 5°/s']; vals=[d['previous_best_fixed']-base,d['dynamic_theta']-base,float(r[2]['X_m'])-base,float(r[3]['X_m'])-base,float(q[1]['X_m'])-base,float(next(x['nominal_X_m'] for x in f if x['strategy']=='MPC'))-base]
    write('nominal_comparison.csv',[['strategy','X_m','gain_m']]+[[n,base+x,x] for n,x in zip(labels,vals)])
    fig,ax=plt.subplots(figsize=(8,4.4)); bars=ax.barh(labels,vals); ax.invert_yaxis(); ax.bar_label(bars,fmt='%.3f',padding=4); ax.set(xlabel='Gain in horizontal landing coordinate (m)',title='Nominal conditions: no wind',xlim=(0,2.25)); ax.grid(axis='x',alpha=.2); fig.tight_layout(); fig.savefig(OUT/'nominal_comparison.png',dpi=180); plt.close(fig)
    names,a=outputs['hybrid']; v=a[np.isfinite(a).all(axis=1)]; chosen=['tail_rate5','P_feedback','PID_feedback','MPC_constant','MPC_harmonic','MPC_mean_reverting','MPC_hard','MPC_hybrid','MPC_oracle']; gain=[np.mean(v[:,names.index(n)]-v[:,0]) for n in chosen]; pretty=['Robust','P feedback','PID','Constant MPC','Harmonic MPC','Mean-reverting MPC','Hard switching','Soft hybrid','Oracle (diagnostic)']; fig,ax=plt.subplots(figsize=(8,5)); bars=ax.barh(pretty,gain); ax.invert_yaxis(); ax.bar_label(bars,fmt='%.3f',padding=4); ax.set(xlabel='Mean paired horizontal gain (m)',title=f'Four wind families: {len(v)} common valid scenarios',xlim=(0,2.5)); ax.grid(axis='x',alpha=.2); fig.tight_layout(); fig.savefig(OUT/'hybrid_comparison.png',dpi=180); plt.close(fig)

if __name__=='__main__':
    plots(audit())
