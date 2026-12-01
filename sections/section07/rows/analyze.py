from pathlib import Path
import json,csv
import numpy as np
from scipy import stats,optimize
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent; OUT=ROOT/'outputs'
FAMILIES=['parallel','meridian','mixed_half','mixed_near_parallel']
def save(n,o): (OUT/(n+'.json')).write_text(json.dumps(o,indent=2,allow_nan=False))
def figure(n):
 j=1
 while (OUT/f'{n}_run{j}.pdf').exists(): j+=1
 plt.tight_layout(); plt.savefig(OUT/f'{n}_run{j}.pdf'); plt.savefig(OUT/f'{n}_run{j}.png',dpi=150); plt.close()

def direction(c,family):
 frac=1. if family in ['parallel','mixed_near_parallel'] else (0. if family=='meridian' else .25/(.25+.75/c**2))
 return frac+(1-frac)/c**2,(1-frac)+frac/c**2

def leading(mu,p,kx,kp):
 mu=np.asarray(mu,dtype=float)
 pm=stats.poisson.pmf(p,mu); prev=stats.poisson.pmf(p-1,mu)
 tail=np.divide(stats.poisson.sf(p,mu),mu,out=np.zeros_like(mu),where=mu!=0)
 return .25*(kx*mu*(pm-prev)+kp*(-pm+tail))

def maximum(p,kx,kp,upper):
 grid=np.linspace(0,upper,6001); vals=abs(leading(grid,p,kx,kp))
 loc=np.flatnonzero((vals[1:-1]>=vals[:-2])&(vals[1:-1]>=vals[2:]))+1
 candidates=[(float(vals[0]),0.),(float(vals[-1]),upper)]
 for j in loc:
  opt=optimize.minimize_scalar(lambda x:-float(abs(leading(x,p,kx,kp))),bounds=(grid[j-1],grid[j+1]),method='bounded',options={'xatol':1e-13})
  candidates.append((-float(opt.fun),float(opt.x)))
 return max(candidates)

rates=[]; rows=[]
for stage in ['capped','supplement']:
 for c in [2,1.25]:
  for family in FAMILIES:
   f=OUT/f'{stage}_c{c:g}_{family}.json'
   if not f.exists(): raise RuntimeError(f'incomplete sweep {f}')
   data=json.loads(f.read_text()); rates.extend(data['rates']); rows.extend(data['rows'])
constants=[]
for c in [2,1.25]:
 for family in FAMILIES:
  kx,kp=direction(c,family)
  for p in [4,8]:
   band,mu_band=maximum(p,kx,kp,3*p)
   U=12*p+50; global_,mu_global=maximum(p,kx,kp,U)
   # For mu>=U>p+2 the Poisson factors and mu*pi_j decrease.
   # Bound the absolute value by their values at U plus kp/(4U).
   tail_bound=.25*(kx*U*(stats.poisson.pmf(p,U)+stats.poisson.pmf(p-1,U))+kp*(stats.poisson.pmf(p,U)+1/U))
   assert tail_bound<global_
   constants.append(dict(c=c,family=family,p=p,kappa_xi_limit=kx,kappa_perp_limit=kp,constant_0_3p=band,mu_at_max_0_3p=mu_band,constant_global=global_,mu_at_max_global=mu_global,search_limit=U,beyond_search_upper_bound=float(tail_bound)))
save('direction_constants',constants)
metrics=[]; coverage=[]
for scope in ['capped','full_band']:
 for c in [2,1.25]:
  for family in FAMILIES:
   for p in [4,8]:
    const=next(v for v in constants if v['c']==c and v['family']==family and v['p']==p)
    for r in [.02,.05]:
     group=[v for v in rows if v['c']==c and v['family']==family and v['p']==p and v['r']==r and (scope=='full_band' or v['stage']=='capped')]
     achieved=max(v['mu'] for v in group)
     valid=[v for v in group if v['mu']<=3*p]
     coverage.append(dict(scope=scope,c=c,family=family,p=p,r=r,n_max=max(v['n'] for v in group),mu_min=min(v['mu'] for v in group),mu_max=achieved,target=3*p,reaches_target=achieved>=3*p,band_n_max=max(v['n'] for v in valid),band_mu_max=max(v['mu'] for v in valid),band_samples=len(valid)))
     result=dict(scope=scope,c=c,family=family,p=p,r=r,samples=len(valid),band_mu_max=max(v['mu'] for v in valid))
     for field in ['plus_scaled_deviation','minus_scaled_deviation','defect_scaled_deviation']:
      v=max(valid,key=lambda z:z[field]); result[field]=v[field]; result[field+'_mu']=v['mu']; result[field+'_n']=v['n']; result[field+'_m']=v['m']
     a=max(valid,key=lambda v:abs(v['exact_jump_defect'])); b=max(valid,key=lambda v:abs(v['predicted_defect']))
     result.update(measured_sup=abs(a['exact_jump_defect']),measured_constant=abs(a['exact_jump_defect'])/r,measured_mu=a['mu'],measured_n=a['n'],measured_m=a['m'],sampled_predicted_sup=abs(b['predicted_defect']),sampled_predicted_constant=abs(b['predicted_defect'])/r,sampled_predicted_mu=b['mu'],continuous_predicted_sup=r*const['constant_global'],continuous_predicted_constant=const['constant_global'],continuous_predicted_mu=const['mu_at_max_global'],measured_to_continuous_ratio=abs(a['exact_jump_defect'])/(r*const['constant_global']),measured_to_sampled_ratio=abs(a['exact_jump_defect'])/abs(b['predicted_defect']))
     side='plus' if result['plus_scaled_deviation']>=result['minus_scaled_deviation'] else 'minus'
     result.update(row_max=result[side+'_scaled_deviation'],row_max_mu=result[side+'_scaled_deviation_mu'],row_max_side=side)
     metrics.append(result)
save('coverage',coverage); save('metrics',metrics)
# Values over the entire capped sweep, also retained if mu exceeds 3p.
unrestricted=[]
for c in [2,1.25]:
 for family in FAMILIES:
  for p in [4,8]:
   for r in [.02,.05]:
    g=[v for v in rows if v['stage']=='capped' and v['c']==c and v['family']==family and v['p']==p and v['r']==r]
    rr=dict(c=c,family=family,p=p,r=r)
    for key in ['plus_scaled_deviation','minus_scaled_deviation','defect_scaled_deviation']:
     v=max(g,key=lambda v:v[key]); rr[key]=v[key]; rr[key+'_mu']=v['mu']
    v=max(g,key=lambda v:abs(v['exact_jump_defect'])); rr['measured_constant']=abs(v['exact_jump_defect'])/r; rr['measured_mu']=v['mu']
    unrestricted.append(rr)
save('capped_unrestricted_metrics',unrestricted)
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
for c in [2,1.25]:
 for p in [4,8]:
  fig,ax=plt.subplots(2,2,figsize=(8,6))
  for axi,family in zip(ax.ravel(),FAMILIES):
   kx,kp=direction(c,family); mus=np.linspace(0,3*p,1000)
   axi.plot(mus,abs(leading(mus,p,kx,kp)),'k--',label='limiting-direction prediction')
   for r in [.02,.05]:
    g=sorted([v for v in rows if v['c']==c and v['family']==family and v['p']==p and v['r']==r and v['mu']<=3*p],key=lambda v:v['mu'])
    axi.plot([v['mu'] for v in g],[abs(v['exact_jump_defect'])/r for v in g],label=f'r={r}')
   axi.set(xlabel=r'$\mu$',ylabel=f'{family.replace("_"," ")}: |E|/r'); axi.legend(fontsize=6)
  figure(f'stability_c{c}_p{p}')
  fig,ax=plt.subplots(2,2,figsize=(8,6))
  for axi,family in zip(ax.ravel(),FAMILIES):
   for r in [.02,.05]:
    g=sorted([v for v in rows if v['c']==c and v['family']==family and v['p']==p and v['r']==r and v['mu']<=3*p],key=lambda v:v['mu'])
    axi.plot([v['mu'] for v in g],[v['defect_scaled_deviation'] for v in g],label=f'r={r}')
   axi.set(xlabel=r'$\mu$',ylabel=f'{family.replace("_"," ")}: remainder/r²'); axi.legend(fontsize=7)
  figure(f'remainders_c{c}_p{p}')
for path in OUT.glob('*.json'):
 obj=json.loads(path.read_text())
 if isinstance(obj,list) and obj and isinstance(obj[0],dict):
  with path.with_suffix('.csv').open('w') as f:
   w=csv.DictWriter(f,fieldnames=list(obj[0]));w.writeheader();w.writerows(obj)
print('coverage failures capped',sum(not v['reaches_target'] for v in coverage if v['scope']=='capped'))
print('coverage failures extended',sum(not v['reaches_target'] for v in coverage if v['scope']=='full_band'))
print('maxima',max(v['row_max'] for v in metrics),max(v['defect_scaled_deviation'] for v in metrics))
for v in constants: print(v)
