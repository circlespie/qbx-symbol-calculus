from pathlib import Path
import json,csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'outputs'
prior=json.loads((ROOT.parents[2]/'data/sphere.json').read_text())
constants={(x['c'],x['p']):x['C'] for x in prior['geometry_constants']}
blocks=[]
for path in OUT.glob('c*_r*_p*_n*_m*_q*.json'):
    x=json.loads(path.read_text());n=int(np.ceil(3*x['p']/x['r']))
    if x['nmax']==n and x['nquad']==2*((n+49)//2):blocks.append(x)
summary=[];fits=[]
for c in [2,1.25]:
 for p in [4,8]:
  for r in [.08,.04]:
   n=int(np.ceil(3*p/r));wanted=sorted(set(list(range(25))+[round(n/2),round(.9*n)]))
   bb=[x for x in blocks if (x['c'],x['p'],x['r'])==(c,p,r)]
   if not bb:continue
   win=max(bb,key=lambda x:x['K_error']);ei=max(bb,key=lambda x:x['Dminus_error']);ee=max(bb,key=lambda x:x['Dplus_error']);C=constants[(c,p)]
   summary.append(dict(c=c,p=p,r=r,nmax=n,nquad=win['nquad'],wanted_m=wanted,computed_m=sorted(x['m'] for x in bb),complete=sorted(x['m'] for x in bb)==wanted,K_error=win['K_error'],ratio=win['K_error']/(r*C),predicted=r*C,constant=C,max_m=win['m'],dominant_n=win['dominant_n'],overlap_dominant_n=win['overlap_dominant_n'],top_modes=win['top_modes'],Dminus_error=ei['Dminus_error'],Dminus_max_m=ei['m'],Dplus_error=ee['Dplus_error'],Dplus_max_m=ee['m'],Dminus_minus_half=ei['Dminus_error']-.5,Dplus_minus_half=ee['Dplus_error']-.5))
  pair=[x for x in summary if x['c']==c and x['p']==p]
  if len(pair)==2:
   large=next(x for x in pair if x['r']==.08);small=next(x for x in pair if x['r']==.04)
   intercept=2*small['ratio']-large['ratio'];slope=(large['ratio']-small['ratio'])/.04
   rr=np.array([.08,.04]);yy=np.array([large['ratio'],small['ratio']]);cc=np.dot(rr,1-yy)/np.dot(rr,rr)
   fits.append(dict(c=c,p=p,complete=all(x['complete'] for x in pair),intercept=intercept,distance_from_one=abs(intercept-1),slope=slope,c_if_intercept_free=-slope,c_if_intercept_fixed_one=cc,fixed_one_residuals=(yy-(1-cc*rr)).tolist(),c_from_each_radius=((1-yy)/rr).tolist()))
(OUT/'summary.json').write_text(json.dumps(dict(blocks=blocks,summary=summary,fits=fits),indent=2))
for key,rows in [('norms',summary),('fits',fits)]:
 with (OUT/(key+'.csv')).open('w') as f:
  if rows:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
plt.rcParams.update({'font.family':'serif','mathtext.fontset':'cm','font.size':10})
fig,axs=plt.subplots(1,2,figsize=(9,3.6))
for ax,c in zip(axs,[2,1.25]):
 for p,style in [(4,'o-'),(8,'s--')]:
  b=sorted([x for x in summary if x['c']==c and x['p']==p],key=lambda x:x['r'])
  if len(b)==2:
   fit=next(x for x in fits if x['c']==c and x['p']==p)
   ax.plot([x['r'] for x in b],[x['ratio'] for x in b],style,label=f'$p={p}$')
   ax.plot([0,b[0]['r']],[fit['intercept'],b[0]['ratio']],':',color='gray');ax.plot(0,fit['intercept'],'o',mfc='none',mec='gray')
 ax.axhline(1,color='gray',lw=.7);ax.set(xlabel='$r$',ylabel=fr'$\|K^Q-K\|/(rC),\ c={c}$',xlim=(-.003,.085));ax.legend()
fig.tight_layout();run=1
while (OUT/f'norm_ratios_run{run}.pdf').exists():run+=1
fig.savefig(OUT/f'norm_ratios_run{run}.pdf');fig.savefig(OUT/f'norm_ratios_run{run}.png',dpi=170)
print('complete groups',sum(x['complete'] for x in summary),'/8');print(json.dumps(fits,indent=2))
