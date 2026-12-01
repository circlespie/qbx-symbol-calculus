from pathlib import Path
import sys
sys.path.insert(0,str(next(p for p in Path(__file__).resolve().parents if (p/"src").is_dir())/"src"))
from style import *
d=load('F11_gmres');fig,ax=plt.subplots(1,2,figsize=(WIDTH,2.5));fig.subplots_adjust(left=.1,right=.98,bottom=.22,top=.87,wspace=.35)
for typ,col in [('one',BLACK),('two',ACCENT)]:
 h=d['kite'][typ];ax[0].semilogy(np.arange(len(h)),h,color=col,label='one-sided' if typ=='one' else 'exact-jump')
 for datum,ls in [('smooth','--'),('point_source','-')]:
  h=d['spheroid']['solves'][typ][datum]['history'];ax[1].semilogy(np.arange(len(h)),h,color=col,ls=ls,label=('one-sided' if typ=='one' else 'exact-jump')+', '+('smooth' if datum=='smooth' else 'source'))
for a,tol in zip(ax,[1e-13,1e-10]):a.set(xlabel='GMRES iteration',ylabel='relative residual',ylim=(1e-14,2));a.axhline(tol,color=GRAY,lw=.6,ls=':')
ax[0].legend(fontsize=7);ax[1].legend(fontsize=6.5);panels(ax);save(fig,'F11_gmres')
