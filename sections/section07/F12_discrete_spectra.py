"""Singular values extracted from the stored surface-L2 modal matrices."""
from pathlib import Path
import sys
sys.path.insert(0,str(next(p for p in Path(__file__).resolve().parents if (p/"src").is_dir())/"src"))
from style import *
d=load('F12_discrete_spectra')

fig,ax=plt.subplots(1,2,figsize=(WIDTH,2.65))
fig.subplots_adjust(left=.10,right=.98,bottom=.23,top=.87,wspace=.35)
for a,case in zip(ax,d['cases']):
    for typ,col,ls in [('one',BLACK,'-'),('two',ACCENT,'-'),('exact',GRAY,'--')]:
        values=[]
        for mode in case['modes']:
            m=mode['m']
            if typ=='exact':
                v=np.abs(mode['continuous_eigenvalues'])
            else:
                v=np.array(mode[typ+'_singular_values'])
            # Retain the +/-m multiplicity of the full 4096-dimensional space.
            values.extend(v)
            if m: values.extend(v)
        y=np.sort(values)[::-1]
        assert len(y)==d['metadata']['real_space_dimension']
        if typ!='exact':
            assert abs(y[-1]-case['global'][typ]['sigma_min'])<1e-12
        a.semilogy(np.arange(1,len(y)+1)/len(y),y,color=col,ls=ls,
                   label={'one':'one-sided','two':'exact-jump','exact':'continuous spectrum'}[typ])
    a.set(xlabel='normalized index',ylabel='singular value',xlim=(0,1),ylim=(1e-4,1.15))
ax[0].legend(loc='lower left',fontsize=7)
panels(ax);save(fig,'F12_discrete_spectra')
