"""Sorted spectra from frozen QBX eigenvalues; fill the missing smooth-kernel reference."""
from pathlib import Path
import sys
sys.path.insert(0,str(next(p for p in Path(__file__).resolve().parents if (p/"src").is_dir())/"src"))
from style import *

d = load('F4_spectra')
reference_path = ROOT / 'F4_continuous_reference.json'
if not reference_path.exists():
    # The original export retained only the -1 and -1/2 reference markers.
    # Compute the smooth periodic Laplace double-layer kernel on the same kite.
    # Convention: D = -Re C; interior trace = K - I/2.
    N = d['metadata']['N']
    t = 2*np.pi*np.arange(N)/N
    z = np.cos(t)+.65*np.cos(2*t)-.65+1.5j*np.sin(t)
    dz = -np.sin(t)-1.3*np.sin(2*t)+1.5j*np.cos(t)
    ddz = -np.cos(t)-2.6*np.cos(2*t)-1.5j*np.sin(t)
    difference = z[None,:]-z[:,None]
    np.fill_diagonal(difference, 1)
    K = -(dz[None,:]/difference).imag/N
    np.fill_diagonal(K, -(ddz/(2*dz)).imag/N)
    A = K-.5*np.eye(N)
    constant_error = np.max(np.abs(A@np.ones(N)+1))
    assert constant_error < 1e-12
    ev = np.linalg.eigvals(A)
    dump('F4_continuous_reference', {
        'provenance': 'Smooth periodic double-layer kernel on the Kress kite, N=512; analytic diagonal limit; computed only because original reference eigenvalues were not saved.',
        'N': N, 'constant_mode_residual': constant_error,
        'kite': np.column_stack([ev.real, ev.imag]),
        'circle': [-1]+[-.5]*(N-1)})
ref = load('F4_continuous_reference')
fig, ax = plt.subplots(1,2,figsize=(WIDTH,2.65))
fig.subplots_adjust(left=.10,right=.98,bottom=.23,top=.87,wspace=.35)
for a, which in zip(ax,['circle','kite']):
    for typ,col,ls in [('one',BLACK,'-'),('two',ACCENT,'-'),('reference',GRAY,'--')]:
        q = np.array(ref[which] if typ=='reference' else d[which+'_'+typ])
        q = q[:,0]+1j*q[:,1] if q.ndim==2 else q.astype(complex)
        if which=='circle' and typ!='reference':
            # Saved unique modes 0,...,256: double modes 1,...,255 for N=512.
            q = np.concatenate([q,q[1:-1]])
        y = np.sort(np.abs(q))[::-1]
        assert len(y)==512 and np.all(y>0)
        a.semilogy(np.arange(1,len(y)+1)/len(y),y,color=col,ls=ls,
                   label={'one':'one-sided','two':'exact-jump','reference':'continuous'}[typ])
    a.set(xlabel=r'$k/N$',ylabel=r'$|\lambda|$',xlim=(0,1),ylim=(1e-9,1.15))
ax[0].legend(loc='lower left',fontsize=7)
panels(ax);save(fig,'F4_spectra')
