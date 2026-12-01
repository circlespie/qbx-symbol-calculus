"""Fixed-design analytic-curve refinement experiment for Theorem 6.1.
FFT row projection equals fine-grid quadrature followed by split-Nyquist trig
interpolation, without allocating the dense interpolation matrix.
"""
import os
os.environ.update(OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2')
from pathlib import Path
import json,time,math
import numpy as np
from scipy.linalg import svdvals,solve
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
HERE=Path(__file__).resolve().parent
PAPER=HERE
(PAPER/'figures').mkdir(exist_ok=True)
(PAPER/'verification').mkdir(exist_ok=True)
OUT=HERE/'curved_run';OUT.mkdir(exist_ok=True)

def raw(t,kind):
 a,b,shift=(.65,1.5,.65) if kind=='our_kite' else (1.,2.,0.)
 z=np.cos(t)+a*np.cos(2*t)-shift+1j*b*np.sin(t)
 dz=-np.sin(t)-2*a*np.sin(2*t)+1j*b*np.cos(t)
 dd=-np.cos(t)-4*a*np.cos(2*t)-1j*b*np.sin(t)
 return z,dz,dd
LENGTH={k:quad(lambda t:abs(raw(t,k)[1]),0,2*np.pi,epsabs=1e-12,epsrel=1e-12)[0] for k in ['our_kite','dt_kite']}
SCALE={'our_kite':1.,'dt_kite':2*np.pi/LENGTH['dt_kite']}
def geom(t,kind):return tuple(SCALE[kind]*v for v in raw(t,kind))
def trap(N,kind):
 t=np.arange(N)*2*np.pi/N;z,dz,dd=geom(t,kind)
 d=z[None,:]-z[:,None];np.fill_diagonal(d,1)
 A=-np.real(dz[None,:]/(1j*N*d))
 np.fill_diagonal(A,-np.imag(dd/dz)/(2*N)-.5)
 return A,z

def disk_clearance(N,kind,r):
 # |z(t)-c|^2 is a real trigonometric polynomial of degree four.
 # Its stationary points follow from a degree-eight polynomial in exp(it).
 t=np.arange(N)*2*np.pi/N;z,dz,_=geom(t,kind);normal=-1j*dz/abs(dz)
 tt=np.arange(32)*2*np.pi/32
 zz,zzp,_=geom(tt,kind);ks=np.arange(-4,5)
 ret={}
 for side in [-1,1]:
  worst=1.;bad=[];minratio=1.
  for i,c in enumerate(z+side*r*normal):
   derivative=2*np.real(np.conj(zz-c)*zzp)
   ft=np.fft.fft(derivative)/32
   coef=ft[ks%32]
   roots=np.roots(coef[::-1])
   angles=np.angle(roots[abs(abs(roots)-1)<1e-6])%(2*np.pi)
   # Include the known tangent target even when a repeated root is ill-conditioned.
   angles=np.r_[angles,t[i]]
   distances=abs(geom(angles,kind)[0]-c)
   ratio=float(distances.min()/r);minratio=min(minratio,ratio)
   if ratio<1-1e-9:bad.append(i)
  ret[str(side)]={'minimum_distance_over_radius':minratio,'invalid_targets':bad}
 return ret

def qbx_all(N,kind,r,osamp):
 M=N*osamp;tf=np.arange(M)*2*np.pi/M;zf,dzf,_=geom(tf,kind)
 t=np.arange(N)*2*np.pi/N;z,dz,_=geom(t,kind);normal=-1j*dz/abs(dz)
 result={}
 for side in [-1,1]:
  mats={p:np.empty((N,N)) for p in [4,6,8]}
  for i in range(N):
   c=z[i]+side*r*normal[i];u=z[i]-c;d=zf-c;q=u/d
   term=np.ones(M,complex);g=np.zeros(M,complex)
   for ell in range(9):
    g+=term;term*=q
    if ell in mats:
     fine=-np.real(dzf*g/(1j*M*d))
     f=np.fft.fft(fine);v=np.r_[f[:N//2],.5*(f[N//2]+f[-N//2]),f[-N//2+1:]]
     mats[ell][i]=np.fft.ifft(v).real
  result[side]=mats
 return result

def save(res):
 (OUT/'curved_theorem.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')
 (PAPER/'verification/curved_theorem.json').write_text(json.dumps(res,indent=2,allow_nan=False)+'\n')

def main():
 from scipy.stats import poisson
 cps={p: max(abs((u-p)*poisson.pmf(p,u)) for u in [(2*p+1-np.sqrt(4*p+1))/2,(2*p+1+np.sqrt(4*p+1))/2]) for p in [4,6,8]}
 roots=[(13+sgn*np.sqrt(25))/2 for sgn in [-1,1]]
 cps[6]=max(abs((u-6)*poisson.pmf(6,u)) for u in roots)
 res={'design':{'N':[128,256,512,1024,2048],'nu':[2,3],'p':[4,6,8],
 'radius':'nu times mean arclength spacing','coefficient_oversampling':16,'crosscheck_oversampling':32,
 'reference_N':[2048,4096],'reference_method':'smooth diagonal-corrected periodic trapezoid for Laplace D; Kress splitting has no logarithmic part for this operator',
 'source':'rightmost x + 0.5*length/(2*pi), imaginary part zero, fixed before runs',
 'disk_check':'all stationary distances from degree-eight polynomial, for every target and both sides; invalid if min distance/r < 1-1e-9',
 'norm':'Euclidean matrix spectral norm, unweighted nodal density max norm',
 'cp':cps,'cp_note':'Poisson formula evaluated at its two analytic critical points',
 'quadrature_note':'Lemma 3.5 is an estimate, not a rigorous bound; report both its value and oversampling-doubling matrix differences'},'curves':{},'cases':[]}
 for kind in ['our_kite','dt_kite']:
  length=LENGTH[kind]*SCALE[kind]
  tt=np.arange(65536)*2*np.pi/65536;zz,dz,dd=geom(tt,kind)
  kmax=float(np.max(abs(np.imag(np.conj(dz)*dd)/abs(dz)**3)))
  source=float(zz.real.max()+.5*length/(2*np.pi));maxspeed=float(abs(dz).max())
  references={}
  for nref in [2048,4096]:
   A,z=trap(nref,kind);f=np.log(abs(z-source));references[nref]=solve(A,f)
   del A
  refdiff=float(np.max(abs(references[2048]-references[4096][::2])))
  res['curves'][kind]={'length':length,'scale':SCALE[kind],'max_abs_curvature':kmax,'source':source,'reference_2048_vs_4096_max_difference':refdiff}
  np.savez_compressed(OUT/f'{kind}_reference.npz',density2048=references[2048],density4096=references[4096])
  print('REFERENCE',kind,refdiff,flush=True);save(res)
  previous={}
  for N in [128,256,512,1024,2048]:
   A,z=trap(N,kind);f=np.log(abs(z-source));ref=references[4096][::4096//N]
   for nu in [2,3]:
    r=nu*length/N;clear=disk_clearance(N,kind,r)
    if any(v['invalid_targets'] for v in clear.values()):
     for p in [4,6,8]:res['cases'].append({'curve':kind,'N':N,'nu':nu,'p':p,'r':r,'status':'SKIP_DISK_INTERSECTION','disk_clearance':clear})
     print('SKIP',kind,N,nu,flush=True);save(res);continue
    start=time.time();Q=qbx_all(N,kind,r,16);Qcheck=qbx_all(N,kind,r,32)
    for p in [4,6,8]:
     A1=Q[-1][p];A2=-.5*np.eye(N)+.5*(Q[-1][p]+Q[1][p]);A2check=-.5*np.eye(N)+.5*(Qcheck[-1][p]+Qcheck[1][p])
     error=float(np.max(abs(solve(A2,f)-ref)))
     s1=svdvals(A1);s2=svdvals(A2);defect=float(svdvals(A2-A)[0])
     quadnorm=float(svdvals(A2check-A2)[0]);quad1=float(svdvals(Qcheck[-1][p]-A1)[0])
     nueff=nu*length/(2*np.pi*maxspeed)
     def estimate(v):return float(np.exp(p*np.log(2*np.pi*v*16)-math.lgamma(p+1)-2*np.pi*v*(16-.5)))
     prev=previous.get((nu,p));order=float(np.log2(prev/error)) if prev is not None and error>0 else None
     previous[nu,p]=error
     row={'curve':kind,'N':N,'nu':nu,'p':p,'r':r,'status':'MEASURED','disk_clearance':clear,'density_max_error':error,'observed_order':order,'target_order':p+1,
     'smin_exact_jump':float(s2[-1]),'cond_exact_jump':float(s2[0]/s2[-1]),'smin_one_sided':float(s1[-1]),'cond_one_sided':float(s1[0]/s1[-1]),
     'defect_spectral_norm':defect,'quarter_cp_r_kmax':.25*cps[p]*r*kmax,'defect_over_comparison':defect/(.25*cps[p]*r*kmax),
     'lemma35_estimate_mean_spacing':estimate(nu),'lemma35_estimate_max_parametric_spacing':estimate(nueff),
     'quad_doubling_exact_jump_norm':quadnorm,'quad_doubling_one_sided_norm':quad1,'oversampling':16,'crosscheck_oversampling':32,'seconds_for_six_matrices':time.time()-start}
     res['cases'].append(row);print('CASE',kind,N,nu,p,'error',error,'order',order,'smin',s2[-1],'quad',quadnorm,flush=True);save(res)
    del Q,Qcheck
 plot(res)

def plot(res):
 fig,axes=plt.subplots(2,4,figsize=(17,8))
 for i,kind in enumerate(['our_kite','dt_kite']):
  for nu in [2,3]:
   for p,col in zip([4,6,8],['C0','C1','C2']):
    rows=[a for a in res['cases'] if a['curve']==kind and a['nu']==nu and a['p']==p and a['status']=='MEASURED']
    ns=np.array([a['N'] for a in rows]);style='-' if nu==2 else '--';label=f'nu={nu}, p={p}'
    axes[i,0].loglog(ns,[a['density_max_error'] for a in rows],style+'o',color=col,label=label)
    axes[i,1].semilogy(ns,[a['smin_exact_jump'] for a in rows],style+'o',color=col,label=label)
    axes[i,1].semilogy(ns,[a['smin_one_sided'] for a in rows],style,alpha=.4,color=col)
    axes[i,2].semilogy(ns,[a['cond_exact_jump'] for a in rows],style+'o',color=col,label=label)
    axes[i,2].semilogy(ns,[a['cond_one_sided'] for a in rows],style,alpha=.4,color=col)
    axes[i,3].loglog([a['r'] for a in rows],[a['defect_spectral_norm'] for a in rows],style+'o',color=col,label=label)
    axes[i,3].loglog([a['r'] for a in rows],[a['quarter_cp_r_kmax'] for a in rows],':',color=col,alpha=.6)
  for j,title in enumerate(['density max error','smallest singular value','condition number','operator defect']):
   axes[i,j].set_title(('Our kite' if kind=='our_kite' else 'D-T kite')+': '+title,fontsize=10);axes[i,j].set_xlabel('N' if j<3 else 'r');axes[i,j].grid(alpha=.2)
  from matplotlib.ticker import NullFormatter, FixedLocator, ScalarFormatter
  axes[i,0].xaxis.set_major_locator(FixedLocator([256,512,1024,2048] if kind=='our_kite' else [1024,2048]));axes[i,0].xaxis.set_major_formatter(ScalarFormatter());axes[i,0].xaxis.set_minor_formatter(NullFormatter())
  axes[i,0].legend(fontsize=7)
 fig.text(.5,.01,'Solid/dashed: nu=2/3. Faint curves in middle panels: one-sided. Dotted in last panel: 0.25 c_p r max|curvature| (comparison, not bound).',ha='center',fontsize=9)
 fig.tight_layout(rect=[0,.035,1,1]);fig.savefig(OUT/'fig8_curved_theorem.pdf');fig.savefig(PAPER/'figures/fig8_curved_theorem.pdf')
if __name__=='__main__':
 import sys
 if '--plot' in sys.argv:plot(json.loads((OUT/'curved_theorem.json').read_text()))
 else:main()
