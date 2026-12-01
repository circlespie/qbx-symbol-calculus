import os
os.environ.update(OPENBLAS_NUM_THREADS='2',OMP_NUM_THREADS='2')
from pathlib import Path
import json,numpy as np
from scipy.optimize import minimize_scalar
from scipy.integrate import quad
from scipy.stats import poisson
H=Path(__file__).resolve().parent;P=H;O=H/'outputs';O.mkdir(exist_ok=True)
(P/'verification').mkdir(exist_ok=True)
CO={'our_kite':{-2:.325,-1:-.25,0:-.65,1:1.25,2:.325},'dt_kite':{-2:.5,-1:-.5,0:0,1:1.5,2:.5},'dt_starfish':{-4:.125j,1:1,6:-.125j}}
def evalz(w,co,der=0):
 return sum(c*np.prod([j-l for l in range(der)])*w**(j-der) for j,c in co.items())
Lraw=quad(lambda t:abs(1j*np.exp(1j*t)*evalz(np.exp(1j*t),CO['dt_kite'],1)),0,2*np.pi,epsabs=1e-12)[0]
CO['dt_kite']={j:c*2*np.pi/Lraw for j,c in CO['dt_kite'].items()}
def geom(t,kind):
 w=np.exp(1j*t);co=CO[kind];z=evalz(w,co);d=1j*w*evalz(w,co,1);dd=-w*evalz(w,co,1)-w*w*evalz(w,co,2);return z,d,dd
def pair(z):return [float(z.real),float(z.imag)]
def closest(z,kind):
 t=np.arange(4096)*2*np.pi/4096;d=abs(geom(t,kind)[0]-z)**2;ii=np.where((d<=np.roll(d,1))&(d<=np.roll(d,-1)))[0];best=None
 for i in ii:
  s=minimize_scalar(lambda tt:abs(geom(tt,kind)[0]-z)**2,bounds=(t[i]-2*np.pi/4096,t[i]+2*np.pi/4096),method='bounded',options={'xatol':1e-14})
  if best is None or s.fun<best.fun:best=s
 return float(np.sqrt(best.fun)),float(best.x%(2*np.pi)),geom(best.x,kind)[0]
def branch():
 res={}
 for kind,co in CO.items():
  q=-min(co);k=q+1;deg=max(co)+q;poly=np.zeros(deg+1,complex)
  for j,c in co.items():poly[j+q]=j*c
  roots=np.roots(poly[::-1]);tt=np.arange(32768)*2*np.pi/32768;zz=geom(tt,kind)[0];points=[]
  for w in sorted(roots,key=lambda w:(w.real,w.imag)):
   z=evalz(w,co);dist,t,foot=closest(z,kind);arg=np.angle((np.roll(zz,-1)-z)/(zz-z));winding=int(round(sum(arg)/(2*np.pi)))
   points.append({'w':pair(w),'abs_w':float(abs(w)),'z_star':pair(z),'distance_to_curve':dist,'foot_t':t,'foot_z':pair(foot),'side':'interior' if winding else 'exterior','winding':winding,'derivative_residual':float(abs(evalz(w,co,1)))})
  res[kind]={'laurent_coefficients':{str(j):pair(complex(c)) for j,c in co.items()},'z_formula':' + '.join(f'({complex(c)})*w**{j}' for j,c in sorted(co.items())),'derivative_polynomial':'w^'+str(k)+' dz/dw','polynomial_coefficients_ascending':[pair(v) for v in poly],'points':points,'delta_int':min(v['distance_to_curve'] for v in points if v['side']=='interior'),'length':quad(lambda t:abs(geom(t,kind)[1]),0,2*np.pi,epsabs=1e-12)[0]}
 for f in [O/'branch_points.json',P/'verification/branch_points.json']:f.write_text(json.dumps(res,indent=2)+'\n')
 return res

if __name__=='__main__':
 print(json.dumps(branch(),indent=2))
