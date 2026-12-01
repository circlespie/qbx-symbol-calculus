"""Quadrature-built modal Laplace QBX, with nodal densities and projection.
No exact prolate field is used to form a QBX matrix.
Run with OPENBLAS_NUM_THREADS=1 python compute.py [--pilot].
"""
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
from pathlib import Path
import json,time,sys,warnings
import numpy as np
from scipy.special import roots_legendre,lpmv,gammaln,lpmn,lqmn,ellipe
from scipy.stats import binom,nbinom,poisson
from scipy.linalg import block_diag
from scipy.sparse.linalg import gmres,LinearOperator
from scipy.optimize import minimize_scalar
OUT=Path(__file__).resolve().parent/'outputs'
OUT.mkdir(exist_ok=True)
MODES=list(range(9))
def basis(t,m,n):
    return np.column_stack([lpmv(m,l,t)*np.exp(.5*(np.log((2*l+1)/2)+gammaln(l-m+1)-gammaln(l+m+1))) for l in range(m,n)])
def geom(t,c):
    rho=np.sqrt(1-t*t);J=np.sqrt(c*c+(1-c*c)*t*t)
    return rho,J,np.column_stack([rho,np.zeros_like(t),c*t]),np.column_stack([c*rho/J,np.zeros_like(t),t/J])
def reference(c,m,n):
    l=np.arange(m,n)
    if c==1:return -(l+1)/(2*l+1)
    x=c/np.sqrt(c*c-1)
    P,dP=lpmn(m,n-1,x);Q,dQ=lqmn(m,n-1,x)
    a=dP[m,l]/P[m,l];b=dQ[m,l]/Q[m,l]
    return b/(a-b)
def coeff(c,n,nu,oversample,pvals=(4,8),modes=None):
    modes=list(range(n)) if modes is None else modes
    start=time.time();t,w=roots_legendre(n);q=oversample*n;tq,wq=roots_legendre(q)
    rho,J,xt,nt=geom(t,c);rhoq,Jq,_,_=geom(tq,c)
    h=2*c*ellipe(1-1/c**2)/n;r=nu*h
    # Tangent ball must fit inside the convex surface; reach is 1/c.
    assert r<1/c,(c,n,nu,r)
    nf=4*q;phi=2*np.pi*np.arange(nf)/nf;co=np.cos(phi);si=np.sin(phi)
    ys=np.stack(np.broadcast_arrays(rhoq[:,None]*co,rhoq[:,None]*si,c*tq[:,None]),axis=-1)
    ns=np.stack(np.broadcast_arrays(c*rhoq[:,None]/Jq[:,None]*co,c*rhoq[:,None]/Jq[:,None]*si,tq[:,None]/Jq[:,None]),axis=-1)
    Y={m:basis(t,m,n) for m in modes};R={m:np.linalg.qr(np.sqrt(w*J)[:,None]*Y[m],mode='reduced')[1] for m in modes}
    Z={m:np.linalg.solve(R[m].T,Y[m].T).T for m in modes}
    Zq={m:np.linalg.solve(R[m].T,basis(tq,m,n).T).T for m in modes}
    mats={(side,p,m):np.zeros((n,n-m)) for side in [-1,1] for p in pvals for m in modes}
    for side in [-1,1]:
      for i in range(n):
        center=xt[i]+side*r*nt[i];vh=-side*nt[i]
        d=ys-center;dist=np.linalg.norm(d,axis=-1);dh=d/dist[:,:,None]
        cosine=dh@vh;nd=np.sum(ns*dh,axis=-1);nv=ns@vh
        P0=np.ones_like(dist);dP0=np.zeros_like(dist);P1=cosine.copy();dP1=np.ones_like(dist)
        kernel=np.zeros_like(dist);factor=1/(4*np.pi*dist**2)
        for l in range(max(pvals)+1):
          if l==0:P,dP=P0,dP0
          elif l==1:P,dP=P1,dP1
          else:
            P=((2*l-1)*cosine*P1-(l-1)*P0)/l
            dP=((2*l-1)*(P1+cosine*dP1)-(l-1)*dP0)/l
            P0,P1=P1,P;dP0,dP1=dP1,dP
          kernel+=factor*(nv*dP-nd*((l+1)*P+cosine*dP))
          if l in pvals:
            # Fourier coefficient integral; cosine suffices by axisymmetry.
            km=np.fft.rfft(kernel,axis=1).real*(2*np.pi/nf)
            for m in modes:mats[side,l,m][i]=(km[:,m]*wq*Jq)@Zq[m]
          factor*=r/dist
    blocks={}
    for p in pvals:
      for m in modes:
        projection=Z[m].T*(w*J)[None,:]
        minus=projection@mats[-1,p,m];plus=projection@mats[1,p,m]
        exact=np.linalg.solve(R[m].T,(R[m]*reference(c,m,n)[None,:]).T).T
        blocks[p,m]={'one':minus,'two':-.5*np.eye(n-m)+.5*(plus+minus),'plus':plus,'exact':exact,'R':R[m],'Z':Z[m]}
    return blocks,{'c':c,'n':n,'nu':nu,'h':h,'r':r,'oversample':oversample,'quadrature_n':q,'quadrature_phi':nf,'seconds':time.time()-start,'modes':modes,'real_space_dimension':n*n,'axisymmetric_surface':True,'density_azimuthal_nodes':2*n-1},(t,w*J,xt)
def symbol_constant(c,p):
    mu=np.linspace(.0001,5*p,8000)
    ph=poisson.cdf(p,mu);d=-poisson.pmf(p,mu);dd=d*(p/mu-1)
    A=mu*dd;B=d+(1-ph)/mu
    th=np.linspace(0,np.pi,1001);e=np.cos(th)**2+c*c*np.sin(th)**2
    km=c/e**1.5;ka=c/np.sqrt(e)
    # Maximum over direction attained at a principal direction: affine in cos²(angle).
    return max(np.max(np.abs(km[:,None]*A+ka[:,None]*B)),np.max(np.abs(ka[:,None]*A+km[:,None]*B)))/4

def solve_history(A,b):
    residual=[1.]
    x,info=gmres(A,b,rtol=1e-10,atol=0,restart=len(b),maxiter=3,callback=lambda z:residual.append(float(z)),callback_type='pr_norm')
    actual=np.linalg.norm(A@x-b)/np.linalg.norm(b)
    return {'iterations':len(residual)-1,'history':residual,'true_relative_residual':float(actual),'info':int(info)}
def analyze(blocks,meta,geo,validation):
    t,wJ,xt=geo;c=meta['c'];n=meta['n'];phi=2*np.pi*np.arange(256)/256
    # Entire right-hand sides are projected to the explicitly retained modes.
    smooth=np.exp(.3*xt[:,2,None]+.2*xt[:,0,None]*np.cos(phi))
    source=np.array([1.25,0.,.2]);sq=xt[:,0,None]**2+source[0]**2-2*xt[:,0,None]*source[0]*np.cos(phi)+(xt[:,2,None]-source[2])**2
    point=1/(4*np.pi*np.sqrt(sq))
    rhs={}
    for name,values in [('smooth',smooth),('point_source',point)]:
      f=np.fft.rfft(values,axis=1).real/len(phi)
      rhs[name]=np.concatenate([(1 if m==0 else np.sqrt(2))*blocks[4,m]['Z'].T@(wJ*f[:,m]) for m in meta['modes']])
    result={'metadata':meta,'validation':validation,'point_source':source.tolist(),'cases':[]}
    arrays={}
    for p in [4,8]:
      C=symbol_constant(c,p);records=[];full={}
      for typ in ['one','two','exact']:
        pieces=[blocks[p,m][typ] for m in meta['modes']]; cuts=np.cumsum([0]+[len(B) for B in pieces]);dim=int(cuts[-1])
        full[typ]=LinearOperator((dim,dim),matvec=lambda x,B=pieces,j=cuts:np.concatenate([b@x[j[i]:j[i+1]] for i,b in enumerate(B)]),dtype=float)
      for m in meta['modes']:
        rec={'m':m,'dimension':n-m,'continuous_degrees':list(range(m,n)),'continuous_eigenvalues':reference(c,m,n).tolist()}
        for typ in ['one','two','exact']:
          A=blocks[p,m][typ];ev=np.linalg.eigvals(A);sv=np.linalg.svd(A,compute_uv=False)
          rec[typ]={'eigenvalues':[[float(z.real),float(z.imag)] for z in ev],'sigma_min':float(sv[-1]),'sigma_max':float(sv[0]),'condition':float(sv[0]/sv[-1])}
          arrays[f'p{p}_m{m}_{typ}']=A
        E=blocks[p,m]['two']-blocks[p,m]['exact'];rec['defect_norm']=float(np.linalg.norm(E,2));rec['norm_ratio']=rec['defect_norm']/(meta['r']*C)
        rec['spectral_hausdorff']=float(max(np.min(np.abs(np.linalg.eigvals(blocks[p,m]['two'])[:,None]-reference(c,m,n)[None,:]),axis=1)))
        records.append(rec)
      case={'p':p,'constant':float(C),'modes':records,'solves':{},'global':{}}
      for typ in ['one','two']:
        case['solves'][typ]={name:solve_history(full[typ],b) for name,b in rhs.items()}
        mn=min(x[typ]['sigma_min'] for x in records);mx=max(x[typ]['sigma_max'] for x in records)
        case['global'][typ]={'sigma_min':mn,'condition':mx/mn}
      case['global']['defect_norm']=max(x['defect_norm'] for x in records)
      case['global']['norm_ratio']=case['global']['defect_norm']/(meta['r']*C)
      result['cases'].append(case)
    stem=f'c{c:g}_n{n}_nu{meta["nu"]}'
    np.savez_compressed(OUT/(stem+'.npz'),**arrays)
    (OUT/(stem+'.json')).write_text(json.dumps(result,indent=2))
    return result

def sphere_error(blocks,meta):
    r=meta['r'];errs={}
    for p in [4,8]:
      worst=0
      for m in meta['modes']:
        l=np.arange(m,meta['n']);fm=binom.cdf(p,l,r);fp=nbinom.cdf(p,l+1,1/(1+r))
        em=-(l+1)/(2*l+1)*fm;ep=l/(2*l+1)*fp
        R=blocks[p,m]['R']
        for typ,ev in [('one',em),('plus',ep)]:
          exact=np.linalg.solve(R.T,(R*ev[None,:]).T).T
          worst=max(worst,np.linalg.norm(blocks[p,m][typ]-exact,2))
      errs[str(p)]=float(worst)
    return errs
if __name__=='__main__':
    pilot='--pilot' in sys.argv
    configurations=[(1,32,3),(2,32,3)] if pilot else [(c,n,nu) for c in [1,2] for n in [32,48,64] for nu in [2,3]]
    for c,n,nu in configurations:
      stem=OUT/f'c{c:g}_n{n}_nu{nu}.json'
      if stem.exists() and not pilot and len(json.loads(stem.read_text())['metadata']['modes'])==n:print('cached',stem.name,flush=True);continue
      coarse,mc,geo=coeff(c,n,nu,4);fine,mf,geo=coeff(c,n,nu,6)
      diff=max(np.linalg.norm(fine[k][typ]-coarse[k][typ],2) for k in fine for typ in ['one','two'])
      errors=sphere_error(fine,mf) if c==1 else None
      val={'oversample4_vs6_norm':float(diff),'sphere_symbol_errors':errors,'matrix_metric':'surface-L2 orthonormal quadrature basis','continuous_spectrum':'exact separated spheroidal eigenvalues; independent of QBX assembly'}
      if diff>1e-8 or (errors and max(errors.values())>1e-8):
        finer,mm,geo=coeff(c,n,nu,8)
        val['oversample6_vs8_norm']=float(max(np.linalg.norm(finer[k][typ]-fine[k][typ],2) for k in fine for typ in ['one','two']))
        fine,mf=finer,mm
        if c==1:val['sphere_symbol_errors']=sphere_error(fine,mf)
      finaldiff=val.get('oversample6_vs8_norm',diff)
      val['quadrature_pass']=bool(finaldiff<1e-8 and (c!=1 or max(val['sphere_symbol_errors'].values())<1e-8))
      print(c,n,nu,val,flush=True)
      if not val['quadrature_pass']:raise RuntimeError('Quadrature validation failed; do not present unvalidated results.')
      if pilot:
        (OUT/f'pilot_c{c}.json').write_text(json.dumps({'metadata':mf,'validation':val},indent=2))
      else:
        result=analyze(fine,mf,geo,val)
        print('saved',stem.name,'seconds',mf['seconds'],flush=True)
