"""MPFR exact recurrences, surface Gram, selected azimuthal blocks.
Reflection symmetry halves field evaluations, not the Galerkin space.
"""
from pathlib import Path
import argparse,json,time,subprocess,os
import mpmath as mp
import numpy as np
from scipy.linalg import cholesky,solve_triangular,svd
import reference_operator as ref
ROOT=Path(__file__).resolve().parent;OUT=ROOT/'outputs';mp.mp.dps=80
ENGINE=ROOT/'engine'
OUT.mkdir(exist_ok=True)
def seed(side,n,m,z):
    return ref.radial(side,n,m,z)
def coords(c,t,s):
    f=mp.sqrt(c*c-1);rho=mp.sqrt(1-t*t);z=c*t;den=mp.sqrt(rho*rho+t*t/c**2)
    rho+=s*rho/den;z+=s*t/c/den
    return (mp.sqrt(rho*rho+(z+f)**2)+mp.sqrt(rho*rho+(z-f)**2))/(2*f)
def evaluate(c0,r0,p,nmax,m,ts):
    c=mp.mpf(str(c0));r=mp.mpf(str(r0));zb=c/mp.sqrt(c*c-1)
    lines=[f'{nmax} {m} {p} {len(ts)}',str(c0),str(r0),mp.nstr(seed('e',nmax,m,zb),82),mp.nstr(seed('e',nmax+1,m,zb),82)]
    for t0 in ts:
        t=mp.mpf(float(t0));lines.append(mp.nstr(t,82))
        lines.extend(['0','0']) # Q values unused for interior P recurrence
        z=coords(c,t,r)
        lines.extend([mp.nstr(seed('e',nmax,m,z),82),mp.nstr(seed('e',nmax+1,m,z),82)])
        ref.radial.cache_clear()
    proc=subprocess.run([str(ENGINE)],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
    values=np.fromstring(proc.stdout,sep=' ').reshape(len(ts),nmax-m+1,3)
    if not np.isfinite(values).all():raise ValueError('non-finite engine result')
    return values

def normmatrix(B,w,V,G,T,vectors=False):
    C=np.linalg.solve(G,B.T@(w[:,None]*V));H=solve_triangular(T.T,(T@C).T,lower=True).T
    if vectors:
        u,s,vh=svd(H,full_matrices=False);coeff=solve_triangular(T,vh[0],lower=False)
        # Mode attribution is basis-dependent in a nonorthogonal basis.
        # Report both coefficient amplitude and normalized surface-mode overlap.
        score=np.abs(coeff)*np.sqrt(np.diag(G));overlap=np.abs(G@coeff)/np.sqrt(np.diag(G))
        return C,float(s[0]),coeff,score,overlap
    return C,float(svd(H,compute_uv=False)[0])
def block(c,r,p,nmax,m,q=None):
    start=time.time();q=q or 2*((nmax+49)//2)
    stem=f'c{c:g}_r{r:g}_p{p}_n{nmax}_m{m}_q{q}'
    if (OUT/(stem+'.json')).exists():return
    ts,ws=np.polynomial.legendre.leggauss(q);positive=ts[q//2:]
    vals=evaluate(c,r,p,nmax,m,positive);ns=np.arange(m,nmax+1);sign=(-1.)**(ns+m)
    full=np.concatenate([vals[::-1]*sign[None,:,None],vals],axis=0)
    B,Vi,Ve=(full[:,:,j] for j in range(3));w=ws*np.sqrt(c*c*(1-ts*ts)+ts*ts)
    G=B.T@(w[:,None]*B);T=cholesky(G,lower=False)
    C,norm,coeff,score,overlap=normmatrix(B,w,(Vi+Ve)/2,G,T,True)
    Ci,ni=normmatrix(B,w,Vi,G,T);Ce,ne=normmatrix(B,w,Ve,G,T)
    top=np.argsort(score)[-8:][::-1]
    res=dict(c=c,r=r,p=p,nmax=nmax,m=m,nquad=q,mpmath_digits=80,MPFR_bits=256,K_error=norm,Dminus_error=ni,Dplus_error=ne,dominant_n=int(ns[np.argmax(score)]),overlap_dominant_n=int(ns[np.argmax(overlap)]),top_modes=[dict(n=int(ns[j]),m=m,scaled_coefficient=float(score[j]),normalized_mode_overlap=float(overlap[j])) for j in top],gram_condition=float(np.linalg.cond(G)),singular_vector_surface_norm=float(np.sqrt(coeff@G@coeff)),seconds=time.time()-start)
    (OUT/'raw_matrices').mkdir(exist_ok=True)
    np.savez_compressed(OUT/'raw_matrices'/(stem+'.npz'),Gram=G,K_defect=C,Dminus_defect=Ci,Dplus_defect=Ce,degrees=ns,right_singular_coefficients=coeff,scaled_coefficients=score,mode_overlaps=overlap)
    (OUT/(stem+'.json')).write_text(json.dumps(res,indent=2));print(stem,round(res['seconds'],2),norm,flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--c',type=float,required=True);a.add_argument('--r',type=float,required=True);a.add_argument('--p',type=int,required=True);a.add_argument('--m',type=int,nargs='*');a.add_argument('--nmax',type=int);a.add_argument('--q',type=int);args=a.parse_args()
    n=args.nmax or int(np.ceil(3*args.p/args.r));ms=args.m if args.m is not None else sorted(set(list(range(25))+[int(round(n/2)),int(round(.9*n))]))
    for m in ms:block(args.c,args.r,args.p,n,m,args.q)
