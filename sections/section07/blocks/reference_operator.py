"""True-normal separable-field Taylor rows; 60-digit jets, surface-L2 Galerkin.
No asymptotic symbol is used in the assembled matrix. Outputs are finite sections.
"""
from pathlib import Path
from functools import lru_cache
import argparse,json,time
import mpmath as mp
import numpy as np
from scipy.linalg import cholesky,solve_triangular,svdvals
mp.mp.dps=60
ORDER=8
RADIAL_TABLE={}
OUT=Path(__file__).resolve().parent/'outputs'
def mul(a,b):
    return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(ORDER+1)]
def power(q,alpha):
    f=[q[0]**alpha]
    for n in range(1,ORDER+1):
        f.append(sum(((alpha+1)*j-n)*q[j]*f[n-j] for j in range(1,n+1))/(n*q[0]))
    return f
def compose(y,z):
    u=list(z);u[0]=mp.mpf(0); out=[mp.mpf(0)]*(ORDER+1)
    for a in y[::-1]:
        out=mul(out,u);out[0]+=a
    return out
@lru_cache(None)
def radial(side,n,m,z):
    if (side,n,m,z) in RADIAL_TABLE:return RADIAL_TABLE[(side,n,m,z)]
    if side=='i':
        if n<m:return mp.mpf(0)
        pref=mp.factorial(n+m)/(2**m*mp.factorial(m)*mp.factorial(n-m))
        term=mp.mpf(1);val=term
        for j in range(1,n-m+1):
            term*=mp.mpf((m-n+j-1)*(n+m+j))/((m+j)*j)*(1-z)/2;val+=term
        return pref*(z*z-1)**(mp.mpf(m)/2)*val
    pref=(-1)**m*mp.sqrt(mp.pi)*mp.gamma(n+m+1)/(mp.power(2,n+1)*mp.gamma(n+mp.mpf('1.5')))
    return pref*(z*z-1)**(-mp.mpf(m)/2)*z**(m-n-1)*mp.hyp2f1(mp.mpf(n-m+1)/2,mp.mpf(n-m+2)/2,n+mp.mpf('1.5'),1/z**2)
def prepare_radial(side,m,nmax,z):
    # Exact Legendre recurrence: P forward, minimal solution Q backward.
    # Start Q from exact hypergeometric values, not a Miller approximation.
    if side=='i':
        prev=mp.mpf(0);cur=radial(side,m,m,z)
        RADIAL_TABLE[(side,m-1,m,z)]=prev
        RADIAL_TABLE[(side,m,m,z)]=cur
        for n in range(m,nmax):
            nxt=((2*n+1)*z*cur-(n+m)*prev)/(n-m+1)
            RADIAL_TABLE[(side,n+1,m,z)]=nxt;prev,cur=cur,nxt
    else:
        nxt=radial(side,nmax+1,m,z);cur=radial(side,nmax,m,z)
        RADIAL_TABLE[(side,nmax,m,z)]=cur
        for n in range(nmax,max(m,1)-1,-1):
            prev=((2*n+1)*z*cur-(n-m+1)*nxt)/(n+m)
            RADIAL_TABLE[(side,n-1,m,z)]=prev;nxt,cur=cur,prev
def angular(n,m,z):
    a=(-1)**m*mp.factorial(2*m)/(2**m*mp.factorial(m))*(1-z*z)**(mp.mpf(m)/2)
    if n==m:return a,mp.mpf(0)
    b=(2*m+1)*z*a
    for k in range(m+2,n+1): a,b=b,((2*k-1)*z*b-(k+m-1)*a)/(k-m)
    return b,a
@lru_cache(None)
def rational(z):
    q=[z*z-1,2*z,mp.mpf(1)]+[mp.mpf(0)]*(ORDER-2)
    inv=power(q,-1);inv2=mul(inv,inv)
    A=[-2*(z*inv[k]+(inv[k-1] if k else 0)) for k in range(ORDER+1)]
    return A,inv,inv2
def legendre_jet(n,m,z,y0,yp):
    A,b,c=rational(z);B=[n*(n+1)*v+m*m*w for v,w in zip(b,c)]
    y=[y0,yp]
    for k in range(ORDER-1):
        y.append((sum(A[j]*(k-j+1)*y[k-j+1] for j in range(k+1))+sum(B[j]*y[k-j] for j in range(k+1)))/((k+2)*(k+1)))
    return y
def coordinates(c,t,s):
    """s is signed center distance; jets in displacement from that center."""
    a=mp.mpf(1);f=mp.sqrt(c*c-1)
    rho=mp.sqrt(1-t*t);z=c*t;den=mp.sqrt(rho*rho+(t/c)**2)
    nr=rho/den;nz=(t/c)/den
    R=[rho+s*nr,nr]+[mp.mpf(0)]*(ORDER-1)
    Z=[z+s*nz,nz]+[mp.mpf(0)]*(ORDER-1)
    if c==1:
        rad=power([u+v for u,v in zip(mul(R,R),mul(Z,Z))],mp.mpf('.5'))
        return rad,mul(Z,power(rad,-1))
    distances=[]
    for sign in [1,-1]:
        zz=list(Z);zz[0]+=sign*f
        distances.append(power([u+v for u,v in zip(mul(R,R),mul(zz,zz))],mp.mpf('.5')))
    return ([(u+v)/(2*f) for u,v in zip(*distances)],[(u-v)/(2*f) for u,v in zip(*distances)])
@lru_cache(None)
def boundary(c,n,m):
    if c==1:return mp.mpf(n)/(2*n+1),-mp.mpf(n+1)/(2*n+1),None,None,None
    z=c/mp.sqrt(c*c-1);v=[];values=[]
    for side in ['i','e']:
        R=radial(side,n,m,z);prev=radial(side,n-1,m,z) if n else (mp.mpf(0) if side=='i' else 1/(z*z-1))
        # Q_0'= -1/(z^2-1), separate from n-1 formula.
        deriv=-1/(z*z-1) if side=='e' and n==0 else (n*z*R-(n+m)*prev)/(z*z-1)
        v.append(deriv/R);values.append(R)
    den=v[0]-v[1]
    return v[0]/den,v[1]/den,z,values[0],values[1]
def row(c,t,s,n,m,coord=None):
    side='e' if s>0 else 'i';rz,az=coordinates(c,t,s) if coord is None else coord
    ap,prev=angular(n,m,az[0]);ad=(n*az[0]*ap-(n+m)*prev)/(az[0]**2-1)
    aj=compose(legendre_jet(n,m,az[0],ap,ad),az)
    dp,dm,zb,pb,qb=boundary(c,n,m)
    if c==1:
        rj=power(rz,n if side=='i' else -n-1)
    else:
        rv=radial(side,n,m,rz[0]);prev=radial(side,n-1,m,rz[0]) if n else mp.mpf(0)
        rd=-1/(rz[0]**2-1) if side=='e' and n==0 else (n*rz[0]*rv-(n+m)*prev)/(rz[0]**2-1)
        rj=compose(legendre_jet(n,m,rz[0],rv,rd),rz)
        rj=[v/(pb if side=='i' else qb) for v in rj]
    y=mul(rj,aj); amp=dm if side=='i' else dp
    norm=mp.sqrt(mp.mpf(2*n+1)/2*mp.factorial(n-m)/mp.factorial(n+m))
    b=angular(n,m,t)[0]
    # High-precision subtraction before converting defects to float.
    return {p:amp*norm*(sum(y[k]*(-s)**k for k in range(p+1))-b) for p in [4,8]}
def weighted_matrix(B,w,V):
    G=B.T@(w[:,None]*B); T=cholesky(G,lower=False)
    C=np.linalg.solve(G,B.T@(w[:,None]*V))
    H=solve_triangular(T.T,(T@C).T,lower=True).T
    return C,H,G

def block(c,nmax,m,nquad,radii):
    start=time.time();ts,ws=np.polynomial.legendre.leggauss(nquad)
    nn=list(range(m,nmax+1));B=np.empty((nquad,len(nn)))
    for j,t in enumerate(ts):
        tt=mp.mpf(float(t))
        for k,n in enumerate(nn):B[j,k]=float(angular(n,m,tt)[0]*mp.sqrt(mp.mpf(2*n+1)/2*mp.factorial(n-m)/mp.factorial(n+m)))
    weight=ws*np.sqrt(float(c)**2*(1-ts*ts)+ts*ts)
    K=np.array([float(sum(boundary(c,n,m)[:2])/2) for n in nn])
    results=[];arrays=dict(B=B,weights=weight,K=K,degrees=np.array(nn))
    for r in radii:
        defects={side:{p:np.empty_like(B) for p in [4,8]} for side in [-1,1]}
        for j,t in enumerate(ts):
            for side in [-1,1]:
                s=side*mp.mpf(str(r));tt=mp.mpf(float(t));coords=coordinates(c,tt,s)
                if c!=1:prepare_radial('e' if side>0 else 'i',m,nmax,coords[0][0])
                for k,n in enumerate(nn):
                    vals=row(c,tt,s,n,m,coords)
                    for p in [4,8]:defects[side][p][j,k]=float(vals[p])
            # Caches are local to this node; avoid retaining all mp field values.
            radial.cache_clear();rational.cache_clear();RADIAL_TABLE.clear()
        for p in [4,8]:
            Vi=defects[-1][p];Ve=defects[1][p];V=(Vi+Ve)/2
            C,H,G=weighted_matrix(B,weight,V)
            _,Hi,_=weighted_matrix(B,weight,Vi);_,He,_=weighted_matrix(B,weight,Ve)
            idx=svdvals(H)[0]
            low={str(n):float(np.sqrt(np.sum(weight*V[:,k]**2)/G[k,k])) for k,n in enumerate(nn) if n<=3}
            key=f'r{r:g}_p{p}'
            arrays[key+'_Kdefect']=C; arrays[key+'_Dminus_defect']=np.linalg.solve(G,B.T@(weight[:,None]*Vi));arrays[key+'_Dplus_defect']=np.linalg.solve(G,B.T@(weight[:,None]*Ve));arrays['Gram']=G
            results.append(dict(c=float(c),nmax=nmax,m=m,nquad=nquad,p=p,r=r,K_error=float(idx),Dminus_error=float(svdvals(Hi)[0]),Dplus_error=float(svdvals(He)[0]),low_degree_consistency=low,gram_cond=float(np.linalg.cond(G))))
    path=OUT/f'block_c{float(c):g}_n{nmax}_m{m}_q{nquad}'
    np.savez_compressed(str(path)+'.npz',**arrays)
    payload=dict(seconds=time.time()-start,dps=mp.mp.dps,rows=results)
    Path(str(path)+'.json').write_text(json.dumps(payload,indent=2))
    print(path.name,round(payload['seconds'],2),flush=True)
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--c',required=True);a.add_argument('--nmax',type=int,default=12);a.add_argument('--nquad',type=int);a.add_argument('--m',type=int,nargs='*');a.add_argument('--r',type=float,nargs='*',default=[.005,.01,.02,.04]);args=a.parse_args()
    q=args.nquad or 2*args.nmax+12
    for m in (args.m if args.m is not None else range(args.nmax+1)):
        path=OUT/f'block_c{float(args.c):g}_n{args.nmax}_m{m}_q{q}.json'
        if path.exists(): print('exists',path.name,flush=True);continue
        block(mp.mpf(args.c),args.nmax,m,q,args.r)
