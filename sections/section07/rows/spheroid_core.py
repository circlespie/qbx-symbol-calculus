# QBX-3D1 compute.py reused; only case() radius list made an argument.
"""Independent prolate-spheroid QBX normal-row tests, using mpmath Legendre P/Q.
Normal coordinate x is cylindrical radius at the equator; boundary x=a.
Taylor jets follow the exact transformed Legendre ODE, not a WKB approximation.
"""
from pathlib import Path
from functools import lru_cache
import json,sys,time
import mpmath as mp
ROOT=Path(__file__).resolve().parent
OUT=ROOT/'outputs'; OUT.mkdir(exist_ok=True)
mp.mp.dps=60

def real(z):
    z=mp.mpc(z)
    if abs(z.imag)>mp.mpf('1e-45')*max(abs(z.real),mp.mpf('1e-1000')): raise ValueError('unexpected complex Legendre branch')
    return z.real

@lru_cache(None)
def radial(side,n,m,x,f):
    xi=mp.sqrt(1+(x/f)**2)
    if side=='i': return real(mp.legenp(n,m,xi,type=3))
    return real(mp.legenq(n,m,xi,type=3))

def rate(side,n,m,x,f):
    xi=mp.sqrt(1+(x/f)**2)
    rr=radial(side,n,m,x,f)
    prev=mp.mpf(0) if side=='i' and n==m else radial(side,n-1,m,x,f)
    first=x/(f*f*xi)*(n*xi-(n+m)*prev/rr)/(xi*xi-1)
    A=-1/x-x/(x*x+f*f)
    B=(n*(n+1)+m*m*f*f/(x*x))/(x*x+f*f)
    second=A*first+B-first*first
    return first,second

@lru_cache(None)
def ode_coeff(x,f,p):
    aa=mp.taylor(lambda t:-1/t-t/(t*t+f*f),x,p-2)
    bb=mp.taylor(lambda t:1/(t*t+f*f),x,p-2)
    cc=mp.taylor(lambda t:f*f/(t*t*(t*t+f*f)),x,p-2)
    return aa,bb,cc

def row(side,n,m,a,f,r,p=8):
    center=a-r if side=='i' else a+r
    val=radial(side,n,m,center,f)/radial(side,n,m,a,f)
    first,_=rate(side,n,m,center,f)
    coeff=[val,first*val]
    A,B,C=ode_coeff(center,f,p)
    for j in range(p-1):
        s=mp.fsum(A[t]*(j-t+1)*coeff[j-t+1]+(n*(n+1)*B[t]+m*m*C[t])*coeff[j-t] for t in range(j+1))
        coeff.append(s/((j+1)*(j+2)))
    return {q:mp.fsum(coeff[j]*(a-center)**j for j in range(q+1)) for q in [4,8] if q<=p}

def poisson(p,mu):
    pm=mp.exp(-mu)*mu**p/mp.factorial(p)
    prev=mp.exp(-mu)*mu**(p-1)/mp.factorial(p-1)
    phi=mp.fsum(mp.exp(-mu)*mu**j/mp.factorial(j) for j in range(p+1))
    return phi,-pm,pm-prev

def curvatures(family,n,m,a,c):
    parallel=1/a; meridian=a/(c*c)
    if family=='parallel': frac=mp.mpf(1)
    elif family=='meridian': frac=mp.mpf(0)
    else:
        kp2=mp.mpf(m*m)/(a*a); km2=mp.mpf(n*(n+1)-m*m)/(c*c)
        frac=kp2/(kp2+km2)
    return frac*parallel+(1-frac)*meridian,(1-frac)*parallel+frac*meridian,frac

def case(a,c,n,m,family,do_rows=True,radii=("0.005","0.01","0.02")):
    a=mp.mpf(str(a)); c=mp.mpf(str(c)); f=mp.sqrt(c*c-a*a)
    li,li2=rate('i',n,m,a,f); le,le2=rate('e',n,m,a,f)
    w=(li-le)/2; kx,kp,frac=curvatures(family,n,m,a,c)
    # Jump relations give D_- = Lambda_e/(Lambda_i-Lambda_e).
    dm=le/(li-le); dp=li/(li-le); K=(dm+dp)/2
    requested=-le/(li-le)-mp.mpf('.5')
    predicted=-kp/(4*w)
    base=dict(a=float(a),c=float(c),n=n,m=m,family=family,frequency=float(w),lambda_i=float(li),lambda_e=float(le),lambda2_i=float(li2),lambda2_e=float(le2),kappa_xi=float(kx),kappa_perp=float(kp),parallel_frequency_fraction=float(frac),rate_sum=float(li+le),rate_sum_residual=float(li+le+kp),lambda2_i_residual=float(li2+w*kx),lambda2_e_residual=float(le2-w*kx),lambda2_i_normalized_residual=float(li2/w+kx),lambda2_e_normalized_residual=float(le2/w-kx),D_minus=float(dm),D_plus=float(dp),K_jump_consistent=float(K),K_requested_ratio=float(requested),K_predicted=float(predicted),K_consistent_remainder=float(K-predicted),K_requested_remainder=float(requested-predicted),K_consistent_scaled_remainder=float((K-predicted)*w*w),K_requested_scaled_remainder=float((requested-predicted)*w*w))
    rows=[]
    if do_rows:
      for rstr in radii:
        r=mp.mpf(rstr); mu=w*r
        ri=row('i',n,m,a,f,r); re=row('e',n,m,a,f,r)
        for p in [4,8]:
            phi,dphi,ddphi=poisson(p,mu)
            correction=r*(kp*dphi+kx*mu*ddphi)/2
            predicted_defect=r*(kx*mu*ddphi+kp*(dphi+(1-phi)/mu))/4
            actual_defect=(dp*(re[p]-1)+dm*(ri[p]-1))/2
            # Also retain the literal requested ratio used as K, rather than silently fixing it.
            literal_defect=((requested+mp.mpf('.5'))*(re[p]-1)+(requested-mp.mpf('.5'))*(ri[p]-1))/2
            rows.append(dict(a=float(a),c=float(c),n=n,m=m,family=family,p=p,r=float(r),mu=float(mu),F_plus=float(re[p]),F_minus=float(ri[p]),phi=float(phi),correction_plus=float(correction),plus_deviation=float(re[p]-phi-correction),minus_deviation=float(ri[p]-phi+correction),plus_scaled_deviation=float(abs(re[p]-phi-correction)/(r*r)),minus_scaled_deviation=float(abs(ri[p]-phi+correction)/(r*r)),exact_jump_defect=float(actual_defect),predicted_defect=float(predicted_defect),defect_deviation=float(actual_defect-predicted_defect),defect_scaled_deviation=float(abs(actual_defect-predicted_defect)/(r*r)),literal_sign_defect=float(literal_defect),literal_sign_scaled_deviation=float(abs(literal_defect-predicted_defect)/(r*r))))
    return base,rows

def modes():
    for n in range(1,201): yield n,n,'parallel'
    for n in range(2,201,2): yield n,0,'meridian'
    for n in range(20,201,20):
        yield n,n//2,'mixed_half'
        yield n,n-2,'mixed_near_parallel'

if __name__=='__main__':
    rates=[]; rows=[]; start=time.time()
    for c in [2,1.25]:
      for j,(n,m,fam) in enumerate(modes()):
        b,r=case(1,c,n,m,fam); rates.append(b); rows.extend(r)
        if j%20==0: print(c,n,m,fam,'elapsed',round(time.time()-start,1),flush=True)
      (OUT/f'rates_c{c}.json').write_text(json.dumps([v for v in rates if v['c']==c],indent=2,allow_nan=False))
      (OUT/f'rows_c{c}.json').write_text(json.dumps([v for v in rows if v['c']==c],indent=2,allow_nan=False))
    (OUT/'rates.json').write_text(json.dumps(rates,indent=2,allow_nan=False))
    (OUT/'rows.json').write_text(json.dumps(rows,indent=2,allow_nan=False))
    print('done',len(rates),len(rows),time.time()-start,flush=True)
