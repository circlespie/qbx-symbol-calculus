"""Extend QBX-3D1 using its exact Legendre ODE/Taylor calculation.
An Euler-transformed exact Q hypergeometric representation avoids large-parameter
cancellation/slow continuation; it is validated against native mpmath legenq.
"""
import argparse,json,time
from functools import lru_cache
import spheroid_core as core
from spheroid_core import mp,ROOT,OUT
@lru_cache(None)
def stable_radial(side,n,m,x,f):
    z=mp.sqrt(1+(x/f)**2)
    if side=='i':
        # Exact terminating polynomial with positive terms for z>1. Native
        # legenp's hypercomb continuation fails for some high n=m at c=2.
        pref=mp.factorial(n+m)/(mp.power(2,m)*mp.factorial(m)*mp.factorial(n-m))
        term=mp.mpf(1); total=term; u=(1-z)/2
        for j in range(1,n-m+1):
            term*=mp.mpf((m-n+j-1)*(n+m+j))/((m+j)*j)*u
            total+=term
        return pref*(z*z-1)**(mp.mpf(m)/2)*total
    # DLMF convention type 3, integer order phase (-1)^m. Euler's exact
    # transformation changes parameters (n+m+2)/2,(n+m+1)/2 to
    # (n-m+1)/2,(n-m+2)/2, so n=m needs only .5,1, not n+.5,n+1.
    pref=(-1)**m*mp.sqrt(mp.pi)*mp.gamma(n+m+1)/(mp.power(2,n+1)*mp.gamma(n+mp.mpf('1.5')))
    return pref*(z*z-1)**(-mp.mpf(m)/2)*z**(m-n-1)*mp.hyp2f1(mp.mpf(n-m+1)/2,mp.mpf(n-m+2)/2,n+mp.mpf('1.5'),1/(z*z))
core.radial=stable_radial

def modes(family,start,stop):
    step=1 if family=='parallel' else (2 if family=='meridian' else 20)
    for n in range(start,stop+1):
        if n%step: continue
        m=n if family=='parallel' else (0 if family=='meridian' else (n//2 if family=='mixed_half' else n-2))
        if n>=step: yield n,m

if __name__=='__main__':
    parser=argparse.ArgumentParser(); parser.add_argument('--c',type=float,required=True); parser.add_argument('--stage',choices=['capped','supplement'],default='capped'); args=parser.parse_args()
    starttime=time.time()
    for family in ['parallel','meridian','mixed_half','mixed_near_parallel']:
        cap=600 if family in ['parallel','meridian'] else 400
        base=[]; rows=[]
        stop=cap
        if args.stage=='supplement':
            # Smallest requested r=.02, largest 3p=24. Include next family mode.
            alpha=1 if family in ['parallel','mixed_near_parallel'] else (1/args.c if family=='meridian' else (0.25+0.75/args.c**2)**.5)
            stop=int(24/(.02*alpha))+40
        path=OUT/f'{args.stage}_c{args.c:g}_{family}.json'
        if path.exists():
            print('already complete',path.name,flush=True); continue
        for j,(n,m) in enumerate(modes(family,1 if args.stage=='capped' else cap+1,stop)):
            b,r=core.case(1,args.c,n,m,family,radii=('0.02','0.05'))
            b['stage']=args.stage
            for v in r: v['stage']=args.stage
            base.append(b); rows.extend(r)
            if j%50==0: print(args.c,args.stage,family,n,'seconds',round(time.time()-starttime,1),flush=True)
            if args.stage=='supplement' and b['frequency']*.02>=24: break
        path.write_text(json.dumps(dict(rates=base,rows=rows),indent=2,allow_nan=False))
        stable_radial.cache_clear(); core.ode_coeff.cache_clear()
        print('saved',path.name,len(base),flush=True)
