"""Light computations and consistency checks for the paper's numerical claims."""
from pathlib import Path
import sys, json, math, importlib.util
import numpy as np
from scipy.stats import poisson, binom, nbinom
from scipy.optimize import brentq
from scipy.integrate import quad
from scipy.special import gamma
import sympy as sp

ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data'
def load(n):return json.loads((DATA/(n+'.json')).read_text())
def check():
    results={}
    # Figure 2: recompute probability filters and their half heights.
    d=load('F2_flat_world');mu=np.array(d['mu'])
    for p in d['p']:
        assert np.max(abs(poisson.cdf(p,mu)-d['phi'][str(p)]))<1e-14
        half=brentq(lambda u:poisson.cdf(p,u)-.5,.01,40)
        assert abs(half-d['lambda_half'][str(p)])<1e-12
        assert abs(half-(p+2/3))<.02
        results[f'QBX_half_p{p}']=half
    hh=-math.log(1-2**(-1/9))
    assert round(hh,1)==2.6 and round(results['QBX_half_p8'],1)==8.7
    assert np.max(abs(1-(1-np.exp(-mu))**9-np.array(d['hedgehog_p8'])))<1e-14
    results['hedgehog_half_P8']=hh

    # Section 3: direct finite Taylor sums versus distribution functions.
    worst=0.
    for p in [2,4,8,16]:
      for degree in [1,2,7,20,80]:
       for r in [.005,.04,.2]:
        interior=sum(math.comb(degree,j)*r**j*(1-r)**(degree-j) for j in range(min(p,degree)+1))
        for shift in [0,1]:
            shape=degree+shift
            exterior=sum(math.comb(shape+j-1,j)*r**j/(1+r)**(shape+j) for j in range(p+1))
            worst=max(worst,abs(interior-binom.cdf(p,degree,r)),abs(exterior-nbinom.cdf(p,shape,1/(1+r))))
        ev=-.5+.25*(nbinom.cdf(p,degree,1/(1+r))-interior)
        assert -.75<=ev<=-.25
    assert worst<1e-12
    results['exact_filter_max_error']=worst
    errors=[]
    for p in [2,4,8]:
      for u in [1.,4.,8.,12.]:
        pm=poisson.pmf(p,u);phi=poisson.cdf(p,u)
        target=.25*((u-p)*pm-pm+poisson.sf(p,u)/u)
        seq=[]
        for degree in [1000,2000,4000]:
            r=u/degree;fm=binom.cdf(p,degree,r);fp=nbinom.cdf(p,degree+1,1/(1+r));K=-1/(2*(2*degree+1))
            e=.25*(fp-fm)+K/2*(fp+fm-2)
            seq.append(abs(e/r-target))
        assert seq[-1]<seq[0] and seq[-1]<.001
        errors.append(seq[-1])
    results['sphere_scaled_defect_max_error_degree4000']=max(errors)

    # Sections 4-5: polynomial-exponential row identities and low-frequency coefficient.
    u,t,kx,kp=sp.symbols('mu t kappa_xi kappa_perp',positive=True)
    symbolic=0
    for p in [1,2,4,8]:
        phi=sp.exp(-u)*sum(u**k/sp.factorial(k) for k in range(p+1))
        for j in [0,1,2,3]:
            f=t**j*sp.exp(-u*t)
            row=sum((-1)**k/sp.factorial(k)*sp.diff(f,t,k).subs(t,1) for k in range(p+1))
            assert sp.simplify(row-(-1)**j*sp.diff(phi,u,j))==0
            symbolic+=1
        b=(kx*u*sp.diff(phi,u,2)+kp*(sp.diff(phi,u)+(1-phi)/u))/4
        coefficient=sp.expand(sp.series(b,u,0,p+1).removeO()).coeff(u,p)
        assert sp.simplify(coefficient+p/(4*sp.factorial(p))*(kx+kp/(p+1)))==0
        assert sp.simplify(b.subs(kp,0)-kx*u*sp.diff(phi,u,2)/4)==0
        assert sp.simplify(b.subs({kx:1,kp:1})-(u*sp.diff(phi,u,2)+sp.diff(phi,u)+(1-phi)/u)/4)==0
        symbolic+=3
    # Schwinger/Gaussian representation of the two-dimensional Fourier integral:
    # pi/Gamma(nu) int_0^infty a^(nu-2) exp(-a*t^2-mu^2/(4a)) da.
    ft32=2*sp.pi/t*sp.exp(-t*u)
    ft52=2*sp.pi/(3*t**3)*(1+t*u)*sp.exp(-t*u)
    for nu,expected in [(sp.Rational(3,2),ft32),(sp.Rational(5,2),ft52)]:
        transformed=2*sp.pi/sp.gamma(nu)*(u/(2*t))**(nu-1)*sp.besselk(nu-1,t*u)
        assert sp.simplify(sp.expand_func(transformed)-expected)==0
    assert sp.simplify(-sp.diff(ft32,t)/(3*t)-ft52)==0
    ft_error=0.
    for nu in [1.5,2.5]:
      for a,b in [(.4,.7),(1.,2.),(2.,.2)]:
        measured=math.pi/gamma(nu)*quad(lambda z:z**(nu-2)*math.exp(-z*a*a-b*b/(4*z)),0,np.inf,epsabs=1e-11,epsrel=1e-11)[0]
        expected=2*math.pi/a*math.exp(-a*b) if nu==1.5 else 2*math.pi/(3*a**3)*(1+a*b)*math.exp(-a*b)
        ft_error=max(ft_error,abs(measured-expected))
    assert ft_error<1e-9
    results['symbolic_identities']=symbolic+3
    results['Fourier_transform_max_error']=ft_error

    # Section 6: independent critical-point computation, and arithmetic on stored solves.
    path=ROOT/'sections/section06/branch_geometry.py'
    spec=importlib.util.spec_from_file_location('geometry',path);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    co=mod.CO['our_kite'];q=-min(co);poly=np.zeros(max(co)+q+1,complex)
    for j,c in co.items():poly[j+q]=j*c
    roots=np.roots(poly[::-1]);saved=load('branch_points')['our_kite']
    distances=[]
    for point in saved['points']:
        w=complex(*point['w']);assert min(abs(roots-w))<1e-12
        dist,_,_=mod.closest(mod.evalz(w,co),'our_kite')
        assert abs(dist-point['distance_to_curve'])<1e-10
        if point['side']=='interior':distances.append(dist)
    delta=min(distances);assert round(delta,4)==.0419
    pairs=load('preasymptotic')['pairs'];maxdiff=0.
    original=load('curved_theorem')['cases']
    for v in pairs:
        if v['curve']!='our_kite' or v['status']!='MEASURED':continue
        x=v['r_coarse']/delta;prediction=v['p']+1-v['p']*math.log2((1+x)/(1+x/2))
        a=next(z for z in original if (z['curve'],z['N'],z['nu'],z['p'])==('our_kite',v['N_coarse'],v['nu'],v['p']))
        b=next(z for z in original if (z['curve'],z['N'],z['nu'],z['p'])==('our_kite',v['N_fine'],v['nu'],v['p']))
        measured=math.log2(a['density_max_error']/b['density_max_error'])
        assert abs(measured-v['measured_order'])<1e-12
        maxdiff=max(maxdiff,abs(measured-prediction))
    assert maxdiff<.08
    results.update(kite_delta=delta,preasymptotic_max_order_difference=maxdiff)

    # Sections 4 and 7: stored arrays are checked without rerunning heavy assembly.
    d=load('F6_spheroid_map');B=max(d['C']);assert .135<B<.145
    assert np.argmax(d['C']) in [0,len(d['C'])-1]
    results['spheroid_B_p8']=B
    d=load('F4_spectra');largest=max(abs(np.array(d[k])[:,1]).max() for k in ['kite_one','kite_two'])
    assert largest<1.2e-5
    m=np.arange(257);r=6*math.pi/512;p=6
    one=-.5*binom.cdf(p,m,r);two=-.5+.25*(nbinom.cdf(p,np.maximum(m,1),1/(1+r))-binom.cdf(p,m,r));one[0]=two[0]=-1
    assert np.max(abs(one-d['circle_one']))<1e-14 and np.max(abs(two-d['circle_two']))<1e-14
    results['kite_max_imaginary_part']=float(largest)
    g=load('F11_gmres')
    for typ,n in [('one',179),('two',11)]:
        h=np.array(g['kite'][typ]);assert np.flatnonzero(h<=1e-13)[0]==n
    s=g['spheroid']['solves']
    for typ in ['one','two']:
      for datum,n in [('smooth',8),('point_source',217 if typ=='one' else 10)]:
        v=s[typ][datum];assert v['iterations']==n and v['true_relative_residual']<1e-10
    results['GMRES_iterations']={'kite':[179,11],'spheroid_smooth':[8,8],'spheroid_source':[217,10]}
    rows=[x for x in load('row_metrics') if x['scope']=='full_band']
    err=max(abs(v['measured_to_continuous_ratio']-1) for v in rows);assert err<.015
    results['row_max_relative_difference']=err
    results['row_remainder_over_r2_max']=max(v['row_max'] for v in rows)
    norms=load('F7_prediction_measurement');ratios=[float(x['ratio']) for x in norms['norms']];intercepts=[float(x['intercept']) for x in norms['fits']]
    assert min(ratios)>=.9445 and max(ratios)<.9905
    assert min(intercepts)>=.9935 and max(intercepts)<.9995
    for fit in norms['fits']:
        pair={float(x['r']):float(x['ratio']) for x in norms['norms'] if (x['c'],x['p'])==(fit['c'],fit['p'])}
        assert abs(2*pair[.04]-pair[.08]-float(fit['intercept']))<1e-12
    results['block_ratio_range']=[min(ratios),max(ratios)]
    results['extrapolated_range']=[min(intercepts),max(intercepts)]
    d=load('F12_discrete_spectra');a=d['cases'][0]['global'];b=d['cases'][1]['global']
    assert abs(a['one']['sigma_min']-2.435e-4)<.0005e-4
    assert abs(a['one']['condition']-4118)<.5
    assert round(a['two']['sigma_min'],4)==.4831 and round(a['two']['condition'],2)==2.08
    assert round(b['one']['sigma_min'],3)==.017
    for case in d['cases']:
      for typ in ['one','two']:
        vals=np.concatenate([np.array(m[typ+'_singular_values']) for m in case['modes']])
        assert abs(vals.min()-case['global'][typ]['sigma_min'])<1e-12
        assert abs(vals.max()/vals.min()-case['global'][typ]['condition'])<1e-8
    v=load('discrete_validation');assert v['max_sphere_symbol_error']<1.32e-11
    results.update(spheroid_p4=a,spheroid_p8=b,sphere_modal_error=v['max_sphere_symbol_error'])
    return results

if __name__=='__main__':print(json.dumps(check(),indent=2))
