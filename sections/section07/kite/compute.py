"""Reassemble the N=512 kite experiment. Heavy; excluded from run_light."""
from pathlib import Path
import os,sys,json,time
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1')
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/'src'))
import numpy as np
import tss
from scipy.stats import binom,nbinom

if __name__=='__main__':
    start=time.perf_counter();out=Path(__file__).resolve().parent/'outputs';out.mkdir(exist_ok=True)
    N=512;p=6;nu=3;_,z,_=tss.kite(N);_,_,dz=tss.kite(16*N)
    r=nu*np.mean(abs(dz))*2*np.pi/N
    minus=tss.qbx_laplace('kite',N,r,p,-1,os=8,ops=('D',))['D']
    plus=tss.qbx_laplace('kite',N,r,p,1,os=8,ops=('D',))['D']
    two=-.5*np.eye(N)+.5*(minus+plus);f=np.log(abs(z-1.08)).astype(complex)
    pack=lambda a:np.column_stack((a.real,a.imag)).tolist()
    modes=np.arange(257);rc=nu*2*np.pi/N
    fm=binom.cdf(p,modes,rc);fp=nbinom.cdf(p,np.maximum(modes,1),1/(1+rc))
    ci=-.5*fm;ct=-.5+.25*(fp-fm);ci[0]=ct[0]=-1
    spectra={'metadata':{'N':N,'p':p,'nu':nu,'coefficient_oversampling':8,'kite_radius':r},'circle_one':ci.tolist(),'circle_two':ct.tolist(),'kite_one':pack(np.linalg.eigvals(minus)),'kite_two':pack(np.linalg.eigvals(two))}
    (out/'F4_spectra.json').write_text(json.dumps(spectra,indent=2)+'\n')
    histories={'one':tss.gmres_hist(minus,f,400,1e-13).tolist(),'two':tss.gmres_hist(two,f,100,1e-13).tolist(),'tolerance':1e-13}
    (out/'kite_gmres.json').write_text(json.dumps(histories,indent=2)+'\n')
    print('Iterations:',len(histories['one'])-1,len(histories['two'])-1,'seconds:',time.perf_counter()-start)
