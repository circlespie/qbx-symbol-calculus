from pathlib import Path
import sys
sys.path.insert(0,str(next(p for p in Path(__file__).resolve().parents if (p/"src").is_dir())/"src"))
from style import *
from scipy.stats import poisson
from scipy.optimize import minimize_scalar
p=8;c=2;theta=np.linspace(0,np.pi,61);phi=np.linspace(0,2*np.pi,91)
mu=np.linspace(1e-5,5*p,12001);f=poisson.cdf(p,mu);fp=-poisson.pmf(p,mu);fpp=fp*(p/mu-1);A=mu*fpp;B=fp+poisson.sf(p,mu)/mu
E=np.cos(theta)**2+c*c*np.sin(theta)**2;km=c/E**1.5;ka=c/np.sqrt(E)
def maximize(kx,kp):
 v=np.abs(kx*A+kp*B)/4;j=int(np.argmax(v))
 def fn(u):
  pm=poisson.pmf(p,u);return -abs(kx*(u-p)*pm+kp*(-pm+poisson.sf(p,u)/u))/4
 z=minimize_scalar(fn,bounds=(mu[max(0,j-1)],mu[min(len(mu)-1,j+1)]),method='bounded',options={'xatol':1e-12})
 return -z.fun
Cmer=np.array([maximize(a,b) for a,b in zip(km,ka)]);Cazi=np.array([maximize(a,b) for a,b in zip(ka,km)]);C=np.maximum(Cmer,Cazi);angles=np.linspace(0,np.pi/2,181)
tail_bound=.5*((40-p)*poisson.pmf(p,40)+poisson.pmf(p,40)+1/40)
assert np.min(C)>tail_bound
def directional(k1,k2):
 kx=k1*np.cos(angles)**2+k2*np.sin(angles)**2;kp=k1+k2-kx
 return np.array([maximize(a,b) for a,b in zip(kx,kp)])
curves={'equator':directional(.25,1),'pole':directional(2,2)}
dump('F6_spheroid_map',{'c':c,'p':p,'theta':theta,'phi':phi,'C':C,'meridian_C':Cmer,'azimuth_C':Cazi,'direction_angle':angles,'curves':curves,'mu_grid':{'min':float(mu[0]),'max':float(mu[-1]),'count':len(mu)},'mu_tail_bound':tail_bound,'maximization':'Scalar maxima refined locally after global mesh search; mu>=40 bound below every plotted maximum. Direction maximum at one of the principal directions by convexity of absolute affine dependence on cos^2 angle; mu sampled.'})
fig=plt.figure(figsize=(WIDTH,2.95));a=fig.add_subplot(121,projection='3d',computed_zorder=False);b=fig.add_subplot(122);fig.subplots_adjust(left=.03,right=.97,bottom=.18,top=.9,wspace=.35)
T,P=np.meshgrid(theta,phi,indexing='ij');X=np.sin(T)*np.cos(P);Y=np.sin(T)*np.sin(P);Z=c*np.cos(T);norm=plt.Normalize(C.min(),C.max());colors=CMAP(norm(np.broadcast_to(C[:,None],T.shape)))
a.plot_surface(X,Y,Z,facecolors=colors,rstride=2,cstride=2,linewidth=0,antialiased=False,shade=False,zorder=1)
for it in range(8,55,8):
 for az in [-1.9,-1.1,-.3]:
  t=theta[it];v=np.array([np.cos(t)*np.cos(az),np.cos(t)*np.sin(az),-c*np.sin(t)]) if Cmer[it]>=Cazi[it] else np.array([-np.sin(az),np.cos(az),0]);v=.28*v/np.linalg.norm(v);point=np.array([np.sin(t)*np.cos(az),np.sin(t)*np.sin(az),c*np.cos(t)]);point+=.025*np.array([2*np.sin(t)*np.cos(az),2*np.sin(t)*np.sin(az),np.cos(t)])/np.sqrt(4*np.sin(t)**2+np.cos(t)**2);a.plot(*np.stack([point-v/2,point+v/2],axis=1),color=BLACK,lw=1.2,zorder=10)
a.set_box_aspect((1,1,2));a.view_init(16,-65);a.set_axis_off();a.text2D(.05,.98,'(a)',transform=a.transAxes)
a.set_position([.00,.08,.36,.82]);b.set_position([.62,.2,.35,.66]);cax=fig.add_axes([.395,.25,.014,.5]);cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=CMAP),cax=cax);cb.solids.set_rasterized(False);cb.set_label('$C(x)$',labelpad=2)
b.plot(angles,curves['equator'],color=ACCENT,label='equator');b.plot(angles,curves['pole'],color=ACCENT,ls='--',label='pole');b.set(xlabel='angle from meridian',ylabel=r'$\sup_\mu|b_1|$',xticks=[0,np.pi/4,np.pi/2],xticklabels=['$0$',r'$\pi/4$',r'$\pi/2$']);b.legend(loc='best');b.text(0,1.04,'(b)',transform=b.transAxes);save(fig,'F6_spheroid_map')
