from pathlib import Path
import sys
sys.path.insert(0,str(next(p for p in Path(__file__).resolve().parents if (p/"src").is_dir())/"src"))
from style import *
d=load('F2_flat_world');fig,ax=plt.subplots(1,2,figsize=(WIDTH,2.45));fig.subplots_adjust(left=.08,right=.98,bottom=.2,top=.88,wspace=.4)
x=np.array(d['wave_x']);z=np.array(d['wave_z']);X,Z=np.meshgrid(x,z);U=np.exp(-d['wave_g']*Z)*np.cos(d['wave_g']*X)
a=ax[0];a.contourf(X,Z,U,levels=np.linspace(-1,1,19),cmap='Greys');a.contour(X,Z,U,levels=[-.5,-.2,.2,.5],colors=GRAY,linewidths=.35)
a.axhline(0,color=BLACK);a.plot([0,0],[0,.65],color=BLACK,lw=1);a.scatter([0,0],[0,.65],s=18,color=BLACK,zorder=4,clip_on=False);a.annotate('$x$',(0,0),xytext=(6,4),textcoords='offset points',bbox=dict(facecolor='white',edgecolor='none',pad=.5));a.annotate('$c$',(0,.65),xytext=(6,4),textcoords='offset points',bbox=dict(facecolor='white',edgecolor='none',pad=.5));a.set(xlabel='$gx$',ylabel='$gz$',xticks=[-np.pi,0,np.pi],xticklabels=[r'$-2\pi$','$0$',r'$2\pi$'],yticks=[0,1,2],yticklabels=['0','2','4'])
a=ax[1];mu=np.array(d['mu']);styles=['-', '--', '-.', ':']
for p,ls in zip(d['p'],styles):
 a.plot(mu,d['phi'][str(p)],color=GRAY,ls=ls,label=f'$p={p}$')
 lam=d['lambda_half'][str(p)];a.plot(lam,.5,'o',color=GRAY,ms=3);a.plot([lam,lam],[0,.5],color=GRAY,lw=.45,ls=':')
a.plot(mu,d['hedgehog_p8'],color=BLACK,ls='--',lw=.9,label='hedgehog, $p=8$');a.axhline(.5,color=GRAY,lw=.5);a.text(19,.53,r'$\lambda_{1/2}:\ \varphi_p=1/2$',fontsize=7);a.set(xlabel=r'$\mu$',ylabel='filter',xlim=(0,32),ylim=(0,1.04));a.legend(loc='upper right',fontsize=6.4)
panels(ax);save(fig,'F2_flat_world')
