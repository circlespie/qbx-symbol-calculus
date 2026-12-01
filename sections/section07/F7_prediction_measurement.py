from pathlib import Path
import sys
sys.path.insert(0,str(next(p for p in Path(__file__).resolve().parents if (p/"src").is_dir())/"src"))
from style import *
d=load('F7_prediction_measurement');fig,ax=plt.subplots(1,2,figsize=(WIDTH,2.65));fig.subplots_adjust(left=.1,right=.98,bottom=.22,top=.87,wspace=.38)
for c,p,mark,ls in [(2,4,'o','-'),(2,8,'s','--'),(1.25,4,'^','-.'),(1.25,8,'d',':')]:
 a=[z for z in d['norms'] if float(z['c'])==c and int(z['p'])==p];a.sort(key=lambda z:float(z['r']));fit=next(z for z in d['fits'] if float(z['c'])==c and int(z['p'])==p)
 ax[0].plot([0]+[float(z['r']) for z in a],[float(fit['intercept'])]+[float(z['ratio']) for z in a],color=ACCENT,ls=ls,lw=.8)
 ax[0].plot([float(z['r']) for z in a],[float(z['ratio']) for z in a],linestyle='none',marker=mark,color=ACCENT,ms=4,label=fr'$c={c:g},\ p={p}$');ax[0].plot(0,float(fit['intercept']),marker=mark,color=ACCENT,mfc='white',ms=4)
ax[0].set_ylim(.9,1.02)
ax[0].axhline(1,color=GRAY,lw=.7);ax[0].set(xlabel='$r$',ylabel=r'$\|K^Q-K\|_{\rm blocks}/(r\sup|b_1|)$',xlim=(-.004,.085));ax[0].legend(fontsize=6,loc='lower right')
# Maximum of the two one-sided row remainders at each sampled mode.
for fam,ls in [('parallel','-'),('meridian','--'),('mixed_half','-.'),('mixed_near_parallel',':')]:
 rows={z['n']:z for z in d['rows'] if z['family']==fam and z['p']==8 and z['r']==.02 and 0<z['mu']<=24};rows=sorted(rows.values(),key=lambda z:z['mu'])
 ax[1].plot([z['mu'] for z in rows],[max(z['plus_scaled_deviation'],z['minus_scaled_deviation']) for z in rows],color=BLACK,ls=ls,label={'parallel':'parallel','meridian':'meridian','mixed_half':r'$m=n/2$','mixed_near_parallel':r'$m=n-2$'}[fam])
ax[1].set(xlabel=r'$\mu$',ylabel=r'$\max(R_+,R_-)/r^2$',xlim=(0,24));ax[1].legend(fontsize=6,loc='upper right');panels(ax);save(fig,'F7_prediction_measurement')
