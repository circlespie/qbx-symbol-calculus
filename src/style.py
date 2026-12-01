"""Shared figure style: A4, 2 cm margins, 17 cm text width."""
from pathlib import Path
import os,json
os.environ.setdefault('MPLCONFIGDIR','/tmp/qbx-readable-mpl')
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
BASE=Path(__file__).resolve().parents[1]
ROOT=Path(os.environ.get('QBX_DATA_DIR',str(BASE/'data')))
OUTPUT=BASE/'figures/out'
OUTPUT.mkdir(parents=True,exist_ok=True)
ACCENT='#007A87';BLACK='#171717';GRAY='#8A8A8A'
WIDTH=.9*17/2.54;HALF=.48*17/2.54
CMAP=LinearSegmentedColormap.from_list('exact_jump',['#f2f2f2',ACCENT])
plt.rcParams.update({'text.usetex':True,'font.family':'serif','font.serif':['Computer Modern Roman'],'font.size':9,'axes.labelsize':9,'xtick.labelsize':8,'ytick.labelsize':8,'legend.fontsize':7.5,'axes.linewidth':.65,'lines.linewidth':1.1,'lines.markersize':3.5,'savefig.dpi':200,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'text.latex.preamble':r'\usepackage{amsmath,amssymb}'})
def panels(axes):
 for k,a in enumerate(np.array(axes,dtype=object).ravel()):a.text(-.10,1.08,'('+chr(97+k)+')',transform=a.transAxes,ha='left',va='bottom',fontsize=9)
def save(fig,name):
 fig.savefig(OUTPUT/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
 plt.close(fig)
def load(name):return json.loads((ROOT/(name+'.json')).read_text())
def dump(name,data):
 def conv(x):
  if isinstance(x,np.ndarray):return x.tolist()
  if isinstance(x,np.generic):return x.item()
  raise TypeError(type(x))
 (OUTPUT/(name+'.json')).write_text(json.dumps(data,indent=2,default=conv)+'\n')
