"""Equal-scale plot of |(z+1)^2+1|<1 for homework 7, question 4."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import importlib.util
ROOT = next(p for p in Path(__file__).resolve().parents if (p / "preamble.tex").is_file())
_spec = importlib.util.spec_from_file_location("course_preamble", ROOT / "preamble.py")
_style = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_style)
_style.apply_style()
out=Path(__file__).resolve().parent
fig,ax=plt.subplots(figsize=(4.2,4.8),layout='constrained')
for start in [np.pi/4,5*np.pi/4]:
 t=np.linspace(start,start+np.pi/2,1201)
 r=np.sqrt(np.maximum(0,-2*np.cos(2*t)))
 x=-1+r*np.cos(t);y=r*np.sin(t)
 assert np.max(np.abs(np.abs((x+1+1j*y)**2+1)-1)) < 1e-12
 ax.fill(x,y,color='#cee8f2')
 ax.plot(x,y,'--',color=_style.COLORS[0],lw=1.6)
ax.axhline(0,color='#a0a0a0',lw=.6)
ax.axvline(-1,color='#a0a0a0',lw=.6)
ax.set(xlim=(-2.15,.15),ylim=(-1.6,1.6),xlabel=r'$\operatorname{Re}z$',ylabel=r'$\operatorname{Im}z$')
ax.set_aspect('equal');ax.set_xticks([-2,-1.5,-1,-.5,0]);ax.set_yticks([-1.5,-1,-.5,0,.5,1,1.5])
for s in ['top','right']:ax.spines[s].set_visible(False)
_style.save_figure(fig, out/'第7次作业-fig01.pdf')
