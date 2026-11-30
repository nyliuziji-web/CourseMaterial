"""Reproduce the two strict inequality regions in homework 1, question 4.

Requires NumPy, Matplotlib and the TeX environment described in README.md.
Dashed blue curves mark excluded boundaries; the plotting window truncates
the unbounded region. Run from any working directory to write the two PDFs.
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, Rectangle
import importlib.util
ROOT = next(p for p in Path(__file__).resolve().parents if (p / "preamble.tex").is_file())
_spec = importlib.util.spec_from_file_location("course_preamble", ROOT / "preamble.py")
_style = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_style)
_style.apply_style()
OUT=Path(__file__).resolve().parent
BLUE=_style.COLORS[0]
FILL='#cee8f2'

def setup(xlim,ylim):
    fig,ax=plt.subplots(figsize=(5.5,4.0),layout='constrained')
    ax.set(xlim=xlim,ylim=ylim,xlabel=r'$\operatorname{Re}z$',ylabel=r'$\operatorname{Im}z$')
    ax.set_aspect('equal')
    for s in ['top','right']:
        ax.spines[s].set_visible(False)
    ax.tick_params()
    ax.axhline(0,color='#a0a0a0',lw=.6,zorder=3)
    ax.axvline(0,color='#a0a0a0',lw=.6,zorder=3)
    return fig,ax

def save(fig,stem):
    _style.save_figure(fig, OUT/(stem+'.pdf'))

R=np.sqrt(2.)
fig,ax=setup((-2.7,2.7),(-1.7,1.7))
for x in [-1,1]:
    ax.add_patch(Circle((x,0),R,facecolor=FILL,edgecolor='none',zorder=0))
x=np.linspace(1-R,R-1,501)
y=np.sqrt(np.maximum(0,2-(np.abs(x)+1)**2))
ax.fill_between(x,-y,y,color='white',zorder=1)
t=np.linspace(0,2*np.pi,901)
for x in [-1,1]:
    # Every plotted boundary satisfies the original equality.
    boundary = x + R*np.cos(t) + 1j*R*np.sin(t)
    assert np.max(np.abs(np.abs(1-boundary**2)-np.abs(2*boundary))) < 1e-12
    ax.plot(x+R*np.cos(t),R*np.sin(t),'--',color=BLUE,lw=1.6,zorder=4)
    ax.plot(x,0,'.',color='#444444',zorder=5)
ax.set_xticks([-2,-1,0,1,2]);ax.set_yticks([-1,0,1])
save(fig,'第1次作业-fig01')

fig,ax=setup((-.65,3.35),(-2.1,2.1))
ax.add_patch(Rectangle((0,-2.1),3.35,4.2,facecolor=FILL,edgecolor='none',zorder=0))
ax.add_patch(Circle((1,0),R,facecolor='white',edgecolor='none',zorder=1))
t=np.linspace(-3*np.pi/4,3*np.pi/4,701)
ax.plot(1+R*np.cos(t),R*np.sin(t),'--',color=BLUE,lw=1.6,zorder=4)
ax.plot([0,0],[1,2.1],'--',color=BLUE,lw=1.6,zorder=4)
ax.plot([0,0],[-2.1,-1],'--',color=BLUE,lw=1.6,zorder=4)
for a,b in [((3.30,1.8),(2.8,1.8)),((.55,2.02),(.55,1.7)),((.55,-2.02),(.55,-1.7))]:
    ax.annotate('',xy=a,xytext=b,arrowprops=dict(arrowstyle='->',color=BLUE,lw=1))
ax.set_xticks([0,1,2,3]);ax.set_yticks([-2,-1,0,1,2])
save(fig,'第1次作业-fig02')
