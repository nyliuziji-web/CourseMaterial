#!/usr/bin/env python3
"""Generate the midterm sample's PPF and grouped Lorenz diagram.

Entry: python midsample_plots.py. Requires Python 3.10+, NumPy, Matplotlib.
All observations are the explicitly supplied exam data; no network is used.
"""
from pathlib import Path
import sys
import numpy as np
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.tex').exists())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure,COLORS
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent.parent/'figures'
PREFIX='经济学原理（II）-zc-期中样题-'

def main():
    apply_style()
    g=np.linspace(0,10,501)
    fig,ax=plt.subplots(figsize=(6.2,5.0),layout='constrained')
    ax.plot(g,10-g*g/10)
    for x,y,lab,offset in [(1,9.9,'A',(6,-12)),(4,8.4,'B',(7,6)),(4,4,'C',(-13,-13)),(9,1.9,'D',(7,6))]:
        ax.scatter(x,y,s=20,c='black');ax.annotate(lab,(x,y),xytext=offset,textcoords='offset points',ha='right' if offset[0]<0 else 'left',va='top' if offset[1]<0 else 'bottom')
    ax.annotate('',(7,4),(4.2,4),arrowprops={'arrowstyle':'->','linestyle':'--','color':COLORS[1]})
    ax.set(xlabel='Guns, $G$ (unit)',ylabel='Butter, $B$ (unit)',xlim=(0,10.8),ylim=(0,10.8))
    ax.spines[['top','right']].set_visible(False)
    save_figure(fig,OUT/(PREFIX+'fig01.pdf'))
    x=np.array([0,.2,.4,.6,.8,.95,1])
    y=np.array([0,3.6,12.6,27.2,49.8,77.8,99.9])/99.9
    slopes=np.diff(y)/np.diff(x)
    assert np.all(np.diff(slopes)>0)
    area=np.sum(np.diff(x)*(y[1:]+y[:-1]))/2
    assert abs(area-.277002002002002)<1e-12
    fig,ax=plt.subplots(figsize=(6.4,5.4),layout='constrained')
    ax.plot([0,1],[0,1],'--',color=COLORS[1],label='Equality')
    ax.plot(x,y,'o-',markersize=4,label='Grouped Lorenz curve')
    ax.annotate('$x=0.95$',(.95,y[-2]),xytext=(.58,.85),arrowprops={'arrowstyle':'-','lw':.8})
    ax.set(xlabel='Cumulative population share, $x$',ylabel='Cumulative income share, $L(x)$',xlim=(0,1),ylim=(0,1))
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.03),ncol=1);ax.set_aspect('equal');ax.grid(alpha=.15)
    save_figure(fig,OUT/(PREFIX+'fig02.pdf'))
    print(f'Grouped Gini coefficient: {1-2*area:.10f}')

if __name__=='__main__':main()
