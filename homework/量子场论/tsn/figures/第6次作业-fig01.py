# -*- coding: utf-8 -*-
"""第6次作业-fig01.py —— 生成 figures/第6次作业-fig01.pdf

实 phi^4 理论的四点树图与 s/t/u 三个一圈道（对称因子 S=1 与 S=2）。
依赖 NumPy、Matplotlib；直接运行生成同名矢量 PDF。
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import importlib.util
PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.tex').exists())
_spec = importlib.util.spec_from_file_location('coursematerial_figure_preamble', PROJECT / 'preamble.py')
STYLE = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(STYLE)
STYLE.apply_style()
from matplotlib.patches import Circle, PathPatch, Polygon
from matplotlib.path import Path as MP

OUT=Path(__file__).resolve().parent
INK='#202124'
LW=1.58

def vertex(ax,p,r=.047):
    ax.add_patch(Circle(p,r,fc=INK,ec=INK,zorder=7))

def external(ax,p):
    ax.add_patch(Circle(p,.039,fc='white',ec=INK,lw=.98,zorder=7))

def straight(ax,a,b,arrow=False):
    a=np.array(a,float);b=np.array(b,float)
    ax.plot([a[0],b[0]],[a[1],b[1]],color=INK,lw=LW,solid_capstyle='round',zorder=2)
    if arrow:
        direction=(b-a)/np.linalg.norm(b-a)
        normal=np.array([-direction[1],direction[0]])
        center=(a+b)/2
        size=.18
        nose=center+(2./3.)*size*direction
        base=center-(1./3.)*size*direction
        tri=np.array([nose,base+.065*normal,base-.065*normal])
        ax.add_patch(Polygon(tri,closed=True,facecolor=INK,edgecolor=INK,lw=.2,zorder=5))

def curved(ax,a,b,h):
    a=np.array(a,float);b=np.array(b,float)
    c=(a+b)/2+np.array([-(b-a)[1],(b-a)[0]])*h
    ax.add_patch(PathPatch(MP([a,c,b],[MP.MOVETO,MP.CURVE3,MP.CURVE3]),
                           fc='none',ec=INK,lw=LW,zorder=2))

def wavy(ax,a,b,n=9,amp=.052):
    a=np.array(a,float);b=np.array(b,float)
    u=(b-a)/np.linalg.norm(b-a)
    v=np.array([-u[1],u[0]])
    ts=np.linspace(0,1,n*24+1)
    pts=a[None,:]+ts[:,None]*(b-a)[None,:]+amp*np.sin(2*np.pi*n*ts)[:,None]*v[None,:]
    ax.plot(pts[:,0],pts[:,1],lw=1.32,color=INK,solid_capstyle='round',zorder=2)

def label(ax,p,t,ha='center',va='center',fs=16):
    ax.text(*p,t,fontsize=fs,ha=ha,va=va,zorder=9)

def init_ax(ax,xlim=(-2.5,2.5),ylim=(-1.5,1.5)):
    ax.set(xlim=xlim,ylim=ylim)
    ax.set_aspect('equal',adjustable='box')
    ax.axis('off')


def main():
    # Tree and three one-loop channels for real phi^4.
    fig,axes=plt.subplots(2,2,figsize=(8.8,6.6))
    for ax,channel in zip(axes.flat,('tree','s','t','u')):
        init_ax(ax,(-2.62,2.62),(-1.45,1.45))
        left=[(-2.04,.78),(-2.04,-.78)]
        right=[(2.04,.78),(2.04,-.78)]
        if channel=='tree':
            for p in left+right:straight(ax,(0,0),p)
            vertex(ax,(0,0))
            syms=('k_1','k_2','k_3','k_4')
        else:
            va=(-.67,0);vb=(.67,0)
            for p in left:straight(ax,va,p)
            for p in right:straight(ax,vb,p)
            curved(ax,va,vb,+.31);curved(ax,va,vb,-.31)
            vertex(ax,va);vertex(ax,vb)
            syms={'s':('k_1','k_2','k_3','k_4'),
                  't':('k_1','k_3','k_2','k_4'),
                  'u':('k_1','k_4','k_2','k_3')}[channel]
        for i,(p,sym) in enumerate(zip(left+right,syms)):
            external(ax,p)
            dx=(-.17 if p[0]<0 else .17)
            dy=(.29 if p[1]>0 else -.29)
            label(ax,(p[0]+dx,p[1]+dy),rf'${sym}$')
        text='Tree, $S=1$' if channel=='tree' else rf'${channel}$ channel, $S=2$'
        ax.set_title(text,pad=12)
    fig.subplots_adjust(left=.02,right=.98,top=.94,bottom=.03,wspace=.20,hspace=.30)
    STYLE.save_figure(fig,OUT/'第6次作业-fig01.pdf',close=False)
    plt.close(fig)

if __name__ == '__main__':
    main()
