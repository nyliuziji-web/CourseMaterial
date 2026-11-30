# -*- coding: utf-8 -*-
"""第5次作业-fig01.py —— 生成 figures/第5次作业-fig01.pdf

s 道与 u 道的 Compton 树图（电子线带费米子流箭头，波浪线为外部光子）。
依赖 NumPy、Matplotlib；直接运行生成同名 PDF。
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import importlib.util
ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.tex').exists())
spec = importlib.util.spec_from_file_location('coursematerial_figure_preamble', ROOT / 'preamble.py')
style = importlib.util.module_from_spec(spec); spec.loader.exec_module(style)
style.apply_style()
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
    # Two Compton tree diagrams, arrow in the middle of each fermion segment.
    fig,axes=plt.subplots(1,2,figsize=(9.0,4.0))
    for ax,channel in zip(axes,('s','u')):
        init_ax(ax,(-2.58,2.58),(-1.30,1.85))
        p0=(-2.16,0);p1=(2.16,0);a=(-.81,0);b=(.81,0)
        for p,q in ((p0,a),(a,b),(b,p1)):
            straight(ax,p,q,True)
        photon_left=(-1.60,1.18)
        photon_right=(1.60,1.18)
        wavy(ax,photon_left,a)
        wavy(ax,b,photon_right)
        for p in (a,b):vertex(ax,p)
        # The electron arrows run from p to p'; photons have wavy lines and NO arrows.
        if channel=='s':
            label(ax,(-1.65,1.52),r'$k$')
            label(ax,(1.65,1.52),r'$k^\prime$')
            label(ax,(0,-.38),r'$p+k$',fs=16)
        else:
            label(ax,(-1.65,1.52),r'$k^\prime$')
            label(ax,(1.65,1.52),r'$k$')
            label(ax,(0,-.38),r'$p-k^\prime$',fs=16)
        label(ax,(-2.26,-.32),r'$p$')
        label(ax,(2.26,-.32),r'$p^\prime$')
        ax.set_title(rf'${channel}$ channel',pad=12)
    fig.subplots_adjust(left=.01,right=.99,bottom=.05,top=.87,wspace=.18)
    style.save_figure(fig, OUT/'第5次作业-fig01.pdf')


if __name__ == '__main__':
    main()
