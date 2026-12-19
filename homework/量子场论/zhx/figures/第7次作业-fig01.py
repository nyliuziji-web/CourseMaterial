#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""General two-field potential: six representative vacuum patterns.

Normalized theory: V=(nu1*x*x+nu2*y*y)/2+(x**4+y**4+2*k*x*x*y*y)/4.
k = 3*lambda12/sqrt(lambda1*lambda2), lambda1,lambda2>0.
Fields are x=X1/M_* and y=X2/M_*, parameters n_i=nu_i/M_*^2, potential V/M_*^4.
Requires NumPy, SciPy (validation), Matplotlib; run this file to regenerate the vector PDF.
Companion scripts reuse the potential function; styles come from the root preamble.py.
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

ROOT = Path(__file__).resolve().parent
LIM = 2.1
TICK_SIZE = STYLE.TICK_SIZE * .5
LABEL_SIZE = STYLE.FONT_SIZE * .53
TITLE_SIZE = STYLE.FONT_SIZE * .475

def configure():
    STYLE.apply_style()

def potential(x, y, n1, n2, k):
    return .5*(n1*x*x+n2*y*y)+.25*(x**4+y**4+2*k*x*x*y*y)

def other_potential(x,y,mu1,mu2,lam1,lam2,lam12):
    return .5*(mu1*x*x+mu2*y*y)+(lam1*x**4+lam2*y**4+6*lam12*x*x*y*y)/24

def sym_pair_x(a):
    return [(-a,0),(a,0)]

def sym_pair_y(b):
    return [(0,-b),(0,b)]

def mixed(n1,n2,k):
    u=(k*n2-n1)/(1-k*k); v=(k*n1-n2)/(1-k*k)
    assert u>0 and v>0
    return [(sx*np.sqrt(u),sy*np.sqrt(v)) for sx in (-1,1) for sy in (-1,1)]

def assert_stationary(points,n1,n2,k):
    for x,y in points:
        assert abs(x*(n1+x*x+k*y*y))<1e-9
        assert abs(y*(n2+k*x*x+y*y))<1e-9

def draw_potential(ax, func, minima=(), metastable=(), curves=(), lim=LIM,
                   colorbar=False, ylab=False, xlab=False):
    ticks = [-2,0,2] if lim>=2 else [-1,0,1]
    xs=np.linspace(-lim,lim,481)
    xx,yy=np.meshgrid(xs,xs)
    zz=func(xx,yy)
    zlo=np.nanmin(zz); zhi=np.nanquantile(zz,.97)
    zz0=np.clip((zz-zlo)/max(zhi-zlo,1e-12),0,1)
    ax.contourf(xx,yy,zz0,levels=np.linspace(0,1,25),cmap='viridis')
    ax.set_aspect('equal')
    ax.contour(xx,yy,zz0,levels=[.10,.22,.38,.56,.75,.91],
               colors='white',alpha=.53,linewidths=.62)
    ax.axhline(0,lw=.6,c='white',alpha=.48)
    ax.axvline(0,lw=.6,c='white',alpha=.48)
    for curve in curves:
        cx,cy=curve
        ax.plot(cx,cy,c=STYLE.COLORS[4],lw=2.05,ls=(0,(4,2)),zorder=5)
    if minima:
        ax.scatter(*np.asarray(minima).T,s=44,facecolors='white',
                   edgecolors=STYLE.COLORS[5],linewidths=1.15,zorder=7)
    if metastable:
        ax.scatter(*np.asarray(metastable).T,s=47,facecolors=STYLE.COLORS[4],
                   edgecolors=STYLE.COLORS[5],linewidths=1.1,zorder=7)
    ax.set_xlim(-lim,lim);ax.set_ylim(-lim,lim)
    ax.set_xticks(ticks);ax.set_yticks(ticks)
    ax.tick_params(length=4,pad=5)
    if xlab:ax.set_xlabel(r'$X_1/M_*$',labelpad=7)
    if ylab:ax.set_ylabel(r'$X_2/M_*$',labelpad=8)

def make():
    configure()
    cases=[
        ('(a) Symmetric', 1.,1.,.3,[(0,0)],[]),
        ('(b) One condensate',-1.,.6,.3,sym_pair_x(1),[]),
        ('(c) Mixed',-1.,-1.,.2,mixed(-1,-1,.2),[]),
        ('(d) Induced',-1.,.2,-.5,mixed(-1,.2,-.5),[]),
        ('(e) Degenerate wells',-1.,-1.,2.,sym_pair_x(1)+sym_pair_y(1),[]),
        ('(f) Metastability',-1.4,-1.,2.,sym_pair_x(np.sqrt(1.4)),sym_pair_y(1))
    ]
    fig,axs=plt.subplots(1,6,figsize=(7.05,1.7))
    fig.subplots_adjust(left=.06,right=.995,top=.82,bottom=.19,wspace=.14)
    for j,(ax,(name,n1,n2,k,mins,meta)) in enumerate(zip(axs.flat,cases)):
        assert_stationary(mins+meta,n1,n2,k)
        if meta:
            assert min(potential(px,py,n1,n2,k) for px,py in mins)<min(potential(px,py,n1,n2,k) for px,py in meta)
        draw_potential(ax,lambda x,y:potential(x,y,n1,n2,k),minima=mins,
                       metastable=meta,xlab=True,ylab=(j==0))
        ax.tick_params(length=2.5,pad=2,labelsize=TICK_SIZE)
        ax.xaxis.label.set_size(LABEL_SIZE); ax.yaxis.label.set_size(LABEL_SIZE)
        ax.xaxis.labelpad=2; ax.yaxis.labelpad=3
        ax.set_title(name+'\n'+rf'$(\widehat\nu_1,\widehat\nu_2)=({n1:g},{n2:g})$'+'\n'+rf'$\kappa={k:g}$',pad=3,fontsize=TITLE_SIZE)
    out=ROOT/'第7次作业-fig01.pdf'
    STYLE.save_figure(fig,out,close=False)
    plt.close(fig)
    print('Saved',out)

if __name__=='__main__': make()
