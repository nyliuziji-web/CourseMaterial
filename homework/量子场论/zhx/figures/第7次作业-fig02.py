#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Analytical vacuum phase diagrams in the (nu1,nu2) plane.
Axes are nu_i/M_*^2. Requires NumPy and Matplotlib; run this file to regenerate the PDF.
Blue O: symmetric; teal A, green B: axis vacua; violet C: mixed vacuum.
Dotted overlay in strong repulsion marks two stable axial branches.
"""
from pathlib import Path
import runpy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap,BoundaryNorm

S=runpy.run_path(str(Path(__file__).with_name('第7次作业-fig01.py')))
S['configure']()
ROOT=Path(__file__).resolve().parent

# 0=O,1=A,2=B,3=C; tie lines are painted separately.
def phases(n1,n2,k):
    p=np.zeros(n1.shape,dtype=int)
    if k<1:
        p[(n1<0)&(n2>=k*n1)]=1
        p[(n2<0)&(n1>=k*n2)]=2
        p[(n1<k*n2)&(n2<k*n1)]=3
    else:
        p[(n1<0)&(n1<n2)]=1
        p[(n2<0)&(n2<n1)]=2
        # exact coexistence line is superposed, not a 2D phase
    return p

def line(ax,xx,yy,style='-',lw=1.4,c='#233748'):
    ax.plot(xx,yy,ls=style,lw=lw,c=c,zorder=6)

def render():
    rng=2.0
    x=np.linspace(-rng,rng,701)
    n1,n2=np.meshgrid(x,x)
    fig,axes=plt.subplots(2,2,figsize=(8.4,8.7),sharex=True,sharey=True)
    fig.subplots_adjust(left=.11,right=.985,top=.935,bottom=.105,wspace=.28,hspace=.31)
    cmap=ListedColormap(['#cad9e5','#73bdb6','#d4c28b','#b1a4db'])
    norm=BoundaryNorm(np.arange(-.5,4.5,1),4)
    for i,(ax,k) in enumerate(zip(axes.flat,[-.5,.5,1,2])):
        p=phases(n1,n2,k)
        ax.imshow(p,origin='lower',extent=(-rng,rng,-rng,rng),aspect='equal',
                  cmap=cmap,norm=norm,interpolation='nearest',zorder=0)
        ax.axhline(0,c='#4b5360',lw=.7,alpha=.7,zorder=3)
        ax.axvline(0,c='#4b5360',lw=.7,alpha=.7,zorder=3)
        if k<1:
            a=np.linspace(-rng,0,150)
            # A/C or B/C boundary rays: nu2=k*nu1 and nu1=k*nu2
            line(ax,a,k*a)
            line(ax,k*a,a)
            ax.text(-1.12,-1.08,'C',ha='center',va='center',fontsize=17,weight='bold',color='#302749')
        elif k==1:
            a=np.linspace(-rng,0,150)
            line(ax,a,a,style='--',lw=2,c='#fffdf4')
            ax.annotate('Vacuum circle', xy=(-1.35,-1.35), xytext=(1.0,-1.75),
                        ha='center', va='center', fontsize=15, color='#193f4c',
                        arrowprops=dict(arrowstyle='-', color='#193f4c', lw=.9))
        else:
            a=np.linspace(-rng,0,150)
            # Both local axial wells survive for k*n1<n2<n1/k, n1<0.
            stable2=(n1<0)&(n2<0)&(n2>k*n1)&(n1>k*n2)
            ax.contourf(n1,n2,stable2.astype(int),levels=[.5,1.5],
                        colors='none',hatches=['....'],alpha=0,zorder=2)
            line(ax,a,k*a,style=':',lw=1.4)
            line(ax,k*a,a,style=':',lw=1.4)
            line(ax,a,a,style='--',lw=2,c='#fffdf4')
        for name,px,py in [('O',1.1,1.1),('A',-1.18,1.05),('B',1.07,-1.18)]:
            ax.text(px,py,rf'$\mathbf{{{name}}}$',ha='center',va='center',fontsize=16,
                    color='#233744')
        ax.set_title(rf'$\kappa={k:g}$',pad=10)
        ax.set_xlim(-rng,rng);ax.set_ylim(-rng,rng)
        ax.set_xticks([-2,-1,0,1,2]);ax.set_yticks([-2,-1,0,1,2])
        ax.tick_params(length=4,pad=5)
        if i>=2:ax.set_xlabel(r'$\widehat\nu_1$',labelpad=8)
        if i%2==0:ax.set_ylabel(r'$\widehat\nu_2$',labelpad=8)
    out=ROOT/'第7次作业-fig02.pdf'
    S['STYLE'].save_figure(fig,out,close=False)
    plt.close(fig)
    print('Saved',out)

if __name__=='__main__':render()
