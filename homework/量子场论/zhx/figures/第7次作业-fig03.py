#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Degenerate quartics, continuous vacua and marginal axial stability.
Panels a--d use phi_i/M_*; panels e--i use X_i/M_*.
Mass parameters are mu_i/M_*^2 and nu_i/M_*^2. Potential is V/M_*^4.
Requires NumPy and Matplotlib; run this file to regenerate the vector PDF.
Dashed curves are continuous minima; panel d shows metastable branches.
"""
from pathlib import Path
import runpy
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
S=runpy.run_path(str(Path(__file__).with_name('第7次作业-fig01.py')))
S['configure']()
V=S['potential']; W=S['other_potential']; draw=S['draw_potential']
STYLE=S['STYLE']
ROOT=Path(__file__).resolve().parent
TICK_SIZE=STYLE.TICK_SIZE*.5
LABEL_SIZE=STYLE.FONT_SIZE*.53
TITLE_SIZE=STYLE.FONT_SIZE*.465

def curve_const_y(yy,lim=2):
    xs=np.linspace(-lim,lim,801)
    return xs, xs*0+yy

def curve_const_x(xx,lim=2):
    ys=np.linspace(-lim,lim,801)
    return ys*0+xx,ys

def render():
    t=np.linspace(-2.1,2.1,901)
    tt=np.linspace(0,2*np.pi,901)
    s=np.linspace(-2.1,2.1,901)
    hyp=np.sqrt(1+s*s)
    # Key: (title, equation label, evaluator, discrete minima, metastable minima, vacuum curves)
    z=lambda x,y:0*x+0*y
    cases=[
      ('(a) Flat axes',r'$\lambda_1=\lambda_2=\hat\mu_1=\hat\mu_2=0$',
       lambda x,y:W(x,y,0,0,0,0,1),[],[],[(t,0*t),(0*t,t)]),
      ('(b) Flat axis',r'$\lambda_1=\hat\mu_1=0,\ \hat\mu_2>0$',
       lambda x,y:W(x,y,0,.6,0,1,.4),[],[],[(t,0*t)]),
      ('(c) Parallel vacua',r'$\lambda_2=\hat\mu_2=\lambda_{12}=0$',
       lambda x,y:W(x,y,-.6,0,1,0,0),[],[],[curve_const_x(np.sqrt(3.6),2.1),curve_const_x(-np.sqrt(3.6),2.1)]),
      ('(d) Metastable axis',r'$\lambda_1=\hat\mu_1=0,\ \hat\mu_2<0$',
       lambda x,y:W(x,y,0,-.4,0,1,.55),[(0,np.sqrt(2.4)),(0,-np.sqrt(2.4))],[],
       [(np.linspace(-2.1,-np.sqrt(.8/.55)-.012,200),np.zeros(200)),
        (np.linspace(np.sqrt(.8/.55)+.012,2.1,200),np.zeros(200))]),
      ('(e) Crossing valleys',r'$\kappa=-1,\ \hat\nu_1=\hat\nu_2=0$',
       lambda x,y:V(x,y,0,0,-1),[],[],[(t,t),(t,-t)]),
      ('(f) Hyperbolic valleys',r'$\kappa=-1$'+'\n'+r'$(\hat\nu_1,\hat\nu_2)=(-1,1)$',
       lambda x,y:V(x,y,-1,1,-1),[],[],[(hyp,s),(-hyp,s)]),
      ('(g) Vacuum circle',r'$\kappa=1,\ \hat\nu_1=\hat\nu_2=-1$',
       lambda x,y:V(x,y,-1,-1,1),[],[],[(np.cos(tt),np.sin(tt))]),
      ('(h) Quartic stability',r'$\kappa=0.5$'+'\n'+r'$(\hat\nu_1,\hat\nu_2)=(-1,-0.5)$',
       lambda x,y:V(x,y,-1,-.5,.5),[(-1,0),(1,0)],[],[]),
      ('(i) Quartic instability',r'$\kappa=2$'+'\n'+r'$(\hat\nu_1,\hat\nu_2)=(-1,-2)$',
       lambda x,y:V(x,y,-1,-2,2),[(0,-np.sqrt(2)),(0,np.sqrt(2))],[],[]),
    ]
    fig,axes=plt.subplots(2,5,figsize=(8.0,3.45))
    fig.subplots_adjust(left=.05,right=.995,top=.83,bottom=.10,wspace=.24,hspace=.84)
    for i,(ax,case) in enumerate(zip(axes.flat,cases)):
        name,params,fun,mins,meta,curves=case
        draw(ax,fun,minima=mins,metastable=meta,curves=curves,
             xlab=False,ylab=False)
        # a--d use original fields; e--i use rescaled fields.
        ax.set_xlabel(r'$\phi_1/M_*$' if i<4 else r'$X_1/M_*$',
                      labelpad=2,fontsize=LABEL_SIZE)
        if i in (0,5):
            ax.set_ylabel(r'$\phi_2/M_*$' if i==0 else r'$X_2/M_*$',
                          labelpad=3,fontsize=LABEL_SIZE)
        if i==8:
            # The two axial stationary points (+/-1,0) are saddles (Hessian semidefinite).
            ax.scatter([-1,1],[0,0],marker='x',s=28,lw=1.3,c=STYLE.COLORS[4],zorder=9)
        ax.set_title(name+'\n'+params,pad=3,fontsize=TITLE_SIZE)
        ax.tick_params(length=3,pad=2,labelsize=TICK_SIZE)
        if i%5: ax.tick_params(labelleft=False)
    axes.flat[-1].axis('off')
    out=ROOT/'第7次作业-fig03.pdf'
    S['STYLE'].save_figure(fig,out,close=False)
    plt.close(fig)
    print('Saved',out)

if __name__=='__main__':render()
