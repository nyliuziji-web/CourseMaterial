#!/usr/bin/env python3
"""Reduced van der Waals isotherms/spinodal, with independent derivative checks.

Run with Python 3.10+, NumPy, SciPy, Matplotlib.  --tau selects the subcritical
isotherm; the default 0.76 is the value printed in 第7次作业.  Writes a same-stem
vector PDF and CSV; stdout gives residuals.  All variables plotted are explicitly
reduced: x=v/b, y=p*b**2/a, tau=T/Tc.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.optimize import brentq

ROOT = next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt


def pressure(x, tau):
    return 8*tau/(27*(x-1))-1/x**2


def derivative(x, tau):
    return -8*tau/(27*(x-1)**2)+2/x**3


def spinodal_temperature(x):
    return 27*(x-1)**2/(4*x**3)


def spinodal_pressure(x):
    return (x-2)/x**3


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tau',type=float,default=0.76)
    args=parser.parse_args()
    if not 0 < args.tau < 1:
        parser.error('tau must lie strictly between zero and one')
    upper=10.0
    while spinodal_temperature(upper)>args.tau:
        upper*=2
    xj=brentq(lambda x:spinodal_temperature(x)-args.tau,1+1e-10,3,xtol=1e-13)
    xn=brentq(lambda x:spinodal_temperature(x)-args.tau,3,upper,xtol=1e-13)
    assert xj<3<xn
    test_x=np.linspace(1.5,max(9,xn+1),50)
    step=1e-5
    fd=(pressure(test_x-2*step,args.tau)-8*pressure(test_x-step,args.tau)+8*pressure(test_x+step,args.tau)-pressure(test_x+2*step,args.tau))/(12*step)
    residual=float(np.max(abs(fd-derivative(test_x,args.tau))))
    assert residual<1e-9
    assert abs(derivative(xj,args.tau))+abs(derivative(xn,args.tau))<1e-12
    assert abs(pressure(3,1)-1/27)<1e-15 and abs(derivative(3,1))<1e-15
    xmax=max(9,xn+2)
    xs=np.linspace(1.24,xmax,1600)
    apply_style()
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.51,5.2),layout='constrained')
    for tau,color in zip([args.tau,1.0,1.16],COLORS):
        ax.plot(xs,pressure(xs,tau),color=color,label=rf'$T/T_c={tau:g}$')
    ax.plot(xs,spinodal_pressure(xs),'--',color=COLORS[3],label='Spinodal')
    ax.scatter([xj,xn,3],[spinodal_pressure(xj),spinodal_pressure(xn),1/27],color='0.2',s=19,zorder=5)
    ax.annotate('$J$',(xj,spinodal_pressure(xj)),xytext=(2.65,-.052),ha='center',arrowprops={'arrowstyle':'-','color':'.4','lw':.7})
    ax.annotate('$N$',(xn,spinodal_pressure(xn)),xytext=(7.0,-.026),ha='center',arrowprops={'arrowstyle':'-','color':'.4','lw':.7})
    ax.annotate('$C$',(3,1/27),xytext=(3.8,.017),ha='center',arrowprops={'arrowstyle':'-','lw':0.7,'color':'0.4'})
    ax.axhline(0,color='0.65',lw=.7)
    ax.set(xlim=(1.24,xmax),ylim=(-.058,.15),xlabel=r'$x=v/b$',ylabel=r'$y=pb^2/a$')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=2)
    ax.grid(False)
    slopes=derivative(xs,args.tau)
    bx.axhline(0,color='0.45',lw=.8)
    bx.axvspan(xj,xn,color=COLORS[1],alpha=.09)
    bx.plot(xs,slopes,color=COLORS[0])
    mask=(xs>=xj)&(xs<=xn)
    bx.plot(xs[mask],slopes[mask],color=COLORS[1],lw=2)
    for root,label,offset in [(xj,'$J$',(10,-20)),(xn,'$N$',(6,-18))]:
        bx.axvline(root,color='0.55',ls='--',lw=.85)
        bx.annotate(label,(root,0),xytext=offset,textcoords='offset points')
    for x,label in [((1.24+xj)/2,'I'),((xj+xn)/2,'II'),((xn+xmax)/2,'III')]:
        bx.text(x,.059,label,ha='center')
    bx.set(xlim=(1.24,xmax),ylim=(-.125,.105),xlabel=r'$x=v/b$',ylabel=r'$(\partial y/\partial x)_T$')
    bx.set_title(rf'$T/T_c={args.tau:g}$')
    bx.grid(False)
    save_figure(fig,Path(__file__).with_suffix('.pdf'))
    np.savetxt(Path(__file__).with_suffix('.csv'),np.column_stack([xs,pressure(xs,args.tau),pressure(xs,1),pressure(xs,1.16),spinodal_pressure(xs),slopes]),delimiter=',',header=f'x,p_tau_{args.tau:g},p_tau_1,p_tau_1p16,p_spinodal,dp_dx',comments='')
    print(json.dumps({'tau':args.tau,'x_J':xj,'x_N':xn,'finite_difference_error_max':residual,'spinodal_residual':float(abs(derivative(xj,args.tau))+abs(derivative(xn,args.tau)))},indent=2))


if __name__=='__main__':
    main()
