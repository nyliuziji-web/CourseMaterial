"""Curie-law magnetic cooling at fixed entropy.

Run with Python 3.10+, NumPy, SciPy and Matplotlib. The physical model is
C_M=a*T**3, M=C*H/T. The dimensionless field/temperature are h=H/H_B,
t=T/T_0; r=3*mu0*C*H_B**2/(2*a*T_0**5), 0<r<1. The isentrope obeys
 t**3-r*h**2/t**2=1-r. Output: matching PDF and CSV beside this source.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
ROOT = next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').is_file())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure, COLORS
import matplotlib.pyplot as plt


def compute(r=0.5, samples=401):
    if not 0 < r < 1:
        raise ValueError('r must be strictly between 0 and 1')
    h=np.linspace(0,1,samples)
    t1=(1-r)**(1/3)
    def residual(t,h): return t**3-r*h*h/t**2-(1-r)
    t=np.array([brentq(residual,.5*t1,1.1,args=(v,),xtol=5e-15) for v in h])
    def rhs(h,y):
        t=y[0]
        return [2*r*h/t**2/(3*t*t+2*r*h*h/t**3)]
    ode=solve_ivp(rhs,(0,1),[t1],t_eval=h,method="DOP853",rtol=1e-12,atol=1e-14)
    metrics={'entropy_residual_max':float(np.max(np.abs(residual(t,h)))),
             'ode_vs_root_max':float(np.max(np.abs(ode.y[0]-t))),
             'initial_ratio':float(t1),'final_ratio':float(t[-1]),'r':r}
    assert metrics['entropy_residual_max']<2e-13
    assert metrics['ode_vs_root_max']<2e-10
    assert np.all(np.diff(t)>=0)
    return h,t,metrics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--r',type=float,default=.5)
    args=parser.parse_args()
    h,t,metrics=compute(args.r)
    path=Path(__file__).with_suffix('')
    np.savetxt(path.with_suffix('.csv'),np.column_stack((h,t)),delimiter=',',
               header=f'h=H/H_B,t=T/T_0; r={args.r}',comments='# ')
    apply_style()
    fig,ax=plt.subplots(figsize=(6.8,4.9),layout='constrained')
    ax.plot(h,np.ones_like(h),label='Isothermal magnetization')
    ax.plot(h,t,label='Isentropic demagnetization')
    ax.annotate('',xy=(.62,1),xytext=(.43,1),arrowprops={'arrowstyle':'->','color':COLORS[0],'lw':1.5})
    i=220
    ax.annotate('',xy=(h[i-35],t[i-35]),xytext=(h[i+15],t[i+15]),arrowprops={'arrowstyle':'->','color':COLORS[1],'lw':1.5})
    for xy,name,offset in [((0,1),'A',(8,11)),((1,1),'B',(-19,11)),((0,t[0]),'C',(8,11))]:
        ax.plot(*xy,'o',color='black',ms=3)
        ax.annotate(name,xy,xytext=offset,textcoords='offset points')
    ax.set(xlabel=r'Field ratio $h$',ylabel=r'Temperature ratio $t=T/T_0$',xlim=(-.03,1.04),ylim=(max(0,t[0]-.06),1.09))
    ax.grid(alpha=.16)
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.05),ncol=1)
    save_figure(fig,path.with_suffix('.pdf'))
    print(json.dumps(metrics,indent=2))

if __name__=='__main__':main()
