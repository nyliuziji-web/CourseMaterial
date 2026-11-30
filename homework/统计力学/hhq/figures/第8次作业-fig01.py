#!/usr/bin/env python3
"""Ideal Bose heat capacities and global numerical peak comparison.

Python 3.10+, NumPy, SciPy, mpmath, Matplotlib.  Uses 35 decimal digits for Bose
functions and root finding; verifies the d=2.8 peak against independent real
quadrature, and the d -> 2 asymptotics against three decreasing dimension gaps.
Writes same-stem vector PDF and CSV.  Dimensionless t=T/Tc, c=Cv/(NkB*d/2).
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gamma
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').is_file())
sys.path.insert(0,str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt
mp.mp.dps=35


def bose(order,z):
    return mp.polylog(order,z)


def capacity(alpha,z):
    f=bose(alpha,z)
    return (alpha+1)*bose(alpha+1,z)/f-alpha*f/bose(alpha-1,z)


def stationary(alpha,z):
    f=bose(alpha,z); fm=bose(alpha-1,z)
    return 1+alpha*f*bose(alpha-2,z)/fm**2-(alpha+1)*bose(alpha+1,z)*fm/f**2


def curve(d,samples):
    a=mp.mpf(str(d))/2
    za=mp.zeta(a)
    low=np.linspace(0,1,samples)
    ylow=np.array([float((a+1)*mp.zeta(a+1)/za*mp.mpf(str(t))**a) for t in low])
    zs=np.unique(np.r_[np.geomspace(1e-4,.75,samples),np.linspace(.75,.985,samples),1-np.geomspace(1e-9,.015,samples)])
    values=[]
    for z in zs:
        zz=mp.mpf(str(z))
        t=float((za/bose(a,zz))**(1/a))
        values.append((t,float(capacity(a,zz)),z))
    values=np.asarray(values)
    return np.column_stack([low,ylow,np.ones_like(low)]),values[np.argsort(values[:,0])]


def checks():
    a=mp.mpf('1.4')
    zstar=mp.findroot(lambda z:stationary(a,z),(mp.mpf('.97'),mp.mpf('.99')))
    cstar=capacity(a,zstar)
    tstar=(mp.zeta(a)/bose(a,zstar))**(1/a)
    # Independent integral representation, valid because a-1>0.
    numerical=[]
    for order in [float(a-1),float(a),float(a+1)]:
        z=float(zstar)
        val,err=quad(lambda x:x**(order-1)*z*np.exp(-x)/(1-z*np.exp(-x)),0,np.inf,epsabs=1e-10,epsrel=1e-10,limit=300)
        numerical.append(val/gamma(order))
    fm,f,fp=numerical
    independent=float((a+1)*fp/f-a*f/fm)
    assert abs(independent-float(cstar))<2e-9
    assert abs(float(tstar)-1.2195498197)<2e-10
    # Scan a logarithmic grid for all changes of derivative sign, then compare
    # endpoint values. This numerical check is not an analytic monotonicity proof.
    grid=np.unique(np.r_[np.geomspace(1e-5,.5,40),np.linspace(.5,.98,40),1-np.geomspace(1e-9,.02,40)])
    grid.sort()
    extrema={}
    for aa in [mp.mpf('1.4'),mp.mpf('1.5')]:
        signs=[float(stationary(aa,mp.mpf(str(z)))) for z in grid]
        roots=[]
        for lo,hi,fl,fh in zip(grid[:-1],grid[1:],signs[:-1],signs[1:]):
            if fl*fh<0:
                roots.append(brentq(lambda z:float(stationary(aa,mp.mpf(str(z)))),lo,hi,xtol=1e-13))
        extrema[str(2*aa)]={'interior_roots':roots,'critical_ratio':float((aa+1)*mp.zeta(aa+1)/mp.zeta(aa))}
    assert len(extrema['2.8']['interior_roots'])==1
    assert len(extrema['3.0']['interior_roots'])==0
    asymptotics=[]
    for delta in [mp.mpf('.01'),mp.mpf('.005'),mp.mpf('.002')]:
        aa=1+delta
        zz=mp.findroot(lambda z:stationary(aa,z),(4*delta,5*delta))
        cc=capacity(aa,zz)
        asymptotics.append({'delta':float(delta),'z_peak':float(zz),'z_over_delta':float(zz/delta),'excess_over_delta_squared':float((cc-1)/delta**2)})
    assert abs(asymptotics[-1]['z_over_delta']-4.5)<.05
    assert abs(asymptotics[-1]['excess_over_delta_squared']-.5625)<.01
    return {'z_peak_d2p8':float(zstar),'t_peak_d2p8':float(tstar),'c_peak_d2p8':float(cstar),'quadrature_capacity_error':abs(independent-float(cstar)),'stationary_scan':extrema,'near_two_dimensions':asymptotics}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--samples',type=int,default=100)
    args=parser.parse_args()
    if args.samples<30:parser.error('samples must be at least 30')
    results=checks()
    apply_style()
    fig,ax=plt.subplots(figsize=(7.5,4.9),layout='constrained')
    rows=[]
    for d,color in zip([3.0,2.8],COLORS):
        below,above=curve(d,args.samples)
        ax.plot(below[:,0],below[:,1],color=color,label=rf'$d={d:g}$')
        visible=above[(above[:,0]>=1)&(above[:,0]<=6)]
        ax.plot(np.r_[1,visible[:,0]],np.r_[below[-1,1],visible[:,1]],color=color)
        rows.extend([[d,0,*r] for r in below]);rows.extend([[d,1,*r] for r in above])
    ax.scatter([results['t_peak_d2p8']],[results['c_peak_d2p8']],color=COLORS[1],zorder=5)
    ax.annotate('Peak',xy=(results['t_peak_d2p8'],results['c_peak_d2p8']),xytext=(2.05,.86),arrowprops={'arrowstyle':'->','lw':.8,'color':COLORS[1]},color=COLORS[1])
    ax.axvline(1,color='0.6',ls='--',lw=.8)
    ax.axhline(1,color='0.6',ls=':',lw=.8)
    ax.set(xlim=(0,6),ylim=(0,1.45),xlabel=r'$t=T/T_c$',ylabel=r'$c=C_V/(N k_{\mathrm{B}}d/2)$')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=2)
    save_figure(fig,Path(__file__).with_suffix('.pdf'))
    np.savetxt(Path(__file__).with_suffix('.csv'),rows,delimiter=',',header='d,normal_phase,t,c,z',comments='')
    print(json.dumps(results,indent=2))


if __name__=='__main__':
    main()
