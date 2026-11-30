#!/usr/bin/env python3
"""Quasi-2D ideal Bose trap: exact axial sums, Tc, and condensate fraction.

Python 3.10+, NumPy, SciPy, mpmath, Matplotlib.  Input frequencies are Hz; the
program converts to angular frequencies explicitly.  The planar modes are a
continuum, while every axial oscillator branch is retained.  Default parameters
are those of the exam.  Writes vector PDF and a CSV of reduced temperature and
fractions.  Stdout reports root convergence and independent axial-mode checks.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
import mpmath as mp
from scipy.optimize import brentq
from scipy.special import zeta
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').is_file())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure,COLORS
import matplotlib.pyplot as plt
KB=1.380649e-23
HBAR=1.054571817e-34


def bose_sum(order,u,terms=200):
    """sum_j 1/[j**order*(1-exp(-j/u))], with analytic zeta tail."""
    if u<=0:raise ValueError('u must be positive')
    j=np.arange(1,terms+1,dtype=float)
    e=np.exp(-j/u)
    return float(zeta(order)+np.sum(e/(j**order*(-np.expm1(-j/u)))))


def reduced_number(u,terms=200):
    return u*u*bose_sum(2,u,terms)


def reduced_energy(u,terms=200):
    j=np.arange(1,terms+1,dtype=float)
    e=np.exp(-j/u)
    axial=np.sum(e/(j*j*(-np.expm1(-j/u))**2))
    return 2*u**3*bose_sum(3,u,terms)+u*u*axial


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--particles',type=float,default=1e5)
    p.add_argument('--f-perp',type=float,default=20)
    p.add_argument('--f-z',type=float,default=5000)
    a=p.parse_args()
    if min(a.particles,a.f_perp,a.f_z)<=0:p.error('all model inputs must be positive')
    wp=2*np.pi*a.f_perp;wz=2*np.pi*a.f_z
    target=a.particles*(wp/wz)**2
    lo=1e-6;hi=max(2,(target/float(zeta(3)))**(1/3)*2)
    while reduced_number(hi, max(200,int(50*hi)))<target:hi*=2
    terms=max(200,int(50*hi))
    uc=brentq(lambda u:reduced_number(u,terms)-target,lo,hi,xtol=1e-13)
    uc2=brentq(lambda u:reduced_number(u,2*terms)-target,lo,hi,xtol=1e-13)
    assert abs(uc2-uc)<1e-11
    mp.mp.dps=35
    # Sum over the axial quantum number instead of over Bose cycles j.
    axial=float(mp.zeta(2)+sum(mp.polylog(2,mp.exp(-mp.mpf(j)/uc)) for j in range(1,100)))
    direct=bose_sum(2,uc,terms)
    assert abs(axial-direct)<1e-11
    b=1/uc;step=1e-5
    def logxi(beta):
        u=1/beta
        return u*u*bose_sum(3,u,terms)
    fd=-(logxi(b-2*step)-8*logxi(b-step)+8*logxi(b+step)-logxi(b+2*step))/(12*step)
    energy=reduced_energy(uc,terms)
    assert abs(fd-energy)<1e-8
    ts=np.linspace(0,1,401)
    exact=np.ones_like(ts)
    exact[1:]=[1-reduced_number(uc*t,terms)/target for t in ts[1:]]
    assert np.all(exact>=-1e-12) and np.all(np.diff(exact)<=0)
    tc=uc*HBAR*wz/KB
    apply_style()
    fig,ax=plt.subplots(figsize=(7.2,4.8),layout='constrained')
    ax.plot(ts,exact,label='Discrete axial modes',color=COLORS[0],lw=2)
    ax.plot(ts,1-ts**2,'--',label=r'2D law: $1-t^2$',color=COLORS[1])
    ax.plot(ts,1-ts**3,':',label=r'3D law: $1-t^3$',color=COLORS[2],lw=2)
    ax.set(xlim=(0,1),ylim=(0,1.03),xlabel=r'$t=T/T_c$',ylabel=r'$N_0/N$')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=1)
    ax.grid(alpha=.13)
    save_figure(fig,Path(__file__).with_suffix('.pdf'))
    np.savetxt(Path(__file__).with_suffix('.csv'),np.column_stack([ts,exact,1-ts**2,1-ts**3]),delimiter=',',header='t,full_axial_modes,pure_2D,pure_3D',comments='')
    print(json.dumps({'particles':a.particles,'f_perp_Hz':a.f_perp,'f_z_Hz':a.f_z,'u_critical':uc,'T_critical_K':tc,'delta_critical':1/uc,'cycle_vs_axial_sum_error':abs(axial-direct),'root_grid_doubling_error':abs(uc2-uc),'energy_vs_log_partition_derivative_error':abs(fd-energy),'root_residual':abs(reduced_number(uc,terms)-target),'terms':terms},indent=2))


if __name__=='__main__':main()
