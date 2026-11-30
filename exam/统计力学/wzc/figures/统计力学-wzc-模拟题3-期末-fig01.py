#!/usr/bin/env python3
"""Stationary trapped-Brownian correlation and mean-square displacement.
Run this file to recreate PDF and CSV. Dependencies: NumPy, SciPy, Matplotlib.
The time axis is omega_0*t; damping parameters are gamma/omega_0.
Each curve is checked against an independent matrix exponential.
"""
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').exists())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure
from wzc_models import brownian_correlation

def main():
    apply_style();stem=Path(__file__).with_suffix('');time=np.linspace(0,12,721);gammas=(.25,1.,2.)
    curves=np.column_stack([brownian_correlation(time,g) for g in gammas])
    for j,g in enumerate(gammas):
        M=np.array([[0.,1.],[-1.,-2*g]])
        vals=np.array([expm(M*t)[0,0] for t in time[::30]])
        assert np.allclose(vals,curves[::30,j],atol=2e-13)
    np.savetxt(stem.with_suffix('.csv'),np.column_stack([time,curves,2*(1-curves)]),delimiter=',',header='omega0_t,C_under,C_critical,C_over,MSD_under,MSD_critical,MSD_over',comments='')
    fig,axes=plt.subplots(1,2,figsize=(8.235,4.9),layout='constrained')
    labels=(r'Underdamped: $\gamma/\omega_0=0.25$',r'Critical: $\gamma/\omega_0=1$',r'Overdamped: $\gamma/\omega_0=2$')
    for j,g in enumerate(gammas):
        axes[0].plot(time,curves[:,j],label=labels[j],linestyle=('-','--',':')[j])
        axes[1].plot(time,2*(1-curves[:,j]),linestyle=('-','--',':')[j])
    axes[0].set(ylabel=r'Correlation $C(t)/C(0)$',ylim=(-.55,1.04))
    axes[1].set(ylabel=r'$\langle\Delta x^2\rangle/C(0)$',ylim=(0,3.2))
    axes[0].axhline(0,color='.65',lw=.65);axes[1].axhline(2,color='.65',lw=.65)
    for ax in axes:ax.set_xlabel(r'Time $\omega_0t$');ax.set_xlim(0,12);ax.grid(alpha=.16)
    handles, names=axes[0].get_legend_handles_labels()
    fig.legend(handles,names,loc='upper center',bbox_to_anchor=(.5,1.24),ncol=1)
    save_figure(fig,stem.with_suffix('.pdf'))
    print({'rows':len(time),'damping_ratios':gammas,'matrix_exponential_check_points':len(time[::30])*3,'output':stem.with_suffix('.pdf').name})
if __name__=='__main__':main()
