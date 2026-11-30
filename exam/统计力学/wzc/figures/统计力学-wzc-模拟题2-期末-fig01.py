#!/usr/bin/env python3
"""Three-state mean-field free energy. Run this file to recreate PDF and CSV.
Dependencies: NumPy, Matplotlib; all model values are defined below.
The axes use m and [f(m,T)-f(0,T)]/J, with k_B T_c/J=1/(4 ln 2).
"""
from pathlib import Path
import sys
import numpy as np
import matplotlib.pyplot as plt
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').exists())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure, COLORS
from wzc_models import potts_free

def main():
    apply_style();stem=Path(__file__).with_suffix('')
    m=np.linspace(0,1,801);ratios=(.98,1.,1.02);tc=1/(4*np.log(2))
    curves=np.column_stack([[potts_free(v,r*tc)-potts_free(0,r*tc) for v in m] for r in ratios])
    assert np.isfinite(curves).all()
    assert abs(potts_free(.5,tc)-potts_free(0,tc))<1e-13
    np.savetxt(stem.with_suffix('.csv'),np.column_stack([m,curves]),delimiter=',',header='m,delta_f_over_J_T_0p98Tc,delta_f_over_J_T_Tc,delta_f_over_J_T_1p02Tc',comments='')
    fig,axes=plt.subplots(1,2,figsize=(8.25,4.8),layout='constrained')
    for ax in axes:
        for j,r in enumerate(ratios):ax.plot(m,curves[:,j],label=fr'$T/T_c={r:g}$',linestyle=('-','--',':')[j])
        ax.axhline(0,color='.65',lw=.65,zorder=0);ax.set_xlabel('Order parameter $m$');ax.grid(alpha=.16)
    axes[0].set(xlim=(0,1),ylabel=r'$[f(m,T)-f(0,T)]/J$',title='Full parameter range')
    axes[1].set(xlim=(0,.6),ylim=(float(curves[m<=.6].min())-.0002,float(curves[m<=.6].max())+.0002),ylabel=r'$[f(m,T)-f(0,T)]/J$',title='Coexistence region')
    handles,names=axes[0].get_legend_handles_labels()
    fig.legend(handles,names,loc='upper center',bbox_to_anchor=(.5,1.22),ncol=3)
    axes[1].scatter([0,.5],[0,0],s=22,color=COLORS[1],zorder=5)
    axes[1].ticklabel_format(axis='y',style='plain')
    save_figure(fig,stem.with_suffix('.pdf'))
    print({'rows':len(m),'coexistence_temperature_kBT_over_J':tc,'coexistence_m':.5,'output':stem.with_suffix('.pdf').name})
if __name__=='__main__':main()
