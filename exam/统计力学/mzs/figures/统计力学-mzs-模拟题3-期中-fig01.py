"""Exact neutral-defect finite-size crossover (mock 3 midterm, Q4).

Run from any directory; requires NumPy, SciPy and Matplotlib.
For N=64 sites in each charged sublattice, b=epsilon/(k_B T), this writes
same-stem PDF and CSV. Curves use the exact binomial trace; dashed curves are
asymptotic formulas, explicitly labeled by their domains of validity.
"""
from pathlib import Path
import sys,json
import numpy as np
ROOT=Path(__file__).resolve().parents[4]
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure
from mzs_models import defect_moments
import matplotlib.pyplot as plt


def main():
    apply_style()
    N=64;beta=np.linspace(.05,9,520)
    moments=np.array([defect_moments(N,float(b)) for b in beta])
    means,variances=moments.T
    r=1/(1+np.exp(beta))
    saddle_mean=N*r
    pair_mean=N*N*np.exp(-2*beta)
    heat=4*beta*beta*variances/N
    saddle_heat=2*beta*beta*r*(1-r)
    assert np.all(np.isfinite(heat)) and np.all(heat>=0)
    stem=Path(__file__).with_suffix('')
    np.savetxt(stem.with_suffix('.csv'),np.column_stack((beta,means,variances,saddle_mean,pair_mean,heat,saddle_heat)),delimiter=',',header='epsilon_over_kBT,mean_pairs,variance_pairs,saddle_mean,first_pair_mean,C_over_NkB,saddle_C_over_NkB',comments='')
    fig,axes=plt.subplots(1,2,figsize=(8.065,5.0),layout='constrained')
    axes[0].semilogy(beta,means,label='Exact finite trace')
    axes[0].semilogy(beta,saddle_mean,'--',label='Thermodynamic saddle')
    mask=beta>np.log(N)+.4
    axes[0].semilogy(beta[mask],pair_mean[mask],':',label='First-pair limit')
    axes[0].set_ylabel(r'Mean pair number $\langle n\rangle$')
    axes[0].set_ylim(3e-5,60)
    axes[0].legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=1)
    axes[1].plot(beta,heat,label='Exact finite trace')
    axes[1].plot(beta,saddle_heat,'--',label='Thermodynamic saddle')
    axes[1].set_ylabel(r'Heat capacity $C/(Nk_{\mathrm{B}})$')
    axes[1].legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=1)
    for ax in axes:
        ax.axvline(np.log(N),color='.45',linestyle=':',linewidth=1)
        ax.set_xlim(0,9)
        ax.set_xticks([0,2,4,6,8])
        ax.set_xlabel('Inverse temperature\n'+r'$\epsilon/(k_{\mathrm{B}}T)$')
        ax.grid(False)
    axes[1].annotate(r'$Nx=1$',xy=(np.log(N),.72),xytext=(6.6,.74),arrowprops={'arrowstyle':'->','color':'.4'},ha='center')
    save_figure(fig,stem.with_suffix('.pdf'))
    print(json.dumps({'sites_per_sublattice':N,'samples':len(beta),'crossover_inverse_temperature':float(np.log(N)),'pdf':str(stem.with_suffix('.pdf'))}))
if __name__=='__main__':main()
