"""Zero-temperature polarization and response across complete spin saturation.

Run this file from any directory. Dependencies: NumPy, SciPy, Matplotlib.
Outputs: same-stem PDF and CSV.
The dimensionless field is x = mu_m B / epsilon_F, polarization is M/(n mu_m),
and response is chi_B epsilon_F/(n mu_m**2). Definitions match mock 3 final Q2.
"""
from pathlib import Path
import sys
import json

import numpy as np
from scipy.optimize import brentq

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS, outside_legend
from ldp_models import polarization
import matplotlib.pyplot as plt


def main():
    apply_style()
    bc = 2**(-1/3)
    # Extra samples resolve the square-root response near saturation.
    grid = np.unique(np.r_[np.linspace(0,1.15,550),
                           bc-np.geomspace(1e-7,.12,250),bc])
    spin = np.array([polarization(x) for x in grid])
    mu = .5*((1+spin)**(2/3)+(1-spin)**(2/3))
    saturated = grid >= bc
    mu[saturated] = 2**(2/3)-grid[saturated]
    response = np.zeros_like(grid)
    mask = ~saturated
    response[mask] = 3/((1+spin[mask])**(-1/3)+(1-spin[mask])**(-1/3))
    residual = np.max(abs(((1+spin[mask])**(2/3)-(1-spin[mask])**(2/3))/2-grid[mask]))
    assert residual < 2e-9
    # Independent root solve in the original number equation for chemical potential.
    independent_error=0.
    for x in np.linspace(0,1.1,41):
        original = brentq(lambda chemical: max(chemical+x,0)**1.5+
                          max(chemical-x,0)**1.5-2,-x,3,xtol=1e-13)
        s=polarization(float(x))
        closed=.5*((1+s)**(2/3)+(1-s)**(2/3)) if x<bc else 2**(2/3)-x
        independent_error=max(independent_error,abs(original-closed))
    assert independent_error < 2e-11
    stem=Path(__file__).with_suffix('')
    np.savetxt(stem.with_suffix('.csv'),np.column_stack((grid,spin,mu,response)),
               delimiter=',',header='b_over_epsilonF,polarization,mu_over_epsilonF,chi_scaled',comments='')
    fig,axes=plt.subplots(1,2,figsize=(6.1,2.7),layout='constrained')
    axes[0].plot(grid,spin,label=r'$M/(n\mu_m)$')
    axes[0].plot(grid,mu,'--',label=r'$\mu/\epsilon_F$')
    axes[0].set_ylabel('Polarization')
    axes[0].set_ylim(0,1.12)
    outside_legend(axes[0],columns=2)
    axes[1].plot(grid,response,color=COLORS[2])
    axes[1].set_ylabel(r'$\chi_B\epsilon_F/(n\mu_m^2)$')
    axes[1].set_ylim(-.04,1.65)
    for ax in axes:
        ax.axvline(bc,color=COLORS[5],linestyle=':',linewidth=1)
        ax.set_xlim(0,1.15)
        ax.grid(False)
    fig.supxlabel(r'Field ratio $b/\epsilon_F$')
    axes[1].annotate('Saturation',xy=(bc,.06),xytext=(.41,.58),
                     arrowprops={'arrowstyle':'->','color':COLORS[5]},ha='center')
    save_figure(fig,stem.with_suffix('.pdf'))
    print(json.dumps({'samples':len(grid),'root_residual':float(residual),
                      'independent_number_root_error':independent_error,
                      'critical_field_ratio':bc,'pdf':str(stem.with_suffix('.pdf'))}))


if __name__=='__main__':
    main()
