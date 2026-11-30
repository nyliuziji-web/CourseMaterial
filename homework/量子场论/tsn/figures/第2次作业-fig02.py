#!/usr/bin/env python3
"""Fast-oscillation kernel: exact common envelope and resolved origin inset.

T_-=-1e10, T_+=4e9; omega_p=1. All axes are dimensionless as in the question.
Both a=1 and a=1e-5 integration windows are represented by the top-panel bound.
Requires NumPy, SciPy, Matplotlib; outputs the adjacent vector PDF.
"""
from pathlib import Path
import importlib.util
import numpy as np
import matplotlib.pyplot as plt
from _oscillatory import integrand, verify

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p/'preamble.tex').exists())
spec = importlib.util.spec_from_file_location('coursematerial_figure_preamble', ROOT/'preamble.py')
style = importlib.util.module_from_spec(spec); spec.loader.exec_module(style)
style.apply_style()


def main():
    values = verify()
    tm, tp = -1e10, 4e9
    nu = np.geomspace(1e-11, 1, 5001)
    bound = np.minimum(abs(tp-tm)*nu, 2)/(nu*(2-nu))
    zoom = np.linspace(-3e-9, 3e-9, 20001)
    result = integrand(zoom, tm, tp)
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 7.3))
    ax = axes[0]
    ax.loglog(nu, bound, color=style.COLORS[2])
    ax.axvline(1e-5, color='.45', lw=.9, ls='--')
    ax.annotate(r'$a=10^{-5}$', (1e-5, 1e5), xytext=(12, 20),
                textcoords='offset points', ha='left')
    ax.set(xlim=(1e-11, 1), ylim=(.5, 2e10), ylabel=r'$|f(\pm|\nu|)|$ bound',
           xlabel=r'$|\nu|$', title='Two-sided amplitude bound')
    ax.grid(False)
    ax = axes[1]
    ax.plot(zoom/1e-9, result.real/1e9, ls='--', label=r'$\operatorname{Re}f$')
    ax.plot(zoom/1e-9, result.imag/1e9, label=r'$\operatorname{Im}f$')
    ax.axhline(0, color='.55', lw=.6, zorder=0)
    ax.set(xlim=(-3, 3), xlabel=r'$\nu/10^{-9}$', ylabel=r'$f(\nu)/10^9$',
           title=r'Resolved window near $\nu=0$')
    ax.grid(False)
    fig.subplots_adjust(left=.16, right=.97, bottom=.20, top=.94, hspace=.55)
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.56, .015),
               ncol=2, frameon=False)
    style.save_figure(fig, Path(__file__).with_suffix('.pdf'))
    print('Fast-oscillation weighted quadrature and envelope checks passed:', values[2:])


if __name__ == '__main__':
    main()
