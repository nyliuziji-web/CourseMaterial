#!/usr/bin/env python3
"""Resolved dimensionless kernel for (T_-,T_+)=(-20,8),(-100,40).

Run with Python 3.10+, NumPy, SciPy and Matplotlib; writes adjacent vector PDF.
The two plots use 6001 samples, resolving the fastest phase by 188 points/period.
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
    fig, axes = plt.subplots(2, 1, figsize=(7.1, 7.2))
    nu = np.linspace(-1, 1, 6001)
    for ax, (tm, tp) in zip(axes, [(-20, 8), (-100, 40)]):
        result = integrand(nu, tm, tp)
        ax.plot(nu, result.real, ls='--', label=r'$\operatorname{Re}f$')
        ax.plot(nu, result.imag, label=r'$\operatorname{Im}f$')
        ax.axhline(0, color='.6', lw=.6, zorder=0)
        ax.set(xlim=(-1, 1), ylabel=r'$f(\nu)$',
               title=rf'$T_-={tm},\quad T_+={tp}$', xlabel=r'$\nu$')
        ax.grid(False)
    fig.subplots_adjust(left=.14, right=.97, bottom=.16, top=.94, hspace=.55)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.55, .015),
               ncol=2, frameon=False)
    style.save_figure(fig, Path(__file__).with_suffix('.pdf'))
    print('Independent weighted-quadrature checks passed:', values[:2])


if __name__ == '__main__':
    main()
