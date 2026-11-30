#!/usr/bin/env python3
"""One-loop GNY flow for N_f=1/4, in dimensionless variables.

X=g_1^2/(pi^2*epsilon), Y=g_2/(pi^2*epsilon), tau=-epsilon*ln(mu/mu0).
Requires NumPy, SciPy, Matplotlib. Run this file to recreate the adjacent PDF.
The vector field and trajectories are calculated from the flow equations.
"""
from pathlib import Path
import importlib.util
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'preamble.tex').exists())
spec = importlib.util.spec_from_file_location('coursematerial_figure_preamble', ROOT / 'preamble.py')
style = importlib.util.module_from_spec(spec)
spec.loader.exec_module(style)
style.apply_style()


def flow(tau, point):
    x, y = point
    return np.array([2*x-7*x*x/16, 2*y-(3*y*y+2*x*y-12*x*x)/16])


def verify():
    fixed = np.array([[0, 0], [0, 32/3], [32/7, 96/7]])
    assert np.max(np.abs([flow(0, p) for p in fixed])) < 1e-12
    jac = np.array([[-2, 0], [36/7, -26/7]])
    assert np.all(np.linalg.eigvals(jac) < 0)
    # Independent accuracy comparison on a non-nullcline trajectory.
    a = solve_ivp(flow, (0, 8), (0.8, 2), rtol=1e-8, atol=1e-10)
    b = solve_ivp(flow, (0, 8), (0.8, 2), rtol=1e-11, atol=1e-13)
    assert a.success and b.success
    err = np.max(np.abs(a.y[:, -1]-b.y[:, -1]))
    assert err < 2e-7
    assert np.linalg.norm(b.y[:, -1]-fixed[2]) < 1e-3
    return err


def main():
    err = verify()
    x = np.linspace(0, 6.3, 161)
    y = np.linspace(0, 17, 181)
    xx, yy = np.meshgrid(x, y)
    u, v = flow(0, (xx, yy))
    fig, ax = plt.subplots(figsize=(6.4, 5.8), layout='constrained')
    ax.streamplot(x, y, u, v, density=1.08, color='#a5b3bc', linewidth=0.7,
                  arrowsize=0.85, zorder=1)
    for seed in [(0.30, 1), (1.5, 3), (3.8, 1.5), (5.9, 4.5), (5.9, 16)]:
        sol = solve_ivp(flow, (0, 6), seed, rtol=2e-9, atol=1e-11,
                        t_eval=np.linspace(0, 6, 500))
        assert sol.success
        ax.plot(sol.y[0], sol.y[1], color=style.COLORS[0], lw=1.25, zorder=2)
    ax.axvline(32/7, color=style.COLORS[1], lw=1, ls='--', alpha=.85)
    null_y = (32-2*x+np.sqrt((2*x-32)**2+144*x*x))/6
    ax.plot(x, null_y, color=style.COLORS[2], lw=1, ls='--')
    for xy, label, marker in [((0, 0), '$G$', 'o'),
                              ((0, 32/3), r'$P_{\mathrm{WF}}$', 's'),
                              ((32/7, 96/7), r'$P_{\mathrm{GNY}}$', 'D')]:
        ax.plot(*xy, marker=marker, linestyle='none', label=label,
                color='#1b2630', ms=7, zorder=5, clip_on=False)
    ax.set(xlim=(0, 6.3), ylim=(0, 17), xlabel=r'$X=g_1^2/(\pi^2\epsilon)$',
           ylabel=r'$Y=g_2/(\pi^2\epsilon)$')
    ax.set_title(r'IR flow: $\mu\downarrow$', pad=12)
    ax.legend(loc='upper center', bbox_to_anchor=(.5, -.20), ncol=3,
              handlelength=1, columnspacing=2)
    ax.set_xticks(range(7)); ax.set_yticks(range(0, 18, 2))
    style.save_figure(fig, Path(__file__).with_suffix('.pdf'))
    print(f'fixed-point residual < 1e-12; trajectory convergence error {err:.3g}')


if __name__ == '__main__':
    main()
