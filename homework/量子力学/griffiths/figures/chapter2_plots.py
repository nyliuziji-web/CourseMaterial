"""Reproduce the dimensionless plots used by the Chapter 2 solutions."""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, apply_style, save_figure
import matplotlib.pyplot as plt

apply_style()
P = Path(__file__).resolve().parent
BLUE, ORANGE = COLORS[0], COLORS[1]
GRAY = LIGHT = COLORS[5]


def finish(fig, name):
    fig.tight_layout()
    save_figure(fig, P / name)


def main():
    z = np.linspace(-4, 4, 1000)
    f, a = plt.subplots(figsize=(7.2, 3.5))
    g = np.exp(-z*z/2)/np.pi**.25
    for n, y in enumerate([g, np.sqrt(2)*z*g, (2*z*z-1)*g/np.sqrt(2)]):
        a.plot(z, y, label=f'$n={n}$')
    a.axhline(0, color=LIGHT, lw=.6)
    a.set(xlabel=r'$\xi=\sqrt{\alpha}x$', ylabel=r'$\psi_n/\alpha^{1/4}$')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=3, frameon=False)
    finish(f, '第2次作业-fig01.pdf')

    z = np.linspace(-7, 7, 1000)
    f, a = plt.subplots(figsize=(7.2, 3.5))
    for tau in (0, 5):
        a.plot(z, np.exp(-z*z/(1+tau*tau))/np.sqrt(np.pi*(1+tau*tau)),
               label=fr'$\tau={tau}$')
    a.set(xlabel=r'$\sqrt{2a}\,x$', ylabel=r'$|\Psi|^2/\sqrt{2a}$')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2, frameon=False)
    finish(f, '第2次作业-fig02.pdf')

    f, a = plt.subplots(figsize=(7.2, 3.5))
    a.axhline(0, color=LIGHT)
    for xp in (-1, 1):
        a.annotate('', xy=(xp, -1), xytext=(xp, 0),
                   arrowprops={'arrowstyle': '->', 'lw': 2, 'color': BLUE})
        a.text(xp+.08, -.65, r'$-\alpha\delta$')
    a.set(xlim=(-2.5, 2.5), ylim=(-1.2, .4), xlabel='$x/a$', ylabel='$V(x)$')
    a.set_xticks([-1, 0, 1])
    a.set_yticks([0])
    finish(f, '第2次作业-fig03.pdf')

    x = np.linspace(-5, 5, 1500)
    f, axes = plt.subplots(1, 2, figsize=(8.8, 3.7))
    for ax, gap in zip(axes, [2, .5]):
        for sign in ([1, -1] if gap > 1 else [1]):
            z = brentq(lambda z: z-gap*(1+sign*np.exp(-z)), 1e-7, 2*gap+1)
            beta = z/2
            norm = (2/beta*(1+sign*(1+2*beta)*np.exp(-2*beta)))**-.5
            ax.plot(x, norm*(np.exp(-beta*np.abs(x-1))
                             + sign*np.exp(-beta*np.abs(x+1))),
                    label='Even' if sign == 1 else 'Odd')
        for xp in [-1, 1]:
            ax.axvline(xp, color=LIGHT, ls=':', lw=.8)
        ax.axhline(0, color=LIGHT, lw=.8)
        ax.set(xlabel='$x/a$', title=fr'$g={gap}$', ylabel=r'$\sqrt{a}\,\psi$')
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28),
                  ncol=2 if gap > 1 else 1, frameon=False)
    finish(f, '第2次作业-fig04.pdf')

    f, a = plt.subplots(figsize=(7.2, 3.7))
    z0 = 5
    z = np.linspace(.001, z0, 1200)
    a.plot(z, np.sqrt(z0*z0-z*z), label=r'$\sqrt{z_0^2-z^2}$')
    for j in [1, 2]:
        lo = (j-.5)*np.pi
        hi = min(j*np.pi, z0)
        z = np.linspace(lo+.0001, hi-.0001, 500)
        a.plot(z, -z/np.tan(z), color=ORANGE, label=r'$-z\cot z$' if j == 1 else None)
        root = brentq(lambda z: -z/np.tan(z)-np.sqrt(z0*z0-z*z), lo+1e-8, hi-1e-8)
        a.plot(root, np.sqrt(z0*z0-root*root), 'o', color=GRAY)
        a.annotate(f'{root:.3f}', (root, np.sqrt(z0*z0-root*root)),
                   xytext=((4.10, 3.5) if root > 4.5 else (1.95, 6.3)),
                   ha='center', arrowprops=dict(arrowstyle='-', lw=.9))
    a.set(xlim=(0, 5.2), ylim=(0, 8), xlabel='$z$', title='$z_0=5$')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2, frameon=False)
    finish(f, '第2次作业-fig05.pdf')

    f, a = plt.subplots(figsize=(7.2, 3.5))
    x = np.linspace(-1, 1, 700)
    for n in (1, 2, 3):
        a.plot(x, np.cos(n*np.pi*x/2) if n % 2 else np.sin(n*np.pi*x/2),
               label=f'$n={n}$')
    a.axhline(0, color=LIGHT, lw=.7)
    a.axvline(-1, color=GRAY)
    a.axvline(1, color=GRAY)
    a.set(xlabel='$x/a$', ylabel=r'$\sqrt{a}\,\psi_n$')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=3, frameon=False)
    finish(f, '第2次作业-fig06.pdf')

    # Exact parity matching of two rectangular wells.
    # u=x/a, d=b/a, epsilon=E/E_star, E_star=hbar^2/(2*m*a^2).
    # Each well has width a and depth 20*E_star.  The gap has V=0.
    DEPTH = 20.0

    def double_well_boundary(energy, gap, parity):
        """Undivided outgoing-decay determinant; no tangent poles."""
        k = np.sqrt(DEPTH + np.asarray(energy))
        decay = np.sqrt(-np.asarray(energy))
        t = np.tanh(decay * gap / 2)
        y0, d0 = (np.ones_like(t), decay*t) if parity == 'even' else (t, decay)
        y1 = np.cos(k)*y0 + np.sin(k)*d0/k
        d1 = -k*np.sin(k)*y0 + np.cos(k)*d0
        return d1 + decay*y1

    def double_well_levels(gap):
        grid = np.linspace(-DEPTH+1e-10, -1e-10, 6001)
        levels = []
        for parity in ['even', 'odd']:
            values = double_well_boundary(grid, gap, parity)
            for j in np.flatnonzero(values[:-1]*values[1:] < 0):
                energy = brentq(double_well_boundary, grid[j], grid[j+1],
                                 args=(gap, parity), xtol=5e-14)
                levels.append((energy, parity))
        return sorted(levels)

    def double_well_wave(u, energy, gap, parity):
        """Normalized eigenfunction; x/a is a scalar or array."""
        k, decay = np.sqrt(DEPTH+energy), np.sqrt(-energy)
        t = np.tanh(decay*gap/2)
        y0, d0 = (1., decay*t) if parity == 'even' else (t, decay)
        outer_value = np.cos(k)*y0 + np.sin(k)*d0/k

        def positive(v):
            v = np.asarray(v)
            inside_gap = (np.cosh(decay*v) if parity == 'even'
                          else np.sinh(decay*v))/np.cosh(decay*gap/2)
            within_well = y0*np.cos(k*(v-gap/2)) + d0*np.sin(k*(v-gap/2))/k
            exterior = outer_value*np.exp(-decay*(v-gap/2-1))
            return np.where(v < gap/2, inside_gap,
                            np.where(v <= gap/2+1, within_well, exterior))

        integral = 2*(quad(lambda v: float(positive(v))**2, 0, gap/2,
                           epsabs=1e-12)[0]
                      + quad(lambda v: float(positive(v))**2, gap/2, gap/2+1,
                             epsabs=1e-12)[0]
                      + outer_value**2/(2*decay))
        u = np.asarray(u)
        return (positive(abs(u))*(1 if parity == 'even' else np.sign(u))
                / np.sqrt(integral))

    fig, axes = plt.subplots(1, 3, figsize=(9.6, 3.5), sharey=True)
    checks = []
    for ax, gap in zip(axes, [0., 1., 4.]):
        u = np.linspace(-gap/2-2.5, gap/2+2.5, 1601)
        lowest = double_well_levels(gap)[:2]
        for n, (energy, parity) in enumerate(lowest, 1):
            wave = double_well_wave(u, energy, gap, parity)
            ax.plot(u, wave, label=rf'$n={n}$')
            norm = 2*sum(quad(lambda v: float(double_well_wave(v, energy, gap, parity))**2,
                              lo, hi, epsabs=2e-10)[0]
                         for lo, hi in [(0, gap/2), (gap/2, gap/2+1), (gap/2+1, gap/2+16)])
            residual = abs(double_well_boundary(energy, gap, parity))
            assert abs(norm-1) < 2e-9 and residual < 2e-10
            checks.append(dict(gap_over_a=gap, n=n, parity=parity,
                               energy_over_Estar=energy, norm=norm,
                               matching_residual=float(residual)))
        for lo, hi in [(-gap/2-1, -gap/2), (gap/2, gap/2+1)]:
            ax.axvspan(lo, hi, color=GRAY, alpha=.18)
        ax.axhline(0, color=GRAY, lw=.6)
        ax.set(xlabel=r'$x/a$', title=rf'$b/a={gap:g}$', ylim=(-1.15, 1.4))
    axes[0].set_ylabel(r'$\sqrt{a}\,\psi_n$')
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=2, frameon=False)
    fig.tight_layout(rect=(0, .08, 1, 1))
    save_figure(fig, P / '第2次作业-fig07.pdf')

    gaps = np.linspace(0, 4, 161)
    energies = np.array([[v[0] for v in double_well_levels(gap)[:2]] for gap in gaps])
    # The isolated width-a well is solved independently, using its even ground state.
    isolated_k = brentq(lambda k: k*np.sin(k/2)-np.sqrt(DEPTH-k*k)*np.cos(k/2),
                         1e-10, min(np.pi, np.sqrt(DEPTH))-1e-10, xtol=5e-14)
    isolated_energy = isolated_k**2-DEPTH
    assert np.all(energies[:, 0] < energies[:, 1])
    assert np.all(np.diff(energies[:, 0]) > 0) and np.all(np.diff(energies[:, 1]) < 0)
    assert np.max(abs(energies[-1]-isolated_energy)) < 2e-6
    fig, ax = plt.subplots(figsize=(7.4, 3.8))
    for n in range(2):
        ax.plot(gaps, energies[:, n], label=rf'$E_{n+1}$')
    ax.axhline(isolated_energy, color=GRAY, ls='--', label='Isolated-well ground energy')
    ax.set(xlabel=r'$b/a$', ylabel=r'$E/E_*$', xlim=(0, 4))
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=1, frameon=False)
    finish(fig, '第2次作业-fig08.pdf')
    print(json.dumps(dict(double_well_depth_over_Estar=DEPTH,
                         isolated_ground_energy_over_Estar=isolated_energy,
                         matched_states=checks,
                         splitting_at_gap4=float(energies[-1, 1]-energies[-1, 0])),
                     indent=2))


if __name__ == "__main__":
    main()
