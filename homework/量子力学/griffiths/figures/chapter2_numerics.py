"""Numerical spectra, wave functions and heat-capacity fits.

Run with Python, NumPy, SciPy, Matplotlib and mpmath.
The diamond data are molar Cp at 0.1 MPa; the Einstein model gives Cv.
"""
from pathlib import Path
import json
import sys

import mpmath as mp
import numpy as np
from scipy.constants import R
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq, minimize_scalar
from scipy.special import ai_zeros, airy

PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, apply_style, save_figure
import matplotlib.pyplot as plt

apply_style()
P = Path(__file__).resolve().parent
BLUE, ORANGE, GRAY = COLORS[0], COLORS[1], COLORS[5]


def save(fig, name, rect=None):
    fig.tight_layout(rect=rect)
    save_figure(fig, P / name)


def main():
    result = {}

    # Reflectionless sech-squared well.
    u = np.linspace(-4, 4, 700)
    fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.5))
    ax[0].plot(u, -1 / np.cosh(u)**2)
    ax[0].set(xlabel='$ax$', ylabel=r'$V/(\hbar^2a^2/m)$')
    ax[1].plot(u, 1 / (np.sqrt(2)*np.cosh(u)))
    ax[1].set(xlabel='$ax$', ylabel=r'$\psi_0/\sqrt{a}$')
    save(fig, '第2次作业-fig09.pdf')

    # Shooting: solve an initial value problem, then zero its endpoint value.
    def shoot_osc(K, odd=False, L=6, dense=False):
        return solve_ivp(lambda x, y: [y[1], (x*x-K)*y[0]], [0, L],
                         [0, 1] if odd else [1, 0], method='DOP853',
                         rtol=1e-11, atol=1e-13, dense_output=dense)

    osc = [brentq(lambda K: shoot_osc(K, n % 2).y[0, -1],
                  2*n+.5, 2*n+1.5, xtol=2e-13) for n in range(4)]
    result['oscillator_K'] = osc
    fig, ax = plt.subplots(figsize=(7.2, 3.2))
    u = np.linspace(0, 5, 700)
    for d, label in [(-1e-4, r'$K=K_0-10^{-4}$'), (0, '$K=K_0$'),
                     (1e-4, r'$K=K_0+10^{-4}$')]:
        ax.plot(u, shoot_osc(osc[0]+d, L=5, dense=True).sol(u)[0], label=label)
    ax.axhline(0, color=COLORS[5], lw=.6)
    ax.set(xlabel=r'$\xi$', ylabel=r'$y(\xi)$', ylim=(-3, 3))
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=3, frameon=False)
    save(fig, '第2次作业-fig10.pdf', rect=(0, .15, 1, 1))

    def box_endpoint(K):
        sol = solve_ivp(lambda u, y: [y[1], -K*y[0]], [0, 1], [0, 1],
                        method='DOP853', rtol=1e-11, atol=1e-13)
        return sol.y[0, -1]

    result['box_shooting_K'] = [brentq(box_endpoint, (n*np.pi-.3)**2,
                                       (n*np.pi+.3)**2, xtol=1e-12)
                                for n in range(1, 5)]

    # Quantum bouncing ball: roots, normalization, overlap and plots.
    roots = -ai_zeros(10)[0]
    norm = 1 / np.abs(airy(-roots)[1])

    def bounce(z, n):
        return norm[n-1]*airy(np.asarray(z)-roots[n-1])[0]

    result['bouncer'] = {
        'a1_a10': roots[[0, 9]].tolist(),
        'N_sqrt_s': norm[[0, 9]].tolist(),
        'uncertainty_over_hbar': (2*roots[[0, 9]]**1.5/(3*np.sqrt(15))).tolist(),
        'overlap_1_10': quad(lambda z: bounce(z, 1)*bounce(z, 10), 0, 45,
                              epsabs=2e-13, epsrel=2e-13, limit=300)[0]}
    fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.6))
    fig2, ax2 = plt.subplots(1, 2, figsize=(8.8, 3.6))
    for axis, axis2, n in zip(ax, ax2, [1, 10]):
        z = np.linspace(0, roots[n-1]+5, 1400)
        y = bounce(z, n)
        axis.plot(z, y)
        axis.axhline(0, color=COLORS[5], lw=.6)
        axis.axvline(roots[n-1], color=COLORS[5], ls=':', lw=.8)
        axis.set(xlabel='$x/s$', ylabel=r'$\sqrt{s}\,\psi_n$', title=f'$n={n}$')
        axis2.plot(z, y*y, label='Quantum')
        clz = np.linspace(0, roots[n-1]-.001, 1400)
        axis2.plot(clz, 1/(2*np.sqrt(roots[n-1]*(roots[n-1]-clz))),
                   '--', label='Classical')
        axis2.axvline(roots[n-1], color=COLORS[5], ls=':', lw=.8)
        axis2.set(xlabel='$x/s$', ylabel=r'$s\rho(x)$', title=f'$n={n}$',
                  ylim=(0, .8 if n == 1 else .45))
    handles, labels = ax2[0].get_legend_handles_labels()
    fig2.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
                ncol=2, frameon=False)
    save(fig, '第2次作业-fig11.pdf')
    save(fig2, '第2次作业-fig12.pdf', rect=(0, .10, 1, 1))

    # Inverse-square well cut off by a wall at x=epsilon: explicit example g=4.
    mp.mp.dps = 30
    g = 4.
    sigma = np.sqrt(g-.25)

    def kb(z):
        return float(mp.re(mp.besselk(1j*sigma, z)))

    scan = np.geomspace(1e-5, np.sqrt(g), 220)
    zeros = [brentq(kb, a, b, xtol=1e-13)
             for a, b in zip(scan[:-1], scan[1:]) if kb(a)*kb(b) < 0]
    r = max(zeros)
    # The largest zero produces the nodeless state on x/epsilon >= 1.
    invnorm = np.sqrt(quad(lambda u: u*kb(r*u)**2, 1, 100,
                           epsabs=1e-11, limit=200)[0])
    result['cutoff_inverse_square'] = {'g': g, 'kappa_epsilon': r,
                                      'C': r*r, 'norm_integral_sqrt': invnorm}
    u = np.linspace(1, 25, 320)
    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    ax.plot(u, np.sqrt(u)*np.array([kb(r*v) for v in u])/invnorm)
    ax.axhline(0, color=COLORS[5], lw=.6)
    ax.set(xlabel=r'$x/\epsilon$', ylabel=r'$\sqrt{\epsilon}\,\psi_0$',
           title='$g=4$')
    save(fig, '第2次作业-fig13.pdf')

    # Numerical diagonalization of finite-difference Hamiltonians.
    def fd_box(N, v=0):
        u = np.arange(1, N+1)/(N+1)
        c = (N+1)**2/np.pi**2
        return eigh_tridiagonal(2*c+v*np.sin(np.pi*u), -c*np.ones(N-1))

    result['box_difference_E_over_exact_E1'] = {
        str(N): fd_box(N)[0][:5].tolist() for N in [1, 2, 3, 10, 100]}
    fig, axes = plt.subplots(1, 5, figsize=(10.5, 3.0), sharey=True)
    for j, (ax, N) in enumerate(zip(axes, [1, 2, 3, 10, 100])):
        values, vectors = fd_box(N)
        u = np.arange(N+2)/(N+1)
        for n in range(min(N, 3)):
            q = vectors[:, n]
            q *= np.sign(q[0])
            ax.plot(u, np.r_[0, np.sqrt(N+1)*q, 0],
                    marker='o' if N < 11 else None, markersize=3, label=f'$n={n+1}$')
        ax.axhline(0, color=COLORS[5], lw=.6)
        ax.set(xlabel='$x/a$', ylabel=r'$\sqrt{a}\,\psi$' if j == 0 else None,
               title=f'$N={N}$')
    handles, labels = axes[2].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=3, frameon=False)
    save(fig, '第2次作业-fig14.pdf', rect=(0, .14, 1, 1))

    result['sine_well_N100'] = {str(v): fd_box(100, v)[0][:3].tolist()
                               for v in [0, 1, 5, 10]}
    vgrid = np.linspace(0, 10, 101)
    energy = np.array([fd_box(100, v)[0][:3] for v in vgrid])
    fig, ax = plt.subplots(1, 2, figsize=(8.8, 3.7))
    for n in range(3):
        ax[0].plot(vgrid, energy[:, n], label=f'$n={n+1}$')
    values, vectors = fd_box(100, 5)
    u = np.linspace(0, 1, 102)
    for n in range(3):
        q = vectors[:, n]*np.sign(vectors[0, n])
        ax[1].plot(u, np.r_[0, np.sqrt(101)*q, 0], label=f'$n={n+1}$')
    ax[0].set(xlabel=r'$v=V_0/E_1^{(0)}$', ylabel=r'$E_n/E_1^{(0)}$')
    ax[1].set(xlabel='$x/a$', ylabel=r'$\sqrt{a}\,\psi_n$', title='$v=5$')
    handles, labels = ax[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=3, frameon=False)
    save(fig, '第2次作业-fig15.pdf', rect=(0, .10, 1, 1))

    # Einstein heat capacity and eight measured diamond data points.
    temperature = np.arange(300., 1001., 100.)
    cp = np.array([6.192, 10.23, 13.56, 16.12, 18.04, 19.50, 20.64, 21.60])

    def einstein(theta_over_T):
        x = np.asarray(theta_over_T)
        return 3*x*x*np.exp(-x)/(-np.expm1(-x))**2

    theta = minimize_scalar(lambda t: np.sum((einstein(t/temperature)-cp/R)**2),
                            bounds=(500, 2500), method='bounded').x
    result['einstein_diamond_comparison'] = {
        'T_K': temperature.tolist(), 'Cp_J_mol_K': cp.tolist(),
        'theta_E_fit_K': float(theta),
        'rms_residual_over_R': float(np.sqrt(np.mean((einstein(theta/temperature)-cp/R)**2)))}
    t = np.linspace(.025, 2, 700)
    fig, ax = plt.subplots(figsize=(7.4, 3.7))
    ax.plot(t, einstein(1/t), label='Einstein model $C_V$')
    ax.axhline(3, color=GRAY, ls='--', label='Classical')
    ax.plot(temperature/theta, cp/R, 'o', ms=4, label='Diamond $C_p$')
    ax.set(xlabel=r'$T/\Theta_{\mathrm{E}}$', ylabel=r'$C/k_{\mathrm{B}}$', ylim=(0, 3.2))
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2, frameon=False)
    save(fig, '第2次作业-fig16.pdf')

    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
