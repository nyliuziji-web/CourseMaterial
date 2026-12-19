"""Semiclassical spectra, tunnelling and decay calculations.

Run with Python, NumPy, SciPy and Matplotlib. Half-oscillator wave-function
lengths use sqrt(hbar/(m*omega)); state n=3 has Hermite index 5.
"""
from pathlib import Path
from math import factorial
import json
import sys

import numpy as np
from scipy import constants as c
from scipy.integrate import quad
from scipy.special import ai_zeros, airy, ellipe, ellipk, eval_hermite

PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, apply_style, save_figure
import matplotlib.pyplot as plt

apply_style()
P = Path(__file__).resolve().parent
YEAR = 365.25 * 86400
BLUE, ORANGE, GREEN = COLORS[:3]
GRAY = COLORS[5]


def alpha_decay():
    m = c.physical_constants["alpha particle mass"][0]
    m_he = 4.00260325413
    pairs = [("U-238", 238, 90, 238.0507884, 234.0436014),
             ("Po-212", 212, 82, 211.9888684, 207.9766525)]
    result = {}
    for name, A, Zd, parent, daughter in pairs:
        Q = (parent - daughter - m_he) * c.atomic_mass * c.c**2
        r1 = 1.25e-15 * A**(1/3)
        C = 2 * Zd * c.e**2 / (4*np.pi*c.epsilon_0)
        r2 = C / Q
        ratio = r1 / r2
        scale = np.sqrt(2*m*Q) * r2 / c.hbar
        gamma = scale * (np.pi/2 - 2*np.sqrt(ratio))
        gamma_exact = scale * (np.arccos(np.sqrt(ratio))
                               - np.sqrt(ratio*(1-ratio)))
        v = np.sqrt(2*Q/m)
        tau = 2*r1/v * np.exp(2*gamma)
        result[name] = dict(Q_J=Q, r1_m=r1,
                            r2_m=r2, gamma_926=gamma,
                            gamma_full_integral=gamma_exact, tau_s=tau)
    return result


def bouncer():
    a = -ai_zeros(4)[0]
    g, m = 9.8, .1
    ell = (c.hbar**2/(2*m*m*g))**(1/3)
    exact = m*g*ell*a
    n = np.arange(1, 5)
    wkb = m*g*ell*(1.5*np.pi*(n-.25))**(2/3)
    # <x> = 2 E/(3 m g); invert the large-n quantization for <x>=1 m.
    n_one_m = .25 + 2/(3*np.pi)*(1.5/ell)**1.5
    ell_e = (c.hbar**2/(2*c.m_e**2*g))**(1/3)
    return dict(airy_positive_zeros=a.tolist(), length_m=ell,
                energies_J=exact.tolist(), wkb_J=wkb.tolist(),
                relative_errors=(wkb/exact-1).tolist(),
                n_for_mean_height_one_m=n_one_m,
                electron_length_m=ell_e,
                electron_E1_J=c.m_e*g*ell_e*a[0],
                electron_mean_height_m=2*ell_e*a[0]/3)


B = np.sqrt(11.)
ALPHA = (2*B)**(1/3)


def half_exact(x):
    return (np.sqrt(2)/(np.pi**.25*np.sqrt(2**5*factorial(5)))
            * eval_hermite(5, x) * np.exp(-x*x/2))


def half_wkb_outer(x):
    if x < B:
        S = (11*np.arccos(x/B) - x*np.sqrt(11-x*x))/2
        return 2/(11-x*x)**.25 * np.sin(S+np.pi/4)
    K = (x*np.sqrt(x*x-11) - 11*np.arccosh(x/B))/2
    return np.exp(-K)/(x*x-11)**.25


def half_patch(x, core, outer):
    d = abs(x-B)
    f = 2*np.sqrt(np.pi)/np.sqrt(ALPHA)*airy(ALPHA*(x-B))[0]
    if d <= core:
        return f
    g = half_wkb_outer(x)
    if d >= outer:
        return g
    t = (d-core)/(outer-core)
    w = t*t*(3-2*t)
    return (1-w)*f + w*g


def half_integral(func, core, outer):
    edges = [0., B-outer, B-core, B+core, B+outer, np.inf]
    return sum(quad(func, a, b, epsabs=2e-12, epsrel=2e-12)[0]
               for a, b in zip(edges[:-1], edges[1:]))


def half_oscillator():
    trials = []
    for core, outer in [(.1, .35), (.2, .5), (.3, .65), (.4, .8), (.5, 1.)]:
        norm2 = half_integral(lambda x: half_patch(x, core, outer)**2,
                              core, outer)
        N = norm2**(-.5)
        error = np.sqrt(half_integral(
            lambda x: (N*half_patch(x, core, outer)-half_exact(x))**2,
            core, outer))
        trials.append(dict(core=core, outer=outer, integral=norm2,
                           normalization=N, L2_error=error))
    chosen = min(trials, key=lambda v: v["L2_error"])
    core, outer, N = chosen["core"], chosen["outer"], chosen["normalization"]
    x = np.linspace(0, 6, 1800)
    wkb = N*np.array([half_patch(y, core, outer) for y in x])
    exact = half_exact(x)
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.8))
    axes[0].plot(x, exact, color=BLUE, lw=1.9, label="Exact, Hermite index 5")
    axes[0].plot(x, wkb, "--", color=ORANGE, lw=1.5,
                 label="Normalized WKB with Airy matching")
    for ax in axes:
        ax.axvspan(B-outer, B+outer, color=GREEN, alpha=.08)
        ax.axvspan(B-core, B+core, color=GREEN, alpha=.10)
        ax.axvline(B, color=GRAY, ls=":", lw=.8)
        ax.axhline(0, color=GRAY, lw=.5, alpha=.5)
    axes[0].set(xlabel=r"$\xi=x/\ell$", ylabel=r"$\sqrt{\ell}\,\psi(x)$",
                xlim=(0, 6), ylim=(-.88, 1.03))
    axes[0].text(5.94, .89, r"$n=3,\ E=11\hbar\omega/2$", ha="right")
    axes[1].plot(x, wkb-exact, color=ORANGE)
    axes[1].set(xlabel=r"$\xi=x/\ell,\quad\ell=\sqrt{\hbar/(m\omega)}$",
                ylabel="Difference", ylim=(-.025, .025))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, .82),
               ncol=2, frameon=False)
    fig.subplots_adjust(left=.075, right=.985, bottom=.21, top=.78, wspace=.26)
    save_figure(fig, P/"第9次作业-fig01.pdf")
    return dict(trials=trials, chosen=chosen,
                normalized_integral=half_integral(
                    lambda x: (N*half_patch(x, core, outer))**2, core, outer))


def double_well():
    # Plot x/ell and E/(hbar*omega), with ell=sqrt(hbar/(m*omega)):
    # a/ell=3 and E/(hbar*omega)=1/2.
    x = np.linspace(-5.5, 5.5, 1600)
    a, E, b = 3., .5, 1.
    fig, ax = plt.subplots(figsize=(7.4, 3.7))
    ax.plot(x, .5*(abs(x)-a)**2, color=BLUE, lw=1.8, label=r"$V(x)$")
    ax.axhline(E, color=ORANGE, ls="--", lw=1.3, label=r"$E=\hbar\omega/2$")
    t = np.linspace(-a+b, a-b, 500)
    ax.fill_between(t, E, .5*(abs(t)-a)**2, color=GREEN, alpha=.18,
                    label="Central forbidden region")
    for pos in (-a-b, -a+b, a-b, a+b):
        ax.plot(pos, E, "o", color=ORANGE, ms=4)
    ax.set_xticks([-a-b, -a+b, 0, a-b, a+b],
                  [r"$-x_2/\ell$", r"$-x_1/\ell$", "$0$",
                   r"$x_1/\ell$", r"$x_2/\ell$"])
    ax.annotate(r"$V(0)=m\omega^2a^2/2$", xy=(0, 4.5), xytext=(1.6, 5.3),
                ha='center', va='bottom', arrowprops=dict(arrowstyle='-', lw=.9))
    ax.set(xlim=(-5.2, 5.2), ylim=(-.25, 6.2),
           xlabel=r"$x/\ell$", ylabel=r"$V/(\hbar\omega)$")
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=3, frameon=False)
    fig.tight_layout(rect=(0, .10, 1, 1))
    save_figure(fig, P/"第9次作业-fig02.pdf")


def stark():
    V0, a, field = 3.204353268e-18, 1e-10, 7e6
    F = c.e*field
    eps = np.pi**2*c.hbar**2/(8*c.m_e*a*a)
    binding = V0-eps
    x2 = binding/F
    gamma = 2*np.sqrt(2*c.m_e)*(binding-F*a)**1.5/(3*c.hbar*F)
    v = np.sqrt(2*eps/c.m_e)
    log_tau_s = np.log10(4*a/v)+2*gamma/np.log(10)
    U = 1e-18
    fig, axes = plt.subplots(1, 2, figsize=(9.2, 3.9))
    ax = axes[0]
    for lo, hi, inside in [(-2, -1, False), (-1, 1, True), (1, 3, False)]:
        x = np.linspace(lo, hi, 100)*a
        ax.plot(x/a, (-F*x-(V0 if inside else 0))/U, color=BLUE)
    for z in [-1, 1]:
        ax.vlines(z, (-V0-F*a*z)/U, -F*a*z/U, color=BLUE)
    ax.axhline(-binding/U, color=ORANGE, ls='--')
    ax.set(xlim=(-2, 3), ylim=(-3.7, .5), xlabel=r'$x/a$',
           ylabel=r'Energy / $(10^{-18}\,\mathrm{J})$', title='Atomic scale')
    ax = axes[1]
    u = np.linspace(0, 1.8e-6, 500)
    V = -F*(a+u)
    ax.plot(u, V/U, color=BLUE, label=r'$V=-\alpha x$')
    ax.axhline(-binding/U, color=ORANGE, ls='--', label=r'$E$')
    ax.fill_between(u, -binding/U, V/U, where=V >= -binding,
                    interpolate=True, color=GREEN, alpha=.18)
    ax.plot(x2-a, -binding/U, 'o', color=ORANGE, ms=4)
    ax.annotate(r'$x_2$', (x2-a, -binding/U), xytext=(5, 7),
                textcoords='offset points')
    ax.text(.45e-6, -1.25, 'Tunneling barrier', color=GREEN, ha='center')
    ax.set(xlim=(0, 1.8e-6), ylim=(-2.1, .16), xlabel=r'$(x-a)$ (m)',
           title='Escape barrier')
    ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3), useMathText=True)
    handles, labels = axes[1].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=2, frameon=False)
    fig.tight_layout(rect=(0, .10, 1, 1))
    save_figure(fig, P/'第9次作业-fig03.pdf')
    return dict(epsilon_J=eps, binding_J=binding, x2_m=x2, gamma=gamma, speed_m_s=v,
                right_wall_attempt_frequency_Hz=v/(4*a), log10_tau_s=log_tau_s)


def beer():
    m, R, h, temperature, g = .37, .0325, .12, 300., 9.8
    x0 = np.hypot(R, h/2)-h/2
    gamma = 2*m*np.sqrt(2*g)*x0**1.5/(3*c.hbar)
    v = np.sqrt(c.k*temperature/m)
    prefactor = 2*x0/v
    return dict(mass_kg=m, radius_m=R, height_m=h, temperature_K=temperature,
                x0_m=x0, gamma=gamma, speed_m_s=v, prefactor_s=prefactor,
                log10_tau_s=np.log10(prefactor)+2*gamma/np.log(10))


def over_barrier():
    eta = 5.  # a sqrt(2 m V0)/hbar
    fig, axes = plt.subplots(1, 3, figsize=(10.2, 3.5))
    x = np.linspace(-4, 4, 700)
    axes[0].plot(x, 1/np.cosh(x)**2, color=BLUE, label=r"$\mathrm{sech}^2(x/a)$")
    axes[0].plot(x, 1/(1+x*x), color=ORANGE, ls="--", label=r"$[1+(x/a)^2]^{-1}$")
    axes[0].set(xlabel=r"$x/a$", ylabel=r"$V/V_0$", ylim=(0, 1.1))
    energy = 2.
    for name, ymax, color, ls in [
            ("sech", np.arccos(1/np.sqrt(energy)), BLUE, "-"),
            ("Lorentz", np.sqrt(1-1/energy), ORANGE, "--")]:
        y = np.linspace(0, ymax, 400)
        v = 1/np.cos(y)**2 if name == "sech" else 1/(1-y*y)
        axes[1].plot(y, np.sqrt(np.maximum(energy-v, 0)), color=color, ls=ls)
        axes[1].plot(ymax, 0, "o", color=color, ms=4)
    axes[1].set(xlabel=r"$y/a$", ylabel=r"$p(iy)/\sqrt{2mV_0}$",
                title=r"$E/V_0=2$", ylim=(0, 1.1))
    # Keep the displayed reflection curves in the small-R regime.  The leading
    # exponential is not a uniform approximation at the barrier top.
    e = np.linspace(1.5, 5, 600)
    lam_sech = np.pi*eta*(np.sqrt(e)-1)
    k2 = 1-1/e
    lam_lor = 2*eta*np.sqrt(e)*(ellipe(k2)-(1-k2)*ellipk(k2))
    axes[2].semilogy(e, np.exp(-2*lam_sech), color=BLUE)
    axes[2].semilogy(e, np.exp(-2*lam_lor), color=ORANGE, ls="--")
    axes[2].set(xlabel=r"$E/V_0$", ylabel=r"$R\simeq e^{-2\lambda}$",
                title=r"$a\sqrt{2mV_0}/\hbar=5$")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=2, frameon=False)
    fig.tight_layout(rect=(0, .10, 1, 1))
    save_figure(fig, P/"第9次作业-fig04.pdf")
    # Independent quadrature checks of the two analytic expressions.
    checks = []
    for e in [1.2, 2., 5., 20.]:
        q = 1/np.sqrt(e)
        k = np.sqrt(1-1/e)
        int_s = quad(lambda u: np.sqrt(max(1-q*q/np.cos(u)**2, 0)),
                     0, np.arccos(q), epsabs=1e-12)[0]
        int_l = quad(lambda u: np.sqrt(max((k*k-u*u)/(1-u*u), 0)),
                     0, k, epsabs=1e-12)[0]
        checks.append(dict(E_over_V0=e,
                           sech_error=int_s-np.pi/2*(1-q),
                           lorentz_error=int_l-(ellipe(k*k)-(1-k*k)*ellipk(k*k))))
    return checks


def gamow_slope():
    # Ground-state alpha energies and total half-lives; exact unit conversions.
    m = c.physical_constants['alpha particle mass'][0]
    per_Z = (2*np.pi/np.log(10)*2*c.e**2/(4*np.pi*c.epsilon_0*c.hbar)*np.sqrt(m/2))
    energies = np.array([5.32012, 4.7746, 4.198])*1e6*c.e
    half_lives = np.array([68.9, 2.455e5, 4.468e9])*YEAR
    X = 1/np.sqrt(energies)
    Y = np.log10(half_lives)
    slope, intercept = np.polyfit(X, Y, 1)
    theory = 90*per_Z
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    xx = np.linspace(X.min()*.995, X.max()*1.005, 300)
    ax.plot(xx/1e6, intercept+slope*xx, color=BLUE, label='Fit to the data')
    ax.plot(xx/1e6, Y.mean()+theory*(xx-X.mean()), color=ORANGE, ls='--',
            label='Leading Gamow slope')
    ax.scatter(X/1e6, Y, color=BLUE, zorder=3)
    for x, y, label in zip(X/1e6, Y, [r'$^{232}\mathrm{U}$', r'$^{234}\mathrm{U}$',
                                      r'$^{238}\mathrm{U}$']):
        ax.annotate(label, (x, y), xytext=(0, 22) if x == X[0]/1e6 else (-10, 22),
                    ha='left' if x == X[0]/1e6 else 'right', textcoords='offset points')
    ax.set(xlabel=r'$E^{-1/2}/(10^6\,\mathrm{J}^{-1/2})$',
           ylabel=r'$\log_{10}(t_{1/2}/\mathrm{s})$')
    ax.set_ylim(Y.min()-.8, Y.max()+1.5)
    ax.grid(False)
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2, frameon=False)
    fig.tight_layout()
    save_figure(fig, P/'第9次作业-fig05.pdf')
    return dict(per_daughter_Z_J_sqrt=per_Z, energies_J=energies.tolist(),
                half_lives_s=half_lives.tolist(),
                fitted_slope_J_sqrt=slope, intercept=intercept, theory_J_sqrt=theory,
                relative_difference=slope/theory-1)


if __name__ == "__main__":
    results = dict(alpha_decay=alpha_decay(), bouncer=bouncer(),
                   half_oscillator=half_oscillator(), stark=stark(),
                   beer=beer(), reflection_integral_checks=over_barrier(),
                   gamow_slope=gamow_slope())
    double_well()
    print(json.dumps(results, ensure_ascii=False, indent=2))
