"""Bound-state illustrations reproduced from the stated dimensionless ratios.

Run: python quantum_bound_states.py from any working directory.
Requires NumPy, SciPy and Matplotlib.
For the delta models u = x/L or x/a, E_* = hbar**2/(m*L**2) or
hbar**2/(m*a**2), and the reduced kinetic operator is -d_u**2/2.
For the truncated oscillator u = x/ell with ell = sqrt(hbar/(m*omega));
the reduced energy is E/(hbar*omega). All plotted amplitudes are
divided by their own maximum absolute value.
Outputs: the adjacent vector PDFs and a JSON record of eigenvalues and norms.
"""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import brentq
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "preamble.py").is_file())
sys.path.insert(0, str(ROOT))
from preamble import COLORS, apply_style, save_figure


def save_states(name, curves, xlabel):
    single = len(curves) == 1
    figsize = (6.8, 2.55) if single else (7.8, 2.85)
    fig, axs = plt.subplots(1, len(curves), figsize=figsize, squeeze=False,
                            sharex=not single, layout="constrained")
    for n, (ax, (u, psi)) in enumerate(zip(axs[0], curves)):
        psi = psi / np.max(np.abs(psi))
        if psi[np.argmax(np.abs(psi))] < 0:
            psi = -psi
        ax.plot(u, psi, color=COLORS[0])
        ax.axhline(0, color=".6", lw=.6)
        ax.axvline(0, color=".75", lw=.5)
        for edge in (-1, 1):
            ax.axvline(edge, color=".5", lw=.55, ls="--")
        ax.set(
            xlabel=xlabel,
            ylabel=r"$\psi/\max|\psi|$" if n == 0 else "",
            ylim=(-.08, 1.12) if single else (-1.15, 1.15),
            xlim=(-2.3, 2.3),
            title=rf"$n={n}$",
            yticks=[0, .5, 1] if single else [-1, 0, 1],
        )
    save_figure(fig, HERE / f"{name}.pdf")


def main():
    apply_style()

    # beta_1*L=2, beta_2*L=4. Match the exact negative-energy solution.
    beta_outer, beta_center = 2.0, 4.0

    def logarithmic_derivative(kappa):
        sh, ch = np.sinh(kappa), np.cosh(kappa)
        return (kappa * sh + (kappa + beta_outer) * ch) / (
            ch + (1 + beta_outer / kappa) * sh
        )

    kappa = brentq(
        lambda k: logarithmic_derivative(k) - beta_center / 2, 1e-8, beta_center / 2
    )
    u = np.linspace(-2.5, 2.5, 2001)
    inside = np.cosh(kappa * (1 - abs(u))) + (
        1 + beta_outer / kappa
    ) * np.sinh(kappa * (1 - abs(u)))
    psi = np.where(abs(u) <= 1, inside, np.exp(-kappa * (abs(u) - 1)))
    save_states("量子力学-wf-23秋-期中-fig01", [(u, psi)], r"$x/L$")

    # V0/E_*=10, V1/E_*=2. Use undivided matching determinants.
    v0, b = 10.0, 2.0

    def det_even(k):
        decay = np.sqrt(2 * v0 - k * k)
        return k * (b + decay) * np.cos(k) + (b * decay - k * k) * np.sin(k)

    def det_odd(k):
        decay = np.sqrt(2 * v0 - k * k)
        return k * np.cos(k) + decay * np.sin(k)

    levels = []
    grid = np.linspace(1e-8, np.sqrt(2 * v0) - 1e-8, 4001)
    for parity, determinant in (("even", det_even), ("odd", det_odd)):
        values = determinant(grid)
        for left, right, fl, fr in zip(grid[:-1], grid[1:], values[:-1], values[1:]):
            if fl * fr < 0:
                k = brentq(determinant, left, right)
                levels.append((k * k / 2 - v0, k, parity))
    levels.sort()
    assert len(levels) == 3
    u = np.linspace(-2.5, 2.5, 2401)
    curves = []
    for energy, k, parity in levels:
        decay = np.sqrt(-2 * energy)
        if parity == "even":
            inner = np.cos(k * abs(u)) + b / k * np.sin(k * abs(u))
            edge = np.cos(k) + b / k * np.sin(k)
            outer = edge * np.exp(-decay * (abs(u) - 1))
        else:
            inner = np.sin(k * u)
            outer = np.sign(u) * np.sin(k) * np.exp(-decay * (abs(u) - 1))
        curves.append((u, np.where(abs(u) <= 1, inner, outer)))
    save_states("量子力学-wf-24秋-期中-fig01", curves, r"$x/a$")

    # a/ell=3, V0/(hbar*omega)=5: solve the full piecewise potential.
    xi = np.linspace(-8, 8, 3201)
    dx = xi[1] - xi[0]
    interior = xi[1:-1]
    potential = np.where(abs(interior) < 3, interior**2 / 2, 5.0)
    energies, states = eigh_tridiagonal(
        1 / dx**2 + potential,
        np.full(len(interior) - 1, -.5 / dx**2),
        select="i",
        select_range=(0, 2),
    )
    assert np.all(energies < 5)
    curves = [(xi / 3, np.r_[0, states[:, n], 0]) for n in range(3)]
    save_states("量子力学-wf-23秋-期中-fig02", curves, r"$x/a$")

    result = {
        "three_delta": {
            "beta_outer_times_L": beta_outer,
            "beta_center_times_L": beta_center,
            "kappa_times_L": kappa,
            "energy_over_hbar2_over_mL2": -kappa**2 / 2,
            "method": "exact jump and decay matching",
        },
        "finite_well_delta": {
            "V0_over_E_star": v0,
            "V1_over_E_star": b,
            "energies_over_E_star": [level[0] for level in levels],
            "parities": [level[2] for level in levels],
            "method": "roots of undivided even and odd matching determinants",
        },
        "finite_harmonic": {
            "a_over_ell": 3,
            "V0_over_hbar_omega": 5,
            "energies_over_hbar_omega": energies.tolist(),
            "grid_spacing_over_ell": dx,
            "method": "centered difference on [-8 ell,8 ell]",
        },
    }
    (HERE / "quantum_bound_states_results.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(json.dumps(result, indent=2))

    # A periodic ring with one attractive point interaction; gamma*L=2.
    gamma = 2.0
    kap = brentq(lambda z: z * np.tanh(z / 2) - gamma, 1e-10, 2 * gamma + 2)
    kr = brentq(lambda z: z * np.tan(z / 2) + gamma,
                np.pi + 1e-10, 2 * np.pi - 1e-10)
    u = np.linspace(-.5, .5, 2001)
    raw = [np.cosh(kap * (abs(u) - .5)), np.cos(kr * (abs(u) - .5)),
           np.sin(2 * np.pi * u)]
    norm2 = [.5 + np.sinh(kap) / (2 * kap), .5 + np.sin(kr) / (2 * kr), .5]
    fig, axs = plt.subplots(1, 3, figsize=(7.8, 2.75), sharex=True,
                            layout="constrained")
    for n, (ax, psi, den) in enumerate(zip(axs, raw, norm2)):
        ax.plot(u, psi / np.sqrt(den), color=COLORS[0])
        ax.axhline(0, color=".6", lw=.6)
        ax.set(xlabel=r"$x/L$", title=rf"$n={n}$", xlim=(-.5, .5))
        if n == 0:
            ax.set_ylabel(r"$\sqrt{L}\,\psi_n$")
    save_figure(fig, HERE / "量子力学-wf-22秋-期中-fig01.pdf")
    assert max(abs(simpson(psi**2 / den, x=u) - 1)
               for psi, den in zip(raw, norm2)) < 2e-11
    result["periodic_delta"] = {
        "gamma_L": gamma,
        "kappa_L": kap,
        "k1_L": kr,
        "eigenvalues_over_hbar2_2mL2": [-kap**2, kr**2, 4 * np.pi**2],
    }
    # Independent grid refinement for the truncated oscillator states.
    refined = []
    for count in [1601, 6401]:
        grid = np.linspace(-8, 8, count)
        step = grid[1] - grid[0]
        inside = grid[1:-1]
        pot = np.where(abs(inside) < 3, inside**2 / 2, 5.)
        vals = eigh_tridiagonal(
            1 / step**2 + pot, np.full(len(inside) - 1, -.5 / step**2),
            select="i", select_range=(0, 2), eigvals_only=True)
        refined.append({"grid_points": count, "energy": vals.tolist()})
    assert np.max(abs(np.array(refined[-1]["energy"]) - energies)) < 8e-5
    result["finite_harmonic"]["grid_refinement"] = refined
    (HERE / "quantum_bound_states_results.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
