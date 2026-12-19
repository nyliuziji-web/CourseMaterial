"""Normalized eigenstates of a central delta potential in a hard-wall box.

Run: python centered_delta_well.py from any working directory.
Requires NumPy, SciPy and Matplotlib.
u = x/a, gamma = m*alpha*a/hbar^2, E_* = hbar^2/(2*m*a^2).
Outputs: the adjacent vector PDF and a JSON record of eigenvalues and norms.
"""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / "preamble.py").is_file())
sys.path.insert(0, str(ROOT))
from preamble import COLORS, apply_style, outside_legend, save_figure


def state(u, gamma, repulsive=False):
    if repulsive:
        k = brentq(lambda k: k / np.tan(k) + gamma,
                   np.pi / 2 + 1e-12, np.pi - 1e-12)
    elif gamma < 1:
        k = brentq(lambda k: k / np.tan(k) - gamma, 1e-6, np.pi / 2 - 1e-12)
    elif gamma == 1:
        return np.sqrt(1.5) * (1 - abs(u)), 0.0
    else:
        kappa = brentq(lambda k: k / np.tanh(k) - gamma, 1e-6, 2 * gamma)
        wave = np.sinh(kappa * (1 - abs(u)))
        norm = np.sqrt(np.sinh(2 * kappa) / (2 * kappa) - 1)
        return wave / norm, -kappa * kappa
    wave = np.sin(k * (1 - abs(u)))
    return wave / np.sqrt(1 - np.sin(2 * k) / (2 * k)), k * k


def main():
    apply_style()
    u = np.linspace(-1, 1, 4001)
    fig, axs = plt.subplots(1, 3, figsize=(8.0, 3.15), sharex=True)
    records = []
    for gamma, linestyle, color in zip((0.5, 1.0, 2.0),
                                       ("-", "--", "-."), COLORS):
        wave, energy = state(u, gamma)
        axs[0].plot(u, wave, ls=linestyle, color=color,
                    label=rf"$\gamma a={gamma:g}$")
        records.append({"attractive": True, "gamma_a": gamma,
                        "E_Estar": energy,
                        "norm": float(simpson(wave * wave, x=u))})
    wave, energy = state(u, 2.0, True)
    axs[1].plot(u, wave, color=COLORS[0], label=r"$\gamma a=2$")
    axs[1].plot(u, abs(np.sin(np.pi * u)), ls="--", color=COLORS[1],
                label=r"$\gamma a\to\infty$")
    records.append({"attractive": False, "gamma_a": 2.0, "E_Estar": energy,
                    "norm": float(simpson(wave * wave, x=u))})
    axs[2].plot(u, np.sin(np.pi * u), color=COLORS[2],
                label=r"$E_1/E_*=\pi^2$")
    fig.subplots_adjust(left=.075, right=.99, top=.90, bottom=.45, wspace=.28)
    for ax, title in zip(axs, ("Attractive", "Repulsive", "First excited")):
        ax.axhline(0, color=".6", lw=.6)
        ax.set(xlabel=r"$x/a$", title=title, xlim=(-1, 1))
        center = (ax.get_position().x0 + ax.get_position().x1) / 2
        outside_legend(ax, columns=1, side="bottom",
                       bbox_to_anchor=(center, 0.28),
                       bbox_transform=fig.transFigure)
    axs[0].set_ylabel(r"$\sqrt{a}\,\psi$")
    for record in records:
        assert abs(record["norm"] - 1) < 1e-10
    save_figure(fig, HERE / "量子力学-cqh-22春-期中-fig01.pdf")
    (HERE / "centered_delta_well_results.json").write_text(
        json.dumps(records, indent=2) + "\n")
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()
