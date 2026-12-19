"""Compute homogeneous van der Waals sound speeds and coexistence endpoints.

Run this file directly with Python 3.10+, NumPy, SciPy and Matplotlib.
Parameters: reduced pressure p/pc = 0.7, 1, 1.3; Cv,m/R = 3/2.
Definitions: t = RTb/a, v = Vm/b, p = Pb^2/a,
speed = c sqrt(Mm b/a). Outputs: identically named PDF and CSV.
The dashed coexistence connection is not a two-phase sound velocity.
"""
from pathlib import Path
import json
import sys

import numpy as np
from scipy.optimize import brentq

ROOT = next(p for p in Path(__file__).resolve().parents if (p / "preamble.py").is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt

TC, PC, GAMMA = 8.0 / 27.0, 1.0 / 27.0, 5.0 / 3.0


def volumes(t, p):
    roots = np.roots([p, -(p + t), 1.0, -1.0])
    return sorted(z.real for z in roots if abs(z.imag) < 1e-7 and z.real > 1.0)


def gibbs(v, t, p):
    return -t * np.log(v - 1.0) - 1.0 / v + p * v


def speed(v, t):
    c2 = GAMMA * t * v * v / (v - 1.0) ** 2 - 2.0 / v
    if c2 <= 0:
        raise ValueError("Nonpositive homogeneous adiabatic modulus.")
    return np.sqrt(c2)


def coexistence(p):
    spinodal = np.roots([p, 0.0, -1.0, 2.0])
    vspin = [z.real for z in spinodal if abs(z.imag) < 1e-8 and z.real > 2.0]
    if len(vspin) != 2:
        raise ValueError("Coexistence requires 0 < p < pc.")
    limits = sorted(2.0 * (v - 1.0) ** 2 / v ** 3 for v in vspin)
    margin = 1e-7 * (limits[1] - limits[0])

    def difference(t):
        roots = volumes(t, p)
        if len(roots) != 3:
            raise ValueError("The coexistence bracket lost three real roots.")
        return gibbs(roots[-1], t, p) - gibbs(roots[0], t, p)

    tb = brentq(difference, limits[0] + margin, limits[1] - margin, xtol=1e-14)
    roots = volumes(tb, p)
    return tb, roots[0], roots[-1]


def main():
    apply_style()
    fig, axes = plt.subplots(1, 3, figsize=(8.4, 3.3), sharey=True, layout="constrained")
    rows = []
    checks = {"model": "van der Waals; Cv,m/R=1.5"}
    residual = 0.0
    for ax, ratio in zip(axes, (0.7, 1.0, 1.3)):
        p = ratio * PC
        if ratio < 1:
            tb, vl, vg = coexistence(p)
            for temperatures, branch in ((np.linspace(0.65 * TC, tb, 651), 0),
                                         (np.linspace(tb, 1.45 * TC, 851), -1)):
                vv = np.array([volumes(t, p)[branch] for t in temperatures])
                cc = np.array([speed(v, t) for v, t in zip(vv, temperatures)])
                ax.plot(temperatures / TC, cc)
                for t, v, c in zip(temperatures, vv, cc):
                    rows.append((ratio, t / TC, v, c))
                    residual = max(residual, abs(p - t / (v - 1) + 1 / v ** 2))
                    assert -t / (v - 1) ** 2 + 2 / v ** 3 < 1e-10
            cl, cg = speed(vl, tb), speed(vg, tb)
            ax.plot((tb / TC,) * 2, (cl, cg), "--", color=COLORS[5], linewidth=1.1)
            ax.plot((tb / TC,) * 2, (cl, cg), "o", color=COLORS[0])
            area = tb * np.log((vg - 1) / (vl - 1)) + 1 / vg - 1 / vl - p * (vg - vl)
            assert abs(area) < 1e-10
            checks["coexistence"] = {"T_over_Tc": tb / TC, "v_liquid": vl,
                                      "v_gas": vg, "c_liquid": cl, "c_gas": cg,
                                      "Maxwell_area_residual": area}
        else:
            temperatures = np.unique(np.r_[np.linspace(.65 * TC, 1.45 * TC, 1701), TC])
            vv = [3.0 if ratio == 1.0 and t == TC
                  else min(volumes(t, p), key=lambda v: gibbs(v, t, p)) for t in temperatures]
            cc = [speed(v, t) for v, t in zip(vv, temperatures)]
            ax.plot(temperatures / TC, cc)
            for t, v, c in zip(temperatures, vv, cc):
                rows.append((ratio, t / TC, v, c))
                residual = max(residual, abs(p - t / (v - 1) + 1 / v ** 2))
                assert -t / (v - 1) ** 2 + 2 / v ** 3 < 1e-9
        ax.set_title(fr"$p/p_c={ratio:g}$")
        ax.set_xlabel(r"$T/T_c$")
        ax.set_xlim(.65, 1.45)
        ax.set_xticks([.7, 1.0, 1.3])
        ax.grid(alpha=.18)
    axes[0].set_ylabel(r"$c\sqrt{M_m b/a}$")
    axes[1].plot(1, 2 / 3, "o", color=COLORS[1])
    assert abs(speed(3.0, TC) - 2 / 3) < 1e-14
    assert residual < 1e-10
    stem = Path(__file__).with_suffix("")
    np.savetxt(stem.with_suffix(".csv"), np.array(rows), delimiter=",",
               header="p_over_pc,T_over_Tc,molar_volume_over_b,c_sqrt_Mmb_over_a", comments="")
    save_figure(fig, stem.with_suffix(".pdf"))
    checks.update({"rows": len(rows), "maximum_eos_residual": residual,
                   "critical_speed": speed(3.0, TC)})
    print(json.dumps(checks, indent=2))


if __name__ == "__main__":
    main()
