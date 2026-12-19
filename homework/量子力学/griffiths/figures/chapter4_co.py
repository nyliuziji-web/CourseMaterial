"""CO rigid-rotor line positions.

Be and alpha_e have units 1/m. Equal line heights indicate positions only.
"""
from pathlib import Path
import json
import sys

import numpy as np
from scipy import constants as c

PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, apply_style, save_figure
import matplotlib.pyplot as plt

apply_style()
P = Path(__file__).resolve().parent
BLUE, ORANGE = COLORS[0], COLORS[1]


def main():
    Be, alpha_e = 193.128087, 1.750441
    B0 = Be-alpha_e/2
    spacing = 2*c.c*B0
    mC, mO = 1.99264688e-26, 2.65601806e-26
    mu = mC*mO/(mC+mO)
    I = c.hbar/(2*np.pi*spacing)
    length = np.sqrt(I/mu)
    js = np.arange(1, 5)
    freq = js*spacing
    fig, ax = plt.subplots(figsize=(7.4, 3.3))
    ax.vlines(freq/1e11, 0, 1, color=BLUE, lw=2)
    for j, x in zip(js, freq):
        ax.text(x/1e11, 1.05, rf'${j}\to {j-1}$', ha='center')
    ax.annotate('', xy=(freq[0]/1e11, .45), xytext=(freq[1]/1e11, .45),
                arrowprops=dict(arrowstyle='<->', color=ORANGE))
    ax.text((freq[0]+freq[1])/2e11, .5, r'$\Delta\nu$', ha='center', color=ORANGE)
    ax.set(xlabel=r'$\nu/(10^{11}\,\mathrm{Hz})$', xlim=(.5, 5.15),
           ylim=(0, 1.28), yticks=[])
    ax.spines['left'].set_visible(False)
    fig.tight_layout()
    save_figure(fig, P/'第4次作业-fig02.pdf')
    print(json.dumps(dict(Be_per_m=Be, alpha_e_per_m=alpha_e, B0_per_m=B0,
                          frequency_Hz=freq.tolist(), spacing_Hz=spacing,
                          reduced_mass_kg=mu, inertia_kg_m2=I,
                          bond_length_m=length), indent=2))


if __name__ == "__main__":
    main()
