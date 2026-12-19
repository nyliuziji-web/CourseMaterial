"""Equal-scale plot of |(z+1)^2+1|<1 for homework 7, question 4.

Run directly with Python; requires NumPy and Matplotlib and the TeX
environment described in README.md.
"""
from pathlib import Path
import sys
import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = next(p for p in OUT.parents if (p / 'preamble.tex').is_file())
sys.path.insert(0, str(ROOT))
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from preamble import COLORS, save_figure

BLUE = COLORS[0]
GRAY = COLORS[5]
FILL = tuple(c + (1 - c) * .78 for c in to_rgb(BLUE))

fig, ax = plt.subplots(figsize=(3.1, 3.8), layout='constrained')
for start in [np.pi / 4, 5 * np.pi / 4]:
    t = np.linspace(start, start + np.pi / 2, 1201)
    r = np.sqrt(np.maximum(0, -2 * np.cos(2 * t)))
    x = -1 + r * np.cos(t)
    y = r * np.sin(t)
    assert np.max(np.abs(np.abs((x + 1 + 1j * y)**2 + 1) - 1)) < 1e-12
    ax.fill(x, y, color=FILL)
    ax.plot(x, y, '--', color=BLUE, lw=1.6)
ax.axhline(0, color=GRAY, lw=.8)
ax.axvline(-1, color=GRAY, lw=.8)
ax.set(xlim=(-2.15, .15), ylim=(-1.6, 1.6),
       xlabel=r'$\operatorname{Re}z$', ylabel=r'$\operatorname{Im}z$')
ax.set_aspect('equal')
ax.set_xticks([-2, -1.5, -1, -.5, 0])
ax.set_yticks([-1.5, -1, -.5, 0, .5, 1, 1.5])
save_figure(fig, OUT / '第7次作业-fig01.pdf')
