"""Reproduce the two strict inequality regions in homework 1, question 4.

Run directly with Python; requires NumPy and Matplotlib and the TeX
environment described in README.md. Dashed blue curves mark excluded
boundaries; the plotting window truncates the unbounded region. Run from any
working directory to write the two PDFs.
"""
from pathlib import Path
import sys
import numpy as np

OUT = Path(__file__).resolve().parent
ROOT = next(p for p in OUT.parents if (p / 'preamble.tex').is_file())
sys.path.insert(0, str(ROOT))
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle, Rectangle
from preamble import COLORS, save_figure

BLUE = COLORS[0]
GRAY = COLORS[5]
FILL = tuple(c + (1 - c) * .78 for c in to_rgb(BLUE))


def setup(xlim, ylim, figsize):
    fig, ax = plt.subplots(figsize=figsize, layout='constrained')
    ax.set(xlim=xlim, ylim=ylim,
           xlabel=r'$\operatorname{Re}z$', ylabel=r'$\operatorname{Im}z$')
    ax.set_aspect('equal')
    ax.axhline(0, color=GRAY, lw=.8, zorder=3)
    ax.axvline(0, color=GRAY, lw=.8, zorder=3)
    return fig, ax


R = np.sqrt(2.)
fig, ax = setup((-2.55, 2.55), (-1.6, 1.6), (4.9, 3.05))
for x in [-1, 1]:
    ax.add_patch(Circle((x, 0), R, facecolor=FILL, edgecolor='none', zorder=0))
x = np.linspace(1 - R, R - 1, 501)
y = np.sqrt(np.maximum(0, 2 - (np.abs(x) + 1)**2))
ax.fill_between(x, -y, y, facecolor=ax.get_facecolor(), zorder=1)
t = np.linspace(0, 2 * np.pi, 901)
for x in [-1, 1]:
    # Every plotted boundary satisfies the original equality.
    boundary = x + R * np.cos(t) + 1j * R * np.sin(t)
    assert np.max(np.abs(np.abs(1 - boundary**2) - np.abs(2 * boundary))) < 1e-12
    ax.plot(x + R * np.cos(t), R * np.sin(t), '--', color=BLUE, lw=1.6,
            zorder=4)
    ax.plot(x, 0, '.', color=GRAY, zorder=5)
ax.set_xticks([-2, -1, 0, 1, 2])
ax.set_yticks([-1, 0, 1])
save_figure(fig, OUT / '第1次作业-fig01.pdf')

fig, ax = setup((-.65, 3.35), (-2.1, 2.1), (3.55, 3.7))
ax.add_patch(Rectangle((0, -2.1), 3.35, 4.2, facecolor=FILL,
                       edgecolor='none', zorder=0))
ax.add_patch(Circle((1, 0), R, facecolor=ax.get_facecolor(),
                    edgecolor='none', zorder=1))
t = np.linspace(-3 * np.pi / 4, 3 * np.pi / 4, 701)
ax.plot(1 + R * np.cos(t), R * np.sin(t), '--', color=BLUE, lw=1.6, zorder=4)
ax.plot([0, 0], [1, 2.1], '--', color=BLUE, lw=1.6, zorder=4)
ax.plot([0, 0], [-2.1, -1], '--', color=BLUE, lw=1.6, zorder=4)
for a, b in [((3.30, 1.8), (2.8, 1.8)), ((.55, 2.02), (.55, 1.7)),
             ((.55, -2.02), (.55, -1.7))]:
    ax.annotate('', xy=a, xytext=b,
                arrowprops=dict(arrowstyle='->', color=BLUE, lw=1))
ax.set_xticks([0, 1, 2, 3])
ax.set_yticks([-2, -1, 0, 1, 2])
save_figure(fig, OUT / '第1次作业-fig02.pdf')
