"""Cosine-potential band from Hermitian covariant second differences."""
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh

PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, apply_style, save_figure
import matplotlib.pyplot as plt

apply_style()
OUT = Path(__file__).resolve().parent


def lowest(qbar, n):
    # qbar=qa/pi; energy in E_R=pi^2*hbar^2/(2*m*a^2).
    j = np.arange(n)
    t = n*n/np.pi**2
    h = np.diag(2*t+np.cos(2*np.pi*j/n)).astype(complex)
    for k in range(n):
        h[k, (k+1) % n] = -t*np.exp(1j*np.pi*qbar/n)
        h[(k+1) % n, k] = -t*np.exp(-1j*np.pi*qbar/n)
    return eigh(h, subset_by_index=[0, 0], check_finite=False)[0][0]


if __name__ == '__main__':
    q = np.linspace(-1, 1, 161)
    es = np.array([lowest(z, 128) for z in q])
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    ax.plot(q, es, color=COLORS[0])
    ax.set(xlabel=r'$qa/\pi$', ylabel=r'$E_1(q)/E_R$', xlim=(-1, 1))
    ax.set_xticks([-1, -.5, 0, .5, 1])
    ax.grid(alpha=.2)
    fig.tight_layout()
    save_figure(fig, OUT/'第6次作业-fig01.pdf')
    for q0 in [0, .5, 1]:
        print(q0, lowest(q0, 128), lowest(q0, 256))
