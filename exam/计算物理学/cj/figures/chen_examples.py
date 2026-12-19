"""Reproduce the 2023 two explanatory figures (NumPy, Matplotlib).

Run from any directory: python chen_examples.py.
The bias/variance curves are an explicit illustrative model, not measured data.
The Gaussian-process panel uses the actual three observations and kernel in
question 12, and checks the posterior by an independent block-Gaussian solve.
"""
from pathlib import Path
import sys
import json
import numpy as np

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.tex').exists())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent


def kernel(x, y, length=.7):
    if length <= 0:
        raise ValueError('Kernel length must be positive')
    return np.exp(-.5 * ((np.asarray(x)[:, None] - np.asarray(y)[None, :]) / length) ** 2)


def main():
    apply_style()
    c = np.linspace(0, 1, 301)
    bias = .95 * np.exp(-4 * c)
    variance = .03 + 1.1 * c * c
    noise = np.full_like(c, .12)
    fig, ax = plt.subplots(figsize=(7.2, 4.8), layout='constrained')
    ax.plot(c, bias, label='Squared bias', color=COLORS[0])
    ax.plot(c, variance, label='Variance', color=COLORS[1])
    ax.plot(c, noise, label='Irreducible noise', ls='--', color=COLORS[5])
    ax.plot(c, bias + variance + noise, label='Test MSE', color=COLORS[3])
    ax.set(xlabel='Model complexity (illustrative)',
           ylabel='Mean squared error (a.u.)', xlim=(0, 1), ylim=(0, 1.3))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(ncol=2, loc='lower center', bbox_to_anchor=(.5, 1.01))
    save_figure(fig, OUT / '计算物理学-cj-23春-期末-fig01.pdf')

    x = np.array([-1., 0., .8])
    y = np.array([.4, -.3, .7])
    noise_sd = .1
    xs = np.linspace(-2.4, 2.4, 401)
    C = kernel(x, x) + noise_sd ** 2 * np.eye(3)
    L = np.linalg.cholesky(C)
    alpha = np.linalg.solve(L.T, np.linalg.solve(L, y))
    Ksx = kernel(xs, x)
    mean = Ksx @ alpha
    v = np.linalg.solve(L, Ksx.T)
    var = 1 - np.einsum('ij,ij->j', v, v)
    assert var.min() > -1e-12
    reference = kernel(xs, x) @ np.linalg.solve(C, y)
    assert np.max(np.abs(reference - mean)) < 5e-15
    full_cov = kernel(xs, xs) - Ksx @ np.linalg.solve(C, Ksx.T)
    assert np.max(np.abs(np.diag(full_cov) - var)) < 5e-15
    assert np.linalg.eigvalsh(full_cov).min() > -5e-12
    sd = np.sqrt(np.maximum(var, 0))
    fig, ax = plt.subplots(figsize=(7.2, 4.9), layout='constrained')
    ax.fill_between(xs, mean - 2 * sd, mean + 2 * sd, color=COLORS[0], alpha=.18,
                    label=r'Latent function: $\pm2$ s.d.')
    ax.plot(xs, mean, color=COLORS[0], label='Posterior mean')
    ax.errorbar(x, y, yerr=noise_sd, fmt='o', color=COLORS[1], capsize=3,
                label='Data: noise s.d.')
    ax.axhline(0, color=COLORS[5], lw=.6, ls=':')
    ax.set(xlabel='$x$', ylabel='$f(x)$', xlim=(-2.4, 2.4), ylim=(-2.15, 2.3))
    ax.legend(loc='lower center', bbox_to_anchor=(.5, 1.01), ncol=2)
    save_figure(fig, OUT / '计算物理学-cj-23春-期末-fig02.pdf')
    print(json.dumps({
        'training_covariance_min_eigenvalue': float(np.linalg.eigvalsh(C)[0]),
        'posterior_variance_min': float(var.min()),
        'mean_independent_error': float(np.max(np.abs(reference - mean))),
        'bias_variance_is_illustrative': True,
    }, indent=2))


if __name__ == '__main__':
    main()
