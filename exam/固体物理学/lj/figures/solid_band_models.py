"""Reproducible band-edge figures for the LJ historical examination papers.

Run directly with Python; requires NumPy and Matplotlib. All energies are
explicitly normalised by Eg (joule) or E0=e*(1 volt). Depletion profiles use
the integrated uniform-space-charge quadratic S(x). The indirect-band example
is an explicit two-band diagonal path Hamiltonian; it is an educational model,
not a first-principles material prediction.
"""
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'preamble.tex').is_file())
sys.path.insert(0, str(ROOT))
import matplotlib.pyplot as plt
from preamble import COLORS, outside_legend, save_figure


def S(x):
    x = np.asarray(x)
    return np.where(x <= -1, 0,
                    np.where(x < 0, .5 * (x + 1)**2,
                             np.where(x < 1, 1 - .5 * (1 - x)**2, 1)))


def finish(fig, name):
    save_figure(fig, HERE / name)


def edges(ax, x, ec, ef=None):
    ev = ec - 1
    assert np.allclose(ec - ev, 1)
    ax.plot(x, ec, label='$E_c$')
    ax.plot(x, ev, label='$E_v$')
    if ef is not None:
        ax.axhline(ef, color=COLORS[5], ls='--', lw=1,
                   label=r'$E_{\mathrm{F}}$')
    ax.set(xlabel=r'$x/\ell$', ylabel=r'$E/E_g$')
    outside_legend(ax, columns=2, side='top')


def main():
    # Explicit path Hamiltonian for the indirect-gap educational example.
    s = np.linspace(0, 3, 901)
    ev = -.2 * (1 - np.cos(2 * np.pi * s / 3))
    ec = 1 + .2 * (1 - np.cos(2 * np.pi * (s - .6) / 3))
    fig, ax = plt.subplots(figsize=(7.8, 3.2), layout='constrained')
    ax.plot(s, ec, label='$E_c$')
    ax.plot(s, ev, label='$E_v$')
    ax.set(xticks=[0, 1, 2, 3],
           xticklabels=[r'$\Gamma$', '$M$', '$K$', r'$\Gamma$'],
           ylabel=r'$E/E_g$', xlabel='Path parameter $s$', xlim=(0, 3))
    ax.plot(.6, 1, 'o', color=COLORS[0])
    ax.plot(0, 0, 'o', color=COLORS[1])
    ax.annotate('$E_g$', (.6, .5), xytext=(1.04, .5),
                arrowprops={'arrowstyle': '-', 'color': COLORS[5]})
    ax.annotate('', xy=(.6, 1), xytext=(.6, 0),
                arrowprops={'arrowstyle': '<->', 'lw': .8,
                            'color': COLORS[5]})
    outside_legend(ax, columns=2, side='top')
    finish(fig, '固体物理学-lj-15春-期末-fig03.pdf')
    np.savetxt(HERE / '固体物理学-lj-15春-期末-fig03-data.csv',
               np.c_[s, ev, ec], delimiter=',',
               header='path_s,Ev_over_Eg,Ec_over_Eg', comments='')

    # p-n junction, equal depletion widths, Eg used as energy unit.
    x = np.linspace(-2, 2, 801)
    fig, axs = plt.subplots(1, 2, figsize=(8.8, 3.4),
                            layout='constrained')
    for sign, ef in [(-1, .15), (1, .85)]:
        xx = (np.linspace(-2, -.25, 100) if sign < 0
              else np.linspace(.25, 2, 100))
        axs[0].plot(xx, np.ones_like(xx), color=COLORS[0])
        axs[0].plot(xx, np.zeros_like(xx), color=COLORS[1])
        axs[0].plot(xx, ef * np.ones_like(xx), '--', color=COLORS[5], lw=1)
    axs[0].set(title='Before contact', xlabel=r'$x/\ell$',
               ylabel=r'$E/E_g$', ylim=(-.98, 1.43))
    axs[0].text(-1.15, 1.2, 'p')
    axs[0].text(1.05, 1.2, 'n')
    edges(axs[1], x, .85 - .7 * S(x), 0)
    axs[1].set(title='After contact', ylim=(-.98, 1.43))
    axs[1].text(-1.6, 1.2, 'p')
    axs[1].text(1.3, 1.2, 'n')
    for name in ['固体物理学-lj-17春-期末-fig09.pdf',
                 '固体物理学-lj-20春-期末-fig03.pdf']:
        save_figure(fig, HERE / name, close=False)
    plt.close(fig)

    # PNP contacts and a finite positive gate shift, same specified profile.
    x = np.linspace(-3, 3, 1201)
    shape = S((x + 1.25) / .6) - S((x - 1.25) / .6)
    fig, axs = plt.subplots(1, 2, figsize=(8.6, 3.3),
                            layout='constrained')
    for lo, hi, ef in [(-3, -1.5, .15), (-.7, .7, .85), (1.5, 3, .15)]:
        xx = np.linspace(lo, hi, 30)
        axs[0].plot(xx, np.ones_like(xx), color=COLORS[0])
        axs[0].plot(xx, np.zeros_like(xx), color=COLORS[1])
        axs[0].plot(xx, ef + 0 * xx, '--', color=COLORS[5], lw=1)
    axs[0].set(title='Before contact', xlabel=r'$x/\ell$',
               ylabel=r'$E/E_g$', ylim=(-.15, 1.45))
    edges(axs[1], x, .85 - .7 * shape, 0)
    axs[1].set(title='After contact', xlabel=r'$x/\ell$',
               ylim=(-1.0, 1.45))
    for ax in axs:
        for p, lab in [(-2.3, 'P'), (0, 'N'), (2.3, 'P')]:
            ax.text(p, 1.2, lab, ha='center')
    finish(fig, '固体物理学-lj-15春-期末-fig07.pdf')

    fig, ax = plt.subplots(figsize=(7.8, 3.2), layout='constrained')
    edges(ax, x, .35 - .2 * shape)
    ax.set(title=r'Positive gate: $eV_G=0.5E_g$', ylim=(-1.0, .8))
    for p, lab in [(-2.3, 'P'), (0, 'N'), (2.3, 'P')]:
        ax.text(p, .55, lab, ha='center')
    finish(fig, '固体物理学-lj-15春-期末-fig08.pdf')

    # NPN transistor: emitter and collector fixed, base lowered by forward bias.
    x = np.linspace(-2.1, 2.1, 901)
    sl = S((x + .85) / .45)
    sr = S((x - .85) / .45)
    fig, axs = plt.subplots(1, 2, figsize=(8.7, 3.3),
                            layout='constrained')
    for ax, base, title in zip(axs, [1.3, 1.0], ['Cutoff', 'Forward active']):
        ec = .5 + (base - .5) * sl - (base + .1) * sr
        ax.plot(x, ec, label='$E_c$')
        ax.plot(x, ec - 1, label='$E_v$')
        for lo, hi, ef in [(-2.1, -1.35, .4), (-.4, .4, base - .9),
                           (1.35, 2.1, -.2)]:
            ax.plot([lo, hi], [ef, ef], '--', color=COLORS[5], lw=1)
        ax.set(title=title, xlabel=r'$x/\ell$', ylabel=r'$E/E_g$',
               ylim=(-1.85, 1.6))
        for p, lab in [(-1.7, 'N'), (0, 'P'), (1.7, 'N')]:
            ax.text(p, -1.60, lab, ha='center', va='center')
    outside_legend(axs[1], columns=2, side='top')
    finish(fig, '固体物理学-lj-20春-期末-fig04.pdf')

    # Spatial band bending viewed by a hole moving left.
    x = np.linspace(-2, 2, 801)
    ec = 1.2 - .4 * S(x)
    fig, ax = plt.subplots(figsize=(7.8, 3.25), layout='constrained')
    edges(ax, x, ec)
    ax.annotate('Hole drift', xy=(-1.2, -.62), xytext=(1.15, -.62),
                ha='center',
                arrowprops={'arrowstyle': '->', 'color': COLORS[5]})
    ax.set(ylim=(-.9, 1.5))
    finish(fig, '固体物理学-lj-15春-期末-fig05.pdf')

    # Metal/p-type semiconductor/metal: exactly 0.2 V contact potential.
    x = np.linspace(-3, 3, 1201)
    inside = np.abs(x) <= 2
    phi = np.where(np.abs(x) > 2, .2, .2 * np.maximum(np.abs(x) - 1, 0)**2)
    fig, axs = plt.subplots(1, 3, figsize=(8.8, 3.1),
                            layout='constrained', sharex=True)
    axs[0].plot(x, phi)
    axs[0].set(ylabel=r'$\varphi\ (\mathrm{V})$', ylim=(-.04, .38))
    axs[1].plot(x, -phi)
    axs[1].set(ylabel=r'$U_e/E_0$', ylim=(-.29, .06))
    axs[2].plot(x[inside], .9 - phi[inside], label='$E_c$')
    axs[2].plot(x[inside], -.1 - phi[inside], label='$E_v$')
    axs[2].axhline(0, color=COLORS[5], ls='--',
                   label=r'$E_{\mathrm{F}}$')
    axs[2].set(ylabel=r'$E/E_0$', xlabel=r'$x/\ell$')
    axs[2].legend(loc='lower right', frameon=False)
    for ax in axs:
        ax.axvline(-2, color=COLORS[5], ls=':', lw=1)
        ax.axvline(2, color=COLORS[5], ls=':', lw=1)
        ax.set_xlabel(r'$x/\ell$')
    for p, lab in [(-2.5, 'Metal'), (0, 'p-type'), (2.5, 'Metal')]:
        axs[0].text(p, .30, lab, ha='center')
    finish(fig, '固体物理学-lj-14春-期末-fig03.pdf')
    print('Generated 8 vector figures. Egaps exact; all profiles '
          'evaluated from defined functions.')


if __name__ == '__main__':
    main()
