"""Momentum distributions for localized and travelling wave packets."""

def main():
    from pathlib import Path
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import sys
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import apply_style, save_figure, style_3d
    apply_style()

    P = Path(__file__).resolve().parent
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 7.1))
    for ax, n in zip(axes.flat, [1, 2, 5, 10]):
        b = n*np.pi
        q = np.linspace(-b-12, b+12, 1800)
        # Integrate the two exponential components of sin(n*pi*x/a) analytically.
        # np.sinc removes the apparent poles at q=+-n*pi automatically.
        I = (np.exp(-.5j*(q-b))*np.sinc((q-b)/(2*np.pi))
             - np.exp(-.5j*(q+b))*np.sinc((q+b)/(2*np.pi)))/(2j)
        ax.plot(q, np.abs(I)**2/np.pi)
        ax.axvline(-b, color='.6', ls=':', lw=.8)
        ax.axvline(b, color='.6', ls=':', lw=.8)
        ax.set(xlabel=r'$pa/\hbar$', ylabel=r'$(\hbar/a)|\Phi_n(p)|^2$', title=f'$n={n}$')
    fig.tight_layout()
    save_figure(fig, P/'第3章-形式理论-fig01.pdf', close=False)
    plt.close(fig)

    fig, ax = plt.subplots(1, 2, figsize=(9.0, 5))
    ax[0].plot([-1.5, -1, -1, 1, 1, 1.5], [0, 0, .5, .5, 0, 0])
    ax[0].set(xlabel=r'$x/L$', ylabel=r'$L|\psi(x)|^2$', ylim=(-.03, .65))
    q = np.linspace(-4*np.pi, 4*np.pi, 1500)
    ax[1].plot(q, np.sinc(q/np.pi)**2/np.pi)
    for x in [-np.pi, np.pi]:
        ax[1].axvline(x, color='.5', ls=':', lw=.8)
    ax[1].set(xlabel=r'$(p-p_0)L/\hbar$', ylabel=r'$(\hbar/L)|\Phi(p)|^2$')
    fig.tight_layout()
    save_figure(fig, P/'第3章-形式理论-fig02.pdf', close=False)
    plt.close(fig)

if __name__ == "__main__":
    main()
