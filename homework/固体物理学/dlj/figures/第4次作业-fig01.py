"""Diamond-lattice bond-stretch/bond-angle phonons and FCC Brillouin zone.

Run directly with Python: python 第4次作业-fig01.py [--mesh 48].
Requires NumPy, SciPy, Matplotlib. All mechanical parameters below use SI.
The model is illustrative crystalline silicon, not a fit to measured phonons.
U = Kr/2 sum_unique_bonds [n_ij.(u_j-u_i)]^2
  + Kb/2 sum_centres sum_j<k [n_ik.(u_j-u_i)+n_ij.(u_k-u_i)]^2.
Four nearest neighbours per diamond site; two sites per primitive cell.
Outputs vector PDF and the evaluated, six-mode-normalised DOS as CSV.
"""
from pathlib import Path
from itertools import combinations, permutations, product
import argparse
import sys
import numpy as np
from scipy.ndimage import gaussian_filter1d

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'preamble.tex').is_file())
sys.path.insert(0, str(ROOT))
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d import proj3d
from preamble import COLORS, save_figure, style_3d

A = 5.43e-10  # conventional lattice constant, m
M = 4.6637e-26  # mass per silicon atom, kg
KR = 50.0  # bond-stretch coefficient, N/m
KB = 10.0  # bond-angle coefficient as defined in docstring, N/m
W0 = 1.0e13  # angular-frequency axis scale, s^-1
avec = A / 2 * np.array([[0, 1, 1], [1, 0, 1], [1, 1, 0]], float)
bvec = 2 * np.pi * np.linalg.inv(avec).T
translations = np.vstack([np.zeros(3), -avec])
tau = A / 4 * np.ones(3)
nvec = (translations + tau) / (np.sqrt(3) * A / 4)


def dynamical(q):
    q = np.atleast_2d(q)
    phase = np.exp(1j * q @ translations.T)
    dyn = np.zeros((len(q), 6, 6), complex)

    def add(row, coef):
        nonlocal dyn
        dyn += coef / M * row.conj()[:, :, None] * row[:, None, :]

    for j in range(4):
        row = np.zeros((len(q), 6), complex)
        row[:, :3] = -nvec[j]
        row[:, 3:] = phase[:, j, None] * nvec[j]
        add(row, KR)
    for j, k in combinations(range(4), 2):
        row = np.zeros((len(q), 6), complex)
        row[:, :3] = -(nvec[j] + nvec[k])
        row[:, 3:] = (phase[:, j, None] * nvec[k]
                      + phase[:, k, None] * nvec[j])
        add(row, KB)
        row = np.zeros((len(q), 6), complex)
        row[:, 3:] = nvec[j] + nvec[k]
        row[:, :3] = (-phase[:, j, None].conj() * nvec[k]
                      - phase[:, k, None].conj() * nvec[j])
        add(row, KB)
    return dyn


def sample(mesh):
    f = (np.arange(mesh) + .5) / mesh - .5
    grid = np.array(np.meshgrid(f, f, f, indexing='ij')).reshape(3, -1).T
    vals = []
    for part in np.array_split(grid, max(1, len(grid) // 4096)):
        d = dynamical(part @ bvec)
        eig = np.linalg.eigvalsh(d)
        assert eig.min() > -1e-11 * np.max(eig)
        vals.append(np.sqrt(np.maximum(eig, 0)) / W0)
    return np.concatenate(vals).ravel()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--mesh', type=int, default=48)
    args = parser.parse_args()
    if args.mesh < 12:
        parser.error('mesh must be at least 12')
    gamma = np.linalg.eigvalsh(dynamical([[0, 0, 0]])[0])
    assert np.max(np.abs(gamma[:3])) < 1e-12 * np.max(gamma)
    assert np.ptp(gamma[3:]) < 1e-12 * np.max(gamma)
    # A rigid infinitesimal rotation has no bond stretch or angle change.
    rot = np.array([[0, -.3, .2], [.3, 0, -.1], [-.2, .1, 0]])
    delta = nvec @ rot.T
    assert np.max(np.abs(np.sum(nvec * delta, axis=1))) < 1e-14
    for j, k in combinations(range(4), 2):
        assert abs(nvec[k] @ delta[j] + nvec[j] @ delta[k]) < 1e-14
    coarse = sample(max(12, args.mesh // 2))
    fine = sample(args.mesh)
    edge = np.linspace(0, 1.04 * max(fine.max(), coarse.max()), 361)
    width = edge[1] - edge[0]
    centres = (edge[:-1] + edge[1:]) / 2

    def dos(data):
        hist = np.histogram(data, bins=edge)[0] * 6 / (len(data) * width)
        # Gaussian broadening of 0.02*omega_max; reflect at endpoints.
        return gaussian_filter1d(hist, .02 * fine.max() / width,
                                 mode='reflect')

    gf, gc = dos(fine), dos(coarse)
    assert abs(gf.sum() * width - 6) < 1e-12
    moment_error = abs(np.mean(fine**2) - np.mean(coarse**2)) / np.mean(fine**2)
    assert moment_error < 1e-10
    change = np.sum(np.abs(gf - gc)) * width / 6
    np.savetxt(HERE / '第4次作业-fig01-data.csv',
               np.c_[centres, gf], delimiter=',',
               header='omega_over_1e13_s_inv,modes_per_cell_per_scaled_frequency',
               comments='')
    fig = plt.figure(figsize=(9.8, 3.7), layout='constrained')
    ax = fig.add_subplot(121)
    ax.plot(centres, gf)
    ax.set(xlabel=r'$\omega/(10^{13}\,\mathrm{s}^{-1})$',
           ylabel=r'$g_{\mathrm{cell}}(\omega)\,\omega_0$',
           xlim=(0, edge[-1]), ylim=(0, None))
    ax.set_title('Diamond harmonic model')
    ax.text(.04, .88, '6 modes / cell', transform=ax.transAxes, va='top')
    bz = fig.add_subplot(122, projection='3d')
    bz.set_proj_type('ortho')
    vertices = np.unique(np.array([
        np.array(p) * np.array(s)
        for p in permutations([0, 1, 2])
        for s in product([-1, 1], repeat=3)]), axis=0) / 2
    for i, j in combinations(range(len(vertices)), 2):
        if np.isclose(np.linalg.norm(vertices[i] - vertices[j]), 1 / np.sqrt(2)):
            bz.plot(*vertices[[i, j]].T, color=COLORS[5], lw=1)
    pts = {r'$\Gamma$': (0, 0, 0), '$X$': (1, 0, 0),
           '$L$': (.5, .5, .5), '$W$': (1, .5, 0)}
    for pt in pts.values():
        bz.scatter(*pt, s=12, color=COLORS[0])
    bz.set(xlim=(-1.2, 1.2), ylim=(-1.2, 1.2), zlim=(-1.2, 1.2),
           xticks=[], yticks=[], zticks=[], title='FCC first Brillouin zone')
    bz.set_box_aspect((1, 1, 1))
    style_3d(bz, elevation=20, azimuth=-56)
    bz.set_axis_off()
    offsets = {r'$\Gamma$': (-4, -12), '$X$': (34, -22),
               '$L$': (18, 24), '$W$': (34, 10)}
    for label, pt in pts.items():
        xp, yp, _ = proj3d.proj_transform(*pt, bz.get_proj())
        bz.annotate(label, xy=(xp, yp), xytext=offsets[label],
                    textcoords='offset points', ha='center', va='center',
                    arrowprops=None if 'Gamma' in label else dict(
                        arrowstyle='-', color=COLORS[5], lw=1,
                        shrinkA=5, shrinkB=4))
    save_figure(fig, HERE / '第4次作业-fig01.pdf')
    print('Gamma omega/W0:', np.sqrt(np.maximum(gamma, 0)) / W0)
    print('DOS integral:', gf.sum() * width,
          'relative second-moment mesh error:', moment_error,
          'broadened DOS L1 change:', change)


if __name__ == '__main__':
    main()
