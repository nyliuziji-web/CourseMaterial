"""Real hydrogen 2p orbitals: exact isodensity surfaces rendered in Python.

Run from any directory: python chapter4_orbitals.py
Use --check-only to check density and normalization without plotting.
Coordinates X,Y,Z mean x/a,y/a,z/a; density means a**3 |psi|**2.
On one lobe, q=+/-sqrt(32*pi*level)*exp(R/2), transverse**2=R**2-q**2.
The axial endpoints solve R**2 exp(-R)=32*pi*level, avoiding voxel errors.
Requires NumPy, SciPy and Matplotlib. Output is a vector PDF.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

BASE = Path(__file__).resolve().parent.parent
PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, FONT_SIZE, apply_style, save_figure, style_3d
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

LEVEL = .001
DOMAIN = 8.


def radial_limits(level=LEVEL):
    """Two roots exist iff the level is below the maximum density."""
    if not 0 < level < np.exp(-2)/(8*np.pi):
        raise ValueError('level must be between zero and exp(-2)/(8*pi)')
    target = 32*np.pi*level
    f = lambda radius: radius**2*np.exp(-radius)-target
    upper = 4.
    while f(upper) > 0:
        upper *= 2
    return (brentq(f, 0., 2., xtol=1e-13),
            brentq(f, 2., upper, xtol=1e-13))


def lobe(axis, sign, level=LEVEL, radial_points=96, angular_points=72):
    if axis not in (0, 1, 2) or sign not in (-1, 1):
        raise ValueError('axis is 0,1,2 and sign is -1 or +1')
    inner, outer = radial_limits(level)
    t = np.linspace(0, np.pi/2, radial_points)
    radius, angle = np.meshgrid(inner+(outer-inner)*np.sin(t)**2,
                               np.linspace(0, 2*np.pi, angular_points),
                               indexing='ij')
    axial = np.sqrt(32*np.pi*level)*np.exp(radius/2)
    transverse = np.sqrt(np.maximum(radius**2-axial**2, 0))
    xyz = [None, None, None]
    xyz[axis] = sign*axial
    other = [j for j in range(3) if j != axis]
    xyz[other[0]] = transverse*np.cos(angle)
    xyz[other[1]] = transverse*np.sin(angle)
    return tuple(xyz)


def verify():
    residual = 0.
    for axis in range(3):
        for sign in (-1, 1):
            xyz = lobe(axis, sign)
            radius = np.sqrt(sum(q*q for q in xyz))
            rho = xyz[axis]**2*np.exp(-radius)/(32*np.pi)
            residual = max(residual, float(np.max(np.abs(rho-LEVEL))))
            assert np.all(sign*xyz[axis] >= 0)
            assert max(np.max(np.abs(q)) for q in xyz) < DOMAIN
    # Independent spherical integration; cos(theta)^2 supplies the angular part.
    angular = quad(lambda t: np.cos(t)**2*np.sin(t), 0, np.pi)[0]*2*np.pi
    radial = quad(lambda r: r**4*np.exp(-r), 0, np.inf)[0]
    norm = angular*radial/(32*np.pi)
    assert residual < 2e-14 and abs(norm-1) < 1e-11
    return {'density_level': LEVEL, 'radial_endpoints': radial_limits(),
            'max_density_residual': residual, 'integrated_norm': norm,
            'all_six_lobes_inside_requested_cube': True}


def render(output):
    apply_style()
    fig = plt.figure(figsize=(8.5, 5.2))
    for axis, label in enumerate('xyz'):
        ax = fig.add_subplot(1, 3, axis+1, projection='3d')
        for sign, color in ((1, COLORS[0]), (-1, COLORS[1])):
            ax.plot_surface(*lobe(axis, sign), color=color, linewidth=0,
                            rstride=1, cstride=1, alpha=.94,
                            antialiased=False, rasterized=False)
        ax.set(xlim=(-DOMAIN, DOMAIN), ylim=(-DOMAIN, DOMAIN),
               zlim=(-DOMAIN, DOMAIN), xlabel=r'$x/a$', ylabel=r'$y/a$',
               zlabel=r'$z/a$', title=rf'$p_{label}$',
               xticks=[-4, 0, 4], yticks=[-4, 0, 4], zticks=[-4, 0, 4])
        style_3d(ax)
        ax.tick_params(labelsize=FONT_SIZE)
        ax.set_box_aspect((1, 1, 1))
    fig.legend(handles=[Patch(facecolor=COLORS[0], label=r'$\psi>0$'),
                        Patch(facecolor=COLORS[1], label=r'$\psi<0$')],
               loc='lower center', bbox_to_anchor=(.5, .015),
               ncol=2, frameon=False, fontsize=FONT_SIZE)
    # Each 3D axes needs an exterior strip for its projected z label.
    fig.subplots_adjust(left=.01, right=.94, bottom=.17, top=.92, wspace=.42)
    save_figure(fig, output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true')
    parser.add_argument('--output', type=Path,
                        default=BASE/'figures/第4章-三维空间中的量子力学-fig07.pdf')
    args = parser.parse_args()
    print(json.dumps(verify(), indent=2))
    if not args.check_only:
        render(args.output)


if __name__ == '__main__':
    main()
