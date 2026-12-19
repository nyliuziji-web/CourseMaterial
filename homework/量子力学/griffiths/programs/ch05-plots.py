r"""Two-particle probabilities, marginal distributions and energy bands.

Run: python ch05-plots.py
Dependencies: NumPy, SciPy, Matplotlib and the root preamble.py.
--check-only runs normalization, moments, dispersion and state-count checks.
Plot coordinates are dimensionless; dimensional values in ch05-results.json
use SI. PDF figures are written to the adjacent figures directory.
"""
from pathlib import Path
import argparse
import json
import sys
import numpy as np
from scipy.integrate import quad, trapezoid
from scipy.optimize import brentq
from scipy import constants as c

BASE = Path(__file__).resolve().parent.parent
PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import COLORS, apply_style, save_figure, style_3d
import matplotlib.pyplot as plt


def joint_densities(x, y):
    """b**2 |Psi|**2, with x=x1/b and y=x2/b, in D,B,F order."""
    gaussian = np.exp(-x*x-y*y)/np.pi
    return (2*y*y*gaussian, (x+y)**2*gaussian, (x-y)**2*gaussian)


def distance_densities(s):
    """b*P(s_physical) for nonnegative s=s_physical/b, in D,B,F order."""
    boson = np.sqrt(2/np.pi)*np.exp(-s*s/2)
    fermion = s*s*boson
    return ((boson+fermion)/2, boson, fermion)


def number_density(x):
    return (1+2*x*x)*np.exp(-x*x)/np.sqrt(np.pi)


def Fpos(z, beta):
    # np.sinc(t)=sin(pi*t)/(pi*t), including its continuous value at zero.
    return np.cos(z)+beta*np.sinc(z/np.pi)


def Fneg(u, beta):
    u = np.asarray(u, dtype=float)
    ratio = np.ones_like(u)
    np.divide(np.sinh(u), u, out=ratio, where=(u != 0))
    return np.cosh(u)+beta*ratio


def band_intervals(beta=1., maximum_energy=30.):
    """Allowed positive-energy intervals for a repulsive delta lattice.

    Work in z=ka=sqrt(2*epsilon). Locate every crossing of F(z)=+/-1,
    include exact z=n*pi edges, and classify each intervening interval.
    Each returned interval is plotted separately, so gaps cannot be bridged.
    """
    if beta < 0 or maximum_energy <= 0:
        raise ValueError('this routine requires beta>=0 and maximum_energy>0')
    zmax = np.sqrt(2*maximum_energy)
    grid = np.unique(np.r_[np.linspace(0, zmax, 3001),
                           np.arange(1, int(zmax/np.pi)+1)*np.pi])
    edges = [0., zmax]
    for target in (-1, 1):
        values = Fpos(grid, beta)-target
        for a, b, fa, fb in zip(grid[:-1], grid[1:], values[:-1], values[1:]):
            if abs(fa) < 1e-12:
                edges.append(a)
            if fa*fb < 0:
                edges.append(brentq(lambda z: Fpos(z, beta)-target, a, b,
                                    xtol=2e-14))
    edges = sorted(edges)
    unique = [edges[0]]
    for x in edges[1:]:
        if x-unique[-1] > 1e-10:
            unique.append(x)
    allowed = []
    for a, b in zip(unique[:-1], unique[1:]):
        if abs(Fpos((a+b)/2, beta)) < 1+1e-12:
            allowed.append((a*a/2, b*b/2))
    return allowed


def density_of_states(energy, beta=1.):
    """D(epsilon)=E_star*G(E)/N, one spin species, inside allowed bands."""
    e = np.asarray(energy, dtype=float)
    z = np.sqrt(2*e)
    f = Fpos(z, beta)
    derivative_z = -np.sin(z)+beta*(z*np.cos(z)-np.sin(z))/(z*z)
    return np.abs(derivative_z)/(np.pi*z*np.sqrt(np.maximum(1-f*f, 0)))


def verify():
    norms, moments = [], []
    for j in range(3):
        norms.append(quad(lambda s: distance_densities(s)[j], 0, np.inf)[0])
        moments.append(quad(lambda s: s*s*distance_densities(s)[j], 0, np.inf)[0])
    count = quad(number_density, -np.inf, np.inf)[0]
    # Independent Cartesian quadrature tests the surfaces, not just marginals.
    axis = np.linspace(-7, 7, 901)
    X, Y = np.meshgrid(axis, axis, indexing='ij')
    surface_norms = [float(trapezoid(trapezoid(rho, axis, axis=1), axis))
                     for rho in joint_densities(X, Y)]
    # Check the dispersion against cos(z)+sin(z)/z at several momenta.
    samples = np.array([.03, .9, 2.2, 4.1, 7.6])
    original_band = np.cos(samples) + np.sin(samples)/samples
    assert np.allclose(Fpos(samples, 1.), original_band, rtol=0, atol=1e-14)
    # Independently marginalize the joint densities using x=(u+s)/sqrt(2),
    # y=(u-s)/sqrt(2) for signed separation sqrt(2)*s.
    for sep in (0., .4, 1.2, 3.):
        for j in range(3):
            def marginal(u):
                x = (u+sep/np.sqrt(2))/np.sqrt(2)
                y = (u-sep/np.sqrt(2))/np.sqrt(2)
                return joint_densities(x,y)[j]+joint_densities(y,x)[j]
            integral = quad(marginal, -np.inf, np.inf)[0]/np.sqrt(2)
            assert abs(integral-distance_densities(sep)[j]) < 2e-11
    bands = band_intervals()
    states_per_full_band = []
    dispersion_error = 0.
    for lower, upper in bands:
        e = np.linspace(lower+1e-8, upper-1e-8, 401)
        f = Fpos(np.sqrt(2*e), 1)
        theta = np.arccos(np.clip(f, -1, 1))
        dispersion_error = max(dispersion_error, float(np.max(np.abs(np.cos(theta)-f))))
        if upper < 30-1e-8:
            width = upper-lower
            integrand = lambda t: float(density_of_states(lower+width*np.sin(t)**2))*2*width*np.sin(t)*np.cos(t)
            states_per_full_band.append(quad(integrand, 0, np.pi/2, epsabs=2e-8)[0])
    assert np.allclose(norms, 1, rtol=0, atol=1e-10)
    assert np.allclose(surface_norms, 1, rtol=0, atol=1e-10)
    assert np.allclose(moments, [2, 1, 3], rtol=0, atol=1e-10)
    assert abs(count-2) < 1e-10
    assert dispersion_error < 1e-12
    assert np.allclose(states_per_full_band, 1, rtol=0, atol=2e-7)
    assert Fpos(0., 1.) == 2 and Fneg(0., -1.5) == -.5
    return dict(surface_normalizations=surface_norms, distance_normalizations=norms,
                distance_squared_in_b2=moments, integrated_number_density=count,
                repulsive_band_intervals=bands, states_per_complete_band=states_per_full_band,
                dispersion_residual=dispersion_error, zero_energy_limits_checked=True)


def render_all(output):
    apply_style()
    output = Path(output)
    labels = ['Distinguishable', 'Bosons', 'Fermions']
    x = np.linspace(-2.8, 2.8, 91)
    X, Y = np.meshgrid(x, x)
    fig = plt.figure(figsize=(8.5, 4.6))
    for i, (title, rho) in enumerate(zip(labels, joint_densities(X, Y))):
        ax = fig.add_subplot(1, 3, i+1, projection='3d')
        ax.plot_surface(X, Y, rho, cmap='viridis', linewidth=0,
                        rstride=2, cstride=2, rasterized=True)
        ax.set(xlabel=r'$x_1/b$', ylabel=r'$x_2/b$', zlabel=r'$b^2|\Psi|^2$',
               title=title, zlim=(0, .25), xticks=[-2, 0, 2],
               yticks=[-2, 0, 2], zticks=[0, .1, .2])
        style_3d(ax, elevation=25)
    # Reserve a full label-width between adjacent projected coordinate boxes.
    fig.subplots_adjust(left=.015, right=.94, bottom=.12, top=.88, wspace=.44)
    save_figure(fig, output/'第5次作业-fig01.pdf', padding=.14)

    fig, axes = plt.subplots(1, 2, figsize=(8.8, 3.8))
    s = np.linspace(0, 5, 501)
    for y, color, label in zip(distance_densities(s), COLORS, labels):
        axes[0].plot(s, y, color=color, label=label)
    axes[0].set(xlabel=r'$s/b$', ylabel=r'$bP(s)$', ylim=(0, .85),
                title='Particle separation')
    x = np.linspace(-3.5, 3.5, 501)
    axes[1].plot(x, number_density(x), color=COLORS[0])
    axes[1].set(xlabel=r'$x/b$', ylabel=r'$b\langle n(x)\rangle$',
                title='Number density', ylim=(0, .8))
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=3, frameon=False)
    fig.tight_layout(rect=(0, .09, 1, 1))
    save_figure(fig, output/'第5次作业-fig02.pdf')

    neg = np.linspace(-4, 0, 1601)
    pos = np.linspace(0, 10, 4001)
    fig, ax = plt.subplots(figsize=(8.8, 3.6))
    ax.axhspan(-1, 1, color=COLORS[0], alpha=.1)
    ax.plot(neg, Fneg(-neg, -1.5), color=COLORS[0])
    ax.plot(pos, Fpos(pos, -1.5), color=COLORS[0])
    for y in (-1, 1):
        ax.axhline(y, color=COLORS[5], ls='--', lw=.8)
    ax.axvline(0, color=COLORS[5], lw=.8)
    ax.set(xlim=(-4, 10), ylim=(-2.2, 2.2),
           xlabel=r'$z=-\kappa a$ ($E<0$),  $z=ka$ ($E\geq0$)',
           ylabel=r'$F(z)$', title=r'$\beta=-1.5$: allowed bands $|F|\leq1$')
    fig.tight_layout()
    save_figure(fig, output/'第5次作业-fig03.pdf')

    bands = band_intervals()
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    for lower, upper in bands:
        energy = lower+(upper-lower)*np.sin(np.linspace(0, np.pi/2, 901))**2
        theta = np.arccos(np.clip(Fpos(np.sqrt(2*energy), 1), -1, 1))
        for sign in (-1, 1):
            ax.plot(sign*theta, energy, color=COLORS[0], lw=1.6)
    ax.set(xlim=(-np.pi, np.pi), ylim=(0, 30), xlabel=r'$\theta=qa$',
           ylabel=r'$\varepsilon=E/E_*$', title=r'$\beta=1$')
    ax.set_xticks([-np.pi, 0, np.pi], [r'$-\pi$', '0', r'$\pi$'])
    fig.tight_layout()
    save_figure(fig, output/'第5次作业-fig04.pdf')

    fig, ax = plt.subplots(figsize=(8.8, 3.9))
    energy = np.linspace(.001, 30, 3001)
    ax.plot(energy, 1/(np.pi*np.sqrt(2*energy)), color=COLORS[1], label=r'$\beta=0$')
    previous = 0.
    for i, (lower, upper) in enumerate(bands):
        if lower > previous:
            ax.plot([previous, lower], [0, 0], color=COLORS[0])
        u = np.linspace(1e-4, 1-1e-4, 1601)
        e = lower+(upper-lower)*np.sin(np.pi*u/2)**2
        ax.plot(e, density_of_states(e), color=COLORS[0], lw=1.6,
                label=r'$\beta=1$' if i == 0 else None)
        previous = upper
    ax.set(xlim=(0, 30), ylim=(0, 1.6), xlabel=r'$\varepsilon=E/E_*$',
           ylabel=r'$D(\varepsilon)=E_*G(E)/N$', title='Density of states')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.28), ncol=2, frameon=False)
    fig.tight_layout()
    save_figure(fig, output/'第5次作业-fig05.pdf')


def physical_results():
    n=8960/.0635*c.N_A; ef=c.hbar**2*(3*np.pi**2*n)**(2/3)/(2*c.m_e)
    z=brentq(lambda z:Fpos(z,10)-1,2,3)
    mhe=5.00823e-27; nhe=82/mhe; efhe=c.hbar**2*(3*np.pi**2*nhe)**(2/3)/(2*mhe)
    rho=1.81e29;efal=c.hbar**2*(3*np.pi**2*rho)**(2/3)/(2*c.m_e)
    mub=c.physical_constants['Bohr magneton'][0]
    Ms=1.9885e30;M=c.m_p;N=Ms/M;d=.5
    R=c.hbar**2/(c.G*c.m_e*M**2)*(9*np.pi/4)**(2/3)*d**(5/3)*N**(-1/3)
    EF=c.hbar**2/(2*c.m_e)*(9*np.pi*d*N/4)**(2/3)/R**2
    Nc=((5/4)*(9*np.pi/4)**(1/3)*c.hbar*c.c/(c.G*M**2)*d**(4/3))**1.5
    Mn=c.m_n;Nn=Ms/Mn
    Rn=c.hbar**2/(c.G*Mn**3)*(9*np.pi/4)**(2/3)*Nn**(-1/3)
    Efn=c.hbar**2/(2*Mn)*(9*np.pi*Nn/4)**(2/3)/Rn**2
    results={
        'copper':dict(n_per_m3=n,EF_J=ef,v_m_per_s=np.sqrt(2*ef/c.m_e),TF_K=ef/c.k,P_Pa=2*n*ef/5,B_Pa=2*n*ef/3),
        'He3_TF_K':efhe/c.k,'repulsive_band_bottom_z':z,'repulsive_band_bottom_E_J':1.602176634e-19*z*z/20,
        'attractive_lowest_band':dict(beta=-1.5,z_negative_edge=-brentq(lambda u:Fneg(u,-1.5)-1,.1,4),z_positive_edge=brentq(lambda zz:Fpos(zz,-1.5)+1,.1,3)),
        'Al_chi':c.mu_0*3*rho*mub*mub/(2*efal),
        'uniform_star_assumptions':dict(solar_mass_kg=Ms,electrons_per_nucleon=d),
        'white_dwarf':dict(R_m=R,EF_J=EF,EF_over_mc2=EF/(c.m_e*c.c*c.c)),
        'critical_nucleons':Nc,'critical_mass_kg':Nc*M,'critical_mass_over_solar':Nc*M/Ms,
        'neutron_star':dict(R_m=Rn,EF_J=Efn,EF_over_mc2=Efn/(Mn*c.c*c.c)),
        'cohesive_energy_J_at_a_4e_10_m':c.hbar**2/(2*c.m_e*(4e-10)**2)*(3*np.pi**2-3/5*(3*np.pi**2)**(2/3))
    }
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only', action='store_true')
    parser.add_argument('--output-directory', type=Path, default=BASE/'figures')
    args = parser.parse_args()
    checks = verify()
    results = physical_results()
    if not args.check_only:
        render_all(args.output_directory)
        (BASE/'programs/ch05-results.json').write_text(json.dumps(results, indent=2)+'\n')
    print(json.dumps({'checks': checks, 'physical_results': results}, indent=2))


if __name__ == '__main__':
    main()
