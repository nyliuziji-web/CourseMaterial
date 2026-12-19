r"""Electrodynamics calculations and two-dipole radiation figure.

Run from any directory with Python 3.10+, NumPy, SciPy, Matplotlib and SymPy.
--check-only runs the calculations; the default also writes the figure/data.
Lengths are normalized by the geometric scale and frequencies by the specified
plasma or carrier frequency. The figure axes are a=k*d and P2/P1.
"""
from pathlib import Path
import argparse
import json
import sys

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
import sympy as sp

PROJECT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(PROJECT))
from preamble import apply_style, save_figure, COLORS, outside_legend
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
CHECKS = []


def check(group, actual, expected, rtol=2e-9, atol=2e-11):
    assert_allclose(actual, expected, rtol=rtol, atol=atol, err_msg=group)
    CHECKS.append({"group": group, "max_absolute_error":
                   float(np.max(np.abs(np.asarray(actual)-np.asarray(expected))))})


def array_ratio(a):
    """Total radiation of two prescribed in-phase dipoles divided by one."""
    x = np.asarray(a, dtype=float)
    small = np.abs(x) < 0.02
    y = np.empty_like(x)
    z = x[small]
    # 2+3*(sin(a)/a+cos(a)/a**2-sin(a)/a**3), evaluated stably.
    y[small] = 4-2*z**2/5+3*z**4/140-z**6/1890
    z = x[~small]
    y[~small] = 2+3*(np.sin(z)/z+np.cos(z)/z**2-np.sin(z)/z**3)
    return y


def verify():
    # Ellipsoid transformed-surface flux, computed from tangent cross products.
    axes = np.sqrt([1.7, 3.1, 0.8])
    determinant = np.prod(axes)
    def ellipsoid_flux(theta):
        phi = .731
        X = np.array([np.sin(theta)*np.cos(phi), np.sin(theta)*np.sin(phi), np.cos(theta)])
        Xt = np.array([np.cos(theta)*np.cos(phi), np.cos(theta)*np.sin(phi), -np.sin(theta)])
        Xp = np.array([-np.sin(theta)*np.sin(phi), np.sin(theta)*np.cos(phi), 0.])
        D = axes*X/(4*np.pi*determinant)
        return np.dot(D, np.cross(axes*Xt, axes*Xp))*2*np.pi
    check("anisotropic point-source flux", quad(ellipsoid_flux, 0, np.pi)[0], 1.)
    for a, d in [(1., 1.1), (1., 2.), (2., 7.)]:
        sigma = lambda ph: -(d*d-a*a)/(2*np.pi*a*(d*d+a*a-2*a*d*np.cos(ph)))
        check("grounded cylinder induced charge", a*quad(sigma, 0, 2*np.pi, epsabs=1e-11)[0], -1.)
        image_b = a*a/d
        ph = np.linspace(0, 2*np.pi, 59)
        check("grounded cylinder boundary", np.log((d/a)*np.abs(a*np.exp(1j*ph)-image_b)/np.abs(a*np.exp(1j*ph)-d)), np.zeros_like(ph))
    # Graded coax: epsilon=r/a, lambda=epsilon0=1.
    a, b = 1.3, 3.4
    voltage = quad(lambda r: a/(2*np.pi*r*r), a, b)[0]
    energy = quad(lambda r: .5*(r/a)*(a/(2*np.pi*r*r))**2*2*np.pi*r, a, b)[0]
    check("graded coax energy", energy, voltage/2)
    for t in [.0, .4, 1.3]:
        # L=mu=sigma=B0=1.
        joule = quad(lambda x: np.pi**2*np.cos(np.pi*x)**2*np.exp(-2*np.pi**2*t), 0, 1)[0]
        check("magnetic diffusion dissipation", joule, np.pi**2*np.exp(-2*np.pi**2*t)/2)
    g = np.geomspace(.001, 1000, 127)
    r, trans = -g/(2+g), 2/(2+g)
    check("resistive sheet energy", 1-r*r-trans*trans, g*trans*trans)
    check("resistive sheet maximum", 4*2/(2+2)**2, .5)
    for n0, n1, n2, phase in [(1, 1.4, 2., .3), (1, np.sqrt(2), 2, np.pi/2), (1.7, .8, 1.2, 3.1)]:
        # Solve all four interface equations independently for (r,A,B,t).
        ep, em = np.exp(1j*phase), np.exp(-1j*phase)
        matrix = np.array([[1,-1,-1,0], [-n0,-n1,n1,0],
                           [0,ep,em,-1], [0,n1*ep,-n1*em,-n2]], complex)
        rhs = np.array([-1,-n0,0,0], complex)
        r_num, _, _, t_num = np.linalg.solve(matrix, rhs)
        r01, r12 = (n0-n1)/(n0+n1), (n1-n2)/(n1+n2)
        r_exact = (r01+r12*ep**2)/(1+r01*r12*ep**2)
        t_exact = 4*n0*n1/((n0+n1)*(n1+n2))*ep/(1+r01*r12*ep**2)
        check("film boundary reflection", r_num, r_exact)
        check("film boundary transmission", t_num, t_exact)
        check("film energy", abs(r_num)**2+(n2/n0)*abs(t_num)**2, 1.)
    h, d, eps1, eps2, area, charge = 1.1, 3., 4., 1.7, 2.3, .8
    hh = sp.symbols("h", real=True)
    energy = charge**2/(2*area)*(hh/eps1+(d-hh)/eps2)
    check("fixed charge interface force", float(-sp.diff(energy, hh)), charge**2/(2*area)*(1/eps2-1/eps1))
    for delta in [.8, .2, .05]:
        check("double-layer energy", .5*(1/delta)**2*delta, 1/(2*delta))
    # Off-axis disk potential by the actual two-dimensional Coulomb integral.
    R, z = 1.2, 1.7
    def disk_potential(rho):
        return quad(lambda rad: quad(lambda ph: rad/(4*np.pi*np.sqrt(z*z+rad*rad+rho*rho-2*rad*rho*np.cos(ph))),
                                      0, 2*np.pi, epsabs=1e-11)[0], 0, R, epsabs=1e-11)[0]
    f = (np.sqrt(R*R+z*z)-z)/2
    fpp = R*R/(2*(R*R+z*z)**1.5)
    for rho in [.005, .01]:
        check("disk near-axis expansion", disk_potential(rho), f-rho*rho*fpp/4, rtol=0, atol=2e-10)
    for width in [.1, .05]:
        mean_r = 1.
        rel = np.log((mean_r+width/2)/(mean_r-width/2))/(width/mean_r)-1
        check("toroid midpoint error", rel, width**2/12, rtol=.0016)
    for sigma in [.001, .3, 80.]:
        omega, mu, eps = 1.3, 1.7, 2.1
        u = sigma/(eps*omega)
        kr = omega*np.sqrt(mu*eps/2)*np.sqrt(np.sqrt(1+u*u)+1)
        # Avoid cancellation for a weak conductor while preserving the formula.
        ki = mu*sigma*omega/(2*kr)
        check("conductor dispersion", (kr+1j*ki)**2, mu*eps*omega**2+1j*mu*sigma*omega)
        check("conductor power loss", 2*ki*kr/(2*mu*omega), sigma/2)
    # Dirichlet Poisson kernel, including both sides of the source slab.
    L, a = 2.1, .7
    for z in np.linspace(0, L, 17):
        numeric = quad(lambda s: min(s,z)*(L-max(s,z))/L, 0, a, points=[z] if 0<z<a else None)[0]
        analytic = a*z-a*a*z/(2*L)-z*z/2 if z<=a else a*a*(L-z)/(2*L)
        check("slab Green kernel", numeric, analytic)
    for wp in [.7, np.sqrt(2), 2.]:
        wL, wR = (np.sqrt(1+4*wp*wp)-1)/2, (np.sqrt(1+4*wp*wp)+1)/2
        for w in np.linspace(.05, 5, 121):
            if abs(w-1)<1e-8 or abs(w-wL)<1e-8 or abs(w-wR)<1e-8:
                continue
            plus, minus = 1-wp*wp/(w*(w-1)), 1-wp*wp/(w*(w+1))
            check("magnetized plasma plus bands", int(plus>0), int(w<1 or w>wR), atol=0)
            check("magnetized plasma minus bands", int(minus>0), int(w>wL), atol=0)
    # Energy velocity of a TE mode in normalized c=epsilon0=mu0=1 variables.
    a, mode, beta = 2., 2, 1.7
    q = mode*np.pi/a
    omega = np.sqrt(beta*beta+q*q)
    power = quad(lambda x: beta/(2*omega)*np.sin(q*x)**2, 0, a)[0]
    energy = quad(lambda x: .25*(np.sin(q*x)**2+(beta**2*np.sin(q*x)**2+q*q*np.cos(q*x)**2)/omega**2), 0, a)[0]
    check("TE energy velocity", power/energy, beta/omega)
    # Fourier integral of a Gaussian envelope at several output times.
    tau, dispersion = 1.2, 1.8
    for T in [0., .7, 2.]:
        f = lambda nu: np.exp(-.5*(tau*tau-1j*dispersion)*nu*nu-1j*nu*T)
        numeric = tau/np.sqrt(2*np.pi)*(quad(lambda v: f(v).real, -12, 12)[0]+1j*quad(lambda v:f(v).imag, -12, 12)[0])
        analytic = tau/np.sqrt(tau*tau-1j*dispersion)*np.exp(-T*T/(2*(tau*tau-1j*dispersion)))
        check("Gaussian pulse dispersion", numeric, analytic)
    for E, B, beta in [(1., 2., .3), (3., 1., .4), (1., 1., .9)]:
        gamma = 1/np.sqrt(1-beta*beta)
        Ep, Bp = gamma*(E-beta*B), gamma*(B-beta*E)
        check("crossed-field invariant", Ep*Ep-Bp*Bp, E*E-B*B)
    for a in [0., .005, .1, 1., 3., 8., 15., 30.]:
        numeric = .75*quad(lambda u: (1+u*u)*(1+np.cos(a*u)), -1, 1, epsabs=1e-12)[0]
        check("dipole array angular integral", float(array_ratio(a)), numeric)
    # Finite image-charge model tends to the perpendicular-dipole force.
    height = 1.
    for length in [.002, .001]:
        source_z = np.array([height+length/2, height-length/2])
        charges = np.array([1., -1.])/length
        force = sum(charges[i]*(-charges[j])/(source_z[i]+source_z[j])**2/(4*np.pi)
                    for i in range(2) for j in range(2))
        check("perpendicular dipole image force", force, -3/(32*np.pi), rtol=3e-6)
    check("magnetized cylinder energy", np.pi*quad(lambda r:(1-r*r)**2*r,0,1)[0], np.pi/6)
    check("magnetized cylinder moment", 2*np.pi*quad(lambda r:(1-r*r)*r,0,1)[0], np.pi/2)
    for n1,n2 in [(1.,1.5),(1.4,2.8)]:
        incidence=np.arctan(n2/n1);transmission=np.arcsin(n1/n2*np.sin(incidence))
        r=(n1*np.cos(transmission)-n2*np.cos(incidence))/(n1*np.cos(transmission)+n2*np.cos(incidence))
        check("Brewster zero",r,0.)
        check("Brewster orthogonality",incidence+transmission,np.pi/2)
    time_integral=quad(lambda u:(u*u-1)**2*np.exp(-u*u),-np.inf,np.inf)[0]
    frequency_integral=quad(lambda nu:nu**4*np.exp(-nu*nu),-np.inf,np.inf)[0]
    check("Gaussian dipole time integral",time_integral,3*np.sqrt(np.pi)/4)
    check("Gaussian dipole frequency integral",frequency_integral,time_integral)
    return {"checks":len(CHECKS),"groups":len(set(c["group"] for c in CHECKS)),
            "max_absolute_error":max(c["max_absolute_error"] for c in CHECKS),
            "results":CHECKS}


def plot():
    apply_style()
    a=np.linspace(0,30,1201)
    values=array_ratio(a)
    data=BASE/"data"/"电动力学-lc-模拟题3-期末-fig01.csv"
    data.parent.mkdir(parents=True,exist_ok=True)
    np.savetxt(data,np.column_stack([a,values]),delimiter=",",
               header="kd_dimensionless,P_two_over_P_one",comments="",fmt="%.12g")
    fig,ax=plt.subplots(figsize=(7.2,3.1),layout="constrained")
    ax.plot(a,values,label="Two coherent dipoles")
    ax.axhline(2,color=COLORS[5],lw=1,ls="--",label="Large-separation limit")
    ax.set(xlabel=r"$a=kd$",ylabel=r"$P_2/P_1$",xlim=(0,30),ylim=(1.1,4.15))
    outside_legend(ax,columns=2,side="top")
    ax.grid(alpha=.16)
    save_figure(fig,BASE/"figures"/"电动力学-lc-模拟题3-期末-fig01.pdf")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only",action="store_true")
    args=parser.parse_args()
    result=verify()
    if not args.check_only:
        plot()
    print(json.dumps(result,ensure_ascii=False,indent=2))
