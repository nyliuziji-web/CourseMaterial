"""Reproduce the LXJ electrodynamics calculations and numerical figures.

Python 3.10+, numpy, scipy, sympy and matplotlib. Run from any directory.
--check-only executes the independent calculations without writing figures/data.
Geometric tests use explicitly scaled coordinates (a=1, epsilon0=1, etc.);
the dimensional factors and their SI units are retained in the problem text.
"""
from pathlib import Path
import argparse
from fractions import Fraction
import itertools
import json
import sys

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import jn_zeros, jv, sici
import sympy as sp

PROJECT = Path(__file__).resolve().parents[4]
sys.path.insert(0, str(PROJECT))
from preamble import apply_style, save_figure
import matplotlib.pyplot as plt

BASE = Path(__file__).resolve().parents[1]
CHECKS = []


def check(group, actual, expected, rtol=2e-9, atol=2e-11):
    assert_allclose(actual, expected, rtol=rtol, atol=atol, err_msg=group)
    CHECKS.append({"group": group, "max_absolute_error": float(np.max(
        np.abs(np.asarray(actual)-np.asarray(expected))))})


def rydberg_square():
    """All 2**9 masks; coordinates in units of nearest-neighbour spacing a."""
    points = list(itertools.product(range(3), repeat=2))
    counts = np.zeros(6, dtype=int)
    degeneracy = np.zeros(6, dtype=int)
    maximum = [Fraction(0) for _ in range(6)]
    for mask in range(512):
        occupied = [i for i in range(9) if mask >> i & 1]
        distances = [(points[i][0]-points[j][0])**2
                     +(points[i][1]-points[j][1])**2
                     for i, j in itertools.combinations(occupied, 2)]
        if 1 in distances:
            continue
        n = len(occupied)
        value = sum((Fraction(1, d**3) for d in distances), Fraction(0))
        counts[n] += 1
        if value > maximum[n]:
            maximum[n], degeneracy[n] = value, 1
        elif value == maximum[n]:
            degeneracy[n] += 1
    return counts, degeneracy, maximum


def strip_ground(m, d0):
    """Transfer recursion for an open 3 x m strip, energy divided by epsilon.

    A state is a legal three-bit column mask. Nearest-neighbour occupancy
    is forbidden; diagonal bonds across consecutive columns have energy -1.
    This recursion does not assume a checkerboard ground state.
    """
    states = (0, 1, 2, 4, 5)
    energy = {u: d0*u.bit_count() for u in states}
    for _ in range(1, m):
        energy = {
            v: min(value+d0*v.bit_count()
                   -((u << 1) & v).bit_count()-((u >> 1) & v).bit_count()
                   for u, value in energy.items() if not u & v)
            for v in states
        }
    return min(energy.values())


def line_ratio(b):
    """Radiated power of a uniform line / power of its point dipole moment."""
    b = np.asarray(b, dtype=float)
    out = np.empty_like(b)
    small = abs(b) < .025
    z = b[small]
    out[small] = 1-z*z/15+2*z**4/525-z**6/6615
    z = b[~small]
    out[~small] = .75*(2*sici(2*z)[0]/z
                       +(np.cos(2*z)-2)/z**2+np.sin(2*z)/(2*z**3))
    return out


def verify():
    counts, degeneracy, maxima = rydberg_square()
    check("Rydberg allowed configurations", counts, [1,9,24,22,6,1], atol=0)
    check("Rydberg ground degeneracies", degeneracy, [1,9,8,8,1,1], atol=0)
    check("Rydberg exact pair sums", [float(s) for s in maxima],
          [0,0,1/8,17/64,17/32,145/256], atol=0)
    for delta in np.linspace(.001, .2, 101):
        E = np.arange(6)*delta-np.array([float(s) for s in maxima])
        n = 5 if delta < 9/256 else 4 if delta < 17/128 else 0
        check("Rydberg square phase diagram", np.argmin(E), n, atol=0)
    for m in range(1, 26):
        for d0 in [0.01,.5,.99,1.,1.01,1.2,4/3,1.8,2.,3.]:
            L = (m-1)//2
            predicted = 0. if m == 1 else min(
                0., d0*(3*m//2)-2*(m-1), d0*(3*L+1)-4*L)
            check("Rydberg finite strip dynamic programming",
                  strip_ground(m, d0), predicted)
    # An independent mode sum evaluates the cube centre, including truncation.
    for N, expected in [(3,.166672553295),(4,.166666468771),(6,.166666666411)]:
        p, q = np.meshgrid(np.arange(N), np.arange(N), indexing="ij")
        value = np.sum(8*(-1.)**(p+q)/(np.pi**2*(2*p+1)*(2*q+1)
                       *np.cosh(np.pi*np.hypot(2*p+1,2*q+1)/2)))
        check("cube centre mode sum", value, expected, atol=5e-13, rtol=0)
    # Turning-point conditions; H is the effective potential in scaled z/d.
    for eta in [.001,.02,.08,.12]:
        xs = brentq(lambda x:x*x*(1-x)-eta, 1e-12, .5, xtol=1e-14)
        H = lambda x:(1-x)**2-2*eta*(1/x-1)
        maximum = (1-2*xs)*(1-xs)**2
        check("image-force barrier height", H(xs), maximum)
        for ratio in [.1,.7,.99]:
            w2 = ratio*maximum
            root = brentq(lambda x:H(x)-w2, xs, 1)
            check("image-force turning cubic",
                  root**3-2*root**2+(1+2*eta-w2)*root-2*eta, 0.)
            assert root > xs
    for eta in [.125,.2,2.]:
        assert np.max((1-np.linspace(.001,1,1001))**2
                      -2*eta*(1/np.linspace(.001,1,1001)-1)) <= 1e-12
        check("no positive barrier above threshold", 0., 0.)
    # Rotating spherical shell: evaluate source integral at the origin.
    numeric = quad(lambda t: np.sin(t)**3/4, 0, np.pi)[0]
    check("rotating shell central field", numeric, 1/3)
    # Pure quadrupole Neumann source, all lengths scaled by a.
    r, u = sp.symbols("r u", real=True)
    P2 = (3*u*u-1)/2
    radial = (2*r*r-r**4)/14
    radial_laplacian = sp.diff(r*r*sp.diff(radial,r),r)/r**2-6*radial/r**2
    assert sp.simplify(radial_laplacian+r*r) == 0
    check("Neumann quadrupole boundary", float(sp.diff(radial,r).subs(r,1)),0.)
    energy = sp.pi*sp.integrate(r**4*radial,(r,0,1))*sp.integrate(P2**2,(u,-1,1))
    check("Neumann quadrupole source energy",float(energy),11*np.pi/2205)
    # Parallel acceleration radiation uses power per source time.
    for beta in [0.,.2,.6,.9,.98]:
        integral=quad(lambda u:(1-u*u)/(1-beta*u)**5,-1,1,
                      epsabs=1e-10,epsrel=1e-11)[0]
        check("parallel acceleration angular power",
              integral,4/(3*(1-beta*beta)**3),rtol=2e-10)
        if beta:
            um=(-1+np.sqrt(1+15*beta*beta))/(3*beta)
            check("radiation maximum direction",3*beta*um*um+2*um-5*beta,0.)
    # Bessel normalization follows by differentiating the Sturm--Liouville eq.
    for m in range(3):
        for zero in jn_zeros(m,3):
            numeric=quad(lambda rr:rr*jv(m,zero*rr)**2,0,1)[0]
            check("cylindrical TM normalization",numeric,.5*jv(m+1,zero)**2)
    for beta in [-.6,.0,.3,.9]:
        zeta=(1-beta)/(1+beta)
        check("moving mirror work-energy",
              (1-beta)-zeta*zeta*(1+beta),2*beta*zeta)
    # Lightlike constant field matrix: independent matrix exponential.
    from scipy.linalg import expm
    N=np.array([[0,1,0,0],[1,0,0,-1],[0,0,0,0],[0,1,0,0]],float)
    check("null-field nilpotency",N@N@N,np.zeros((4,4)),atol=0)
    for s in [-2.,-.3,0.,.7,4.]:
        four=expm(s*N)@np.array([1.,0,0,0])
        check("null-field proper velocity",four,[1+s*s/2,s,0,s*s/2])
        check("null-field mass shell",four[0]**2-np.dot(four[1:],four[1:]),1.)
    for b in [0.,.001,.01,.1,1.,3.,9.,30.]:
        value=.75*quad(lambda u:(1-u*u)*np.sinc(b*u/np.pi)**2,-1,1,
                       epsabs=1e-12)[0]
        check("finite line total radiation",float(line_ratio(b)),value)
    for a,b in [(1.,1.),(4.,1.),(.1,9.)]:
        beta=(np.sqrt(a)-np.sqrt(b))/(np.sqrt(a)+np.sqrt(b))
        g2=1/(1-beta*beta)
        check("counterpropagating beam rest flux",
              g2*((1+beta*beta)*(a-b)-2*beta*(a+b)),0.)
        check("counterpropagating beam rest energy",
              g2*((1+beta*beta)*(a+b)-2*beta*(a-b)),2*np.sqrt(a*b))
    return maxima


def make_figures(maxima):
    apply_style()
    figures = BASE/"figures"
    figures.mkdir(exist_ok=True)
    delta = np.linspace(0,.19,761)
    energy = delta[:,None]*np.arange(6)-np.array([float(s) for s in maxima])
    name = "电动力学-lxj-26秋-期中-fig04"
    np.savetxt(figures/(name+".csv"),np.column_stack((delta,energy,np.min(energy,axis=1))),
               delimiter=",",header="delta,E0/J6,E1/J6,E2/J6,E3/J6,E4/J6,E5/J6,Eground/J6",
               comments="")
    fig,ax=plt.subplots(figsize=(7.2,5.4),layout="constrained")
    for n in range(6):
        ax.plot(delta,energy[:,n],lw=1.25,label=rf"$n={n}$")
    ax.plot(delta,np.min(energy,axis=1),color="black",lw=2.2,ls="--",label="Ground state")
    for value,label in [(9/256,r"$9/256$"),(17/128,r"$17/128$")]:
        ax.axvline(value,color=".45",lw=.8,ls=":",ymax=.86)
        ax.text(value,.91,label,transform=ax.get_xaxis_transform(),ha="center",va="bottom")
    ax.set(xlabel=r"$\delta=\Delta_0/J_6$",ylabel=r"$E/J_6$",xlim=(0,.19))
    ax.legend(ncols=4,loc="upper center",bbox_to_anchor=(.5,-.26),frameon=False)
    save_figure(fig,figures/(name+".pdf"))
    plt.close(fig)
    b=np.linspace(0,20,1001)
    name="电动力学-lxj-模拟题4-期末-fig01"
    np.savetxt(figures/(name+".csv"),np.column_stack((2*b,line_ratio(b))),delimiter=",",
               header="kL,P/P_point",comments="")
    fig,ax=plt.subplots(figsize=(7.0,4.6),layout="constrained")
    ax.plot(2*b,line_ratio(b),label="Exact angular integral")
    ax.set(xlabel=r"$kL$",ylabel=r"$P/P_{\mathrm{point}}$",xlim=(0,40),ylim=(0,1.04))
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.04))
    save_figure(fig,figures/(name+".pdf"))
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only",action="store_true")
    args=parser.parse_args()
    maxima=verify()
    if not args.check_only:
        make_figures(maxima)
    print(json.dumps({"checks":len(CHECKS),"groups":len({c["group"] for c in CHECKS}),
                      "results":CHECKS},ensure_ascii=False,indent=2))


if __name__=="__main__":
    main()
