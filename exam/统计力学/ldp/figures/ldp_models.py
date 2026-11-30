r"""Numerical checks for the LDP statistical-mechanics models.

Run: python ldp_models.py [--output results.json]
Dependencies: Python 3, NumPy, SciPy, SymPy and mpmath.
Variables are normalized by the energy, length and temperature scales of each
model. Integral evaluation, finite-state enumeration and constrained
derivatives are compared with the analytic expressions.
"""
from __future__ import annotations

import argparse
import itertools
import json
import math
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
from scipy.special import beta as beta_fn, expit, gamma, zeta
import sympy as sp


def polarization(field_ratio: float) -> float:
    """Return spin polarization for b/epsilon_F >= 0 (mock 3 final, Q2)."""
    if field_ratio < 0:
        raise ValueError("field_ratio must be nonnegative")
    bc = 2.0 ** (-1.0 / 3.0)
    if field_ratio >= bc:
        return 1.0
    if field_ratio == 0:
        return 0.0
    return brentq(lambda s: ((1+s)**(2/3)-(1-s)**(2/3))/2-field_ratio,
                  0, 1, xtol=2e-14)


def spin_energy(field_ratio: float) -> float:
    s = polarization(field_ratio)
    return .3*((1+s)**(5/3)+(1-s)**(5/3))-field_ratio*s


def band_mu(beta: float, filling: float) -> float:
    """Chemical potential divided by W; beta means W/(k_B T)."""
    if beta == 0:
        raise ValueError("Use beta*mu at infinite temperature")
    zz = np.expm1(beta*filling)/(-np.expm1(-beta*(1-filling)))
    return float(np.log(zz)/beta)


def verify() -> dict:
    records = []

    def check(name, error, tolerance, detail=None):
        error = float(error)
        assert math.isfinite(error) and error <= tolerance, (name, error, tolerance)
        records.append({"name": name, "error": error, "tolerance": tolerance,
                        "detail": detail})

    # Nonquadratic Bose density of states: radial integral.
    radial = quad(lambda k: k*k*np.exp(-k**(4/3)), 0, np.inf)[0]/(2*np.pi**2)
    check("old_nonquadratic_trace", abs(radial-3*gamma(9/4)/(8*np.pi**2)), 2e-10)

    # Exact finite-bath marginal, not a random Monte Carlo estimate.
    n, energy = 7, 3.1
    f = lambda e: (n-1)/energy*(1-e/energy)**(n-2)
    norm = quad(f, 0, energy)[0]
    mean = quad(lambda e: e*f(e), 0, energy)[0]
    var = quad(lambda e: (e-mean)**2*f(e), 0, energy)[0]
    check("mid1_finite_microcanonical", max(abs(norm-1), abs(mean-energy/n),
          abs(var-energy**2*(n-1)/(n*n*(n+1)))), 2e-12)

    # Coupled-coordinate covariance by direct two-dimensional Gaussian quadrature.
    kappa, coupling = 1.4, .6
    def gauss_moment(i, j):
        return quad(lambda x: quad(lambda y: x**i*y**j*np.exp(
            -.5*kappa*(x*x+y*y)-coupling*x*y), -9, 9,
            epsabs=1e-10)[0], -9, 9, epsabs=1e-9)[0]
    norm = gauss_moment(0, 0)
    corr = gauss_moment(1, 1)/norm
    check("mid1_coupled_gaussian", abs(corr+coupling/(kappa*kappa-coupling*coupling)), 2e-9)

    # Rotor trace checks the sign of the first nonclassical heat-capacity term.
    x = .002
    ell = np.arange(500, dtype=float)
    aa = ell*(ell+1); ww = (2*ell+1)*np.exp(-x*aa); ww /= ww.sum()
    cv = x*x*(np.dot(ww, aa*aa)-np.dot(ww, aa)**2)
    check("mid1_rotor_high_temperature", abs((cv-1)/x**2-1/45), 1e-4)

    # Strict zero total momentum: orthogonal projection in the full covariance.
    n = 6
    qmat, _ = np.linalg.qr(np.column_stack((np.ones(n), np.eye(n)[:, 1:])))
    covariance = qmat[:, 1:] @ qmat[:, 1:].T
    check("mid2_total_momentum_constraint", np.max(abs(covariance-(np.eye(n)-np.ones((n,n))/n))), 2e-14)

    # Cooperative two-site adsorption, all four occupations enumerated.
    for j in [-2., 0., 1.7]:
        v = np.exp(j); w = np.exp(-j/2)
        states = np.array(list(itertools.product([0,1], repeat=2)))
        prob = w**states.sum(axis=1)*v**states.prod(axis=1); prob /= prob.sum()
        total = states.sum(axis=1)
        variance = np.dot(prob, (total-1)**2)
        check(f"mid2_adsorption_{j}", abs(variance-np.sqrt(v)/(1+np.sqrt(v))), 2e-14)

    # Joule-Thomson inversion evaluated through independent pressure derivatives.
    errors = []
    for volume in [1.6, 2., 3., 7.]:
        temperature = 2*(volume-1)**2/volume**2
        dpdt = 1/(volume-1)
        dpdv = -temperature/(volume-1)**2+2/volume**3
        errors.append(abs(-temperature*dpdt/dpdv-volume))
    check("mid2_joule_thomson_inversion", max(errors), 2e-13)

    # Saha equilibrium response including ionization energy in the heat capacity.
    def saha_state(t):
        kk = .8*t**1.5*np.exp(-2/t)
        xion = 2*kk/(kk+np.sqrt(kk*kk+4*kk))
        return xion, 1.5*(1+xion)*t-2*(1-xion)
    t = .9; dx = 2e-5
    ion, _ = saha_state(t)
    ionprime = ion*(1-ion)/(2-ion)*(1.5/t+2/t**2)
    c_expected = 1.5*(1+ion)+(2+1.5*t)*ionprime
    c_num = (saha_state(t+dx)[1]-saha_state(t-dx)[1])/(2*dx)
    check("mid2_saha_heat_capacity", abs(c_num-c_expected), 2e-9)

    # Exponential work identity evaluated as a normalized initial-position integral.
    for ratio in [.6, 1.9]:
        a = ratio*ratio-1
        integral = quad(lambda xx: np.exp(-(1+a)*xx*xx/2)/np.sqrt(2*np.pi),
                        -np.inf, np.inf)[0]
        check(f"mid2_quench_{ratio}", abs(integral-1/ratio), 2e-12)

    # Three-state circulating Markov process, directly diagonalized.
    u, v = 1.1, .3
    mat = np.array([[-u-v,v,u],[u,-u-v,v],[v,u,-u-v]])
    eig = np.linalg.eigvals(mat)
    expected = np.array([0, -1.5*(u+v)+.5j*np.sqrt(3)*(u-v),
                         -1.5*(u+v)-.5j*np.sqrt(3)*(u-v)])
    check("mid3_cyclic_generator", max(min(abs(eig-e)) for e in expected), 2e-14)

    # Penetrable-sphere triangular cluster from geometric overlap integration.
    overlap = lambda r: np.pi*(4+r)*(2-r)**2/12
    geom = quad(lambda r: 4*np.pi*r*r*overlap(r), 0, 1)[0]
    check("mid3_triangle_cluster", abs(geom-5*np.pi**2/6), 2e-12)

    for ratio in [.45, 1., 1.4]:
        m = 19; nn = np.arange(m+1)
        pp = ratio**nn; pp /= pp.sum()
        mean = np.dot(pp, nn); var = np.dot(pp, (nn-mean)**2)
        if ratio == 1:
            mean_formula, var_formula = m/2, m*(m+2)/12
        else:
            mean_formula = ratio/(1-ratio)-(m+1)*ratio**(m+1)/(1-ratio**(m+1))
            var_formula = ratio/(1-ratio)**2-(m+1)**2*ratio**(m+1)/(1-ratio**(m+1))**2
        check(f"mid3_zipper_{ratio}", max(abs(mean-mean_formula),abs(var-var_formula)), 2e-11)

    nl, nr = 4, 9
    dens = lambda xx: xx**nl*(1-xx)**nr/beta_fn(nl+1,nr+1)
    piston_mean = quad(lambda xx: xx*dens(xx), 0, 1)[0]
    piston_var = quad(lambda xx: (xx-piston_mean)**2*dens(xx), 0, 1)[0]
    check("mid3_piston_beta_distribution", max(abs(piston_mean-(nl+1)/(nl+nr+2)),
          abs(piston_var-(nl+1)*(nr+1)/((nl+nr+2)**2*(nl+nr+3)))), 2e-13)

    xx = .017; jj = np.arange(1,500)
    trace = np.exp(-xx*jj*jj).sum()
    poisson = np.sqrt(np.pi/xx)/2-.5+np.sqrt(np.pi/xx)*sum(
        np.exp(-np.pi**2*k*k/xx) for k in range(1,10))
    check("mid3_dirichlet_trace", abs(trace-poisson), 2e-13)

    # Relativistic energy and momentum-flux integrals, including both limits.
    for xf in [.12, .9, 9.]:
        integ_u = quad(lambda xx: xx*xx*np.sqrt(1+xx*xx), 0, xf)[0]
        integ_p = quad(lambda xx: xx**4/np.sqrt(1+xx*xx), 0, xf)[0]
        closed_u = (xf*np.sqrt(1+xf*xf)*(2*xf*xf+1)-np.arcsinh(xf))/8
        closed_p = (xf*np.sqrt(1+xf*xf)*(2*xf*xf-3)+3*np.arcsinh(xf))/8
        check(f"final1_relativistic_{xf}", max(abs(integ_u-closed_u)/integ_u,
              abs(integ_p-closed_p)/integ_p), 2e-10)

    mp.mp.dps = 40
    # Internal excited Bose branch: differentiate its original energy integral.
    def bose_energy(t, gap=1.3, degeneracy=2):
        def branch(offset):
            return quad(lambda e: np.sqrt(e)*(e+offset)*np.exp(-(e+offset)/t)
                        /(-np.expm1(-(e+offset)/t)), 0, np.inf)[0]
        return branch(0)+degeneracy*branch(gap)
    t = .7; gap = 1.3; g = 2; x = gap/t; q = mp.exp(-x)
    a5 = float(mp.zeta(2.5)+g*mp.polylog(2.5,q))
    cv = gamma(1.5)*t**1.5*(15*a5/4+3*g*x*float(mp.polylog(1.5,q))+
                           g*x*x*float(mp.polylog(.5,q)))
    cv_num = (bose_energy(t+1e-5)-bose_energy(t-1e-5))/2e-5
    check("final1_internal_bose_heat", abs(cv_num-cv), 3e-8)

    # Mean-field Potts: all stationary states and sampled global free energies.
    for qn in [3,4,7]:
        tc = (qn-2)/(2*(qn-1)*np.log(qn-1)); mc = (qn-2)/(qn-1)
        def delta_f(m):
            vals = np.array([(1+(qn-1)*m)/qn]+[(1-m)/qn]*(qn-1))
            return -.5*np.dot(vals,vals)+tc*np.dot(vals,np.log(vals))+.5/qn+tc*np.log(qn)
        station = np.log((1+(qn-1)*mc)/(1-mc))-mc/tc
        grid_min = min(delta_f(m) for m in np.linspace(0, .99999, 5001))
        check(f"final1_potts_{qn}", max(abs(delta_f(mc)),abs(station),max(0,-grid_min)), 2e-12)

    # Cubic Landau endpoint: symbolic coefficient comparison after the shift.
    phi, aa, ww, uu, hh = sp.symbols('phi a w u h', nonzero=True)
    mm = phi+ww/(3*uu)
    polynomial = sp.expand(aa*mm**2/2-ww*mm**3/3+uu*mm**4/4-hh*mm)
    expected2 = (aa-ww**2/(3*uu))/2
    expected1 = -(hh-aa*ww/(3*uu)+2*ww**3/(27*uu**2))
    assert sp.simplify(polynomial.coeff(phi,2)-expected2)==0
    assert sp.simplify(polynomial.coeff(phi,1)-expected1)==0
    check("final1_landau_endpoint", 0, 0)

    # Anisotropic trace by three direct integrations and the mu critical exponent.
    xx = quad(lambda k: np.exp(-k**4), -np.inf, np.inf)[0]/(2*np.pi)
    yy = quad(lambda k: np.exp(-k*k), -np.inf, np.inf)[0]/(2*np.pi)
    check("final2_anisotropic_trace", abs(xx*yy*yy-gamma(.25)/(16*np.pi**2)), 2e-12)
    alpha = mp.mpf('1.25'); tau = mp.mpf('0.0001')
    coef = (5*mp.zeta(alpha)/(16*mp.gamma(mp.mpf('.75'))))**4
    target = mp.zeta(alpha)/(1+tau)**alpha
    lo, hi = mp.mpf('0'), coef*tau**4*2
    for _ in range(130):
        mid = (lo+hi)/2
        if mp.polylog(alpha,mp.exp(-mid)) > target: lo = mid
        else: hi = mid
    ratio = float((lo+hi)/(2*coef*tau**4))
    check("final2_anisotropic_critical_mu", abs(ratio-1), .002)

    # Shell minimum: integrate both radial sides for a dilute activated gas.
    temp, gap = .002, .1
    radial = quad(lambda k: k*k*np.exp(-(k-1)**2/temp), 0, 1,
                  epsabs=1e-12)[0]+quad(lambda k: k*k*np.exp(-(k-1)**2/temp),1,3,
                                      epsabs=1e-12)[0]
    leading = np.sqrt(np.pi*temp)
    check("final2_shell_two_roots", abs(radial/leading-(1+temp/2)), 2e-12)
    # n = pi*C*T/sqrt(Delta-mu), evaluated by rescaling the singular integral.
    t, d = 1e-4, np.pi**2*1e-8
    root = np.sqrt(d)
    density = 2*t/root*quad(lambda theta: (1+d*np.tan(theta)**2)
            * ((d/(t*np.cos(theta)**2))/np.expm1(d/(t*np.cos(theta)**2))
               if d/(t*np.cos(theta)**2)<700 else 0), 0, np.pi/2,
            epsabs=1e-11)[0]
    check("final2_conserved_shell_asymptotic", abs(density-1), .04)

    # Transfer matrix compared against every spin configuration of a finite ring.
    qn, size, coupling, field = 3, 6, .61, -.23
    transfer = np.array([[np.exp(coupling*(a==b)+field*((a==0)+(b==0))/2)
                          for b in range(qn)] for a in range(qn)])
    enum = 0.
    for state in itertools.product(range(qn), repeat=size):
        enum += np.exp(coupling*sum(state[i]==state[(i+1)%size] for i in range(size))+
                       field*sum(s==0 for s in state))
    check("final2_potts_transfer", abs(enum-np.trace(np.linalg.matrix_power(transfer,size)))/enum, 3e-14)

    # Quantum virial coefficients against converged grand partition sums.
    for eta in [-1,1]:
        x = .002
        def nd(zv): return sum(eta**(j-1)*zv**j/j**1.5 for j in range(1,30))
        zv = brentq(lambda zv: nd(zv)-x, .5*x, 2*x, xtol=1e-15)
        pres = sum(eta**(j-1)*zv**j/j**2.5 for j in range(1,30))/x
        expected = 1-eta*x/2**2.5+(1/8-2/3**2.5)*x*x
        check(f"final2_quantum_virial_{eta}", abs(pres-expected), 1e-10)

    # Coupled-order global minimization checked in m1,m2 rather than x,y.
    for r1,r2,w in [(-1.,-.8,.3),(-1.,-.4,1.6),(.2,-.4,1.6),(.2,.4,-.5)]:
        u,v = 1.,1.
        fun = lambda z: (r1*z[0]**2+r2*z[1]**2)/2+(z[0]**4+z[1]**4)/4+w*z[0]**2*z[1]**2/2
        sols = [minimize(fun,np.array(start),method='BFGS',tol=1e-11).fun
                for start in [(0,0),(1,0),(0,1),(1,1),(.3,.7)]]
        candidates = [0.]+[-r*r/4 for r in (r1,r2) if r<0]
        dd = 1-w*w
        if dd>0 and w*r2-r1>0 and w*r1-r2>0:
            candidates.append(-(r1*r1-2*w*r1*r2+r2*r2)/(4*dd))
        check(f"final2_coupled_order_{r1}_{r2}_{w}", abs(min(sols)-min(candidates)), 3e-11)

    # Full-field fixed-density energy derivative, including the saturated branch.
    for bb in [.01,.3,.7,.9,1.8]:
        hstep = 1e-5
        deriv = (spin_energy(bb+hstep)-spin_energy(bb-hstep))/(2*hstep)
        check(f"final3_magnetic_work_{bb}", abs(deriv+polarization(bb)), 2e-8)
    bc = 2**(-1/3); db = 1e-5
    check("final3_saturation_exponent", abs((1-polarization(bc-db))/(2*db)**1.5-1), .01)

    # Finite-band number, energy reflection, and fixed-density heat capacity.
    for bet in [-8.,-1.3,.8,7.]:
        filling = .27; mu = band_mu(bet,filling)
        f = lambda e: expit(-bet*(e-mu))
        nn = quad(f,0,1)[0]; energy = quad(lambda e:e*f(e),0,1)[0]
        muminus = band_mu(-bet,filling)
        energyminus = quad(lambda e:e*expit(bet*(e-muminus)),0,1)[0]
        check(f"final3_finite_band_{bet}", max(abs(nn-filling),abs(energy+energyminus-filling),
              abs(mu+muminus-1)), 2e-13)
    temp = .73; bet = 1/temp; mu = band_mu(bet,.27)
    moments = [quad(lambda e,j=j:e**j*expit(-bet*(e-mu))*expit(bet*(e-mu)),0,1)[0] for j in range(3)]
    cv = (moments[2]-moments[1]**2/moments[0])/temp**2
    def band_energy(t):
        b=1/t; u=band_mu(b,.27)
        return quad(lambda e:e*expit(-b*(e-u)),0,1)[0]
    check("final3_finite_band_heat", abs(cv-(band_energy(temp+1e-5)-band_energy(temp-1e-5))/2e-5), 2e-10)

    # Fixed-number harmonic Bose occupations: exhaustive ordered-state counting.
    q, n = .2, 4
    weights = np.zeros(n+1)
    for state in itertools.combinations_with_replacement(range(18),n):
        weights[state.count(0)] += q**sum(state)
    zz = np.prod([1/(1-q**j) for j in range(1,n+1)])
    expected = np.array([q**(n-j)*np.prod([1/(1-q**k) for k in range(1,n-j+1)]) /zz
                         for j in range(n+1)])
    check("final3_canonical_bose_enumeration", max(abs(weights.sum()/zz-1),np.max(abs(weights/weights.sum()-expected))), 4e-12)

    # Common-tangent regular solution near the continuous critical point.
    temp = .9999
    m = brentq(lambda m: np.arctanh(m)-m/temp, 1e-8,.1,xtol=1e-14)
    cv = m*m*(1-m*m)/(temp*(temp-1+m*m))
    check("final3_regular_solution_critical", max(abs(m*m/(3*(1-temp))-1),abs(cv-1.5)), .001)

    # Finite critical distribution and double-well susceptibility by quadrature.
    nn, bb, temp = 31.,1.3,.7; aa=nn*bb/(4*temp)
    zint = quad(lambda m: np.exp(-aa*m**4),-np.inf,np.inf)[0]
    m2 = quad(lambda m:m*m*np.exp(-aa*m**4),-np.inf,np.inf)[0]/zint
    m4 = quad(lambda m:m**4*np.exp(-aa*m**4),-np.inf,np.inf)[0]/zint
    check("final3_quartic_critical_distribution", max(abs(m2-aa**(-.5)*gamma(.75)/gamma(.25)),
          abs(m4-temp/(nn*bb))), 3e-12)
    nn, rr, bb, temp = 10000.,-1.,1.,1.
    weight = lambda m: np.exp(-nn*((m*m-1)**2)/4)
    zint=quad(weight,.7,1.3,epsabs=1e-12)[0]
    moment=quad(lambda m:m*m*weight(m),.7,1.3,epsabs=1e-12)[0]/zint
    check("final3_double_well_global_response", abs(moment-1), .0002)

    return {"checks":len(records),"all_passed":True,"results":records}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args()
    result=verify(); text=json.dumps(result,ensure_ascii=False,indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(text+'\n',encoding='utf-8')
    print(text)


if __name__=='__main__':
    main()
