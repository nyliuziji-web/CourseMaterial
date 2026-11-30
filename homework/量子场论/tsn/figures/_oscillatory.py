r"""Dimensionless oscillatory kernel for the two homework figures.

Inputs: nu, T_minus, T_plus and cutoff a, with omega_p=1 and 0<a<2.
Dependencies: NumPy and SciPy. Integration uses Si/Ci primitives and
sine/cosine-weighted quadrature.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import sici


def integrand(nu, t_minus, t_plus):
    nu = np.asarray(nu, dtype=float)
    out = np.empty_like(nu, dtype=complex)
    zero = nu == 0
    out[zero] = .5j*(t_plus-t_minus)
    z = nu[~zero]
    out[~zero] = -(np.expm1(1j*z*t_minus)-np.expm1(1j*z*t_plus))/(z*(2+z))
    return out


def primitive_integral(t, a):
    """Principal value for one exponential, valid for 0<a<2 and nonzero t."""
    if not (0 < a < 2 and t != 0):
        raise ValueError('Require 0<a<2 and T!=0')
    si, _ = sici(a*t)
    si_hi, _ = sici((2+a)*t)
    si_lo, _ = sici((2-a)*t)
    _, ci_hi = sici((2+a)*abs(t))
    _, ci_lo = sici((2-a)*abs(t))
    return -.5*(2j*si-np.exp(-2j*t)*(ci_hi-ci_lo+1j*(si_hi-si_lo)))


def weighted_primitive(t, a):
    """PV integral with no subtraction of nearly equal sine integrals.

    The 1/nu part is analytic; QUADPACK integrates only the smooth factor
    1/(nu+2), using oscillatory weights even when abs(T) is 1e10.
    """
    if not (0 < a < 2 and t != 0):
        raise ValueError('Require 0<a<2 and T!=0')
    real = quad(lambda z: 1/(z+2), -a, a, weight='cos', wvar=t,
                epsabs=1e-14)[0]
    imag = quad(lambda z: 1/(z+2), -a, a, weight='sin', wvar=t,
                epsabs=1e-14)[0]
    return -1j*sici(a*t)[0]+.5*(real+1j*imag)


def integral(t_minus, t_plus, a):
    return weighted_primitive(t_minus, a)-weighted_primitive(t_plus, a)


def verify():
    table = [(-20., 8., 1.), (-100., 40., 1.), (-1e10, 4e9, 1.),
             (-1e10, 4e9, 1e-5)]
    values = []
    for tm, tp, a in table:
        exact = integral(tm, tp, a)
        # Independent closed Si/Ci expression checks the complex result.
        check = primitive_integral(tm, a)-primitive_integral(tp, a)
        assert abs(exact-check) < 2e-12, (exact, check)
        assert integrand(np.array([0.]), tm, tp)[0] == .5j*(tp-tm)
        values.append(exact)
    # References from the Si/Ci expression evaluated at 60 decimal digits.
    # These relative checks protect the tiny real parts, which an absolute
    # tolerance on a result of magnitude pi would otherwise fail to test.
    reference_real = [-0.0490169734085967916211391072,
                      -0.0155590136558476482649683637,
                      -1.55714905981873362654567164e-10,
                      -1.16530017202529211317747207e-10]
    for value, reference in zip(values, reference_real):
        assert abs(value.real/reference-1) < 1e-9, (value, reference)
    u = np.geomspace(1e-11, 1, 4001)
    bound = np.minimum(1.4e10*u, 2)/(u*(2-u))
    assert np.all(np.abs(integrand(u, -1e10, 4e9)) <= bound*(1+1e-12))
    assert np.all(np.abs(integrand(-u, -1e10, 4e9)) <= bound*(1+1e-12))
    assert abs(values[2]-1j*np.pi) < 1e-8
    return values


if __name__ == '__main__':
    for result in verify():
        print(f'{result.real:.13g} {result.imag:+.13g}j')
