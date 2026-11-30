#!/usr/bin/env python3
r"""Numerical checks for the HHQ statistical-mechanics models.

Run: python hhq_models.py
Dependencies: Python 3.10+, NumPy, SciPy and SymPy.
Energy, length and k_B are divided by the positive reference scales defined
below. The program prints JSON residuals and raises on failed comparisons.
"""
import itertools
import json
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import expit,gamma,ndtr


def check(name,error,tolerance,results):
    error=float(error)
    if not np.isfinite(error) or error>tolerance:
        raise AssertionError((name,error,tolerance))
    results[name]={'error':error,'tolerance':tolerance}


def main():
    out={}
    # Direct quartic integrals, independent of the gamma-function evaluation.
    beta,kappa,mass=1.3,2.1,.8
    norm=quad(lambda x:np.exp(-beta*kappa*x**4),-np.inf,np.inf,epsabs=1e-12)[0]
    analytic=gamma(.25)/(2*(beta*kappa)**.25)
    check('quartic_position_partition',abs(norm-analytic),1e-10,out)
    e4=quad(lambda x:x**4*np.exp(-beta*kappa*x**4),-np.inf,np.inf,epsabs=1e-12)[0]/norm
    e8=quad(lambda x:x**8*np.exp(-beta*kappa*x**4),-np.inf,np.inf,epsabs=1e-12)[0]/norm
    check('quartic_mean_potential',abs(kappa*e4-1/(4*beta)),1e-10,out)
    check('quartic_potential_variance',abs(kappa**2*(e8-e4**2)-1/(4*beta**2)),1e-10,out)
    # Full coupled Gaussian matrix, with x,y,px,py,pz ordering.
    omega0,omega=1.7,.8
    matrix=np.diag([mass*omega0**2,mass*omega0**2,1/mass,1/mass,1/mass])
    matrix[0,3]=matrix[3,0]=-omega
    matrix[1,2]=matrix[2,1]=omega
    covariance=np.linalg.inv(beta*matrix)
    jmat=np.zeros((5,5));jmat[0,3]=jmat[3,0]=.5;jmat[1,2]=jmat[2,1]=-.5
    delta=omega0**2-omega**2
    mean_j=np.trace(jmat@covariance)
    var_j=2*np.trace(jmat@covariance@jmat@covariance)
    check('rotation_mean_angular_momentum',abs(mean_j-2*omega/(beta*delta)),1e-12,out)
    check('rotation_angular_variance',abs(var_j-2*(omega0**2+omega**2)/(beta**2*delta**2)),1e-12,out)
    # Finite bath: exact simplex marginal integrated directly.
    M,E=7,11.3
    density=lambda u:M/E*(1-u/E)**(M-1)
    mu=quad(lambda u:u*density(u),0,E)[0]
    moment=quad(lambda u:u*u*density(u),0,E)[0]
    check('finite_bath_mean',abs(mu-E/(M+1)),1e-12,out)
    check('finite_bath_variance',abs(moment-mu*mu-M*E*E/((M+1)**2*(M+2))),1e-12,out)
    # Truncated elastic volume: direct positive-half-line integration.
    max_mean=max_var=0.0
    for pressure,temp in itertools.product([.4,1,1.8],[.3,.04]):
        vc=1-pressure;sigma=np.sqrt(temp);z=vc/sigma
        rr=np.exp(-z*z/2)/np.sqrt(2*np.pi)/ndtr(z)
        fn=lambda v:np.exp(-((v-vc)**2-max(0,-vc)**2)/(2*sigma*sigma))
        moments=[quad(lambda v,p=p:v**p*fn(v),0,np.inf,epsabs=1e-12)[0] for p in range(3)]
        mn=moments[1]/moments[0];vv=moments[2]/moments[0]-mn*mn
        max_mean=max(max_mean,abs(mn-(vc+sigma*rr)))
        max_var=max(max_var,abs(vv-sigma*sigma*(1-z*rr-rr*rr)))
    check('truncated_volume_mean_all_pressure_branches',max_mean,1e-10,out)
    check('truncated_volume_variance_all_pressure_branches',max_var,1e-10,out)
    # Alternating Ising ring: sum every microscopic configuration.
    length=8;beta=.73;j1,j2=.8,1.4
    couplings=np.array([j1,j2]*(length//2))
    states=np.asarray(list(itertools.product([-1,1],repeat=length)))
    energies=-np.sum(couplings*states*np.roll(states,-1,axis=1),axis=1)
    weights=np.exp(-beta*energies);partition=weights.sum()
    ts=np.tanh(beta*couplings);ring=np.prod(ts)
    closed=2**length*np.prod(np.cosh(beta*couplings))*(1+ring)
    check('alternating_Ising_full_enumeration_Z',abs(partition/closed-1),1e-12,out)
    errors=[]
    for distance in range(1,length):
        direct=np.dot(weights,states[:,0]*states[:,distance])/partition
        short=np.prod(ts[:distance]);long=np.prod(ts[distance:])
        errors.append(abs(direct-(short+long)/(1+ring)))
    check('alternating_Ising_every_finite_ring_correlation',max(errors),1e-12,out)
    # Exact 2D energy difference, from separate Fermi and Bose energy integrals.
    density_2d,temp,D0=.8,1.3,1.0
    xx=density_2d/(D0*temp)
    mu_f=temp*np.log(np.expm1(xx));mu_b=temp*np.log(-np.expm1(-xx))
    ef=quad(lambda e:D0*e*expit((mu_f-e)/temp),0,np.inf,epsabs=1e-11)[0]
    eb=quad(lambda e:D0*e*np.exp((mu_b-e)/temp)/(-np.expm1((mu_b-e)/temp)),0,np.inf,epsabs=1e-11)[0]
    check('two_dimensional_Bose_Fermi_energy_difference',abs(ef-eb-density_2d**2/(2*D0)),1e-10,out)
    # Spin-one tricritical coefficient from an exact symbolic logarithm.
    order=sp.symbols('m')
    f=sp.Rational(3,2)*order**2-sp.log(1+sp.Rational(1,2)*sp.cosh(3*order))
    series=sp.series(f,order,0,8).removeO().expand()
    assert series.coeff(order,2)==0 and series.coeff(order,4)==0
    assert series.coeff(order,6)==sp.Rational(9,40)
    out['spin_one_tricritical_series']={'quadratic':0,'quartic':0,'sixth':'9/40 for k_B*T=1, J=3'}
    # Elastic first-order coexistence: evaluate both stationarity and equality.
    u,c=-.4,1.1;rr=3*u*u/(16*c);ys=-3*u/(4*c)
    check('elastic_coexistence_stationarity',abs(rr+u*ys+c*ys*ys),1e-14,out)
    check('elastic_coexistence_equal_free_energies',abs(rr*ys/2+u*ys*ys/4+c*ys**3/6),1e-14,out)
    # Finite-mode Bose model: explicit state sums, not derivatives of closed Z.
    zerr=perr=0.0
    for N,q in itertools.product([1,2,5,12],[.13,.65,.95]):
        triples=[(N-a-b,a,b) for a in range(N+1) for b in range(N-a+1)]
        weights=np.array([q**(a+2*b) for _,a,b in triples])
        Z=weights.sum();closed=(1-q**(N+1))*(1-q**(N+2))/((1-q)*(1-q*q))
        zerr=max(zerr,abs(Z/closed-1))
        for j in range(N+1):
            direct=sum(w for (n0,_,_),w in zip(triples,weights) if n0==j)/Z
            expected=q**(N-j)*(1-q**(N-j+1))/((1-q)*closed)
            perr=max(perr,abs(direct-expected))
    check('three_mode_Bose_all_partition_sums',zerr,1e-12,out)
    check('three_mode_Bose_all_ground_probabilities',perr,1e-12,out)
    degerr=0.0
    for N in [1,2,5,12]:
        ground=np.array([N-a-b for a in range(N+1) for b in range(N-a+1)])
        degerr=max(degerr,abs(np.var(ground)-N*(N+3)/18))
    check('three_mode_Bose_degenerate_variance',degerr,1e-12,out)
    # Fermi sphere overlap by a radial/solid-angle integral.
    errors=[]
    for q in [.1,.4,1,1.9,2,2.5]:
        def shell(r):
            if r==0:return 0.0
            threshold=(1-r*r-q*q)/(2*r*q)
            angle_length=np.clip(threshold+1,0,2)
            return 2*np.pi*r*r*angle_length
        points=[v for v in [abs(1-q),1-q] if 0<v<1]
        overlap=quad(shell,0,1,points=points,epsabs=1e-11,epsrel=1e-11)[0]
        numerical=1-overlap/(4*np.pi/3)
        expected=3*q/4-q**3/16 if q<=2 else 1
        errors.append(abs(numerical-expected))
    check('Fermi_structure_factor_sphere_integral',max(errors),1e-10,out)
    # Repulsive inverse power: independent original-r integration.
    power,x=7.2,.8
    b2=2*np.pi*quad(lambda r:(-np.expm1(-x/r**power))*r*r,0,np.inf,epsabs=1e-10)[0]
    formula=2*np.pi/3*gamma(1-3/power)*x**(3/power)
    check('inverse_power_second_virial_integral',abs(b2-formula),1e-9,out)
    # The resummed Debye ring integral, with an analytic large-y tail bound.
    ring=lambda y:1-y*y*np.log1p(1/(y*y)) if y>0 else 1
    integral=quad(ring,0,100,epsabs=1e-11)[0]
    # Integral tail = 1/(2R)-1/(9R^3)+1/(20R^5)+... .
    R=100.;tail=1/(2*R)-1/(9*R**3)+1/(20*R**5)
    check('resummed_Debye_integral',abs(integral+tail-np.pi/3),1e-9,out)
    print(json.dumps(out,indent=2))


if __name__=='__main__':main()
