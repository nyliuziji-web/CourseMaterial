r"""Numerical checks for the MZS statistical-mechanics models.

Run: python mzs_models.py [--output results.json]
Dependencies: Python 3, NumPy, SciPy and mpmath.
Inputs are dimensionless ratios defined by the scales in each question.
Calculations use finite-state counting, quadrature, constrained minimization
and derivatives of partition functions.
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
from scipy.optimize import brentq, minimize_scalar, root
from scipy.special import expit, gammaln, zeta


def defect_moments(nsites: int, inverse_temperature: float):
    """Return E[n] and Var[n] for equal positive/negative defect numbers.

    inverse_temperature means epsilon/(k_B T); the energy is 2 epsilon n.
    Logarithmic binomial coefficients keep the exact finite-N trace stable.
    """
    nn=np.arange(nsites+1,dtype=float)
    logw=2*(gammaln(nsites+1)-gammaln(nn+1)-gammaln(nsites-nn+1))-2*inverse_temperature*nn
    ww=np.exp(logw-logw.max());ww/=ww.sum()
    mean=float(ww@nn)
    return mean,float(ww@(nn-mean)**2)


def verify():
    checks=[]
    def check(name,error,tolerance=1e-9,detail=None):
        error=float(error)
        if not math.isfinite(error) or error>tolerance:
            raise AssertionError((name,error,tolerance))
        checks.append(dict(name=name,error=error,tolerance=tolerance,detail=detail))
    mp.mp.dps=45
    # 1. Radiation plus gas: independent entropy derivatives give the adiabat.
    for T,V in [(1.2,.8),(.3,2.1),(3.1,1.7)]:
        N,a=1.3,.7
        S=lambda t,v:N*(1.5*mp.log(t)+mp.log(v))+4*a*v*t**3/3
        cv=T*mp.diff(lambda t:S(t,V),T)
        slope=-V/T*mp.diff(lambda v:S(T,v),V)/mp.diff(lambda t:S(t,V),T)
        check('mid1_radiation_adiabat',abs(slope+(N+4*a*V*T**3/3)/(1.5*N+4*a*V*T**3)))
        check('mid1_radiation_Cv',abs(cv-(1.5*N+4*a*V*T**3)))
    # 2. Volume-dependent Schottky system: derivative of free energy.
    alpha,g,T,V=1.4,3,1.1,1.7
    F=lambda v:-T*mp.log(1+g*mp.exp(-v**(-alpha)/T))
    Delta=V**(-alpha);r=g*np.exp(-Delta/T)/(1+g*np.exp(-Delta/T))
    pressure=alpha*Delta*r/V
    check('mid1_twolevel_pressure',abs(-mp.diff(F,V)-pressure))
    derivative=-alpha*Delta*r/V**2*(alpha+1-alpha*Delta/T*(1-r))
    check('mid1_twolevel_compressibility',abs(-mp.diff(F,V,2)-derivative))
    xpeak=brentq(lambda x:x*np.tanh((x-np.log(g))/2)-2,np.log(g)+1e-10,15)
    cv=lambda x:x*x*g*mp.exp(-x)/(1+g*mp.exp(-x))**2
    check('mid1_twolevel_heat_capacity_peak',abs(mp.diff(cv,xpeak)),1e-10)
    # 3. Finite-height gravity: original position distribution, moments.
    for x in [.01,.6,8.]:
        Z=quad(lambda t:np.exp(-x*t),0,1)[0]
        mean=quad(lambda t:t*np.exp(-x*t),0,1)[0]/Z
        var=quad(lambda t:(t-mean)**2*np.exp(-x*t),0,1)[0]/Z
        check('mid1_gravity_height',abs(mean-(1/x-1/np.expm1(x))),2e-12)
        check('mid1_gravity_heat_capacity',abs(1.5+x*x*var-(2.5-x*x*np.exp(x)/np.expm1(x)**2)),2e-10)
    # 4. Microcanonical oscillator marginal: exact integer compositions.
    M,Q=5,9
    states=np.array([s for s in itertools.product(range(Q+1),repeat=M-1) if sum(s)<=Q])
    states=np.column_stack((states,Q-states.sum(axis=1)))
    check('mid1_oscillator_multiplicity',abs(len(states)-math.comb(Q+M-1,M-1)),0)
    var=Q*(M-1)*(Q+M)/(M*M*(M+1));cov=-Q*(Q+M)/(M*M*(M+1))
    check('mid1_oscillator_variance',abs(np.var(states[:,0])-var))
    check('mid1_oscillator_cross_covariance',abs(np.cov(states[:,:2].T,bias=True)[0,1]-cov))
    # 5. Four-direction chain: exact single-step weights and entropy.
    for y in [-1.3,.2,2.7]:
        steps=np.array([1.,-1.,0.,0.]);w=np.exp(y*steps);w/=sum(w)
        xx=float(w@steps);entropy=-float(w@np.log(w))
        check('mid1_chain_extension',abs(xx-np.tanh(y/2)))
        check('mid1_chain_fixed_extension_entropy',abs(entropy-(np.log(4)-np.log(1-xx*xx)-2*xx*np.arctanh(xx))))
    # 6. Nonquadratic oscillator phase volume: beta trace and inverse Laplace.
    aa,kk,beta=.7,1.6,.8
    zp=2*quad(lambda p:np.exp(-beta*aa*p**3),0,np.inf)[0]
    zq=2*quad(lambda q:np.exp(-beta*kk*q**6),0,np.inf)[0]
    C=4*float(mp.gamma(mp.mpf(4)/3)*mp.gamma(mp.mpf(7)/6))/(aa**(1/3)*kk**(1/6))
    check('mid2_nonquadratic_partition',abs(zp*zq-C*beta**(-.5)),2e-10)
    N=7
    omega=lambda E:C**N*E**(N/2-1)/math.gamma(N/2)
    trace=quad(lambda E:omega(E)*np.exp(-beta*E),0,np.inf)[0]
    check('mid2_phase_volume_laplace',abs(trace/(C*beta**(-.5))**N-1),2e-10)
    # 7. Dimerization: constrained canonical free energy minimum.
    T,chi,n0,la,ld,ga,gd=1.4,2.3,.08,.9,.9/np.sqrt(2),2.,3.
    K=ga*ga/gd*ld**3/la**6*np.exp(-chi/T);k=K/(2*n0)
    x=2*k/(k+np.sqrt(k*k+4*k))
    f=lambda y:T*(n0*y*(np.log(n0*y*la**3/ga)-1)+n0*(1-y)/2*(np.log(n0*(1-y)/2*ld**3/gd)-1))-chi*n0*(1-y)/2
    opt=minimize_scalar(f,bounds=(1e-9,1-1e-9),method='bounded',options={'xatol':1e-13})
    check('mid2_dimer_equilibrium',abs(opt.x-x),3e-8)
    # 8. Rotating cylinder: radial integral and momentum Gaussian fluctuations.
    for s in [.03,.9,5.]:
        Z=quad(lambda t:np.exp(s*t),0,1)[0]
        aa=quad(lambda t:t*np.exp(s*t),0,1)[0]/Z
        vv=quad(lambda t:(t-aa)**2*np.exp(s*t),0,1)[0]/Z
        check('mid2_rotating_cylinder_radius',abs(aa-(1/(-np.expm1(-s))-1/s)),2e-12)
        check('mid2_rotating_cylinder_variance',abs(vv-(1/s**2-np.exp(s)/np.expm1(s)**2)),2e-10)
    # 9. Compound Poisson gas: finite sum of conditional gamma moments.
    nu,beta=2.7,1.3
    ns=np.arange(70.);pp=np.exp(-nu+ns*np.log(nu)-gammaln(ns+1))
    em=1.5*ns/beta
    e2=(1.5*ns+(1.5*ns)**2)/beta**2
    check('mid2_compound_energy_variance',abs(pp@e2-(pp@em)**2-15*nu/(4*beta**2)))
    check('mid2_compound_energy_number_covariance',abs(pp@(em*ns)-(pp@em)*(pp@ns)-1.5*nu/beta))
    # 10. Coexistence: analytic pressure differentiated independently.
    ell0,dc,T0,R,T=5.2,.4,1.1,1.7,1.6
    lp=lambda t:(ell0-dc*T0)/R*(1/T0-1/t)+dc/R*mp.log(t/T0)
    check('mid2_clapeyron_pressure',abs(mp.diff(lp,T)-(ell0+dc*(T-T0))/(R*T*T)))
    # 11. Ternary entropy Hessian and multinomial inverse covariance.
    xa,xb=.2,.3;xc=1-xa-xb
    H=np.array([[1/xa+1/xc,1/xc],[1/xc,1/xb+1/xc]])
    cov=np.diag([xa,xb])-np.outer([xa,xb],[xa,xb])
    check('mid3_ternary_covariance',np.max(abs(np.linalg.inv(H)-cov)))
    check('mid3_ternary_determinant',abs(np.linalg.det(H)-1/(xa*xb*xc)))
    # 12. Spin-one trace: heat capacity as an independently differentiated energy.
    D,b,T=1.6,.7,.9
    def spin_u(t):
        ee=[D+b,mp.mpf('0'),D-b];ww=[mp.exp(-e/t) for e in ee]
        return sum(e*w for e,w in zip(ee,ww))/sum(ww)
    energy=np.array([D+b,0,D-b]);w=np.exp(-energy/T);w/=sum(w)
    check('mid3_spinone_heat_capacity',abs(mp.diff(spin_u,T)-float(w@(energy-w@energy)**2)/T**2))
    # 13. Neutral defects: exact finite trace and both asymptotic regimes.
    N=2000;x=1.3;m,v=defect_moments(N,x);r=expit(-x)
    check('mid3_defect_saddle_mean',abs(m/N-r),2e-4)
    check('mid3_defect_saddle_variance',abs(v/(N*r*(1-r)/2)-1),1e-3)
    N,x=12,12.;m,v=defect_moments(N,x)
    check('mid3_defect_first_pair',abs(m/(N*N*np.exp(-2*x))-1),2e-8)
    # 14. Two-state detailed balance: relative-entropy decay identity.
    beta,Delta,Gamma,p=.8,1.9,1.2,.4
    up=Gamma*np.exp(-beta*Delta/2);down=Gamma*np.exp(beta*Delta/2)
    pe=expit(-beta*Delta);dp=up*(1-p)-down*p
    derivative=dp*np.log(p*(1-pe)/(pe*(1-p)))
    a,b=up*(1-p),down*p
    check('mid3_markov_entropy_production',abs(-derivative-(a-b)*np.log(a/b)))
    # 15. Bounded two-system marginal: finite hypergeometric sum.
    N1,N2,Q=7,9,11;N=N1+N2
    qq=np.arange(max(0,Q-N2),min(N1,Q)+1)
    pp=np.array([math.comb(N1,int(q))*math.comb(N2,int(Q-q))/math.comb(N,Q) for q in qq])
    check('mid3_hypergeometric_variance',abs(pp@(qq-N1*Q/N)**2-N1*N2*Q*(N-Q)/(N*N*(N-1))))
    # 16. Rotating harmonic Bose trace: derivative of grand potential.
    wr,wz,Omega,T=2.,1.1,.7,.6
    phi=lambda o:-mp.zeta(4)*T**4/((wr*wr-o*o)*wz)
    Lex=2*Omega/(wr*wr-Omega*Omega)*float(mp.zeta(4))*T**4/((wr*wr-Omega*Omega)*wz)
    check('final1_rotating_bose_angular_momentum',abs(-mp.diff(phi,Omega)-Lex))
    # 17. Intrinsic semiconductor: charge neutrality and fixed-volume derivative.
    me,mh,ge,gh,Eg,T=.7,1.4,2,4,3.,.3
    nc=ge*(me*T/(2*np.pi))**1.5;nv=gh*(mh*T/(2*np.pi))**1.5
    mu=Eg/2+.5*T*np.log((gh/ge)*(mh/me)**1.5)
    check('final1_semiconductor_charge_neutrality',abs(nc*np.exp(-(Eg-mu)/T)-nv*np.exp(-mu/T)))
    ni=lambda t:mp.sqrt(ge*gh)*(me*mh)**mp.mpf('.75')*(t/(2*mp.pi))**mp.mpf('1.5')*mp.exp(-Eg/(2*t))
    check('final1_semiconductor_heat_capacity',abs(mp.diff(lambda t:ni(t)*(Eg+3*t),T)-ni(T)*(.5*(Eg/T)**2+3*Eg/T+7.5)))
    # 18. Debye integral and branch cutoff: no identical-frequency assumption.
    integ=quad(lambda x:x**3*np.exp(-x)/(-np.expm1(-x)),0,np.inf)[0]
    check('final1_debye_integral',abs(integ-np.pi**4/15))
    for speed in [1.2,2.7]:
        kd=(6*np.pi**2)**(1/3)
        modes=quad(lambda w:w*w/(2*np.pi**2*speed**3),0,speed*kd)[0]
        check('final1_debye_branch_count',abs(modes-1))
    # 19. Binary virial Hessian at half composition.
    B,Bx,n=.7,1.2,.08
    f=lambda x:x*mp.log(x)+(1-x)*mp.log(1-x)+n*(B*(x*x+(1-x)**2)+2*Bx*x*(1-x))
    check('final1_binary_virial_curvature',abs(mp.diff(f,.5,2)-(4-4*n*(Bx-B))))
    # 20. Antiferromagnetic mean field: solve both sublattice equations in field.
    for T in [1.3,.7]:
        Jz=1.;ell=0. if T>1 else brentq(lambda e:np.tanh(e/T)-e,1e-8,1)
        def magnet(h,hs):
            sol=root(lambda y:[y[0]-np.tanh((h+hs-y[1])/T),y[1]-np.tanh((h-hs-y[0])/T)],[ell,-ell],tol=1e-11)
            assert sol.success or np.linalg.norm(sol.fun)<1e-11
            return np.array([(sol.x[0]+sol.x[1])/2,(sol.x[0]-sol.x[1])/2])
        dh=1e-6
        cu=(magnet(dh,0)[0]-magnet(-dh,0)[0])/(2*dh)
        cs=(magnet(0,dh)[1]-magnet(0,-dh)[1])/(2*dh)
        aa=1-ell*ell
        check('final1_AF_uniform_response',abs(cu-aa/(T+aa)),2e-8)
        check('final1_AF_staggered_response',abs(cs-aa/(T-aa)),2e-8)
    # 21. Gravity Bose density of states: trace directly from z and momentum.
    beta,force=1.3,.8
    direct=quad(lambda p:p*p*np.exp(-beta*p*p/2),0,np.inf)[0]/(2*np.pi**2)*quad(lambda zz:np.exp(-beta*force*zz),0,np.inf)[0]
    trace=(1/(2*np.pi))**1.5/force*beta**(-2.5)
    check('final2_gravity_bose_trace',abs(direct-trace))
    # 22. Anisotropic mass determinant Jacobian via a product Gaussian trace.
    masses=np.array([.7,1.3,2.8]);beta=.9
    direct=np.prod([quad(lambda p:np.exp(-beta*p*p/(2*m)),-np.inf,np.inf)[0] for m in masses])/(2*np.pi)**3
    check('final2_ellipsoid_trace',abs(direct-np.sqrt(np.prod(masses))/(2*np.pi*beta)**1.5))
    # 23. Decorated finite ring: sum ALL original spins before transfer reduction.
    N=6
    sigma=np.array(list(itertools.product([-1,1],repeat=N)),float)
    deco=np.array(list(itertools.product([-1,0,1],repeat=N)),float)
    neighbor=np.roll(sigma,-1,axis=1)
    for J0,J,D,beta in [(-.4,.8,1.1,.7),(.2,1.,2.,1.3)]:
        energy=-J0*np.sum(sigma*neighbor,axis=1)[:,None]-J*(sigma+neighbor)@deco.T+D*np.sum(deco*deco,axis=1)[None,:]
        weights=np.exp(-beta*energy);Z=weights.sum()
        wp=np.exp(beta*J0)*(1+2*np.exp(-beta*D)*np.cosh(2*beta*J));wa=np.exp(-beta*J0)*(1+2*np.exp(-beta*D))
        check('final2_decorated_partition',abs(Z/((wp+wa)**N+(wp-wa)**N)-1),3e-12)
        t=(wp-wa)/(wp+wa)
        corr=(weights*(sigma[:,0]*sigma[:,2])[:,None]).sum()/Z
        check('final2_decorated_correlation',abs(corr-(t*t+t**(N-2))/(1+t**N)))
    J0,J,D=0.,1.,2.
    energy=-J0*np.sum(sigma*neighbor,axis=1)[:,None]-J*(sigma+neighbor)@deco.T+D*np.sum(deco*deco,axis=1)[None,:]
    check('final2_decorated_multicritical_ground_count',abs(np.count_nonzero(abs(energy-energy.min())<1e-12)-(3**N+1)),0)
    # 24. Gaussian repulsion: original Mayer radial integral versus convergent sum.
    for q in [.2,1.2,3.]:
        integ=2*np.pi*quad(lambda r:-np.expm1(-q*np.exp(-r*r))*r*r,0,np.inf,epsabs=1e-12)[0]
        series=np.pi**1.5/2*sum((-1)**(j+1)*q**j/(math.factorial(j)*j**1.5) for j in range(1,80))
        check('final2_gaussian_virial_series',abs(integ-series),2e-11)
    # 25. Domain wall: differentiated profile, energy integral, translational zero mode.
    r,u,kappa=-.8,1.3,1.7;m0=np.sqrt(-r/u);delta=np.sqrt(2*kappa/(-r))
    profile=lambda x:m0*mp.tanh(x/delta)
    for x in [-2.,.3,1.7]:
        check('final2_domain_wall_equation',abs(kappa*mp.diff(profile,x,2)-r*profile(x)-u*profile(x)**3))
        check('final2_domain_wall_zero_mode',abs(-kappa*mp.diff(profile,x,3)+(r+3*u*profile(x)**2)*mp.diff(profile,x)))
    tension=quad(lambda x:kappa*(m0/delta/np.cosh(x/delta)**2)**2,-25*delta,25*delta)[0]
    check('final2_domain_wall_tension',abs(tension-2*np.sqrt(2*kappa)*abs(r)**1.5/(3*u)))
    # 26. Two-component Bose threshold solved independently for each field.
    g32=lambda z:float(mp.polylog(mp.mpf('1.5'),z))
    critical=[]
    for b in [0,.1,1.,8.]:
        tc=brentq(lambda t:t**1.5*(float(mp.zeta(1.5))+g32(np.exp(-2*b/t)))-float(mp.zeta(1.5)),.2,1.1)
        critical.append(tc)
    check('final3_two_component_bose_zero_field',abs(critical[0]-2**(-2/3)),1e-11)
    check('final3_two_component_bose_monotone',max(0,-min(np.diff(critical))),0,critical)
    # 27. Quartic 2D Fermi band: solve density integral, test low-T coefficient.
    A,B,qF=1.2,.6,1.1;ef=A*qF+B*qF*qF
    dos=lambda E:1/np.sqrt(A*A+4*B*E)
    for T in [.02,.01]:
        density=lambda mu:quad(lambda E:dos(E)*expit((mu-E)/T),0,ef+2,points=[max(mu,0)],epsabs=1e-11)[0]
        chemical=brentq(lambda mu:density(mu)-qF,ef-.1,ef+.1,xtol=1e-13)
        coeff=np.pi*np.pi*B/(3*(A*A+4*B*ef))
        check('final3_quartic_fermi_sommerfeld',abs((chemical-ef)/T**2-coeff),2e-4)
    # 28. Gapped nonconserved Bose gas: asymptotic energies from exact integrals.
    def eu(d):
        return quad(lambda e:e*e*np.sqrt(e*e-d*d)*np.exp(-e)/(-np.expm1(-e)),d,np.inf,epsabs=1e-12)[0]/(2*np.pi**2)
    def pressure(d):
        return quad(lambda e:(e*e-d*d)**1.5*np.exp(-e)/(-np.expm1(-e)),d,np.inf,epsabs=1e-12)[0]/(6*np.pi**2)
    for d in [.02,.01]:
        check('final3_gapped_bose_highT_energy',abs((eu(d)-np.pi**2/30)/d**2+1/24),3e-5)
        check('final3_gapped_bose_highT_pressure',abs((pressure(d)-np.pi**2/90)/d**2+1/24),6e-4)
    # Shift by gap before quadrature, avoiding underflow in the low-T test.
    d=1000.
    scaled_n=quad(lambda t:(d+t)*np.sqrt(t*(2*d+t))*np.exp(-t),0,np.inf)[0]/(2*np.pi**2)
    check('final3_gapped_bose_lowT_count',abs(scaled_n/(d/(2*np.pi))**1.5-1),.002)
    # 29. Fixed-magnetization ring: enumerate configurations and ground correlation.
    N,n=10,5
    states=np.array([s for s in itertools.product([-1,1],repeat=N) if sum(v==1 for v in s)==n])
    walls=np.sum(states!=np.roll(states,-1,axis=1),axis=1)
    for k in range(1,min(n,N-n)+1):
        exact=math.comb(n-1,k-1)*math.comb(N-n-1,k-1)*N//k
        check('final3_fixed_magnetization_domain_count',abs(np.count_nonzero(walls==2*k)-exact),0)
    ground=states[walls==2]
    for rr in range(N//2+1):
        check('final3_fixed_magnetization_ground_correlation',abs(np.mean(ground[:,0]*ground[:,rr])-(1-4*rr/N)),1e-14)
    # 30. Gaussian field: cutoff covariance integral and Ginzburg coefficient.
    kappa,r,cutoff,T=1.4,.3,7.,1.2;xi=np.sqrt(kappa/r)
    c0=T/(2*np.pi**2)*quad(lambda k:k*k/(r+kappa*k*k),0,cutoff)[0]
    check('final3_gaussian_cutoff_variance',abs(c0-T/(2*np.pi**2*kappa)*(cutoff-np.arctan(cutoff*xi)/xi)))
    longwave=quad(lambda t:t*t/(1+t*t),0,1)[0]
    check('final3_ginzburg_integral',abs(longwave-(1-np.pi/4)))
    # Historical MZS 2015: 2D linear-dispersion two-spin number conservation.
    ef,b=1.8,.4;mu=np.sqrt(ef*ef-b*b)
    direct=sum(quad(lambda p:p,0,mu+s*b)[0] for s in [-1,1])
    check('old2015_linear_spin_number',abs(direct-ef*ef))
    return {'checks':len(checks),'passed':True,'records':checks,
            'precision':{'mpmath_decimal_digits':mp.mp.dps,'quadrature':'adaptive QUADPACK'},
            'scope':'MZS six independent mock papers and selected historical hard formulas'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path)
    args=parser.parse_args();result=verify();body=json.dumps(result,indent=2,ensure_ascii=False)
    if args.output:args.output.write_text(body+'\n')
    print(body)

if __name__=='__main__':main()
