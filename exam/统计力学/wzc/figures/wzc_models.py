#!/usr/bin/env python3
r"""Numerical checks for the WZC statistical-mechanics models.

Run: python wzc_models.py [--output results.json]
Dependencies: Python 3.10+, NumPy, SciPy and mpmath.
Scaled calculations use the energy, length and temperature units defined
below; transport and Brownian-data calculations use SI. Checks compare
quadrature, finite-state enumeration, matrix evolution and asymptotic limits.
"""
import argparse
import itertools
import json
from pathlib import Path
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from scipy.linalg import expm, solve_continuous_lyapunov
from scipy.optimize import brentq, minimize_scalar
from scipy.special import beta, expit, gammaln

mp.mp.dps=40
CHECKS=[]
def close(name, actual, expected, rtol=2e-8, atol=2e-10):
    a=np.asarray(actual,dtype=float); b=np.asarray(expected,dtype=float)
    error=float(np.max(np.abs(a-b)))
    ok=bool(np.allclose(a,b,rtol=rtol,atol=atol))
    CHECKS.append({'name':name,'passed':ok,'max_abs_error':error})
    if not ok: raise AssertionError((name,a,b,error))
def require(name, condition):
    CHECKS.append({'name':name,'passed':bool(condition)})
    if not condition: raise AssertionError(name)
def mdiff(f,x): return float(mp.diff(f,mp.mpf(x)))
def regular_binodal(t):
    return brentq(lambda x:np.log(x/(1-x))+2/t*(1-2*x),1e-12,.5-1e-7)
def potts_free(m,t):
    """f/J for k_B T/J=t; m in [-1/2,1]."""
    p=np.array([(1+2*m)/3,(1-m)/3,(1-m)/3])
    return -.5*np.sum(p*p)+t*np.sum(np.where(p>0,p*np.log(np.maximum(p,1e-300)),0))
def brownian_correlation(t,gamma,omega0=1.):
    """C(t)/C(0), t measured in the chosen time unit."""
    t=np.asarray(t)
    if np.isclose(gamma,omega0):return np.exp(-gamma*t)*(1+gamma*t)
    if gamma<omega0:
        w=np.sqrt(omega0**2-gamma**2)
        return np.exp(-gamma*t)*(np.cos(w*t)+gamma/w*np.sin(w*t))
    w=np.sqrt(gamma**2-omega0**2)
    return .5*((1+gamma/w)*np.exp((-gamma+w)*t)+(1-gamma/w)*np.exp((-gamma-w)*t))

def run():
    # Finite reservoirs, EOS integrability, Joule--Thomson and thermoelasticity.
    for a1,a2,T1,T2 in [(2.,3.,5.,1.),(.7,4.,8.,3.)]:
        Tf=np.sqrt((a1*T1*T1+a2*T2*T2)/(a1+a2)); Tr=(a1*T1+a2*T2)/(a1+a2)
        U=lambda S:S*S/(2*a1)+(a1*T1+a2*T2-S)**2/(2*a2)
        opt=minimize_scalar(U,bounds=(0,a1*T1+a2*T2),method='bounded')
        close('finite-body minimum-energy temperature',opt.x/a1,Tr,rtol=1e-7)
        close('finite-body maximum work',.5*(a1*T1*T1+a2*T2*T2)-opt.fun,a1*a2*(T1-T2)**2/(2*(a1+a2)))
        require('finite-body entropy production',Tf>=Tr)
    R,b,a,c=1.,.7,1.4,2.3
    for T,v in [(1.2,1.6),(2.,4.)]:
        p=lambda tt,vv:tt*(R/(vv-b)-a/vv**2)
        s=lambda tt,vv:c*mp.log(tt)+R*mp.log(vv-b)+a/vv
        close('EOS entropy volume derivative',mdiff(lambda vv:s(T,vv),v),mdiff(lambda tt:p(tt,v),T))
        close('EOS internal energy compatibility',T*mdiff(lambda tt:p(tt,v),T)-p(T,v),0)
        cp=c-(R/(v-b)-a/v**2)**2/(-R/(v-b)**2+2*a/v**3)
        h=lambda tt,vv:c*tt+p(tt,vv)*vv
        vT=-(R/(v-b)-a/v**2)/(T*(-R/(v-b)**2+2*a/v**3))
        close('EOS heat capacity path derivative',mdiff(lambda tt:h(tt,v),T)+mdiff(lambda vv:h(T,vv),v)*vT,cp)
    close('EOS stability threshold',minimize_scalar(lambda x:x**3/(2*(x-1)**2),bounds=(1.01,8),method='bounded').fun,27/8)
    aa,bb,dd=2.,.8,.4
    Ti=(aa+np.sqrt(aa*aa+3*bb*dd))/bb
    close('Joule Thomson inversion',2*aa/Ti+3*dd/Ti**2-bb,0)
    C0,k0,alpha,T0=2.1,1.4,.12,1.
    T,x=1.3,.7; kap=k0*(1-alpha*(T-T0)); ff=kap*x
    S=lambda tt,xx:C0*mp.log(tt/T0)+k0*alpha*xx**2/2
    close('thermoelastic fixed-force heat',T*mdiff(lambda tt:S(tt,ff/(k0*(1-alpha*(tt-T0)))),T),C0+T*(k0*alpha*x)**2/kap)
    tx=lambda xx:T*mp.exp(-k0*alpha*(xx**2-x**2)/(2*C0))
    close('thermoelastic adiabatic stiffness',mdiff(lambda xx:k0*(1-alpha*(tx(xx)-T0))*xx,x),kap+T*(k0*alpha*x)**2/C0)
    for dc in [-.8,0,.6]:
        l0,Tref,dv=1.2,1.1,.7
        pc=lambda tt:(l0*(tt/Tref-1)+dc*(tt*mp.log(tt/Tref)-(tt-Tref)))/dv
        close('phase coexistence Clapeyron',mdiff(pc,1.5),(l0/Tref+dc*np.log(1.5/Tref))/dv)
    # Regular solution, curvature energy, reaction and finite-time engine.
    for t in [.5,.9,.99]:
        xb=regular_binodal(t)
        g=lambda x:t*(x*np.log(x)+(1-x)*np.log(1-x))+2*x*(1-x)
        close('regular solution common tangent',g(xb),g(1-xb))
        require('regular solution stable binodal',t/(xb*(1-xb))-4>0)
    m=1-2*regular_binodal(.999)
    close('regular solution critical amplitude',m/np.sqrt(.003),1,rtol=.002)
    vg,gam,n=1.3,.8,2.
    r=lambda nn:(3*vg*nn/(4*mp.pi))**(mp.mpf(1)/3)
    G=lambda nn:4*mp.pi*gam*r(nn)**2
    close('droplet chemical potential',mdiff(G,n),2*gam*vg/float(r(n)))
    close('droplet instability curvature',float(mp.diff(G,mp.mpf(n),2)),-gam*vg**2/(2*np.pi*float(r(n))**4))
    dh,ds,cp,T=1.7,.4,2.,1.2
    frac=lambda tt:1/(1+mp.exp(dh/tt-ds))
    close('reaction heat capacity derivative',mdiff(lambda tt:cp*tt+dh*frac(tt),T),cp+dh**2*float(frac(T))*(1-float(frac(T)))/T**2)
    for q in [.2,.6,.95]:
        eff=lambda x:-x*(x+q)/(1+q*x)
        res=minimize_scalar(lambda x:-eff(x),bounds=(-q,0),method='bounded')
        close('Onsager efficiency optimum',-res.fun,(1-np.sqrt(1-q*q))/(1+np.sqrt(1-q*q)),rtol=1e-6)
        close('Onsager maximum-power efficiency',eff(-q/2),q*q/(4-2*q*q))
    TL,TR,L,Tref,kappa=3.,1.,2.,1.4,.8
    J=kappa*(TL*TL-TR*TR)/(2*L*Tref)
    temp=lambda z:np.sqrt(TL*TL-z/L*(TL*TL-TR*TR))
    prod=quad(lambda z:J*J/(kappa*temp(z)/Tref*temp(z)**2),0,L)[0]
    close('nonlinear conduction entropy integral',prod,J*(1/TR-1/TL))
    for g in [-.8,.3,.9]:
        K=np.array([[1.,g],[g,1.]])
        evals=np.linalg.eigvalsh(K)
        close('coupled oscillator determinant',np.prod(evals),1-g*g)
        close('coupled oscillator covariance',np.linalg.inv(K),np.array([[1,-g],[-g,1]])/(1-g*g))
    for s,al,E in [(1.5,4.,5.),(.7,2.3,3.)]:
        density=lambda e:e**(s-1)*(E-e)**(al-1)/(E**(s+al-1)*beta(s,al))
        norm=quad(density,0,E,epsabs=1e-11)[0]; mean=quad(lambda e:e*density(e),0,E)[0]
        var=quad(lambda e:(e-mean)**2*density(e),0,E)[0]
        close('finite bath normalization',norm,1,rtol=1e-7)
        close('finite bath mean',mean,s*E/(s+al))
        close('finite bath variance',var,s*al*E*E/((s+al)**2*(s+al+1)))
    N,V1,V2,T=9,1.2,.8,1.3
    Z=lambda D:(V1+V2*mp.exp(-D/T))**N
    for Di,Df in [(.1,1.5),(2.,.3)]:
        F=lambda D:-T*mp.log(Z(D)); ri=V2*np.exp(-Di/T)/(V1+V2*np.exp(-Di/T))
        close('two-chamber generalized force',mdiff(F,Di),N*ri)
        require('two-chamber sudden-work bound',N*ri*(Df-Di)>=float(F(Df)-F(Di))-1e-12)
    for N1,N2 in [(1,3),(7,4)]:
        dens=lambda x:x**N1*(1-x)**N2/beta(N1+1,N2+1)
        mean=quad(lambda x:x*dens(x),0,1)[0]
        var=quad(lambda x:(x-mean)**2*dens(x),0,1)[0]
        close('finite piston mean',mean,(N1+1)/(N1+N2+2))
        close('finite piston variance',var,(N1+1)*(N2+1)/((N1+N2+2)**2*(N1+N2+3)))
        close('finite piston mean force',quad(lambda x:N1/x*dens(x),0,1)[0],N1+N2+1)
    Th,Tc,kap,ta=5.,1.,.7,1.2
    astar=np.sqrt(Th/Tc)
    tau=brentq(lambda t:2*np.sinh(kap*t)-kap*(2*t+ta),1e-8,10)
    power=lambda a,t:(1-1/a)*(Th-a*Tc)*np.tanh(kap*t/2)/(2*t+ta)
    close('Otto compression optimum',minimize_scalar(lambda a:-power(a,tau),bounds=(1,Th/Tc),method='bounded').x,astar,rtol=1e-6)
    close('Otto contact-time optimum',minimize_scalar(lambda t:-power(astar,t),bounds=(1e-5,10),method='bounded').x,tau,rtol=1e-6)
    # Quantum statistics: sums, finite-state counting and band-edge limits.
    for x in [.1,.02,.005]:
        j=np.arange(1,int(np.ceil(35/x))+1)
        nex=np.sum(1/np.expm1(j*x))
        lower=-np.log(-np.expm1(-x))/x
        require('one-dimensional Bose exact integral bounds',lower<=nex<=lower+1/np.expm1(x))
        U=np.sum(j/np.expm1(j*x))*x*x
        close('one-dimensional Bose energy asymptotic',U,np.pi**2/6,rtol=.04)
    # Midpoint orbital expansion from independently quadrature-evaluated longitudinal spectrum.
    mu=2.
    def ff(E):return -quad(lambda p:np.logaddexp(0.,mu-E-p*p/2)/np.pi,0,14,epsabs=1e-11)[0]
    integral=quad(ff,0,35,epsabs=1e-9)[0]
    fp=quad(lambda p:expit(mu-p*p/2)/np.pi,0,14)[0]
    for step in [.16,.08]:
        j=np.arange(int(np.ceil(35/step)))
        mids=np.array([ff(step*(k+.5)) for k in j])
        coeff=(step*mids.sum()-integral)/step**2
        close('Landau midpoint coefficient',coeff,fp/24,rtol=2e-4,atol=1e-8)
    mp_,hb,e=1.3,.7,.8
    pF=1.2
    spin=(e*hb/(2*mp_))**2*(mp_*pF/(np.pi**2*hb**3))
    orb=-e*e*pF/(12*np.pi**2*mp_*hb)
    close('Landau to Pauli ratio',orb/spin,-1/3)
    for power,expect in [(1,np.pi**2/6),(2,2*float(mp.zeta(3)))]:
        integral=quad(lambda t:t**power*np.exp(-t)/(-np.expm1(-t)) if t else (1 if power==1 else 0),0,80)[0]
        close('phonon thermal integral',integral,expect)
    bose=[q for q in itertools.product(range(3),repeat=3) if sum(q)==2]
    fermi=[q for q in itertools.product(range(2),repeat=3) if sum(q)==2]
    for name,states,coefs,var in [('Bose',bose,[1,1,2,1,1],5/3),('Fermi',fermi,[0,1,1,1,0],2/3)]:
        en=np.array([q[1]+2*q[2] for q in states],float)
        close(name+' exact finite-state partition',np.exp(-.7*en).sum(),sum(c*np.exp(-.7*j) for j,c in enumerate(coefs)))
        close(name+' high-temperature variance',en.var(),var)
    A1,A2,Delta=1.,.7,1.
    coeff=A2/(A1*np.sqrt(Delta))*float(mp.gamma(mp.mpf('1.5'))*(1-2**(-.5))*mp.zeta(mp.mpf('1.5')))
    def n1(mu,T):
        diff=quad(lambda x:(np.sqrt(mu+T*x)-np.sqrt(max(mu-T*x,0)))*expit(-x),0,50,epsabs=1e-12)[0]
        return A1*mu**1.5+1.5*A1*T*diff
    def n2(mu,T):return 1.5*A2*T**1.5*quad(lambda x:np.sqrt(x)*expit((mu-Delta)/T-x),0,70,epsabs=1e-11)[0]
    ratios=[]
    for T in [1e-3,2e-4,4e-5]:
        muf=brentq(lambda mu:n1(mu,T)+n2(mu,T)-A1*Delta**1.5,Delta-2*T,Delta+T,xtol=1e-14)
        close('band-edge fixed-density residual',n1(muf,T)+n2(muf,T),A1*Delta**1.5,atol=1e-10)
        ratios.append((Delta-muf)/(coeff*T**1.5))
    require('band-edge fractional-power convergence',abs(ratios[-1]-1)<abs(ratios[0]-1))
    close('band-edge fractional-power coefficient',ratios[-1],1,rtol=.015)
    # Hard rods and lattice gas: exact integration and finite configuration sums.
    for N in [2,3,4]:
        free=2.3
        volume=free**N/np.exp(gammaln(N+1))
        recursive=quad(lambda z:z**(N-1)/np.exp(gammaln(N)),0,free)[0]
        close('hard-rod ordered configuration volume',recursive,volume)
    for n,a in [(1.,.2),(.6,.9)]:
        mum=lambda nn:mp.log(nn/(1-a*nn))+a*nn/(1-a*nn)
        close('hard-rod grand variance susceptibility',1/mdiff(mum,n),n*(1-a*n)**2)
    for M in [4,6]:
        w,K=.3,.9
        tr=np.array([[1,np.exp(w/2)],[np.exp(w/2),np.exp(K+w)]])
        z=0.;nav=0.
        for bits in itertools.product([0,1],repeat=M):
            ni=sum(bits);bonds=sum(bits[i]*bits[(i+1)%M] for i in range(M))
            weight=np.exp(w*ni+K*bonds);z+=weight;nav+=ni*weight
        close('lattice-gas exact enumeration partition',z,np.trace(np.linalg.matrix_power(tr,M)))
        # Independent derivative of the finite transfer-matrix trace.
        def trace(ww):
            tt=mp.matrix([[1,mp.exp(ww/2)],[mp.exp(ww/2),mp.exp(K+ww)]])
            tm=tt**M
            return tm[0,0]+tm[1,1]
        close('lattice-gas exact enumeration occupation',nav/z,mdiff(lambda ww:mp.log(trace(ww)),w))
    tc=1/(4*np.log(2))
    close('three-state coexistence free energies',potts_free(.5,tc),potts_free(0,tc))
    for m in [0,.25,.5]:
        close('three-state coexistence stationary points',-m+tc*np.log((1+2*m)/(1-m)),0)
    require('three-state coexistence local stability',tc*3>1)
    require('three-state coexistence barrier',potts_free(.25,tc)>potts_free(0,tc))
    # Orientational second moment from spherical quadrature rather than tensor formula.
    z,w=np.polynomial.legendre.leggauss(24);phi=np.arange(48)*2*np.pi/48
    normals=np.array([[np.sqrt(1-zz*zz)*np.cos(pp),np.sqrt(1-zz*zz)*np.sin(pp),zz] for zz in z for pp in phi])
    weights=np.repeat(w/2/48,48)
    tensor=np.diag([1,1,-2]);qmatrix=normals@tensor@normals.T
    close('dipole angular first moment',weights@qmatrix@weights,0)
    close('dipole angular second moment',weights@(qmatrix*qmatrix)@weights,2/3)
    eta=.04
    Zang=weights@np.exp(-eta*qmatrix)@weights
    close('dipole angular perturbation',Zang,1+eta*eta/3,rtol=2e-7)
    for c in [-.8,.4,.9]:
        K=np.array([[1.,c],[c,1.]])
        C=np.linalg.inv(K); wv=np.array([1.,-1.])
        Ccond=C-np.outer(C@wv,C@wv)/(wv@C@wv)
        close('Gaussian constrained covariance',Ccond,np.ones((2,2))/(2+2*c))
    # Kinetics: effusive energy moments and linear response.
    for T in [.7,2.1]:
        density=lambda E:E*np.exp(-E/T)/T**2
        close('effusive energy normalization',quad(density,0,np.inf)[0],1)
        close('effusive first energy moment',quad(lambda E:E*density(E),0,np.inf)[0],2*T)
        close('effusive second energy moment',quad(lambda E:E*E*density(E),0,np.inf)[0],6*T*T)
    T0,mu0=1.3,.2; G0=np.exp(mu0/T0)*T0*T0
    def currents(XN,XU):
        bL=1/T0-XU/2;bR=1/T0+XU/2
        alphaL=mu0/T0+XN/2;alphaR=mu0/T0-XN/2
        GL=mp.exp(alphaL)/bL**2;GR=mp.exp(alphaR)/bR**2
        return GL-GR,2*GL/bL-2*GR/bR
    Lmat=np.array([[mdiff(lambda x:currents(x,0)[j],0),mdiff(lambda x:currents(0,x)[j],0)] for j in [0,1]])
    close('effusion Onsager independent derivatives',Lmat,G0*np.array([[1,2*T0],[2*T0,6*T0*T0]]))
    for gam in [.35,1.,1.8]:
        drift=np.array([[0,1],[-1,-2*gam]],float)
        noise=np.diag([0,4*gam])
        cov=solve_continuous_lyapunov(drift,-noise)
        close('Brownian stationary Lyapunov covariance',cov,np.eye(2))
        for t in [.1,1.,3.]:
            close('Brownian three-branch matrix exponential',float((expm(drift*t)@cov)[0,0]),brownian_correlation(t,gam))
        spec=lambda w:4*gam/((1-w*w)**2+4*gam*gam*w*w)
        close('Brownian spectral normalization',quad(spec,0,np.inf,epsabs=1e-10)[0]/np.pi,1)
    for affinity in [-2.,0.,3.]:
        wp=np.exp(affinity/6);wm=np.exp(-affinity/6)
        generator=np.zeros((3,3))
        for j in range(3):
            generator[(j+1)%3,j]+=wp;generator[(j-1)%3,j]+=wm;generator[j,j]-=wp+wm
        a=1.5*(wp+wm);b=np.sqrt(3)*(wp-wm)/2
        for t in [.2,1.,2.]:
            expected=np.array([(1+2*np.exp(-a*t)*np.cos(b*t-2*np.pi*j/3))/3 for j in range(3)])
            close('three-state biased-cycle propagator',expm(generator*t)@np.array([1,0,0]),expected)
        require('three-state cycle entropy positive',affinity*(wp-wm)>=0)
    rng=np.random.default_rng(918)
    for i in range(10):
        v,v1=rng.normal(size=(2,3));nh=rng.normal(size=3);nh/=np.linalg.norm(nh)
        dot=(v-v1)@nh;vp=v-dot*nh;v1p=v1+dot*nh
        close('elastic collision momentum conservation',vp+v1p,v+v1)
        close('elastic collision energy conservation',vp@vp+v1p@v1p,v@v+v1@v1)
    # Gaussian quadrature for the transport moments and particle-flux cancellation.
    nodes,weights=np.polynomial.hermite.hermgauss(10)
    vals=np.sqrt(2)*nodes;weights=weights/np.sqrt(np.pi)
    mom={2:0.,4:0.,6:0.,'xy':0.}
    for i,j,k in itertools.product(range(10),repeat=3):
        vx,vy,vz=vals[[i,j,k]];w=weights[i]*weights[j]*weights[k];r2=vx*vx+vy*vy+vz*vz
        mom[2]+=w*vx*vx;mom[4]+=w*vx*vx*r2;mom[6]+=w*vx*vx*r2*r2;mom['xy']+=w*vx*vx*vy*vy
    close('transport Gaussian moments',[mom[2],mom[4],mom[6],mom['xy']],[1,5,35,1])
    close('heat-conduction zero particle flux',mom[4]/2-2.5*mom[2],0)
    kb=1.380649e-23;n=2.5e25;m=4.65e-26;T=300;tau=2e-10
    eta=n*kb*T*tau;kcond=2.5*n*kb*kb*T*tau/m
    close('transport SI Prandtl number',(2.5*kb/m)*eta/kcond,1)
    close('transport SI viscosity rounded',eta,2.07e-5,rtol=.002,atol=0)
    close('transport SI thermal conductivity rounded',kcond,1.54e-2,rtol=.004,atol=0)
    kb_data=3*np.pi*2.78e-3*.4e-6*3.3e-12/(291.15*10)
    close('old Brownian data kB estimate',kb_data,1.19e-23,rtol=.004,atol=0)
    wien=brentq(lambda x:5*(-np.expm1(-x))-x,1,8)
    close('old Wien wavelength maximum',wien,4.965114231744276)
    return {'passed':True,'check_count':len(CHECKS),'checks':CHECKS,'band_edge_ratios':ratios,
            'SI_transport':{'viscosity_Pa_s':eta,'conductivity_W_m_K':kcond},
            'SI_Brownian_estimated_kB_J_K':kb_data}

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path)
    args=parser.parse_args();result=run();text=json.dumps(result,ensure_ascii=False,indent=2)
    if args.output:args.output.parent.mkdir(parents=True,exist_ok=True);args.output.write_text(text+'\n',encoding='utf-8')
    print(text)
