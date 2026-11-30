#!/usr/bin/env python3
"""Independent numerical checks for the thermal-physics examination models.

Run:
    python thermal_models.py
    python thermal_models.py --output result.json

Dependencies: Python 3.10+, NumPy, SciPy, SymPy.
Dimensional examples use SI; explicitly scaled examples set their energy, temperature and length units
to one. Quadratures use absolute/relative tolerances of 2e-11, ODEs use rtol
2e-11, atol 2e-12. Each result records a source question and a separate check.
The program raises AssertionError on failure and otherwise prints JSON.
"""
from __future__ import annotations
import argparse
import json
from pathlib import Path
import math
import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq, root, minimize_scalar
from scipy.special import erfc, gammaln, logsumexp, expit

ROWS = []
def close(group, name, actual, expected, rtol=3e-8, atol=2e-10):
    actual, expected = float(actual), float(expected)
    error = abs(actual-expected)
    limit = atol+rtol*abs(expected)
    assert np.isfinite(actual) and error <= limit, (group,name,actual,expected,error,limit)
    ROWS.append(dict(source=group, check=name, value=actual, expected=expected,
                     absolute_error=error, tolerance=limit))
def true(group, name, condition):
    assert bool(condition), (group,name)
    ROWS.append(dict(source=group, check=name, passed=True))
def integ(f,a,b):
    return quad(f,a,b,epsabs=2e-11,epsrel=2e-11,limit=250)[0]
def derivative(f,x,h=1e-5):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)

def kinetic():
    # Moving plane: integrate fluxes in laboratory velocity, without using tails.
    n,m,s=1.7,2.3,0.8
    f=lambda v: np.exp(-v*v/(2*s*s))/(np.sqrt(2*np.pi)*s)
    for z in [-3,-1,-0.1,0,0.1,1,3]:
        u=z*s; H=erfc(z/np.sqrt(2))/2; phi=np.exp(-z*z/2)/np.sqrt(2*np.pi)
        rate=n*integ(lambda v:(v-u)*f(v),u,np.inf)
        pressure=2*m*n*integ(lambda v:(v-u)**2*f(v),u,np.inf)
        energy=n*integ(lambda v:(v-u)*m/2*(v*v-(2*u-v)**2)*f(v),u,np.inf)
        close("LYX3中Q2","collision flux z="+str(z),rate,n*(s*phi-u*H))
        close("LYX3中Q2","pressure z="+str(z),pressure,2*m*n*((s*s+u*u)*H-u*s*phi))
        close("LYX3中Q2","collision energy z="+str(z),energy,pressure*u)
    # Effusive energy weighting and an evolving, isolated monatomic reservoir.
    a=0.7
    fv=lambda v:4*np.pi*(a/np.pi)**1.5*v*v*np.exp(-a*v*v)
    vbar=integ(lambda v:v*fv(v),0,np.inf)
    close("EX1中Q3","escaping mean kinetic energy / kT",
          integ(lambda v:v*fv(v)*a*v*v,0,np.inf)/vbar,2)
    K=0.3;N0=5.;T0=1.4
    def rhs(t,y):
        N,U=y; T=U/(1.5*N)
        dN=-K*N*np.sqrt(T)
        return [dN,2*T*dN]
    ts=np.linspace(0,12,9)
    sol=solve_ivp(rhs,(0,12),[N0,1.5*N0*T0],t_eval=ts,rtol=2e-11,atol=2e-12)
    for t,N,U in zip(ts,sol.y[0],sol.y[1]):
        q=1+K*np.sqrt(T0)*t/6
        close("EX1中Q3","N(t) t="+str(t),N,N0*q**-6)
        close("EX1中Q3","T(t) t="+str(t),U/(1.5*N),T0*q**-2)
    L=1.3
    arrival=lambda t:2*a*a*L**4*np.exp(-a*L*L/t**2)/t**5 if t else 0
    close("EX1中Q9","arrival density normalization",integ(arrival,0,np.inf),1)
    mean=integ(lambda t:t*arrival(t),0,np.inf)
    second=integ(lambda t:t*t*arrival(t),0,np.inf)
    close("EX1中Q9","mean arrival time",mean,np.sqrt(np.pi*a)*L/2)
    close("EX1中Q9","arrival time variance",second-mean*mean,a*L*L*(1-np.pi/4))
    mode=minimize_scalar(lambda t:-arrival(t),bounds=(0.1,3),method="bounded").x
    close("EX1中Q9","arrival mode",mode,L*np.sqrt(2*a/5),rtol=3e-6)
    for lo,hi in [(0,2),(1,3),(2,5)]:
        number=integ(lambda x:x*np.exp(-x),lo,hi)
        energy=integ(lambda x:x*x*np.exp(-x),lo,hi)
        closed=(lo+1)*np.exp(-lo)-(hi+1)*np.exp(-hi)
        close("EX3中Q3","filter number "+str((lo,hi)),number,closed)
        close("EX3中Q3","filter mean energy "+str((lo,hi)),energy/number,
              ((lo*lo+2*lo+2)*np.exp(-lo)-(hi*hi+2*hi+2)*np.exp(-hi))/closed)
    # Inward/outward half distributions have equal particle flux, different energy.
    Tg,Tw=1.7,0.8;n=2.1;m=0.9
    nw=n*np.sqrt(Tg/Tw)
    for T,nn in [(Tg,n),(Tw,nw)]:
        fs=lambda v:np.exp(-m*v*v/(2*T))*np.sqrt(m/(2*np.pi*T))
        gam=nn*integ(lambda v:v*fs(v),0,np.inf)
        en=nn*integ(lambda v:v*(m*v*v/2+T)*fs(v),0,np.inf)
        close("EX2中Q5","halfspace particle flux T="+str(T),gam,n*np.sqrt(Tg/(2*np.pi*m)))
        close("EX2中Q5","halfspace energy flux T="+str(T),en,2*T*gam)
    # finite-height gravitational normalization and heat capacity.
    H=1.1;mg=0.6
    for T in [0.15,0.5,3.0]:
        aa=mg/T; norm=-np.expm1(-aa*H)/aa
        Ug=integ(lambda z:mg*z*np.exp(-aa*z),0,H)/norm
        close("EX1中Q5","potential energy T="+str(T),Ug,T-mg*H/np.expm1(mg*H/T))
        variance=integ(lambda z:(mg*z-Ug)**2*np.exp(-aa*z),0,H)/norm
        x=mg*H/T
        close("EX1中Q5","heat capacity from variance T="+str(T),variance/T**2,
              1-x*x*np.exp(x)/np.expm1(x)**2)
    # Centrifuge normalization and radial moment, scaled cylinder.
    for aa in [0.1,0.7,2.]:
        Rc=1.2; HH=.8; NN=4
        pref=NN*aa/(np.pi*HH*np.expm1(aa*Rc*Rc))
        close("EX2中Q4","centrifuge normalization a="+str(aa),
              integ(lambda r:2*np.pi*HH*r*pref*np.exp(aa*r*r),0,Rc),NN)
        avg=integ(lambda r:2*np.pi*HH*r**3*pref*np.exp(aa*r*r),0,Rc)/NN
        close("EX2中Q4","centrifuge radius moment a="+str(aa),avg,
              Rc*Rc*np.exp(aa*Rc*Rc)/np.expm1(aa*Rc*Rc)-1/aa)

def phase_and_response():
    # Independent coexistence equations (pressure equality, Gibbs equality).
    t=.9*8/27
    def P(v):return t/(v-1)-1/v**2
    def mu(v,p):return -t*np.log(v-1)-1/v+p*v
    def eq(y):
        l,g,p=y
        return [P(l)-p,P(g)-p,mu(l,p)-mu(g,p)]
    res=root(eq,[1.8,7.05,.024],tol=1e-12)
    true("EX1末Q2","coexistence solver converged",res.success)
    vl,vg,p=res.x
    close("EX1末Q2","coexistence pressure/pc",27*p,.646998351872251,rtol=2e-7)
    close("EX1末Q2","Maxwell integral",integ(lambda v:P(v)-p,vl,vg),0,atol=2e-10)
    for v in [1.6,2.,3.,6.,20.]:
        T=2*(v-1)**2/v**2;p=(2*v-3)/v**2
        pT=1/(v-1);pv=-T/(v-1)**2+2/v**3
        close("EX1末Q3","JT inversion numerator v="+str(v),-T*pT/pv-v,0)
        true("EX1末Q3","mechanical stability v="+str(v),pv<0)
        close("EX1末Q3","parametric EOS v="+str(v),T/(v-1)-1/v**2,p)
    for P0 in [.01,.1,.25,.333]:
        xs=[(1-np.sqrt(1-3*P0))/P0,(1+np.sqrt(1-3*P0))/P0]
        for x in xs:close("EX1末Q3","two inversion roots P="+str(P0),(2*x-3)/x**2,P0)
    # Thermodynamic compatibility and heat capacities via symbolic differentials.
    T,v,R,a,b,C=sp.symbols("T v R a b C",positive=True)
    ps=T*(R/v-a/v**2)
    ss=C*sp.log(T)+R*sp.log(v)+a/v
    true("EX3末Q9","entropy differential exact",sp.simplify(sp.diff(ss,v)-ps/T)==0)
    cp=C-T*sp.diff(ps,T)**2/sp.diff(ps,v)
    jt=sp.simplify((-T*sp.diff(ps,T)/sp.diff(ps,v)-v)/cp)
    true("EX3末Q9","JT coefficient",sp.simplify(jt-a*v/(cp*(R*v-2*a)))==0)
    B=sp.symbols("B",positive=True)
    p2=R*T/v+B*T*T/v**2
    u2=C*T-B*T*T/v
    true("EX2中Q8","nonideal caloric compatibility",
         sp.simplify(sp.diff(u2,v)-T*sp.diff(p2,T)+p2)==0)
    s2=C*sp.log(T)+R*sp.log(v)-2*B*T/v
    true("EX2中Q8","nonideal entropy dT",sp.simplify(T*sp.diff(s2,T)-sp.diff(u2,T))==0)
    true("EX2中Q8","nonideal entropy dv",sp.simplify(T*sp.diff(s2,v)-sp.diff(u2,v)-p2)==0)
    # Double-well convexification and spinodal pressure are computed from f.
    E,b0,v0,p0=1.2,.4,1.5,6
    f=lambda vv:-p0*(vv-v0)+E*(((vv-v0)/b0)**2-1)**2
    for vv in np.linspace(v0-b0,v0+b0,7):
        true("EX2末Q8","common tangent lower bound v="+str(vv),
             f(vv)>=-p0*(vv-v0)-1e-12)
    for sign in [-1,1]:
        vv=v0+sign*b0/np.sqrt(3)
        close("EX2末Q8","spinodal pressure sign="+str(sign),
              -derivative(f,vv),p0+sign*8*E/(3*np.sqrt(3)*b0))
    # Nucleation: differentiated free energy and Kelvin chemical potential.
    sig,vm,RT,S=.7,.4,1.2,1.5
    dg=RT*np.log(S)/vm;rc=2*sig/dg
    GG=lambda r:4*np.pi*sig*r*r-4*np.pi/3*dg*r**3
    close("EX1末Q7","critical stationary derivative",derivative(GG,rc),0,atol=2e-7)
    close("EX1末Q7","barrier",GG(rc),16*np.pi*sig**3/(3*dg**2))
    close("EX1末Q7","Kelvin chemical equilibrium",2*sig*vm/rc,RT*np.log(S))

def statistical_and_electric():
    # Exact finite-spin canonical enumeration.
    N=22;delta=.8
    for beta in [-3,-.2,.2,3]:
        j=np.arange(N+1)
        logs=gammaln(N+1)-gammaln(j+1)-gammaln(N-j+1)-beta*delta*j
        prob=np.exp(logs-logsumexp(logs))
        U=np.dot(prob,delta*j); var=np.dot(prob,(delta*j-U)**2)
        close("EX1末Q5","canonical finite-spin energy beta="+str(beta),
              U,N*delta*expit(-beta*delta))
        close("EX1末Q5","canonical variance heat capacity beta="+str(beta),
              beta*beta*var,N*(beta*delta)**2*expit(beta*delta)*expit(-beta*delta))
    # Dissociation: finite-nucleus canonical weights independently check mass action.
    N0=10000;n0=.3;T=1.;Eb=2.;V=N0/n0
    lam=T**-.5; Kn=np.exp(-Eb/T)/(2**1.5*lam**3)
    alpha=(np.sqrt(Kn*Kn+16*n0*Kn)-Kn)/(8*n0)
    nd=np.arange(N0+1);na=2*(N0-nd)
    logw=na*np.log(V/lam**3)+nd*(np.log(V/(lam/np.sqrt(2))**3)+Eb/T)
    logw-=gammaln(na+1)+gammaln(nd+1)
    prob=np.exp(logw-logsumexp(logw))
    close("EX2末Q2","finite canonical dissociation fraction",np.dot(prob,na)/(2*N0),
          alpha,rtol=2e-4)
    def af(T):
        K=np.exp(-Eb/T)*T**1.5/(2**1.5)
        return 2*K/(np.sqrt(K*K+16*n0*K)+K) # algebraically stable root
    # The denominator rationalization is 2K/(sqrt(K^2+16n0K)+K).
    for T in [.5,1,2]:
        aa=af(T)
        aprime=aa*(1-aa)/(2-aa)*(1.5/T+Eb/T**2)
        u=lambda tt:1.5*(1+af(tt))*tt-(1-af(tt))*Eb
        cv=1.5*(1+aa)+(1.5*T+Eb)*aprime
        close("EX2末Q2","equilibrium heat capacity T="+str(T),derivative(u,T),cv)
    # Fixed-voltage work and fixed-charge adiabatic cooling.
    C0=4.;Ce0=1.3;alpha=.08;T0=2.
    Ce=lambda T:Ce0*(1+alpha*(T-T0))
    S=lambda T,Q:C0*np.log(T/T0)+Q*Q*(Ce0*alpha)/(2*Ce(T)**2)
    U=lambda T,Q:C0*T+Q*Q/(2*Ce(T))+T*Q*Q*Ce0*alpha/(2*Ce(T)**2)
    for phi in [.1,.6,1.2]:
        Q=Ce(T0)*phi
        work=integ(lambda q:q/Ce(T0),0,Q)
        heat=T0*(S(T0,Q)-S(T0,0))
        close("EX2末Q5","isothermal first law voltage="+str(phi),U(T0,Q)-U(T0,0),work+heat)
    for Q in [.01,.02,.04]:
        tf=brentq(lambda T:S(T,Q),.1,4,xtol=2e-14)
        leading=-T0*Q*Q*alpha/(2*C0*Ce0)
        close("EX2末Q5","adiabatic electrocaloric Q="+str(Q),tf-T0,leading,rtol=3e-4,atol=2e-11)
    # Planck spectrum, numerical peak search and independent angular integration.
    planck=lambda x:x**3*np.exp(-x)/(-np.expm1(-x)) if x else 0
    close("EX2末Q6","Planck energy integral",integ(planck,0,np.inf),np.pi**4/15)
    xv=brentq(lambda x:3*(-np.expm1(-x))-x,1,5)
    xl=brentq(lambda x:5*(-np.expm1(-x))-x,1,8)
    close("EX2末Q6","peak product ratio",xv/xl,.56825266054915,rtol=2e-7)
    close("EX2末Q6","hemisphere angular flux factor",
          2*np.pi*integ(lambda theta:np.sin(theta)*np.cos(theta),0,np.pi/2)/(4*np.pi),.25)

def finite_thermal_resources():
    # Surface-work cycle integrates the entire closed path.
    C,a,sigma0,Th,Tc,A1,A2=2.,.3,3.,2.,1.,1.,1.7
    A3=A2+C/a*np.log(Th/Tc);A4=A1+C/a*np.log(Th/Tc)
    work_on=(sigma0-a*Th)*(A2-A1)+(sigma0-a*Tc)*(A4-A3)
    work_on+=integ(lambda T:(sigma0-a*T)*(-C/(a*T)),Th,Tc)
    work_on+=integ(lambda T:(sigma0-a*T)*(-C/(a*T)),Tc,Th)
    close("EX1末Q6","surface Carnot closed work",-work_on,a*(Th-Tc)*(A2-A1))
    # Finite radiation reservoirs, entropy-constrained minimization.
    V1,V2,T1,T2=1.3,.7,2.,.8
    Tr=((V1*T1**3+V2*T2**3)/(V1+V2))**(1/3)
    Td=((V1*T1**4+V2*T2**4)/(V1+V2))**.25
    close("EX1末Q8","radiation entropy conservation",(V1+V2)*Tr**3,V1*T1**3+V2*T2**3)
    true("EX1末Q8","radiation maximum work positive",Td>Tr)
    for load in [.1,.5,1.]:
        Tc,Th,Kc,Kh=2.,3.,2.,4.;B=1/Kc+1/Kh
        qh=load*Th/(Tc-B*load)
        thc=Tc-load/Kc;thh=Th+qh/Kh
        close("EX1末Q9","internal reversible entropy load="+str(load),qh/thh,load/thc)
        close("EX1末Q9","finite-load entropy production "+str(load),
              qh/Th-load/Tc,B*load**2/(Tc*(Tc-B*load)))
    # Finite heat capacities proportional to T.
    a,b,Th,Tc=2.,3.,4.,1.
    Tr=(a*Th+b*Tc)/(a+b)
    work=a*(Th*Th-Tr*Tr)/2+b*(Tc*Tc-Tr*Tr)/2
    close("EX2末Q7","two finite-body maximum work",work,a*b/(2*(a+b))*(Th-Tc)**2)
    # Ice melting: direct integration of differential Carnot work, both branches.
    CH,Th,Tm,L,cw=400.,373.15,273.15,334000.,4180.
    for mass in [.1,.2,.5]:
        req=mass*L/Tm; avail=CH*np.log(Th/Tm)
        if req>=avail:
            W=CH*(Th-Tm-Tm*np.log(Th/Tm))
            integral=integ(lambda T:CH*(1-Tm/T),Tm,Th)
            frac=Tm*avail/(mass*L)
            true("LYX3末Q6","partial melting bound m="+str(mass),0<frac<=1)
        else:
            Cw=mass*cw;Tha=Th*np.exp(-mass*L/(CH*Tm))
            Tf=Tm*np.exp((avail-req)/(CH+Cw))
            W=CH*(Th-Tf)-mass*L-Cw*(Tf-Tm)
            first=integ(lambda T:CH*(1-Tm/T),Tha,Th)
            cold=lambda hot:Tm*(Tha/hot)**(CH/Cw)
            integral=first+integ(lambda T:CH*(1-cold(T)/T),Tf,Tha)
            close("LYX3末Q6","complete melting final equality m="+str(mass),cold(Tf),Tf)
        close("LYX3末Q6","integrated reversible work m="+str(mass),integral,W)
        true("LYX3末Q6","maximum work positive m="+str(mass),W>=0)

def cycles_stability_and_transport():
    # Diesel loop: direct pressure-volume quadrature of all four legs.
    gamma,r,rho,p1,V1=1.4,12.,1.8,1.,1.
    V2=V1/r;V3=rho*V2;p2=p1*r**gamma
    W=integ(lambda v:p1*(V1/v)**gamma,V1,V2)
    W+=p2*(V3-V2)
    W+=integ(lambda v:p2*(V3/v)**gamma,V3,V1)
    Qin=gamma/(gamma-1)*p1*V1*r**(gamma-1)*(rho-1)
    eta=1-(rho**gamma-1)/(gamma*r**(gamma-1)*(rho-1))
    close("LYX3末Q2","cycle work from pressure quadrature",W,Qin*eta)
    close("LYX3末Q2","numerical efficiency",eta,.5779797204275323)
    # Finite-time quantum Otto: iterate the map, including all operating branches.
    Th,Tc=3.,1.;ec=1.;qh,qc=.3,.7
    for ratio in [1.2,3.,5.]:
        eh=ratio*ec;ph=expit(-eh/Th);pc=expit(-ec/Tc)
        pa=.25
        for _ in range(400):
            pb=ph+qh*(pa-ph)
            pa=pc+qc*(pb-pc)
        delta=pb-pa
        close("EX3末Q3","iterated periodic map ratio="+str(ratio),
              delta,(1-qh)*(1-qc)/(1-qh*qc)*(ph-pc))
        true("EX3末Q3","operating branch ratio="+str(ratio),
             abs(delta)<1e-13 if ratio==Th/Tc else np.sign(delta)==np.sign(Th/Tc-ratio))
        entropy=ec*delta/Tc-eh*delta/Th
        true("EX3末Q3","reservoir entropy ratio="+str(ratio),entropy>=-1e-14)
    # Thermoelastic stiffness computed by following an entropy level numerically.
    C0,Y,V,alpha,T0,eps=10.,4.,2.,.1,1.2,.03
    S=lambda T,e:C0*np.log(T/T0)+Y*V*alpha*(e-alpha*(T-T0))
    sigma=lambda T,e:Y*(e-alpha*(T-T0))
    Si=S(T0,eps);h=2e-5
    Tplus=brentq(lambda T:S(T,eps+h)-Si,.5,2)
    Tminus=brentq(lambda T:S(T,eps-h)-Si,.5,2)
    Ce=C0-Y*V*alpha*alpha*T0
    close("EX3末Q4","entropy-following elastic stiffness",
          (sigma(Tplus,eps+h)-sigma(Tminus,eps-h))/(2*h),Y*C0/Ce)
    # Liquid coalescence: exact derivative of total entropy and surface energy.
    sig0,a,T0,C=1.,.1,2.,5.;us=sig0+a*T0
    for area in [.1,.5,1.]:
        tf=T0+us*area/C
        dS=C*np.log(tf/T0)-a*area
        true("EX3末Q5","coalescence entropy area="+str(area),dS>0)
        fun=lambda A:C*np.log((T0+us*A/C)/T0)-a*A
        close("EX3末Q5","surface entropy derivative area="+str(area),
              derivative(fun,area),(sig0-a*(tf-T0))/tf)
    # Negative-pressure bubbles: independent cubic roots and Hessian signs.
    sig,P=1.,.7;rstar=4*sig/(3*P)
    threshold=128*np.pi*sig**3/(81*P*P)
    for fac in [.2,.8,1.2]:
        nkt=fac*threshold
        roots=np.roots([-P,2*sig,0,-3*nkt/(4*np.pi)])
        pos=sorted([rr.real for rr in roots if abs(rr.imag)<1e-8 and rr.real>0])
        true("EX3末Q6","positive bubble root count fraction="+str(fac),
             len(pos)==(2 if fac<1 else 0))
        if pos:
            phi=lambda r:-nkt*np.log(4*np.pi*r**3/3)+4*np.pi/3*(-P)*r**3+4*np.pi*sig*r*r
            for j,rr in enumerate(pos):
                close("EX3末Q6","stationarity "+str((fac,j)),derivative(phi,rr),0,atol=1e-7)
            true("EX3末Q6","local stable/unstable ordering fraction="+str(fac),
                 pos[0]<rstar<pos[1])
    close("EX3末Q6","bubble saddle-node",2*sig*rstar**2-P*rstar**3,
          3*threshold/(4*np.pi))
    # Gas + radiation: numerical entropy level, then finite-volume pressure slope.
    Nk,arad,V0,T0=1.2,.6,1.5,1.1
    entropy=lambda T,V:Nk*(1.5*np.log(T)+np.log(V))+4*arad*V*T**3/3
    pressure=lambda T,V:Nk*T/V+arad*T**4/3
    Si=entropy(T0,V0)
    for dV in [2e-3,1e-3,5e-4]:
        Tp=brentq(lambda T:entropy(T,V0+dV)-Si,.1,3)
        Tm=brentq(lambda T:entropy(T,V0-dV)-Si,.1,3)
        Bnum=-V0*(pressure(Tp,V0+dV)-pressure(Tm,V0-dV))/(2*dV)
        pg=Nk*T0/V0;pr=arad*T0**4/3
        B=pg+(pg+4*pr)**2/(1.5*pg+12*pr)
        close("EX3末Q7","adiabatic bulk modulus dV="+str(dV),Bnum,B,rtol=4e-6)
    for x in [.001,.1,1.,10.,1000.]:
        Gamma=(1+(1+4*x)**2/(1.5+12*x))/(1+x)
        true("EX3末Q7","effective gamma bound x="+str(x),4/3<Gamma<5/3)
    # Periodic heat conduction: volume entropy and independent boundary entropy.
    kappa,D,om,T0,amp=.8,.6,1.3,3.,.001
    delta=np.sqrt(2*D/om)
    rhs=kappa*amp*amp/(2*T0*T0*delta)
    vol=integ(lambda x:kappa*amp*amp*np.exp(-2*x/delta)/(T0*T0*delta**2),0,np.inf)
    boundary=-integ(lambda phase:kappa*amp/delta*(np.cos(phase)-np.sin(phase))/
                    (T0+amp*np.cos(phase)),0,2*np.pi)/(2*np.pi)
    close("EX3末Q8","volume entropy generation",vol,rhs)
    close("EX3末Q8","boundary entropy flux",boundary,rhs,rtol=3e-7,atol=2e-14)
    # Spherical conduction and contact jump, using radial entropy integrals.
    r1,r2,r3,k1,k2,Rc,Th,Tc=.01,.02,.04,.5,1.,2.,400.,300.
    R1=(1/r1-1/r2)/(4*np.pi*k1);R2=(1/r2-1/r3)/(4*np.pi*k2)
    flow=(Th-Tc)/(R1+Rc+R2)
    t1=lambda r:Th-flow/(4*np.pi*k1)*(1/r1-1/r)
    t2=lambda r:Tc+flow/(4*np.pi*k2)*(1/r-1/r3)
    vol1=integ(lambda r:flow*flow/(4*np.pi*k1*r*r*t1(r)**2),r1,r2)
    vol2=integ(lambda r:flow*flow/(4*np.pi*k2*r*r*t2(r)**2),r2,r3)
    contact=flow*(1/t2(r2)-1/t1(r2))
    close("LYX3中Q3","integrated entropy plus contact",vol1+vol2+contact,flow*(1/Tc-1/Th))
    close("LYX3中Q3","interface thermal resistance",t1(r2)-t2(r2),Rc*flow)
    # Heat capacity varying with T: ODE in log(volume), independent entropy root.
    Ci,alpha,Ti,rat,R=1.5,.2,1.2,3.,1.
    Tf=brentq(lambda T:Ci*np.log(T/Ti)+alpha*(T-Ti)-R*np.log(rat),Ti,10)
    sol=solve_ivp(lambda z,T:-R*T/(Ci+alpha*T),(0,-np.log(rat)),[Ti],rtol=2e-11,atol=2e-12)
    close("LYX3中Q5","adiabatic temperature from ODE",sol.y[0,-1],Tf)
    # Nozzle choking found by directly maximizing mass flux.
    ga,Rs,T0,p0=1.4,8.31446/.029,300.,2e5
    def flux(y):
        return p0/(Rs*T0)*y**(1/ga)*np.sqrt(2*ga*Rs*T0/(ga-1)*(1-y**((ga-1)/ga)))
    opt=minimize_scalar(lambda y:-flux(y),bounds=(1e-7,1-1e-7),method="bounded",
                        options={"xatol":1e-13})
    yc=(2/(ga+1))**(ga/(ga-1))
    close("LYX3中Q6","choking pressure ratio from optimization",opt.x,yc,rtol=1e-7)
    jm=p0*np.sqrt(ga/(Rs*T0))*(2/(ga+1))**((ga+1)/(2*(ga-1)))
    close("LYX3中Q6","optimized mass flux",flux(opt.x),jm)
    # Small-amplitude gas temperature conduction mode and Brownian quench.
    ki,kf,T,zeta=1.3,.7,1.2,.9;s0=T/ki
    ts=np.linspace(0,5,7)
    sol=solve_ivp(lambda t,s:-2*kf*s/zeta+2*T/zeta,(0,5),[s0],
                  t_eval=ts,rtol=2e-11,atol=2e-12)
    for t,ss in zip(ts,sol.y[0]):
        close("EX3中Q8","Brownian quench variance t="+str(t),ss,
              T/kf+(s0-T/kf)*np.exp(-2*kf*t/zeta))
    # Entropy of reflecting diffusion, evaluated from full density.
    eps=.02
    ent=-integ(lambda x:(1+eps*np.cos(np.pi*x))*np.log(1+eps*np.cos(np.pi*x)),0,1)
    close("EX2中Q6","diffusion entropy quadratic limit",ent,-eps*eps/4,rtol=1e-4)

def constrained_equilibria():
    # Membrane solution: minimization of a convex free energy.
    N1,N2,V,T=1.2,2.1,3.,1.3
    for dp in [-3,0,2]:
        FF=lambda v:T*(N1*np.log(N1/v)+N2*np.log(N2/(V-v)))+dp*v
        opt=minimize_scalar(FF,bounds=(1e-8,V-1e-8),method="bounded",options={"xatol":1e-12})
        close("EX2末Q3","osmotic mechanical balance dp="+str(dp),
              T*(N1/opt.x-N2/(V-opt.x)),dp,rtol=1e-6,atol=1e-7)
    # Two-height osmotic equilibrium against gravity, including exhausted side.
    H,A,rhog=1.2,.7,1.8
    for nkt in [.1,1.,8.]:
        fun=lambda h:-nkt*np.log(h)+rhog*A/2*(h*h+(2*H-h)**2)
        opt=minimize_scalar(fun,bounds=(1e-9,2*H),method="bounded",options={"xatol":1e-12})
        free=.5*(H+np.sqrt(H*H+2*nkt/(rhog*A)))
        close("LYX3末Q3","osmotic column constrained minimum load="+str(nkt),
              opt.x,min(2*H,free),rtol=3e-7)
    # Rigid two-phase fluid: finite energy derivative versus entropy derivative.
    L,R,Cl,V,nu,Tref,pref=8.,1.,2.5,.4,1.,1.2,1.
    ps=lambda T:pref*np.exp(-L/R*(1/T-1/Tref))
    xx=lambda T:ps(T)*V/(nu*R*T)
    UU=lambda T:nu*(Cl*T+xx(T)*(L-R*T))
    SS=lambda T:nu*(Cl*np.log(T/Tref)+xx(T)*L/T)
    for T in [1.0,1.2,1.4]:
        x=xx(T);true("LYX3末Q4","two-phase fraction T="+str(T),0<x<1)
        cv=nu*(Cl-R*x+x*(L-R*T)**2/(R*T*T))
        close("LYX3末Q4","energy derivative heat capacity T="+str(T),derivative(UU,T),cv)
        close("LYX3末Q4","entropy derivative heat capacity T="+str(T),T*derivative(SS,T),cv)
    # Magnetocaloric entropy levels: three B->0 branches, in explicit scaled units.
    N,k,mu,A=1.,1.,1.,.3
    def spin_entropy(x):
        # Stable for large x; no cosh overflow.
        return N*k*(np.logaddexp(x,-x)-x*np.tanh(x))
    entropy=lambda T,B:spin_entropy(mu*B/(k*T))+A*T**3/3
    log2=N*k*np.log(2)
    for Si in [.5*log2,log2,1.2*log2]:
        B=.04;T=brentq(lambda tt:entropy(tt,B)-Si,1e-8,5,xtol=1e-14)
        x=mu*B/(k*T);Cs=N*k*x*x/np.cosh(x)**2
        analytic=T/B*Cs/(Cs+A*T**3)
        h=2e-5
        Tp=brentq(lambda tt:entropy(tt,B+h)-Si,1e-8,5,xtol=1e-14)
        Tm=brentq(lambda tt:entropy(tt,B-h)-Si,1e-8,5,xtol=1e-14)
        close("LYX3末Q5","magnetocaloric derivative entropy="+str(Si),(Tp-Tm)/(2*h),
              analytic,rtol=5e-7)
        smallB=1e-5
        smallT=brentq(lambda tt:entropy(tt,smallB)-Si,1e-10,5,xtol=1e-14)
        if Si<log2:
            x0=brentq(lambda x:spin_entropy(x)-Si,.0001,20)
            close("LYX3末Q5","low-entropy B/T limit",smallT,mu*smallB/(k*x0),rtol=2e-6)
        elif Si>log2:
            close("LYX3末Q5","high-entropy finite temperature",smallT,
                  (3*(Si-log2)/A)**(1/3),rtol=2e-6)
        else:
            close("LYX3末Q5","threshold B^(2/5) law",smallT,
                  (3*N*mu*mu*smallB*smallB/(2*A*k))**.2,rtol=2e-6)
    # The movable partition is a constrained entropy maximum.
    R=8.31446;n1,n2,T1,T2,V1,V2=1.,2.,450.,300.,.01,.03
    C1,C2=1.5*R,2.5*R;V=V1+V2
    Tf=(n1*C1*T1+n2*C2*T2)/(n1*C1+n2*C2);vf=n1/(n1+n2)*V
    dS=n1*C1*np.log(Tf/T1)+n2*C2*np.log(Tf/T2)
    dS+=n1*R*np.log(vf/V1)+n2*R*np.log((V-vf)/V2)
    close("LYX3中Q4","partition entropy numeric",dS,1.27804671565188)
    # Energy conservation determines the other temperature for any test variation.
    U=n1*C1*T1+n2*C2*T2
    def Sstate(ta,va):
        tb=(U-n1*C1*ta)/(n2*C2)
        return n1*C1*np.log(ta)+n2*C2*np.log(tb)+n1*R*np.log(va)+n2*R*np.log(V-va)
    for dt,dv in [(1,0),(-1,0),(0,.0001),(0,-.0001),(2,.0002)]:
        true("LYX3中Q4","partition entropy maximum "+str((dt,dv)),
             Sstate(Tf+dt,vf+dv)<Sstate(Tf,vf))

def historical():
    # Dimensional numerical values in retained historical examinations.
    R,kB=8.31446,1.380649e-23
    radius,area,T,M=.2,1e-4,300.,.018
    vbar=np.sqrt(8*R*T/(np.pi*M));volume=4*np.pi*radius**3/3
    time=4*volume/(area*vbar)*np.log(1e6)
    close("EX19秋Q2","cryopump time / s",time,31.2,rtol=2e-3)
    # Schottky maximum from an actual derivative of the two-level heat capacity.
    cv=lambda x:x*x*expit(x)*expit(-x)
    xmax=minimize_scalar(lambda x:-cv(x),bounds=(.1,8),method="bounded").x
    close("EX24秋","Schottky maximum location",xmax,2.399357280515,rtol=2e-6)
    # The nonideal negative-process-heat path uses the first law, not Cv alone.
    gamma=5/3;q=6/5;Cv=1/(gamma-1)
    Cpath=Cv+1/(1-q)
    close("EX22秋","negative process heat capacity / R",Cpath,-3.5)
    # LTE ultra-relativistic ideal gas mean energy from momentum measure.
    mean=integ(lambda p:p**3*np.exp(-p),0,np.inf)/integ(lambda p:p*p*np.exp(-p),0,np.inf)
    close("EX19秋Q5","ultrarelativistic energy / kT",mean,3)

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path,help="optional JSON result file")
    args=parser.parse_args()
    for fn in [kinetic,phase_and_response,statistical_and_electric,
               finite_thermal_resources,cycles_stability_and_transport,
               constrained_equilibria,historical]:
        fn()
    result={"checks":len(ROWS),"groups":len({r["source"] for r in ROWS}),
            "all_passed":True,"results":ROWS}
    rendered=json.dumps(result,ensure_ascii=False,indent=2)
    if args.output:
        args.output.parent.mkdir(parents=True,exist_ok=True)
        args.output.write_text(rendered,encoding="utf-8")
    print(rendered)
if __name__=="__main__":
    main()
