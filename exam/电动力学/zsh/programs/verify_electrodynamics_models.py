r"""Electrodynamics calculations, four figures and their numerical data.

Run from any directory with Python 3.10+, NumPy, SciPy, SymPy and Matplotlib.
--check-only runs the calculations; the default also writes figures/data.
Geometric coordinates use the dimensionless variables defined in the questions.
Numerical tolerances and quadrature refinements are specified in each check.
"""
from pathlib import Path
import argparse
import json
import sys

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm
import sympy as sp

ROOT = Path(__file__).resolve().parents[4]
BASE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt

RESULTS = []


def check(group, value, expected, rtol=2e-9, atol=2e-11):
    assert_allclose(value, expected, rtol=rtol, atol=atol, err_msg=group)
    RESULTS.append({"group": group, "max_absolute_error": float(np.max(
        np.abs(np.asarray(value)-np.asarray(expected))))})


def layer_ratio(xi, reflection, terms=180):
    """F / F_infinite, xi=h/l and reflection=(epsilon1-epsilon2)/(sum)."""
    xi = np.asarray(xi, dtype=float)
    n = np.arange(1, terms+1)
    return 1-(1-reflection**2)*np.sum(
        reflection**(2*n-2)*xi[..., None]**2/(xi[..., None]+n)**2, axis=-1)


def cylinder_field(x, y):
    """A/(mu0 J2 a^2), Bx/(mu0 J2 a), By/(mu0 J2 a); J0=0, J2>0."""
    radius = np.hypot(x, y)
    safe = np.where(radius == 0, 1., radius)
    phi = np.arctan2(y, x)
    inside = radius <= 1
    f = np.where(inside, radius**2/8-radius**4/12, 1/(24*safe**2))
    fp = np.where(inside, radius/4-radius**3/3, -1/(12*safe**3))
    br = -2*f/safe*np.sin(2*phi)
    bp = -fp*np.cos(2*phi)
    return (f*np.cos(2*phi), br*np.cos(phi)-bp*np.sin(phi),
            br*np.sin(phi)+bp*np.cos(phi))


def verify():
    # Independent four-equation interface solution rather than substituting
    # the analytic coefficients into the same closed expression.
    for e2 in [.2, .7, 2., 9.]:
        refl = (1-e2)/(1+e2)  # permittivities divided by epsilon1
        for k in [.05, .3, 1., 3.]:
            ell = 1.3
            p, m = np.exp(k*ell), np.exp(-k*ell)
            M = np.array([[1,-1,-1,0],[-1,-e2,e2,0],
                          [0,m,p,-1],[0,e2*m,-e2*p,-1.]])
            solved = np.linalg.solve(M, [-1,-1,0,0])
            s = np.exp(-2*k*ell)
            C = (1+refl)/(1-refl**2*s)
            exact = [refl*(1-s)/(1-refl**2*s), C, -refl*s*C,
                     (1-refl**2)*m/(1-refl**2*s)]
            check("dielectric slab four boundary equations", solved, exact)
        for xi in [.08,.4,1.,5.,25.]:
            R = lambda y:refl*(-np.expm1(-2*y/xi))/(1-refl**2*np.exp(-2*y/xi))
            numeric = quad(lambda y:4*y*np.exp(-2*y)*R(y)/refl,
                           0,np.inf,epsabs=2e-12)[0]
            check("slab spectral integral versus image series", numeric,
                  layer_ratio(xi,refl))
            check("slab image truncation convergence",
                  layer_ratio(xi,refl,90),layer_ratio(xi,refl,180))
            # Distances measured in units of ell, energy scaled by q^2/(16pi eps1 ell).
            n=np.arange(1,181)
            U=lambda h:refl/h-(1-refl**2)*np.sum(refl**(2*n-1)/(h+n))
            step=xi*1e-4
            derivative=(U(xi-2*step)-8*U(xi-step)+8*U(xi+step)-U(xi+2*step))/(12*step)
            check("slab energy derivative", -derivative,
                  refl*layer_ratio(xi,refl)/xi**2,rtol=2e-8)

    # Transfer matrix obtained independently by the matrix exponential of
    # the first-order ODE, then solve the incident/reflected boundary system.
    for beta in [.2,.7,1.,3.]:
        for kappa in [.3,1.,2.]:
            for L in [.0,.15,.8,2.]:
                M=expm(np.array([[0,1],[kappa*kappa,0.]])*L)
                left=np.array([1,1j*beta]);back=np.array([1,-1j*beta])
                r,t=np.linalg.solve(np.column_stack([M@back,-left]),-M@left)
                T=1/(1+(beta*beta+kappa*kappa)**2/(4*beta*beta*kappa*kappa)
                     *np.sinh(kappa*L)**2)
                check("waveguide ODE transmission",abs(t)**2,T)
                check("waveguide lossless power",abs(r)**2+abs(t)**2,1.)
                state=M@np.array([1+r,1j*beta*(1-r)])
                check("waveguide flux across barrier",np.imag(state[0].conjugate()*state[1]),
                      beta*T)

    # Rectangular aperture transform and spherical angular integration.
    for nx,ny in [(.0,.0),(.2,.4),(.7,-.4),(.99,.01)]:
        a,b,k=1.2,.7,4.
        fx=quad(lambda x:np.cos(k*nx*x),-a/2,a/2,epsabs=1e-13)[0]
        fy=quad(lambda y:np.cos(k*ny*y),-b/2,b/2,epsabs=1e-13)[0]
        check("rectangular current Fourier transform",fx*fy,
              a*b*np.sinc(k*a*nx/(2*np.pi))*np.sinc(k*b*ny/(2*np.pi)))
    angular=quad(lambda u:2*np.pi*(1-u*u),-1,1)[0]
    check("dipole power angular normalization",angular,8*np.pi/3)
    for N in [32,64,128]:
        nodes,weights=np.polynomial.legendre.leggauss(N)
        phi=np.arange(2*N)*np.pi/N
        nx=np.sqrt(1-nodes[:,None]**2)*np.cos(phi)
        ny=np.sqrt(1-nodes[:,None]**2)*np.sin(phi)
        value=np.sum(weights[:,None]*(1-ny*ny)
                     *np.sinc(1e-3*nx)**2*np.sinc(5e-4*ny)**2)*np.pi/N
        check("finite aperture dipole limit",value,8*np.pi/3,rtol=4e-6)

    # Exact radial differential equation and energy including the outside region.
    x=sp.symbols("x",positive=True)
    f=x*x/8-x**4/12
    assert sp.simplify(sp.diff(f,x,2)+sp.diff(f,x)/x-4*f/x**2+x*x)==0
    check("angular harmonic of axial current Poisson equation",0.,0.)
    e_in=sp.integrate((sp.diff(f,x)**2+4*f*f/x**2)*x,(x,0,1))/2
    f_out=1/(24*x*x)
    e_out=sp.integrate((sp.diff(f_out,x)**2+4*f_out*f_out/x**2)*x,(x,1,sp.oo))/2
    check("angular harmonic of axial current magnetic energy inside",float(e_in),1/288)
    check("angular harmonic of axial current magnetic energy outside",float(e_out),1/576)
    check("angular harmonic of axial current total magnetic energy",float(e_in+e_out),1/192)
    check("angular harmonic of axial current field matching",
          [float(f.subs(x,1)),float(sp.diff(f,x).subs(x,1))],
          [float(f_out.subs(x,1)),float(sp.diff(f_out,x).subs(x,1))])
    # Independent Cartesian finite-difference curl/divergence at nonsingular points.
    for xx,yy in [(.2,.3),(.6,-.3),(1.2,.4),(-1.1,.9)]:
        step=1e-5
        _,bx0,by0=cylinder_field(xx,yy)
        _,bxp,byp=cylinder_field(xx+step,yy)
        _,bxm,bym=cylinder_field(xx-step,yy)
        _,bxq,byq=cylinder_field(xx,yy+step)
        _,bxn,byn=cylinder_field(xx,yy-step)
        divergence=(bxp-bxm+byq-byn)/(2*step)
        curl=(byp-bym-bxq+bxn)/(2*step)
        source=xx*xx-yy*yy if xx*xx+yy*yy<1 else 0.
        check("angular harmonic of axial current Cartesian divergence",divergence,0.,atol=4e-10)
        check("angular harmonic of axial current Cartesian curl",curl,source,atol=4e-10)

    # Lorentz transformation of the field tensor independently of vector formula.
    eta=np.diag([1.,-1.,-1.,-1.])
    for beta in [-.9,-.3,0.,.4,.95]:
        gamma=1/np.sqrt(1-beta*beta)
        boost=np.eye(4);boost[0,0]=boost[3,3]=gamma
        boost[0,3]=boost[3,0]=-gamma*beta
        check("boost metric identity",boost.T@eta@boost,eta)
        for theta in np.linspace(0,np.pi,11):
            n=np.array([np.sin(theta),0.,np.cos(theta)])
            E=np.array([0.,1.,0.]);B=np.cross(n,E)
            F=np.zeros((4,4));F[0,1:]=-E;F[1:,0]=E
            F[1:,1:]=np.array([[0,-B[2],B[1]],[B[2],0,-B[0]],[-B[1],B[0],0]])
            transformed=boost@F@boost.T
            Ep=-transformed[0,1:]
            Bp=np.array([-transformed[2,3],transformed[1,3],-transformed[1,2]])
            kp=boost@np.r_[1.,n]
            D=gamma*(1-beta*np.cos(theta))
            check("oblique wave frequency and amplitude",[kp[0],np.linalg.norm(Ep)],[D,D])
            check("oblique wave transverse relation",Bp,np.cross(kp[1:]/kp[0],Ep))
            check("oblique wave null invariants",[np.dot(Ep,Bp),Ep@Ep-Bp@Bp],[0.,0.])
        check("aberration total solid angle",
              quad(lambda u:2*np.pi/(gamma*(1-beta*u))**2,-1,1,
                   epsabs=1e-10)[0],4*np.pi)

    # Field integrals and mechanical-energy derivatives.
    for b in [1.2,2.,5.]:
        U=quad(lambda r:1/(4*np.pi*r),1,b)[0]
        check("coaxial field energy",U,np.log(b)/(4*np.pi))
    for alpha in [.01,.1,1.,20.]:
        b=2.4
        integral=quad(lambda r:1/(r*r+alpha),1,b)[0]
        analytic=(np.arctan(b/np.sqrt(alpha))-np.arctan(1/np.sqrt(alpha)))/np.sqrt(alpha)
        check("graded dielectric shell potential",integral,analytic)
    for angle in [.1,.6,1.2]:
        eps=np.array([.3,1.,2.])
        S0=1+eps**2;S1=1-eps**2
        S2=2*eps*np.cos(angle);S3=2*eps*np.sin(angle)
        check("Stokes identity",S0*S0,S1*S1+S2*S2+S3*S3)
    for spacing in [.0,.1,1.,3.,8.]:
        u,w=np.polynomial.legendre.leggauss(100)
        # z-oriented pair separated along z, weight sin^2(theta).
        numeric=.75*np.sum(w*(1-u*u)*np.cos(spacing*u))
        analytic=(1. if spacing==0 else
                  3*(np.sin(spacing)-spacing*np.cos(spacing))/spacing**3)
        check("two-dipole interference integral",numeric,analytic)
    for nH,nL,ns in [(2.,1.4,1.5),(3.,1.2,1.),(1.8,1.7,2.)]:
        MH=np.array([[0,1j/nH],[1j*nH,0]])
        ML=np.array([[0,1j/nL],[1j*nL,0]])
        for N in range(7):
            matrix=np.linalg.matrix_power(MH@ML,N)
            vector=matrix@np.array([1,ns])
            check("quarter-wave multilayer admittance",vector[1]/vector[0],
                  ns*(nH/nL)**(2*N))
    w=sp.symbols("w",positive=True)
    w0,wp,g=sp.symbols("w0 wp g",positive=True)
    delta=w0*w0-w*w;den=delta*delta+g*g*w*w
    difference=sp.diff(wp*wp*delta/den,w)-2*w*wp*wp*(delta*delta-g*g*w0*w0)/den**2
    assert sp.simplify(difference)==0
    check("Lorentz dielectric dispersion slope",0.,0.)
    # Abraham--Lorentz force: kinetic plus Schott plus radiated power.
    t,m,tau=sp.symbols("t m tau",positive=True)
    motion=t**4-2*t**2+3*t
    v=sp.diff(motion,t);acc=sp.diff(v,t)
    force=m*(acc-tau*sp.diff(acc,t))
    balance=sp.diff(m*v*v/2-m*tau*v*acc,t)+m*tau*acc*acc-force*v
    assert sp.expand(balance)==0
    check("radiation-reaction Schott energy balance",0.,0.)


def figures():
    apply_style()
    folder=BASE/"figures";data=BASE/"data"
    folder.mkdir(exist_ok=True);data.mkdir(exist_ok=True)
    xi=np.geomspace(.01,100,801)
    refls=(.2,.5,.8)
    values=[layer_ratio(xi,r) for r in refls]
    fig,ax=plt.subplots(figsize=(7.2,4.6),layout="constrained")
    for r,y in zip(refls,values):
        ax.semilogx(xi,y,label=rf"$r_\varepsilon={r:g}$")
    ax.set(xlabel=r"$\xi=h/\ell$",ylabel=r"$F_z/F_\infty$",ylim=(0,1.04))
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.04),ncol=3);ax.grid(alpha=.18)
    stem="电动力学-zsh-模拟题3-期中-fig01"
    save_figure(fig,folder/f"{stem}.pdf")
    np.savetxt(data/f"{stem}.csv",np.column_stack([xi,*values]),delimiter=",",
               header="h_over_l,force_ratio_r02,force_ratio_r05,force_ratio_r08",comments="")
    chi=np.linspace(0,5,801);ratios=(.5,1.,3.)
    values=[1/(1+(b*b+1)**2/(4*b*b)*np.sinh(chi)**2) for b in ratios]
    fig,ax=plt.subplots(figsize=(7.2,4.6),layout="constrained")
    for b,y in zip(ratios,values):ax.semilogy(chi,y,label=rf"$\beta/\kappa={b:g}$")
    ax.set(xlabel=r"$\chi=\kappa L$",ylabel=r"Power transmission $\mathcal{T}$")
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.04),ncol=3);ax.grid(alpha=.18)
    stem="电动力学-zsh-模拟题2-期末-fig01"
    save_figure(fig,folder/f"{stem}.pdf")
    np.savetxt(data/f"{stem}.csv",np.column_stack([chi,*values]),delimiter=",",
               header="kappa_L,T_beta_kappa_05,T_beta_kappa_1,T_beta_kappa_3",comments="")
    theta=np.linspace(0,np.pi,721)
    xz=np.sinc(np.sin(theta))**2
    yz=np.cos(theta)**2*np.sinc(.5*np.sin(theta))**2
    fig,ax=plt.subplots(figsize=(7.2,4.6),layout="constrained")
    ax.plot(theta*180/np.pi,xz,label=r"$xz$ plane")
    ax.plot(theta*180/np.pi,yz,label=r"$yz$ plane",linestyle="--")
    ax.set(xlabel=r"Observation angle $\theta$ (deg)",ylabel="Normalized angular power",
           xlim=(0,180),ylim=(0,1.04),xticks=[0,45,90,135,180])
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.04),ncol=2);ax.grid(alpha=.18)
    stem="电动力学-zsh-模拟题3-期末-fig01"
    save_figure(fig,folder/f"{stem}.pdf")
    np.savetxt(data/f"{stem}.csv",np.column_stack([theta,xz,yz]),delimiter=",",
               header="theta_rad,I_xz,I_yz",comments="")
    grid=np.linspace(-2,2,161)
    X,Y=np.meshgrid(grid,grid);A,BX,BY=cylinder_field(X,Y)
    fig,ax=plt.subplots(figsize=(6.0,5.8),layout="constrained")
    levels=np.r_[np.linspace(-.045,-.005,7),np.linspace(.005,.045,7)]
    ax.contour(X,Y,A,levels=levels,colors=COLORS[0],linewidths=.8)
    sample=np.linspace(-1.85,1.85,17);qx,qy=np.meshgrid(sample,sample)
    _,u,v=cylinder_field(qx,qy)
    norm=np.hypot(u,v);unit=np.maximum(norm,1e-10)
    ax.quiver(qx,qy,u/unit,v/unit,color=COLORS[1],pivot="mid",
              scale=30,width=.0035,headwidth=3.7)
    ax.add_patch(plt.Circle((0,0),1,fill=False,color="#333333",linestyle="--",linewidth=1.1))
    ax.set(xlabel=r"$X=x/a$",ylabel=r"$Y=y/a$",xlim=(-2,2),ylim=(-2,2),aspect="equal")
    stem="电动力学-zsh-模拟题4-期中-fig01"
    save_figure(fig,folder/f"{stem}.pdf")
    np.savetxt(data/f"{stem}.csv",np.column_stack([X.ravel(),Y.ravel(),A.ravel(),
                                                 BX.ravel(),BY.ravel()]),delimiter=",",
               header="x_over_a,y_over_a,Az_scaled,Bx_scaled,By_scaled",comments="")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only",action="store_true")
    args=parser.parse_args()
    verify()
    if not args.check_only:figures()
    print(json.dumps({"checks":len(RESULTS),
                      "groups":sorted({x["group"] for x in RESULTS}),
                      "max_absolute_error":max(x["max_absolute_error"] for x in RESULTS),
                      "results":RESULTS},indent=2))


if __name__=="__main__":
    main()
