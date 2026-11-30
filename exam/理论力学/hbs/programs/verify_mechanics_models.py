#!/usr/bin/env python3
"""Reproduce numerical checks and the rotating-trap figure for six hbs mocks.

Run: python exam/理论力学/hbs/programs/verify_mechanics_models.py
Requires Python 3.10+, NumPy, SciPy, SymPy, Matplotlib and the root preamble.py.
All dimensional example parameters below use SI.  Plot coordinates r=Omega/omega_x
and f=nu**2/omega_x**2 are dimensionless.
The program raises on a failed check, prints a compact JSON summary, and writes
one vector PDF plus its CSV data.  --check-only omits these two output files.
Tolerances are local to each check; ODE error is checked independently of the
analytic identities and the perturbative convergence rate.
"""
from pathlib import Path
import argparse
import json
import sys

import numpy as np
import sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.linalg import eigvalsh
from scipy.optimize import brentq
from scipy.special import ellipk, ellipe

ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt

COUNTS = {}
METRICS = {}


def check(group, condition):
    if not bool(condition):
        raise AssertionError(group)
    COUNTS[group] = COUNTS.get(group, 0) + 1


def close(group, actual, expected, tol=1e-10):
    check(group, np.allclose(actual, expected, rtol=tol, atol=tol))


def symbolic_checks():
    th, I, s, ell, h, Om = sp.symbols('theta I s ell h Omega', real=True)
    U = (ell-s*sp.cos(th))**2/(2*I*sp.sin(th)**2)+h*sp.cos(th)
    sub = {ell: s*sp.cos(th)+I*Om*sp.sin(th)**2,
           h: s*Om-I*Om**2*sp.cos(th)}
    close('heavy_top_first_derivative', float(sp.simplify(sp.diff(U, th).subs(sub))), 0)
    target = (s/I-2*Om*sp.cos(th))**2+Om**2*sp.sin(th)**2
    res = sp.trigsimp(sp.expand_trig(sp.diff(U, th, 2).subs(sub)/I-target))
    check('heavy_top_nutation_identity', res == 0)
    t, m, g, q, P, Q = sp.symbols('t m g q P Q', real=True)
    F = (q+g*t**2/2)*P-m*g*t*q-m*g**2*t**3/6
    p = sp.diff(F, q)
    check('falling_frame_generator', sp.simplify(p**2/(2*m)+m*g*q+sp.diff(F, t)-P**2/(2*m)) == 0)
    b, bd, bdd, w, ws = sp.symbols('b bd bdd omega omega_star', nonzero=True, real=True)
    F = q*P/b+m*bd*q*q/(2*b)
    dF = sp.diff(F, b)*bd+sp.diff(F, bd)*bdd
    H = (P/b+m*bd*q/b)**2/(2*m)+m*w*w*q*q/2
    K = sp.expand((H+dF).subs(q,b*Q)).subs(bdd, ws**2/b**3-w*w*b)
    check('ermakov_generator', sp.simplify(K-(P*P/(2*m)+m*ws*ws*Q*Q/2)/b**2) == 0)
    J, w0 = sp.symbols('J omega0', positive=True)
    S = J*J/(m*m*w0**3)*(sp.sin(2*th)/4-sp.sin(4*th)/32)
    res = sp.trigsimp(sp.expand_trig(w0*sp.diff(S, th)+J*J*sp.sin(th)**4/(m*m*w0*w0)-3*J*J/(8*m*m*w0*w0)))
    check('duffing_canonical_average', res == 0)
    x, I0, k = sp.symbols('x I0 k', positive=True)
    U = k*x*x/2+ell*ell/(2*(I0+m*x*x))
    res = sp.diff(U,x,2).subs(ell**2,k*(I0+m*x*x)**2/m)-4*m*k*x*x/(I0+m*x*x)
    check('free_platform_nutation', sp.simplify(res)==0)


def midterm_checks():
    for M, m, l, g, k in [(2.,1.,.8,9.81,3.),(1.,.4,1.3,9.81,0.)]:
        mass=np.array([[M+m,m*l],[m*l,m*l*l]])
        spring=np.diag([k,m*g*l])
        eig=eigvalsh(spring,mass)
        roots=np.sort(np.roots([M,-(k+(M+m)*g/l),k*g/l]))
        close('cart_pendulum_generalized_eigenproblem', eig, roots)
    B=np.array([[2.,1.],[1.,1.]])
    K=np.diag([2.,1.])
    close('double_pendulum_spectrum',eigvalsh(K,B),[2-np.sqrt(2),2+np.sqrt(2)])
    modes=np.column_stack(([1,np.sqrt(2)],[1,-np.sqrt(2)]))
    modes=modes/np.sqrt([4+2*np.sqrt(2),4-2*np.sqrt(2)])
    close('double_pendulum_mass_normalization',modes.T@B@modes,np.eye(2))
    for a,L in [(1.,2.05),(1.,3.),(.7,4.)]:
        d=brentq(lambda d:2*d*np.sinh(a/d)-L,a/30,100*a)
        arc=quad(lambda x:np.cosh(x/d),-a,a,epsabs=1e-11)[0]
        close('catenary_length',arc,L)
        close('catenary_force_balance',2*d*np.sinh(a/d),L)
    phi=brentq(lambda v:v-np.sin(v)-1+np.cos(v),.1,5)
    a=1/(1-np.cos(phi));g=9.81
    time=phi*np.sqrt(a/g)
    close('cycloid_endpoint',[a*(phi-np.sin(phi)),a*(1-np.cos(phi))],[1,1])
    close('cycloid_travel_time',time,.5828954631547416)
    check('cycloid_beats_straight',time<np.sqrt(4/g))
    for gamma in [-.9,0.,2.,10.]:
        L=1.3;rho=2.
        mass=rho*L*(1+gamma/2)
        xc=L*(.5+gamma/3)/(1+gamma/2)
        Ic=rho*L**3*(1/3+gamma/4)-mass*xc**2
        val=quad(lambda x:rho*(1+gamma*x/L)*(x-xc)**2,0,L)[0]
        close('nonuniform_physical_pendulum_inertia',Ic,val)
        check('positive_mass_inertia',mass>0 and Ic>0)
    for bmax in [.2,1.,3.,10.]:
        a=.7
        integral=quad(lambda b:(2*a*a/(a*a+b*b))*2*np.pi*b,0,bmax)[0]
        close('coulomb_transport_cross_section',integral,2*np.pi*a*a*np.log1p((bmax/a)**2))
    for theta0 in [.1,.7,1.3]:
        R=1.4
        for ratio in [0.,.5,1.,2.]:
            v0=np.sqrt(ratio*g*R*np.cos(theta0))
            td=theta0 if ratio>=1 else np.arccos((2*np.cos(theta0)+v0*v0/(g*R))/3)
            vd=v0 if ratio>=1 else np.sqrt(g*R*np.cos(td))
            tau=np.linspace(0,2,31)
            x=R*np.sin(td)+vd*np.cos(td)*tau
            z=R*np.cos(td)-vd*np.sin(td)*tau-g*tau*tau/2
            residual=tau*tau*(vd*vd-g*R*np.cos(td))+g*vd*np.sin(td)*tau**3+g*g*tau**4/4
            close('sphere_flight_no_recontact_polynomial',x*x+z*z-R*R,residual)
            check('sphere_flight_no_recontact_sign',np.all(residual[1:]>0))
    METRICS['cycloid']={'phi':phi,'a_m':1/(1-np.cos(phi)),
        'time_s':time,'percent_faster':100*(1-time/np.sqrt(4/g))}


def exact_dynamics_checks():
    m=1.7;scale=2.;ws=1.3;q0=.4;p0=-.6
    times=np.linspace(0,10,301)
    def rhs(t,y):
        b=np.sqrt(1+(t/scale)**2)
        return [y[1]/m,-m*(ws*ws-1/scale**2)*y[0]/b**4]
    sol=solve_ivp(rhs,(0,10),[q0,p0],t_eval=times,method='DOP853',rtol=2e-12,atol=2e-13)
    b=np.sqrt(1+(times/scale)**2);bd=times/(scale*scale*b)
    tau=scale*np.arctan(times/scale)
    Q=q0*np.cos(ws*tau)+p0/(m*ws)*np.sin(ws*tau)
    P=p0*np.cos(ws*tau)-m*ws*q0*np.sin(ws*tau)
    close('ermakov_independent_ode',sol.y,np.vstack((b*Q,P/b+m*bd*Q)),2e-10)
    inv=(b*sol.y[1]-m*bd*sol.y[0])**2/(2*m)+m*ws*ws*sol.y[0]**2/(2*b*b)
    close('ermakov_invariant',inv,inv[0],2e-10)
    for u,v,px,py in [(1.2,-.7,.4,1.8),(.1,2.,-1.,.3),(2.,0.,1.,0.)]:
        x=(u*u-v*v)/2;y=u*v
        pu=u*px+v*py;pv=-v*px+u*py
        energy=(px*px+py*py)/(2*m)
        close('parabolic_canonical_kinetic_energy',(pu*pu+pv*pv)/(2*m*(u*u+v*v)),energy)
        close('parabolic_separation_constant',pu*pu-2*m*energy*u*u,-2*py*(x*py-y*px))
    # Direct Newton integration independently checks the scale-invariant orbit.
    kap=.8;r0=np.array([1.2,.3]);v0=np.array([-.4,.7]);E=m*(v0@v0)/2+kap/(r0@r0)
    D=m*(r0@v0)
    def scale_rhs(t,z):
        r=z[:2];return np.r_[z[2:],2*kap*r/(m*(r@r)**2)]
    times=np.linspace(0,3,201)
    sol=solve_ivp(scale_rhs,(0,3),np.r_[r0,v0],t_eval=times,method='DOP853',rtol=2e-12,atol=2e-13)
    close('inverse_square_noether_time_law',np.sum(sol.y[:2]**2,axis=0),2*E*times**2/m+2*D*times/m+r0@r0,3e-10)
    # General-axis torque-free top: numerical ODE vs analytic separatrix.
    inertia=np.array([1.,1.8,3.]);ell=2.3;I1,I2,I3=inertia
    rate=ell/I2*np.sqrt((I2-I1)*(I3-I2)/(I1*I3))
    A=ell*np.sqrt(I1*(I3-I2)/(I2*(I3-I1)))
    B=ell*np.sqrt(I3*(I2-I1)/(I2*(I3-I1)))
    times=np.linspace(0,8/rate,401)
    def euler(t,L):return np.cross(L,L/inertia)
    sol=solve_ivp(euler,(0,times[-1]),[A,0.,B],t_eval=times,method='DOP853',rtol=2e-12,atol=2e-13)
    exact=np.vstack((A/np.cosh(rate*times),ell*np.tanh(rate*times),B/np.cosh(rate*times)))
    close('asymmetric_top_separatrix_ode',sol.y,exact,2e-8)
    close('asymmetric_top_energy',np.sum(sol.y**2/inertia[:,None],axis=0)/2,ell*ell/(2*I2),2e-10)
    close('asymmetric_top_angular_momentum',np.sum(sol.y**2,axis=0),ell*ell,2e-10)
    # Conservative helix: original-coordinate equations vs reduced pendulum.
    a=.8;k=1.2;V=1.1;Q=.6;u0=.7;ud0=.2
    Ie=m*a*a/(1+k*k*a*a);P0=k*a*a*Q/(1+k*k*a*a)
    pphi=P0+Ie*ud0;pz=Q-k*pphi
    def helix(t,z):
        phi,zz,p1,p2=z;u=phi-k*zz
        return [p1/(m*a*a),p2/m,-V*np.sin(u),k*V*np.sin(u)]
    times=np.linspace(0,6,151)
    sol=solve_ivp(helix,(0,6),[u0,0.,pphi,pz],t_eval=times,method='DOP853',rtol=2e-12,atol=2e-13)
    red=solve_ivp(lambda t,z:[z[1],-V*np.sin(z[0])/Ie],(0,6),[u0,ud0],t_eval=times,method='DOP853',rtol=2e-12,atol=2e-13)
    close('helical_symmetry_reduced_ode',sol.y[0]-k*sol.y[1],red.y[0],2e-10)
    predicted=Q*times/(m*(1+k*k*a*a))-k*a*a*(red.y[0]-u0)/(1+k*k*a*a)
    close('helical_symmetry_reconstruction',sol.y[1],predicted,2e-10)


def action_and_stability_checks():
    # Dimensionless m=omega0=a=1; delta=lambda is the actual small ratio.
    errs=[]
    for delta in [.08,.04,.02,.01]:
        period=4*quad(lambda u:(1+delta*(1+np.sin(u)**2)/2)**-.5,0,np.pi/2,epsabs=1e-12)[0]
        om=2*np.pi/period
        errs.append(abs(om-(1+3*delta/8)))
    check('duffing_second_order_remainder',all(3.7<errs[i]/errs[i+1]<4.1 for i in range(3)))
    I=1.7;U=2.3
    def action(E):
        if E<2*U:
            z=E/(2*U)
            return 8*np.sqrt(I*U)/np.pi*(ellipe(z)-(1-z)*ellipk(z))
        z=2*U/E
        return 2*np.sqrt(2*I*E)/np.pi*ellipe(z)
    for E in [.2,1.,4.,4.5,4.7,6.,20.]:
        h=1e-5
        der=(action(E+h)-action(E-h))/(2*h)
        if E<2*U:
            T=4*np.sqrt(I/U)*ellipk(E/(2*U))
        else:T=4*np.sqrt(I/(2*E))*ellipk(2*U/E)
        close('pendulum_action_derivative_period',der,T/(2*np.pi),2e-8)
    for eps in [1e-4,1e-6,1e-8]:
        close('elliptic_log_asymptotics',ellipk(1-eps),np.log(4/np.sqrt(eps)),3e-5 if eps==1e-4 else 1e-6)
    for r in [0.,.3,.9,1.1,1.7,1.99,2.01,2.5,3.]:
        matrix=np.array([[0,0,1,0],[0,0,0,1],[-(1-r*r),0,0,2*r],[0,-(4-r*r),-2*r,0]],float)
        values=np.linalg.eigvals(matrix)
        predicted=np.array([(5+2*r*r+np.sqrt(9+40*r*r))/2,(5+2*r*r-np.sqrt(9+40*r*r))/2])
        squared=-values**2
        for z in squared:check('rotating_trap_matrix_spectrum',min(abs(z-predicted))<1e-10)
        check('rotating_trap_stability_branch',bool(np.any(values.real>1e-8))==(1<r<2))
    for r in [1.,2.]:
        c=.7;d=.3;t=.8
        if r==1:
            z=np.array([c*t+d,-2*r*c/(4-r*r),c,0.]);dz=np.array([c,0,0,0])
        else:
            z=np.array([2*r*c/(1-r*r),c*t+d,0.,c]);dz=np.array([0,c,0,0])
        matrix=np.array([[0,0,1,0],[0,0,0,1],[-(1-r*r),0,0,2*r],[0,-(4-r*r),-2*r,0]],float)
        close('rotating_trap_critical_drift',matrix@z,dz)


def draw_figure():
    apply_style()
    r=np.linspace(0,3,901)
    plus=(5+2*r*r+np.sqrt(9+40*r*r))/2
    minus=(5+2*r*r-np.sqrt(9+40*r*r))/2
    base=Path(__file__).resolve().parent.parent
    out=base/'data'/'理论力学-hbs-模拟题3-期末-fig01.csv'
    out.parent.mkdir(parents=True,exist_ok=True)
    np.savetxt(out,np.column_stack((r,plus,minus)),delimiter=',',header='Omega_over_omega_x,nu_plus_squared_over_omega_x_squared,nu_minus_squared_over_omega_x_squared',comments='',fmt='%.12g')
    fig,axes=plt.subplots(2,1,figsize=(7.0,7.2),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[1.1,1]})
    axes[0].plot(r,plus,label=r'$\nu_+^2/\omega_x^2$')
    axes[0].plot(r,minus,label=r'$\nu_-^2/\omega_x^2$')
    axes[0].legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=2)
    axes[0].set_ylabel(r'$\nu^2/\omega_x^2$')
    axes[0].text(1.5,19,'Unstable',ha='center',va='center')
    axes[1].plot(r,minus,color=COLORS[1])
    axes[1].set_ylabel(r'$\nu_-^2/\omega_x^2$')
    axes[1].set_xlabel(r'$\Omega/\omega_x$')
    axes[1].set_ylim(-.45,2.1)
    for ax in axes:
        ax.axvspan(1,2,color=COLORS[1],alpha=.10)
        ax.axhline(0,color='.4',lw=.7)
        ax.set_xlim(0,3)
        ax.set_xticks(np.arange(0,3.1,.5))
        for x in [1,2]:ax.axvline(x,color='.55',lw=.7,ls=':')
    save_figure(fig,base/'figures'/'理论力学-hbs-模拟题3-期末-fig01.pdf')


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-only',action='store_true')
    args=parser.parse_args()
    symbolic_checks();midterm_checks();exact_dynamics_checks();action_and_stability_checks()
    if not args.check_only:draw_figure()
    print(json.dumps({'checks':sum(COUNTS.values()),'groups':len(COUNTS),'passed':COUNTS,'metrics':METRICS},ensure_ascii=False,indent=2))


if __name__=='__main__':main()
