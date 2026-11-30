"""Numerical models and publication figure for nonlinear-optics mock papers.

Python 3.10+, NumPy, SciPy, Matplotlib. Run this file from any directory.
ODE checks use the dimensionless or photon-flux amplitudes explicitly defined
in the papers. The phase-matching model takes wavelength u=lambda/(1 um),
returns angles in degrees, and preserves all physically allowed branches.
The script writes the named vector PDF and its wavelength/angle CSV only.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.linalg import expm
from scipy.special import erf,fresnel

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'preamble.tex').exists())
spec=importlib.util.spec_from_file_location('course_preamble',ROOT/'preamble.py')
style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style);style.apply_style()
import matplotlib.pyplot as plt

def complex_quad(f,a,b):
    return quad(lambda x:np.real(f(x)),a,b,epsabs=1e-11)[0]+1j*quad(lambda x:np.imag(f(x)),a,b,epsabs=1e-11)[0]

def check_models():
    errors={}
    # Depleted SHG, including an initially opposite harmonic phase.
    for v0 in [0.,-.4,.3]:
        u0=np.sqrt(1-v0*v0); z=np.linspace(0,4,301)
        sol=solve_ivp(lambda z,y:[-y[0]*y[1],y[0]**2],(0,4),[u0,v0],t_eval=z,rtol=2e-11,atol=2e-13)
        a=z+np.arctanh(v0);exact=np.vstack([1/np.cosh(a),np.tanh(a)])
        errors[f'SHG_v0_{v0}']=float(np.max(abs(sol.y-exact)))
    # Detuned oscillator threshold checked with the original complex matrix.
    ks,ki,ds,di=2.,3.,.8,-.2
    threshold=ks*ki/4*(1+4*(ds+di)**2/(ks+ki)**2)
    shift=(ks*di-ki*ds)/(ks+ki)
    matrix=np.array([[-ks/2-1j*ds,np.sqrt(threshold)],[np.sqrt(threshold),-ki/2+1j*di]])
    eigen=np.linalg.eigvals(matrix)
    errors['OPO_threshold_root']=float(min(abs(eigen-1j*shift)))
    assert max(np.linalg.eigvals(matrix).real)<1e-10
    for ratio,stable in [(.99,True),(1.01,False)]:
        M=matrix.copy();M[0,1]*=ratio;M[1,0]*=ratio
        assert (max(np.linalg.eigvals(M).real)<0)==stable
    # Delayed thermal cavity cubic versus independently constructed Jacobian.
    largest=0.
    for D in [-2.,-.5,.5,2.]:
        kappa,tau,beta,n=1.7,.8,.6,1.3
        M=np.array([[-kappa/2,D,0],[-D,-kappa/2,np.sqrt(n)],[2*beta*np.sqrt(n)/tau,0,-1/tau]])
        coeff=np.array([1,kappa+1/tau,kappa*kappa/4+D*D+kappa/tau,(kappa*kappa/4+D*D-2*beta*n*D)/tau])
        largest=max(largest,float(np.max(abs(np.poly(M)-coeff))))
    errors['thermal_cavity_polynomial']=largest
    # Boundary-value phase conjugator; incoming condition is at opposite ends.
    g=.43+.2j;L=1.4;q=abs(g);M=np.array([[0,1j*g],[1j*g.conjugate(),0]])
    U=expm(M*L);C0star=-1j*g.conjugate()/q*np.tan(q*L)
    out=U@np.array([1,C0star])
    errors['conjugator_boundary']=float(abs(out[1]))
    errors['conjugator_transmission']=float(abs(out[0]-1/np.cos(q*L)))
    # Direct temporal integration of chirped SPM spectral second moment.
    largest=0.
    for C in [-2.,0.,1.2]:
        for B in [0.,.7,1.4]:
            numerator=quad(lambda t:np.exp(-t*t)*(t*t+(C*t+2*B*t*np.exp(-t*t))**2),-10,10,epsabs=1e-11)[0]
            value=numerator/np.sqrt(np.pi)
            formula=(1+C*C)/2+C*B/np.sqrt(2)+2*B*B/(3*np.sqrt(3))
            largest=max(largest,abs(value-formula))
    errors['chirped_SPM_spectral_variance']=largest
    # Pulse walkoff: both signs of group-delay mismatch and zero limit.
    largest=0.
    for delta in [-.7,.7]:
        L=2.3;tau=.8
        for T in np.linspace(-2,3,11):
            integ=quad(lambda s:np.exp(-(T-delta*s)**2/tau**2),0,L)[0]
            exact=np.sqrt(np.pi)*tau/(2*delta)*(erf(T/tau)-erf((T-delta*L)/tau))
            largest=max(largest,abs(integ-exact))
    errors['pulse_walkoff_integral']=largest
    # Chirped QPM: Fresnel formula versus independent direct quadrature.
    largest=0.
    for b in [-1.3,.7]:
        L=2.1;d0=.8;sig=np.sign(b)
        u0=np.sqrt(abs(b)/np.pi)*d0/b;uL=np.sqrt(abs(b)/np.pi)*(L+d0/b)
        S0,C0=fresnel(u0);SL,CL=fresnel(uL)
        exact=np.exp(1j*d0*d0/(2*b))*np.sqrt(np.pi/abs(b))*((CL-C0)-1j*sig*(SL-S0))
        direct=complex_quad(lambda z:np.exp(-1j*(d0*z+b*z*z/2)),0,L)
        largest=max(largest,abs(exact-direct))
    errors['chirped_QPM_integral']=largest
    # Raman thermometry uses angular rather than cyclic frequency.
    T=7.6382e-12*(2*np.pi*1e13)/(4*np.log(510/490)-np.log(.25))
    errors['Raman_temperature_rounding']=abs(T/310-1)
    assert all(v<2e-9 for k,v in errors.items() if k!='Raman_temperature_rounding'),errors
    assert abs(T-310)<1
    # Loss-limited SHG optimum is checked by a central derivative.
    for a1,a2 in [(1.,.6),(1.,3.),(1.,2.)]:
        L=1/a1 if a2==2*a1 else np.log(2*a1/a2)/(a1-a2/2)
        def amp(z):
            return z*np.exp(-a1*z) if a2==2*a1 else (np.exp(-a2*z/2)-np.exp(-a1*z))/(a1-a2/2)
        derivative=(amp(L+1e-5)-amp(L-1e-5))/2e-5
        assert abs(derivative)<1e-8
    return errors|{'Raman_temperature_K':float(T)}

def phase_matching():
    def no(u):return 1.50+.010/u**2
    def ne(u):return 1.46+.008/u**2
    u=np.linspace(.80,1.20,801)
    ratio=(no(u)**-2-no(u/2)**-2)/(ne(u/2)**-2-no(u/2)**-2)
    assert np.all((ratio>=0)&(ratio<=1))
    theta=np.arcsin(np.sqrt(ratio))
    neff=(np.cos(theta)**2/no(u/2)**2+np.sin(theta)**2/ne(u/2)**2)**-.5
    error=np.max(abs(neff-no(u)))
    assert error<1e-12
    # At fixed crystal angle, analytic group derivative versus finite difference.
    u1=1.;u2=.5
    angle=np.arcsin(np.sqrt((no(u1)**-2-no(u2)**-2)/(ne(u2)**-2-no(u2)**-2)))
    f=lambda w:(np.cos(angle)**2/no(w)**2+np.sin(angle)**2/ne(w)**2)**-.5
    derivative=f(u2)**3*(np.cos(angle)**2*(-.020/u2**3)/no(u2)**3+np.sin(angle)**2*(-.016/u2**3)/ne(u2)**3)
    finite=(f(u2+1e-6)-f(u2-1e-6))/2e-6
    assert abs(derivative-finite)<1e-8
    fig,ax=plt.subplots(figsize=(7.2,4.8))
    ax.plot(u,np.degrees(theta),label='Type-I phase matching')
    ax.scatter([1],[np.degrees(angle)],color=style.COLORS[1],zorder=3)
    ax.set(xlabel=r'Fundamental wavelength $\lambda_1$ ($\mu$m)',ylabel=r'Matching angle $\theta$ (deg)',xlim=(.8,1.2))
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.04));ax.grid(alpha=.18);fig.tight_layout()
    stem='非线性光学-czj-模拟题3-期末-fig01'
    style.save_figure(fig,HERE/(stem+'.pdf'))
    np.savetxt(HERE/(stem+'.csv'),np.column_stack([u,np.degrees(theta)]),delimiter=',',header='lambda1_um,theta_deg',comments='')
    return {'phase_matching_index_error':float(error),'theta_at_1um_deg':float(np.degrees(angle)),
            'ng1_at_1um':1.53,'ng2_at_0p5um':float(f(u2)-u2*derivative),'fixed_angle_derivative_error':float(abs(derivative-finite))}

if __name__=='__main__':
    print(json.dumps({'verification':check_models(),'phase_matching':phase_matching()},indent=2))
