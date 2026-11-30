"""Reproduce quantum-optics mock figures and independently check model formulas.

Python 3.10+, NumPy, SciPy, Matplotlib. Run this file from any directory.
All times in the Jaynes--Cummings figure are tau = g*t; g is an angular
frequency in s^-1. The mean incident photon number is 25. All state vectors
and quadratures use the normalisation written in the corresponding papers.
Outputs: the named vector PDF and the underlying tau/W CSV beside this file.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
from scipy.linalg import eigh, expm
from scipy.integrate import quad
from scipy.stats import poisson

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'preamble.tex').exists())
spec=importlib.util.spec_from_file_location('course_preamble',ROOT/'preamble.py')
style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style)
style.apply_style()
import matplotlib.pyplot as plt

def destroy(n):
    return np.diag(np.sqrt(np.arange(1,n)),1)

def check_models():
    errors={}
    # Squeezed-state fourth moment is verified by a finite Hilbert-space exponential.
    a=destroy(100); ad=a.T; n=ad@a; vacuum=np.eye(100)[:,0]
    r=.55; psi=expm(r*(a@a-ad@ad)/2)@vacuum
    mean=np.vdot(psi,n@psi).real; var=np.vdot(psi,n@n@psi).real-mean**2
    errors['squeezed_mean']=abs(mean-np.sinh(r)**2)
    errors['squeezed_variance']=abs(var-2*mean*(mean+1))
    # Conditional resonant fluorescence: direct affine Bloch evolution,
    # including underdamping, exact repeated root, and overdamping.
    worst=0.
    for omega in [.10,.25,1.7]:
        gamma=1.; M=np.array([[-gamma/2,-omega],[omega,-gamma]])
        steady=np.linalg.solve(M,np.array([0.,gamma]))
        pe=omega**2/(gamma**2+2*omega**2)
        for t in np.linspace(0,12,41):
            state=steady+expm(M*t)@(np.array([0.,-1.])-steady)
            actual=(1+state[1])/(2*pe)
            r2=omega**2-gamma**2/16
            if abs(r2)<1e-14: bracket=1+3*gamma*t/4
            elif r2>0:
                w=np.sqrt(r2);bracket=np.cos(w*t)+3*gamma*np.sin(w*t)/(4*w)
            else:
                z=np.sqrt(-r2);bracket=np.cosh(z*t)+3*gamma*np.sinh(z*t)/(4*z)
            expected=1-np.exp(-3*gamma*t/4)*bracket
            worst=max(worst,abs(actual-expected))
    errors['fluorescence_all_branches']=worst
    # Thermal creation/destruction probabilities, checked as independent sums.
    nu=.7;q=nu/(1+nu);m=np.arange(200)
    pminus=(m+1)*(1-q)**2*q**m
    pplus=np.r_[0,pminus[:-1]]
    for label,p,mu in [('minus',pminus,2*nu),('plus',pplus,2*nu+1)]:
        errors[label+'_normalisation']=abs(p.sum()-1)
        errors[label+'_mean']=abs(np.sum(m*p)-mu)
        errors[label+'_variance']=abs(np.sum((m-mu)**2*p)-2*nu*(1+nu))
    errors['wigner_normalisation']=abs(quad(lambda x:4*(4*x*x-1)*np.exp(-2*x*x)*x,0,np.inf)[0]-1)
    errors['wigner_radial_moment']=abs(quad(lambda x:4*(4*x*x-1)*np.exp(-2*x*x)*x**3,0,np.inf)[0]-1.5)
    # Finite counting gate: direct quadrature, not a fit to the derived formula.
    kappa=.8;T=1.6
    direct=2*quad(lambda t:(T-t)*np.exp(-2*kappa*t),0,T)[0]
    formula=T/kappa-(1-np.exp(-2*kappa*T))/(2*kappa*kappa)
    errors['counting_gate_integral']=abs(direct-formula)
    assert max(errors.values())<1e-10,errors
    return errors

def revival():
    nbar=25.;tail=1e-13;nmax=int(poisson.isf(tail,nbar))
    n=np.arange(nmax+1);p=poisson.pmf(n,nbar)
    tau=np.linspace(0,40,4001)
    inversion=np.cos(2*np.sqrt(n+1)[:,None]*tau) .T@p
    # Full joint atom/field Hamiltonian, independent of the sector-sum formula.
    dim=nmax+3;a=destroy(dim);sp=np.array([[0.,1.],[0.,0.]])
    H=np.kron(sp,a)+np.kron(sp.T,a.T)
    coeff=np.zeros(dim);coeff[:len(p)]=np.sqrt(p)
    psi0=np.kron(np.array([1.,0.]),coeff)
    eigen,U=eigh(H);proj=U.T@psi0
    error=0.
    for t in np.linspace(0,40,51):
        state=U@(np.exp(-1j*eigen*t)*proj)
        direct=np.sum(abs(state[:dim])**2)-np.sum(abs(state[dim:])**2)
        formula=p@np.cos(2*np.sqrt(n+1)*t)
        error=max(error,abs(direct-formula))
    assert error<1e-10
    # Increasing the cutoff controls the omitted Poisson probability uniformly.
    n2=np.arange(nmax+21);p2=poisson.pmf(n2,nbar)
    upper=(np.cos(2*np.sqrt(n2+1)[:,None]*tau).T@p2)
    cutoff=float(np.max(abs(upper-inversion)))
    assert cutoff<tail*1.1
    fig,ax=plt.subplots(figsize=(7.6,4.8))
    ax.plot(tau,inversion,label='Exact inversion')
    early=tau[tau<=4.5];envelope=np.exp(-nbar*early**2/(2*(nbar+1)))
    ax.plot(early,envelope,'--',color=style.COLORS[1],label='Early-time envelope')
    ax.plot(early,-envelope,'--',color=style.COLORS[1])
    ax.axhline(0,color='.55',linewidth=.7);ax.set(xlim=(0,40),ylim=(-1.08,1.08),xlabel=r'$\tau = gt$',ylabel=r'$W=P_e-P_g$')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=2);fig.tight_layout()
    basename='量子光学-gy-模拟题1-期末-fig01'
    style.save_figure(fig,HERE/(basename+'.pdf'))
    np.savetxt(HERE/(basename+'.csv'),np.column_stack([tau,inversion]),delimiter=',',header='tau_gt,inversion_W',comments='')
    return {'nbar':nbar,'nmax':nmax,'omitted_probability':float(poisson.sf(nmax,nbar)),
            'matrix_comparison_error':error,'cutoff_comparison_error':cutoff,
            'revival_peak_27_to_37':float(np.max(inversion[(tau>27)&(tau<37)]))}

if __name__=='__main__':
    print(json.dumps({'verification':check_models(),'revival':revival()},indent=2))
