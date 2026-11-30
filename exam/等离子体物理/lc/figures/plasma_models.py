"""Reproduce collisional-fluid roots and verify plasma model calculations.

Python 3.10+, NumPy, SciPy, SymPy, Matplotlib. Run from any directory.
The root plot uses h=nu/omega0, b=Omega_e^2/omega0^2 and lambda=s/omega0.
All dimensional constants appear explicitly in the source questions; this
program verifies their mathematically defined dimensionless reductions.
Outputs are a named vector PDF and a CSV of all three complex roots.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
from scipy.linalg import eigvals
from scipy.optimize import linear_sum_assignment,minimize_scalar,root
from scipy.special import wofz
from scipy.integrate import quad
import sympy as sp

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'preamble.tex').exists())
spec=importlib.util.spec_from_file_location('course_preamble',ROOT/'preamble.py')
style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style);style.apply_style()
import matplotlib.pyplot as plt

def matched_error(a,b):
    rows,cols=linear_sum_assignment(abs(np.asarray(a)[:,None]-np.asarray(b)[None,:]))
    return float(np.max(abs(np.asarray(a)[rows]-np.asarray(b)[cols])))

def matrix_roots(h,b):
    om=np.sqrt(b);A=1-b
    M=np.array([[0,-1j,0],[-1j*A,-h,-om],[0,om,-h]],dtype=complex)
    return eigvals(M)

def check_models():
    errors={}
    # Symbolic force balance for a nonuniform current pinch.
    r,a,j,mu=sp.symbols('r a j mu',positive=True)
    B=mu*j*(r/2-r**3/(4*a*a));J=j*(1-r*r/a**2)
    p=mu*j*j*(5*a*a/sp.Integer(48)-r*r/4+3*r**4/(16*a*a)-r**6/(24*a**4))
    assert sp.simplify(sp.diff(p,r)+J*B)==0
    assert sp.simplify(p.subs(r,a))==0
    # Two-stream maximum from numerical optimisation, independent of derivative.
    f=lambda x:(np.sqrt(1+8*x)-1)/2-x
    result=minimize_scalar(lambda x:-f(x),bounds=(0,1),method='bounded',options={'xatol':1e-13})
    errors['two_stream_peak_position']=abs(result.x-3/8)
    errors['two_stream_peak_growth']=abs(np.sqrt(f(result.x))-1/(2*np.sqrt(2)))
    # Exact warm Maxwell dielectric using the Faddeeva function.
    kinetic=[]
    for K in [.15,.20,.25]:
        def eps(w):
            z=w/(np.sqrt(2)*K);Z=1j*np.sqrt(np.pi)*wofz(z)
            return 1+(1+z*Z)/(K*K)
        approx_r=np.sqrt(1+3*K*K)
        approx_i=-np.sqrt(np.pi/8)/K**3*np.exp(-1/(2*K*K)-1.5)
        sol=root(lambda y:[eps(y[0]+1j*y[1]).real,eps(y[0]+1j*y[1]).imag],[approx_r,approx_i],tol=1e-10)
        w=sol.x[0]+1j*sol.x[1]
        assert abs(eps(w))<1e-8 and w.imag<0
        kinetic.append({'k_lambda_D':K,'omega_over_omega_p_real':float(w.real),
                        'gamma_over_omega_p':float(w.imag),'asymptotic_gamma':float(approx_i),
                        'relative_damping_error':float(abs((approx_i-w.imag)/w.imag))})
    # Drift-diffusion Green function: derivative jump and positive flux partition.
    D,u,L,x0=0.7,-0.8,3.,.9;k=abs(u)/(2*D)
    def density(x):
        return np.exp(u*(x-x0)/(2*D))*np.sinh(k*min(x,x0))*np.sinh(k*(L-max(x,x0)))/(D*k*np.sinh(k*L))
    epsx=1e-5
    left=(density(x0)-density(x0-epsx))/epsx
    right=(density(x0+epsx)-density(x0))/epsx
    errors['diffusion_source_jump']=abs(D*(right-left)+1)
    pR=(1-np.exp(-u*x0/D))/(1-np.exp(-u*L/D))
    numeric=-D*(density(L)-density(L-epsx))/epsx
    errors['diffusion_right_flux']=abs(numeric-pR)
    assert 0<pR<1
    # Bohm/Sagdeev expression: derivative equals the charge-density response.
    psi,M=sp.symbols('psi M',positive=True)
    sag=M*M*(sp.sqrt(1+2*psi/M**2)-1)+sp.exp(-psi)-1
    assert sp.simplify(sp.diff(sag,psi)-(1/sp.sqrt(1+2*psi/M**2)-sp.exp(-psi)))==0
    # Magnetosonic characteristic polynomial from an independent coefficient matrix.
    kx,kz,va,cs=.7,.9,1.3,.6
    W=np.array([[va*va*(kx*kx+kz*kz)+cs*cs*kx*kx,cs*cs*kx*kz],
                [cs*cs*kx*kz,cs*cs*kz*kz]])
    k2=kx*kx+kz*kz;disc=(va*va+cs*cs)**2-4*va*va*cs*cs*kz*kz/k2
    expected=k2*np.array([(va*va+cs*cs+np.sqrt(disc))/2,(va*va+cs*cs-np.sqrt(disc))/2])
    errors['magnetosonic_roots']=matched_error(eigvals(W),expected)
    assert errors['two_stream_peak_position']<1e-7
    assert errors['diffusion_source_jump']<3e-5 and errors['diffusion_right_flux']<1e-5
    assert errors['magnetosonic_roots']<1e-12
    return errors,kinetic

def collisional_branches():
    b=.04;hs=np.linspace(.01,8.,2401);tracked=[];worst=0.;exact_worst=0.
    for h in hs:
        values=np.roots([1,2*h,1+h*h,h*(1-b)])
        worst=max(worst,matched_error(values,matrix_roots(h,b)))
        assert np.max(values.real)<0
        if tracked:
            rows,cols=linear_sum_assignment(abs(tracked[-1][:,None]-values[None,:]))
            values=values[cols[np.argsort(rows)]]
        else:values=values[np.argsort(values.imag)]
        tracked.append(values)
        exact=np.r_[-h,(-h+np.lib.scimath.sqrt(h*h-4))/2,(-h-np.lib.scimath.sqrt(h*h-4))/2]
        zero=np.roots([1,2*h,1+h*h,h])
        exact_worst=max(exact_worst,matched_error(zero,exact))
    values=np.asarray(tracked)
    assert worst<1e-8 and exact_worst<1e-7
    # Verify both asymptotic regimes at independently selected small/large h.
    h=1e-5;weak=np.r_[-(1-b)*h,1j-(1+b)*h/2,-1j-(1+b)*h/2]
    weak_error=matched_error(matrix_roots(h,b),weak)
    h=1e5;strong=np.r_[-(1-b)/h,-h+1j*np.sqrt(b),-h-1j*np.sqrt(b)]
    strong_error=matched_error(matrix_roots(h,b),strong)
    assert weak_error<1e-9 and strong_error<1e-4
    fig,axes=plt.subplots(1,2,figsize=(8.62,4.5))
    for j in range(3):
        axes[0].plot(hs,values[:,j].real,color=style.COLORS[0])
        axes[1].plot(hs,values[:,j].imag,color=style.COLORS[1])
    axes[0].set(title='Decay rates',ylabel=r'$\operatorname{Re}\lambda$')
    axes[1].set(title='Oscillation frequencies',ylabel=r'$\operatorname{Im}\lambda$')
    for ax in axes:
        ax.set(xlabel=r'$h=\nu/\omega_0$',xlim=(0,8));ax.axhline(0,color='.55',linewidth=.6);ax.grid(alpha=.18)
    fig.tight_layout(w_pad=2.)
    stem='等离子体物理-lc-模拟题3-期末-fig01'
    style.save_figure(fig,HERE/(stem+'.pdf'))
    np.savetxt(HERE/(stem+'.csv'),np.column_stack([hs,values.real,values.imag]),delimiter=',',
               header='h,lambda1_real,lambda2_real,lambda3_real,lambda1_imag,lambda2_imag,lambda3_imag',comments='')
    realmask=np.max(abs(values.imag),axis=1)<1e-9
    interval=[float(hs[realmask].min()),float(hs[realmask].max())] if np.any(realmask) else None
    return {'b':b,'matrix_eigenvalue_error':worst,'zero_field_exact_error':exact_worst,
            'weak_collision_error':weak_error,'strong_collision_error':strong_error,
            'sampled_three_real_root_interval':interval}

if __name__=='__main__':
    errors,kinetic=check_models()
    print(json.dumps({'verification':errors,'kinetic_dispersion':kinetic,'collisional_branches':collisional_branches()},indent=2))
