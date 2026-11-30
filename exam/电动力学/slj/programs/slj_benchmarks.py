"""Reproducible checks and vector geometry for the SLJ electrodynamics papers.

Python >= 3.10; dependencies: NumPy, SciPy, SymPy, Matplotlib.
Run from any directory: python slj_benchmarks.py
All validation inputs are explicitly specified below. Normalised test values
are used only to test algebra; the printed equations retain their SI factors.
The generated geometry uses coordinates divided by the impact length b and
alpha = 0.22 rad. The point-charge trajectory is the prescribed weak-deflection
model, not an integrated exact Coulomb trajectory.
"""
from pathlib import Path
import os
import argparse, importlib.util, json
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import eval_legendre, gammaln
import sympy as sy

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'preamble.tex').is_file())
spec = importlib.util.spec_from_file_location('course_publication_style', ROOT / 'preamble.py')
style = importlib.util.module_from_spec(spec)
spec.loader.exec_module(style)
import matplotlib.pyplot as plt
from matplotlib.patches import Arc

def run_checks():
    records = []
    def check(name, error, tolerance, details=None):
        error = float(abs(error))
        if not np.isfinite(error) or error > tolerance:
            raise AssertionError((name, error, tolerance))
        records.append(dict(name=name, maximum_error=error, tolerance=tolerance, details=details))

    # Surface integration on the two grounded perpendicular planes, q = 1.
    a, b = 1.3, 0.7
    qx = quad(lambda y: -a/np.pi*(1/(a*a+(y-b)**2)-1/(a*a+(y+b)**2)), 0, np.inf, epsabs=1e-12)[0]
    qy = quad(lambda x: -b/np.pi*(1/(b*b+(x-a)**2)-1/(b*b+(x+a)**2)), 0, np.inf, epsabs=1e-12)[0]
    check('grounded_wedge_integrated_surface_charge', max(abs(qx+2/np.pi*np.arctan(b/a)), abs(qx+qy+1)), 2e-11)

    # Hemisphere Dirichlet coefficients are checked by orthogonal projection.
    coefficients=[]
    for ell in range(1, 20, 2):
        projection=(2*ell+1)*quad(lambda x: eval_legendre(ell,x),0,1,epsabs=1e-13)[0]
        formula=eval_legendre(ell-1,0)-eval_legendre(ell+1,0)
        coefficients.append(abs(projection-formula))
    check('hemisphere_legendre_projection', max(coefficients), 1e-12)
    ells=np.arange(1,302,2)
    coeff=np.array([eval_legendre(int(l-1),0)-eval_legendre(int(l+1),0) for l in ells])
    errors=[]
    for u in [-.8,-.5,.2,.7]:
        series=np.sum(coeff*u**ells)
        closed=2*u/np.sqrt(1+u*u)-(np.sqrt(1+u*u)-1)/u
        errors.append(abs(series-closed))
    check('hemisphere_axis_resummation',max(errors),2e-12)
    def hemisphere_energy(N):
        j=np.arange(N+1,dtype=float)
        c=np.exp(gammaln(2*j+1)-2*j*np.log(2)-2*gammaln(j+1))
        aa=(4*j+3)/(2*j+2)*c
        return 2*np.pi*np.sum((2*j+1)/(4*j+3)*aa*aa)
    slope=(hemisphere_energy(50000)-hemisphere_energy(5000))/np.log(10)
    check('hemisphere_logarithmic_energy_coefficient',slope/4-1,4e-4,dict(measured_slope=slope,limit=4))

    # Dielectric sphere: two independent boundary conditions at r = a.
    er=2.7; A=3/(er+2); B=(er-1)/(er+2)
    check('dielectric_sphere_boundary_conditions',max(abs(-A-(-1+B)),abs(er*A-(1+2*B))),1e-14)
    # Planar dielectric image and off-centre grounded spherical cavity.
    eps=3.4; qq=(1-eps)/(1+eps); qtrans=2*eps/(1+eps)
    check('dielectric_interface_image_equations',max(abs(1+qq-qtrans/eps),abs(1-qq-qtrans)),1e-14)
    a,d=1.8,.64; qi=-a/d; di=a*a/d
    angles=np.linspace(0,np.pi,500)
    surface=1/np.sqrt(a*a+d*d-2*a*d*np.cos(angles))+qi/np.sqrt(a*a+di*di-2*a*di*np.cos(angles))
    sigma_total=quad(lambda mu: -(a*a-d*d)*a/2/(a*a+d*d-2*a*d*mu)**1.5,-1,1,epsabs=1e-12)[0]
    check('grounded_cavity_boundary_and_charge',max(np.max(np.abs(surface)),abs(sigma_total+1)),2e-13)

    # Three spherical capacitors: assemble independently from Q_i/V_j.
    a,b,c=1.,2.,4.
    inv_potential=np.array([[1/a,1/b,1/c],[1/b,1/b,1/c],[1/c,1/c,1/c]])/(4*np.pi)
    matrix=np.linalg.inv(inv_potential)
    cab=4*np.pi*a*b/(b-a);cbc=4*np.pi*b*c/(c-b);cout=4*np.pi*c
    from_energy=np.array([[cab,-cab,0],[-cab,cab+cbc,-cbc],[0,-cbc,cbc+cout]])
    check('three_sphere_capacitance_matrix',np.max(abs(matrix-from_energy)),2e-12,dict(eigenvalues=np.linalg.eigvalsh(matrix).tolist()))
    assert np.linalg.eigvalsh(matrix).min()>0
    # Whole-space magnetic energy of given uniform magnetisation, a = M = mu0 = 1.
    inner=(2/3)**2/2*4*np.pi/3
    m=4*np.pi/3
    outer=m*m/(32*np.pi*np.pi)*quad(lambda r: r**-4,1,np.inf)[0]*quad(lambda u:2*np.pi*(1+3*u*u),-1,1)[0]
    check('magnetised_sphere_separate_energies',max(abs(inner-8*np.pi/27),abs(outer-4*np.pi/27)),1e-12)
    # Rotating charged spherical shell angular momentum, Q = a = Omega = eps0 = mu0 = 1.
    m=1/3
    L=m/(16*np.pi*np.pi)*quad(lambda r:r**-2,1,np.inf)[0]*quad(lambda u:2*np.pi*(1-u*u),-1,1)[0]
    check('rotating_shell_field_angular_momentum',L-1/(18*np.pi),2e-13)

    # Leaky coax, independent finite-difference energy derivative.
    eps=np.array([2.,4.]);sigma=np.array([.4,1.7]);logs=np.log([2.,2.5]);V0=1.3
    j=2*np.pi*V0/np.sum(logs/sigma);AA=j/(2*np.pi*sigma);tau=eps/sigma
    def energy(t):return np.pi*np.sum(eps*AA**2*logs*np.exp(-2*t/tau))
    errors=[]
    for t in [.0,.4,2.]:
        h=1e-5;der=(energy(t+h)-energy(t-h))/(2*h)
        power=2*np.pi*np.sum(sigma*AA**2*logs*np.exp(-2*t/tau))
        errors.append(abs(der+power))
    check('leaky_coax_energy_and_dissipation',max(errors),2e-9,dict(relaxation_times=tau.tolist()))

    # Symbolic curl and divergence checks for TE10 phasors.
    x,z,k,beta,w,cc=sy.symbols('x z k beta w c',real=True,positive=True)
    I=sy.I;phase=sy.exp(I*beta*z)
    EE=sy.Matrix([0,I*w/k*sy.sin(k*x)*phase,0])
    BB=sy.Matrix([-I*beta/k*sy.sin(k*x)*phase,0,sy.cos(k*x)*phase])
    def curl(v):return sy.Matrix([-sy.diff(v[1],z),sy.diff(v[0],z)-sy.diff(v[2],x),sy.diff(v[1],x)])
    symbolic=list(curl(EE)-I*w*BB)+list(curl(BB)+I*w/cc**2*EE)
    symbolic+=[sy.diff(BB[0],x)+sy.diff(BB[2],z)]
    symbolic=[sy.simplify(sy.expand(t).subs(w*w,cc*cc*(k*k+beta*beta))) for t in symbolic]
    assert all(t==0 for t in symbolic),symbolic
    check('TE10_Maxwell_equations',0,0,dict(symbolic_components=len(symbolic)))

    # Gaussian dipole pulse: temporal and spectral quadratures.
    temporal=quad(lambda s:(s*s-1)**2*np.exp(-s*s),-np.inf,np.inf,epsabs=1e-12)[0]/(6*np.pi)
    spectral=quad(lambda w:w**4*np.exp(-w*w)/(3*np.pi),0,np.inf,epsabs=1e-12)[0]
    check('gaussian_pulse_time_frequency_energy',max(abs(temporal-spectral),abs(temporal-1/(8*np.sqrt(np.pi)))),3e-13)
    # Lossy half-space flux balance, positive imaginary wave number.
    eps,mu,omega,sigma=1.4,1.,2.,.6
    kk=np.sqrt(mu*eps*omega**2+1j*mu*sigma*omega);Z=omega*mu/kk;Z0=1
    r=(Z-Z0)/(Z+Z0);t=2*Z/(Z+Z0)
    absorbed=sigma*abs(t)**2/(4*kk.imag)
    entering=(1-abs(r)**2)/(2*Z0)
    check('conducting_halfspace_flux_heat',absorbed-entering,1e-13,dict(wave_number_real=float(kk.real),wave_number_imag=float(kk.imag)))

    # Parallel E/B trajectory from independent proper-time ODE.
    E,B,p0=.7,1.3,1.1;g0=np.sqrt(1+p0*p0)
    def rhs(tau,y):
        energy,px,py,pz,t,x,ypos,zpos=y
        return [E*pz,B*py,-B*px,E*energy,energy,px,py,pz]
    time=np.linspace(0,1.8,51)
    sol=solve_ivp(rhs,(0,time[-1]),[g0,p0,0,0,0,0,0,0],t_eval=time,rtol=2e-12,atol=2e-13).y
    exact=np.array([g0*np.cosh(E*time),p0*np.cos(B*time),-p0*np.sin(B*time),g0*np.sinh(E*time),g0*np.sinh(E*time)/E,p0*np.sin(B*time)/B,p0*(np.cos(B*time)-1)/B,g0*(np.cosh(E*time)-1)/E])
    check('parallel_fields_proper_time_trajectory',np.max(abs(sol-exact)),2e-10)
    check('parallel_fields_mass_shell_and_work',max(np.max(abs(sol[0]**2-np.sum(sol[1:4]**2,axis=0)-1)),np.max(abs(sol[0]-g0-E*sol[7]))),2e-10)

    # Fabry-Perot complex amplitudes and resonance delay.
    n,L=3.2,1.4;r0=(1-n)/(1+n);R=r0*r0
    def slab(w):
        delta=n*w*L
        return ((1-R)*np.exp(1j*delta)/(1-R*np.exp(2j*delta)),r0*(1-np.exp(2j*delta))/(1-R*np.exp(2j*delta)))
    errors=[abs(abs(slab(w)[0])**2+abs(slab(w)[1])**2-1) for w in np.linspace(.1,6,101)]
    check('slab_reflection_transmission_conservation',max(errors),3e-14)
    w0=np.pi/(n*L);h=1e-6
    td=np.imag((slab(w0+h)[0]-slab(w0-h)[0])/(2*h)/slab(w0)[0])
    check('slab_phase_delay_and_dwell_energy',td-L*(n*n+1)/2,2e-9,dict(numerical_delay=td))

    # Explicit 4x4 tensor transformation, c = 1 normalised test.
    E,B,u=.8,1.6,.35;g=1/np.sqrt(1-u*u)
    tensor=np.array([[0,-E,0,0],[E,0,-B,0],[0,B,0,0],[0,0,0,0.]])
    boost=np.array([[g,0,g*u,0],[0,1,0,0],[g*u,0,g,0],[0,0,0,1.]])
    new=boost@tensor@boost.T
    Ep,Bp=-new[0,1],-new[1,2]
    check('crossed_fields_tensor_transform',max(abs(Ep-g*(E-u*B)),abs(Bp-g*(B-u*E)),abs(Ep*Ep-Bp*Bp-E*E+B*B)),1e-14)

    # Angular spectrum centroid integral across total-reflection threshold.
    n1,n2=1.5,1.;kc=n2;centre=1.012;width=.04
    lo,hi=centre-4*width,centre+4*width
    def amp(k):
        u=(k-centre)/(4*width)
        if abs(u)>=1:return 0.
        return np.exp(-.5*((k-centre)/width)**2-1/(1-u*u))
    def refl(k):
        p=np.sqrt(n1*n1-k*k)
        q=np.sqrt(n2*n2-k*k+0j)
        return (p-q)/(p+q)
    den=quad(lambda k:amp(k)**2*abs(refl(k))**2,lo,kc,epsabs=1e-12)[0]+quad(lambda k:amp(k)**2, kc,hi,epsabs=1e-12)[0]
    # k = kc + u^2 removes the square-root endpoint singularity.
    num=quad(lambda u: amp(kc+u*u)**2*4*(kc+u*u)/(np.sqrt(n1*n1-(kc+u*u)**2)*np.sqrt(2*kc+u*u)),0,np.sqrt(hi-kc),epsabs=1e-12)[0]
    centroid=num/den
    check('finite_beam_critical_centroid',0 if np.isfinite(centroid) and centroid>0 else 1,0,dict(centroid_in_inverse_k0_units=centroid,angular_support=[lo,hi]))
    samples=np.linspace(kc+.01,n1-.04,100);h=1e-6
    phase_derivative=np.array([np.imag((refl(k+h)-refl(k-h))/(2*h)/refl(k)) for k in samples])
    formula=-2*samples/(np.sqrt(n1*n1-samples*samples)*np.sqrt(samples*samples-n2*n2))
    check('Goos_Hanchen_phase_derivative',np.max(abs(phase_derivative/formula-1)),3e-8)

    # Coherent separated dipoles: direct weighted angular integration.
    errors=[]
    for xx in [.03,.4,1.7,4.0]:
        direct=.75*quad(lambda u:(1-u*u)*np.cos(xx*u),-1,1,epsabs=1e-12)[0]
        analytic=3*(np.sin(xx)-xx*np.cos(xx))/xx**3
        errors.append(abs(direct-analytic))
    check('separated_dipoles_full_angular_integral',max(errors),4e-13)

    # Radiation angle integrals and broken-line Coulomb model energy.
    angular=quad(lambda mu:2*np.pi*(1-mu*mu),-1,1)[0]
    check('electric_and_magnetic_dipole_angle_measure',angular-8*np.pi/3,1e-13)
    for alpha in [.0,.02,.12,.22]:
        direct=2*quad(lambda s:1/(s*s+1-2*s*np.sin(alpha))**2,0,np.inf,epsabs=1e-12)[0]
        exact=(np.pi/2+alpha+np.sin(alpha)*np.cos(alpha))/np.cos(alpha)**3
        check(f'broken_line_radiation_alpha_{alpha:g}',direct-exact,1e-12)
    # Unipolar disk torque and mechanical energy via radial quadrature.
    a,b,h,sigma,Omega,B,load=.3,1.2,.05,3.,.4,1.1,2.
    emf=Omega*B*(b*b-a*a)/2;Rd=np.log(b/a)/(2*np.pi*sigma*h);current=emf/(Rd+load)
    torque=quad(lambda r:-r*(current/(2*np.pi*r*h))*B*(2*np.pi*r*h),a,b,epsabs=1e-13)[0]
    check('unipolar_disk_power_balance',-Omega*torque-current*current*(Rd+load),1e-13)
    return records

def render_geometry(outdir):
    style.apply_style()
    fig,axes=plt.subplots(1,2,figsize=(9.0,4.4))
    alpha=.22
    for ax in axes:
        ax.set_aspect('equal');ax.set_xlim(-2.35,2.35);ax.set_ylim(-1.55,1.0);ax.axis('off')
        ax.plot(0,-1,'o',color=style.COLORS[1],ms=6)
        ax.text(.18,-1.13,r'$Q$',color=style.COLORS[1],ha='left',va='center')
        ax.annotate('',xy=(0,-.94),xytext=(0,-.04),arrowprops=dict(arrowstyle='<->',color='#444444',lw=1.1))
        ax.text(.17,-.52,r'$b$',ha='left',va='center')
    ax=axes[0]
    ax.set_title('Straight path',pad=10)
    ax.plot([-2.2,2.2],[0,0],color=style.COLORS[0])
    ax.plot(-1.85,0,'o',color=style.COLORS[0],ms=5)
    ax.text(-1.85,.28,r'$q$',ha='center')
    ax.annotate('',xy=(-.65,0),xytext=(-1.5,0),arrowprops=dict(arrowstyle='->',color=style.COLORS[0],lw=1.7))
    ax.text(-1.08,.28,r'$v$',ha='center')
    ax=axes[1]
    ax.set_title('Broken-line model',pad=10)
    s=np.linspace(0,2.2,100)
    ax.plot(-s*np.cos(alpha),-s*np.sin(alpha),color=style.COLORS[0])
    ax.plot(s*np.cos(alpha),-s*np.sin(alpha),color=style.COLORS[0])
    ax.plot([-2.2,2.2],[0,0],'--',color='#999999',lw=.9)
    ax.plot(-1.85*np.cos(alpha),-1.85*np.sin(alpha),'o',color=style.COLORS[0],ms=5)
    ax.text(-1.87,-.79,r'$q$',ha='center')
    for sign,s1,s2 in [(-1,1.55,.65),(1,.65,1.55)]:
        ax.annotate('',xy=(sign*s2*np.cos(alpha),-s2*np.sin(alpha)),xytext=(sign*s1*np.cos(alpha),-s1*np.sin(alpha)),arrowprops=dict(arrowstyle='->',color=style.COLORS[0],lw=1.7))
    deg=np.degrees(alpha)
    ax.add_patch(Arc((0,0),1.25,1.25,theta1=-deg,theta2=0,color=style.COLORS[1],lw=1.2))
    ax.add_patch(Arc((0,0),1.25,1.25,theta1=180,theta2=180+deg,color=style.COLORS[1],lw=1.2))
    for sign in [-1,1]:
        ax.annotate(r'$\alpha$',xy=(sign*.62*np.cos(alpha/2),-.62*np.sin(alpha/2)),xytext=(sign*.82,.50),ha='center',color=style.COLORS[1],arrowprops=dict(arrowstyle='-',color=style.COLORS[1],lw=.8))
    fig.subplots_adjust(wspace=.30,top=.85,bottom=.08)
    path=outdir/'电动力学-slj-25秋-期末-库仑辐射几何.pdf'
    style.save_figure(fig,path)
    return {'path':os.path.relpath(path.resolve(), ROOT),'alpha_radian':alpha,'length_normalisation':'b = 1','generated_from':'explicit prescribed straight and two-ray trajectories'}

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir',type=Path,default=HERE.parent/'figures')
    args=parser.parse_args();args.output_dir.mkdir(parents=True,exist_ok=True)
    records=run_checks()
    figure=render_geometry(args.output_dir)
    result={'checks_passed':len(records),'checks':records,'figure':figure}
    dest=HERE/'slj_benchmark_results.json'
    dest.write_text(json.dumps(result,ensure_ascii=False,indent=2))
    print(json.dumps(result,ensure_ascii=False,indent=2))
if __name__=='__main__':
    main()
