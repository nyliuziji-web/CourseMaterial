r"""Variational H2+ and Heitler--London H2 energy curves.

Coordinates are R/a and E/Rydberg_energy, with scales computed from the
physical constants below. The exchange integral uses a Neumann expansion
in prolate spheroidal coordinates, checked by spherical-multipole and
one-dimensional prolate quadratures.
"""

def main():
    from pathlib import Path
    import json
    import sys
    import numpy as np
    import mpmath as mp
    from scipy.constants import hbar, electron_mass, proton_mass, c, alpha
    from scipy.integrate import cumulative_trapezoid, simpson
    from scipy.special import eval_legendre
    from numpy.polynomial.legendre import leggauss
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import COLORS, apply_style, save_figure
    apply_style()

    mp.mp.dps = 80
    HERE = Path(__file__).resolve().parent
    FIG = HERE.parent / "figures"
    FIG.mkdir(exist_ok=True)
    sys.path.insert(0, str(FIG))
    def ints(x):
        x = mp.mpf(x)
        S = (1+x+x*x/3)*mp.exp(-x)
        D = 1/x-(1+1/x)*mp.exp(-2*x)
        X = (1+x)*mp.exp(-x)
        D2 = 1/x-mp.exp(-2*x)*(x*x/6+3*x/4+mp.mpf(11)/8+1/x)
        St = (1-x+x*x/3)*mp.exp(x)
        X2 = mp.exp(-2*x)*(mp.mpf(5)/8-23*x/20-3*x*x/5-x**3/15)
        X2 += 6/(5*x)*(S*S*(mp.euler+mp.log(x))+St*St*mp.ei(-4*x)-2*S*St*mp.ei(-2*x))
        return S,D,X,D2,X2

    def ion(x, sign=1):
        x=mp.mpf(x)
        S,D,X,_,_=ints(x)
        return -1+2/x-2*(D+sign*X)/(1+sign*S)

    def molecule(x, sign=1):
        S,D,X,D2,X2=ints(x)
        den=1+sign*S*S
        T=-2+4*(1+sign*S*X)/den
        Vep=-4*(1+D+sign*2*S*X)/den
        Vee=2*(D2+sign*X2)/den
        Vpp=2/mp.mpf(x)
        return [T,Vep,Vee,T+Vep+Vee+Vpp]

    def exchange_quadrature(separation, nr=3001, lmax=20):
        """Compute integral tau(r1)*tau(r2)/|r1-r2| in a=1 units.

        tau=(1/pi)*exp[-r_A-r_B], expanded in Legendre polynomials about
        the midpoint; azimuths are integrated analytically.
        """
        r=np.linspace(0,separation/2+18,nr)
        mu, weights=leggauss(120)
        rr=r[:,None]
        rp=np.sqrt(rr*rr+(separation/2)**2+rr*separation*mu)
        rm=np.sqrt(rr*rr+(separation/2)**2-rr*separation*mu)
        tau=np.exp(-rp-rm)/np.pi
        total=0.0
        for ell in range(0,lmax+1,2):
            tl=(2*ell+1)/2*(tau@(weights*eval_legendre(ell,mu)))
            inner=cumulative_trapezoid(r**(ell+2)*tl,r,initial=0)
            outer=np.zeros_like(r)
            outer[1:]=r[1:]**(1-ell)*tl[1:]*inner[1:]
            total += 2*(4*np.pi)**2/(2*ell+1)**2*simpson(outer,x=r)
        return float(total)

    def exchange_prolate_quadrature(separation):
        """One-dimensional reduction of the exchange integral.

        The azimuth-averaged Neumann series contains only l=0,2 after the
        eta integrals. Its remaining ordered radial integrals reduce to
        the logarithmic kernel below.
        """
        x=mp.mpf(separation)
        overlap=(1+x+x*x/3)*mp.exp(-x)
        def integrand(u):
            if u == 0:
                return mp.mpf(0)
            xi=1+u
            inner=2*overlap/x**3-mp.exp(-x*xi)*(
                (xi*xi-mp.mpf(1)/3)/x+2*xi/x**2+2/x**3
            )
            kernel=(3*xi*xi-1)*mp.log((xi+1)/(xi-1))-xi
            return mp.exp(-x*xi)*inner*kernel
        return x**5/5*mp.quad(integrand,[0,mp.mpf('.01'),mp.mpf('.1'),1,5,mp.inf])

    x0=mp.findroot(lambda t:mp.diff(ion,t),(2,3))
    Fmin=ion(x0)
    curvature=mp.diff(ion,x0,2)
    a=hbar/(electron_mass*c*alpha)
    Ry=electron_mass*c*c*alpha*alpha/2
    spring=Ry/a**2*float(curvature)
    omega=np.sqrt(2*spring/proton_mass)
    hw=hbar*omega
    binding=Ry*(-1-float(Fmin))
    levels=max(0,int(np.ceil(binding/hw-.5)))

    xs=np.linspace(.3,8,400)
    fig,ax=plt.subplots(figsize=(7.2, 3.7))
    ax.plot(xs,[float(ion(x,1)) for x in xs],color=COLORS[0],label="Bonding (+)")
    ax.plot(xs,[float(ion(x,-1)) for x in xs],color=COLORS[1],label="Antibonding (−)")
    ax.axhline(-1,color=COLORS[5],linestyle=":",label="Dissociation threshold")
    ax.plot(float(x0),float(Fmin),"o",color=COLORS[0],markersize=4)
    ax.set(xlabel=r"$R/a$",ylabel=r"$E/\mathcal{R}$",xlim=(.3,8),ylim=(-1.25,1.5))
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.25), ncol=3, frameon=False)
    fig.tight_layout()
    save_figure(fig, FIG/"第8次作业-fig01.pdf", close=False)
    None
    plt.close(fig)

    fig,axes=plt.subplots(2,2,figsize=(10.0, 4.5))
    axes=axes.ravel()
    plus=np.array([[float(v) for v in molecule(x,1)] for x in xs])
    minus=np.array([[float(v) for v in molecule(x,-1)] for x in xs])
    labels=["Kinetic energy", "Electron–proton potential", "Electron–electron potential", "Total energy, including nuclei"]
    for i,ax in enumerate(axes):
        ax.plot(xs,plus[:,i],color=COLORS[0],label="Singlet (+)")
        ax.plot(xs,minus[:,i],color=COLORS[1],linestyle="--",label="Triplet (−)")
        ax.set(xlabel=r"$R/a$",ylabel=r"$E/\mathcal{R}$",xlim=(.3,8),title=labels[i])
    axes[3].axhline(-2,color=COLORS[5],linestyle=":")
    handles,leglabels=axes[0].get_legend_handles_labels()
    fig.legend(handles,leglabels,loc='lower center',bbox_to_anchor=(.5,.01),
               ncol=2,frameon=False)
    fig.tight_layout(rect=(0,.08,1,1))
    save_figure(fig, FIG/"第8次作业-fig02.pdf", close=False)
    None
    plt.close(fig)

    def scaled_exchange_split(z):
        S,D,X,D2,X2=ints(z)
        return mp.exp(2*z)/z**3*(2*S*X-X2-(2*D-D2)*S*S)

    cross=mp.findroot(scaled_exchange_split,(40,70),solver="anderson")
    assert abs(scaled_exchange_split(cross)) < mp.mpf("1e-60")
    quad=[]
    for x in (.5,2,4):
        closed=float(ints(x)[4])
        coarse=exchange_quadrature(x,1501)
        fine=exchange_quadrature(x,3001)
        quad.append({"R_over_a":x,"closed_X2":closed,"quadrature_1501":coarse,"quadrature_3001":fine,"absolute_error_fine":abs(fine-closed)})
        assert abs(fine-closed)<1e-5
    prolate=[]
    for x in (mp.mpf('.5'),mp.mpf(2),mp.mpf(4),cross):
        closed=ints(x)[4]
        direct=exchange_prolate_quadrature(x)
        relative=abs(direct/closed-1)
        assert relative < mp.mpf('1e-30')
        prolate.append({'R_over_a':str(x),'closed_X2':str(closed),
                        'prolate_integral_X2':str(direct),'relative_error':str(relative)})
    results={
        "q05":{"trial_energy_in_mg_length_unit":3*(3/4)**(2/3), "exact_airy_first_zero":float(-mp.airyaizero(1))},
        "q08":{"Hminus_Zeff":11/16,"Hminus_energy_J":-121/128*Ry,"Liplus_Zeff":43/16,"Liplus_energy_J":-1849/128*Ry},
        "q11":{"R0_over_a":float(x0),"F_min":float(Fmin),"F_second_derivative":float(curvature),
               "spring_constant_N_per_m":spring,"angular_frequency_rad_s":omega,"hbar_omega_J":hw,
               "zero_point_energy_J":hw/2,"binding_depth_J":binding,"harmonic_bound_level_estimate":levels},
        "q15":{"exchange_integral_cross_checks":quad,
               "prolate_integral_cross_checks":prolate,
               "HL_singlet_triplet_tail_crossing_R_over_a":float(cross),
               "warning":"The restricted Heitler--London trial energies reverse ordering in the exponentially small far tail; this is not the exact molecular ordering."}
    }
    (HERE/"ch08-molecule-results.json").write_text(json.dumps(results,indent=2)+"\n")
    print(json.dumps(results,indent=2))

if __name__ == "__main__":
    main()
