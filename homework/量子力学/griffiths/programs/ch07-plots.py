"""Chapter 7: reproducible finite-difference, spectral and Zeeman calculations.

Run with Python 3, NumPy, SciPy and Matplotlib. Question 7 uses the
ratio V0/E_star=8 with E_star=hbar**2/(2*m*a**2).
"""

def main():
    from pathlib import Path
    import json
    import sys
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    from scipy.optimize import brentq
    from scipy.integrate import simpson
    from scipy.constants import h, hbar, c, electron_mass, proton_mass, elementary_charge, alpha, physical_constants
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import COLORS, apply_style, save_figure
    apply_style()

    HERE = Path(__file__).resolve().parent
    FIG = HERE.parent / "figures"
    FIG.mkdir(exist_ok=True)
    sys.path.insert(0, str(FIG))
    def save(fig, name):
        save_figure(fig, FIG / (name + ".pdf"), close=False)
        None
        plt.close(fig)

    def fd_ground(n):
        dx = 1 / (n + 1)
        x = np.arange(1, n + 1) * dx
        d = 2 / dx**2 + np.where(x < 0.5, 8.0, 0.0)
        vals, vecs = eigh_tridiagonal(d, np.full(n - 1, -1 / dx**2), select="i", select_range=(0, 0))
        psi = vecs[:, 0] / np.sqrt(dx)
        if psi.sum() < 0:
            psi = -psi
        return float(vals[0]), np.r_[0, x, 1], np.r_[0, psi, 0]

    E100, x100, psi100 = fd_ground(100)
    E1000, _, _ = fd_ground(1000)
    matching = lambda energy: np.sqrt(energy - 8) / np.tan(np.sqrt(energy - 8) / 2) + np.sqrt(energy) / np.tan(np.sqrt(energy) / 2)
    Eexact = brentq(matching, 10, 16, xtol=1e-13)
    x = np.linspace(0, 1, 2001)
    kl, kr = np.sqrt(Eexact - 8), np.sqrt(Eexact)
    psiexact = np.where(x <= 0.5, np.sin(kl*x), np.sin(kl/2) / np.sin(kr/2) * np.sin(kr*(1-x)))
    psiexact /= np.sqrt(simpson(psiexact**2, x=x))
    psi0 = np.sqrt(2)*np.sin(np.pi*x)
    psi1 = psi0.copy()
    coeffs = {}
    for n in (2, 4, 6):
        matrix = 8/np.pi * (np.sin((n-1)*np.pi/2)/(n-1) - np.sin((n+1)*np.pi/2)/(n+1))
        coef = matrix / (np.pi**2 * (1-n*n))
        coeffs[str(n)] = float(coef)
        psi1 += coef*np.sqrt(2)*np.sin(n*np.pi*x)
    psi1 /= np.sqrt(simpson(psi1**2, x=x))
    fig, ax = plt.subplots(figsize=(7.6, 3.9))
    ax.axvspan(0, .5, color=COLORS[4], alpha=.15, label=r"$V/E_*=8$")
    ax.plot(x, psi0, color=COLORS[5], linestyle="--", label="Unperturbed")
    ax.plot(x100, psi100, color=COLORS[0], linewidth=2, label=r"Finite difference ($N=100$)")
    ax.plot(x, psi1, color=COLORS[1], linestyle="-.", linewidth=1.8, label="First order (3 terms)")
    ax.set(xlabel=r"$x/a$", ylabel=r"$\sqrt{a}\,\psi(x)$", xlim=(0,1), ylim=(0,1.65))
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.26), ncol=2, frameon=False)
    fig.tight_layout()
    save(fig, "第7次作业-fig01")

    A = electron_mass*c*c*alpha**4
    Ry = electron_mass*c*c*alpha**2/2
    nu_bohr = Ry*(1/4-1/9)/h
    C = A/(8*h)
    offsets = np.array([-7/144, 11/432, 65/1296, 29/144, 119/432]) * C
    mu_ep = electron_mass*proton_mass/(electron_mass+proton_mass)
    muon_mass = physical_constants["muon mass"][0]
    mu_mup = muon_mass*proton_mass/(muon_mass+proton_mass)
    gp = 5.58569
    def fermi(m1, m2, g1, g2):
        reduced = m1*m2/(m1+m2)
        return (2/3)*g1*g2*alpha**4*reduced**3*c*c/(m1*m2)
    hydrogen = fermi(electron_mass, proton_mass, 2, gp)
    muonic = fermi(muon_mass, proton_mass, 2, gp)
    ps_magnetic = A/3
    ps_full_leading = 7*A/12
    deuteron_mass = physical_constants["deuteron mass"][0]
    mu_ed = electron_mass*deuteron_mass/(electron_mass+deuteron_mass)
    deuteron_mu_over_nuclear = 0.857438
    deuterium_ratio = (deuteron_mu_over_nuclear/gp)*1.5*(mu_ed/mu_ep)**3
    nu_d = deuterium_ratio*1.420e9

    # n=3 exact diagonalization within each (ell, m_j) subspace, including
    # order-alpha^4 fine structure and the linear Zeeman term.
    bs = np.linspace(0, .025, 700)  # b = mu_B*B/A
    n = 3
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.1))
    colors = COLORS[:3]
    counts = 0
    for ell in (0,1,2):
        curves = []
        if ell == 0:
            fine = -(4*n-3)/(8*n**4)
            curves = [fine+bs, fine-bs]
        else:
            zeta = 1/(2*n**3*ell*(ell+.5)*(ell+1))
            rel = -(4*n/(ell+.5)-3)/(8*n**4)
            curves.extend([rel+zeta*ell/2+(ell+1)*bs, rel+zeta*ell/2-(ell+1)*bs])
            for mj in np.arange(-ell+.5, ell, 1):
                base = rel-zeta/4+bs*mj
                rad = .5*np.sqrt(zeta*zeta*(ell+.5)**2+2*zeta*bs*mj+bs*bs)
                curves.extend([base-rad, base+rad])
        counts += len(curves)
        for j, curve in enumerate(curves):
            for ax in axes:
                ax.plot(bs, curve, color=colors[ell], linewidth=1.15, alpha=.87, label=rf"$\ell={ell}$" if j==0 else None)
    axes[0].set(xlim=(0,.003), ylim=(-.02,.012), title="Weak and intermediate fields", xlabel=r"$\mu_{\mathrm{B}} B/(mc^2\alpha^4)$", ylabel=r"$(E-E_3^{(0)})/(mc^2\alpha^4)$")
    axes[1].set(xlim=(0,.025), ylim=(-.085,.08), title="Paschen–Back limit", xlabel=r"$\mu_{\mathrm{B}} B/(mc^2\alpha^4)$")
    for ax in axes:
        ax.ticklabel_format(axis='x', style='sci', scilimits=(-3, 3), useMathText=True)
    axes[0].set_xticks([0, .001, .002, .003])
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5, .01),
               ncol=3, frameon=False)
    fig.tight_layout(rect=(0, .10, 1, 1))
    save(fig, "第7次作业-fig02")
    assert counts == 18

    results = {
        "q07": {"energy_unit":"hbar^2/(2ma^2)", "V0":8, "unperturbed":float(np.pi**2),
                "first_order_energy":float(np.pi**2+4), "finite_difference_N100":E100,
                "finite_difference_N1000":E1000, "piecewise_matching":float(Eexact),
                "wavefunction_first_order_coefficients":coeffs,
                "normalized_three_term_L2_error":float(np.sqrt(simpson((psi1-psiexact)**2,x=x)))},
        "q21":{"bohr_infinite_nuclear_mass_wavelength_m":c/nu_bohr,
               "bohr_frequency_Hz":nu_bohr, "fine_structure_offsets_Hz":offsets.tolist(),
               "adjacent_gaps_Hz":np.diff(offsets).tolist(),
               "reduced_mass_bohr_wavelength_m":c/nu_bohr*electron_mass/mu_ep},
        "q30":{"number_of_curves":counts, "field_coordinate":"mu_B*B/(m_e*c^2*alpha^4)"},
        "q32":{"point_particle_fermi_muonic_hydrogen_J":muonic,
               "muonic_to_hydrogen_ratio":muonic/hydrogen,
               "positronium_magnetic_only_J":ps_magnetic,
               "positronium_leading_including_annihilation_J":ps_full_leading,
               "positronium_leading_frequency_Hz":ps_full_leading/h,
               "positronium_leading_wavelength_m":h*c/ps_full_leading},
        "q47":{"deuterium_to_hydrogen_ratio":deuterium_ratio,
               "hydrogen_reference_Hz":1.420e9,
               "deuterium_estimate_Hz":nu_d,"deuterium_estimate_wavelength_m":c/nu_d}
    }
    (HERE/"ch07-results.json").write_text(json.dumps(results, indent=2)+"\n")
    print(json.dumps(results, indent=2))

if __name__ == "__main__":
    main()
