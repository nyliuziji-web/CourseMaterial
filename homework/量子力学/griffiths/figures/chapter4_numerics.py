"""Central-difference spectra for a confined hydrogen atom.

Units: radius a; energy hbar**2/(2*m*a**2). N denotes the number of
intervals; only N-1 interior values are unknown. The box has Dirichlet ends.
"""

def main():
    from pathlib import Path
    import json
    import numpy as np
    from scipy.linalg import eigh_tridiagonal
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import sys
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import apply_style, save_figure, style_3d
    apply_style()

    P=Path(__file__).resolve().parent

    def hydrogen_box(ell,b,h):
        N=round(b/h)
        x=np.arange(1,N)*h
        diagonal=2/h**2+ell*(ell+1)/x**2-2/x
        energies,vectors=eigh_tridiagonal(diagonal,np.full(N-2,-1/h**2),
                                         select='i',select_range=(0,2))
        u=np.zeros((N+1,3));u[1:-1,:]=vectors/np.sqrt(h)
        for j in range(3):
            if u[1,j]<0:u[:,j]*=-1
        assert np.allclose(np.sum(u*u,axis=0)*h,1.,atol=1e-12)
        return np.arange(N+1)*h,energies,u

    def sturm_refine(ell,b,h,index,estimate):
        """Refine a sorted eigenvalue without subtracting O(h^-2) doubles.

        The convergence table prints nine decimals. Its last ell=2 value is
        close to a rounding midpoint, so form the mesh and LDL Sturm count
        in extended precision; the float64 eigensolver only supplies a bracket.
        """
        real=np.longdouble
        step=real(str(h))
        N=round(b/h)
        x=np.arange(1,N,dtype=real)*step
        diagonal=2/step**2+ell*(ell+1)/x**2-2/x
        off_squared=1/step**4
        tiny=np.finfo(real).tiny

        def count(energy):
            pivot=diagonal[0]-energy
            negative=0
            for j in range(len(diagonal)):
                if j:
                    pivot=diagonal[j]-energy-off_squared/pivot
                if abs(pivot)<tiny:
                    pivot=-tiny
                negative+=pivot<0
            return negative

        center=real(str(estimate));width=real('1e-8')
        for _ in range(16):
            lo,hi=center-width,center+width
            if count(lo)<=index<count(hi):
                break
            width*=2
        else:
            raise RuntimeError('Could not bracket the requested eigenvalue')
        for _ in range(96):
            mid=(lo+hi)/2
            if mid==lo or mid==hi:
                break
            if count(mid)<=index:
                lo=mid
            else:
                hi=mid
        return (lo+hi)/2

    data=[]
    fig,axes=plt.subplots(3,1,figsize=(8.1, 9.0),sharex=True,sharey=True)
    colors=['#235b86','#bd6231','#43896a']
    for ell,ax in enumerate(axes):
        x,e,u=hydrogen_box(ell,20.,.02)
        _,efar,_=hydrogen_box(ell,80.,.02)
        for k,(energy,color) in enumerate(zip(e,colors)):
            n=ell+k+1
            ax.plot(x,u[:,k],color=color,label=fr'$n={n},\ E/E_0={energy:.5f}$')
            data.append({'ell':ell,'radial_index':k,'hydrogen_n':n,
                         'energy_b20':float(energy),'energy_b80':float(efar[k]),
                         'bohr_energy':float(-1/n**2)})
        ax.axhline(0,color='#888888',lw=.55)
        ax.set(ylabel=r'$\sqrt{a}\,u(r)$',title=fr'$\ell={ell}$',xlim=(0,20),ylim=(-.6,.9))
        ax.legend(loc='center left', bbox_to_anchor=(1.02, 0.5), ncol=1, frameon=False)
    axes[-1].set_xlabel(r'$r/a$')
    fig.subplots_adjust(left=.12, right=.65, bottom=.09, top=.94, hspace=.32)
    save_figure(fig, P/'第4章-三维空间中的量子力学-fig06.pdf', close=False);plt.close(fig)
    convergence=[]
    for h in (.02,.01,.005):
        row={'b_over_a':80., 'h_over_a':h}
        _,e0,_=hydrogen_box(0,80.,h)
        _,e2,_=hydrogen_box(2,80.,h)
        ground=sturm_refine(0,80.,h,0,e0[0])
        third=sturm_refine(2,80.,h,2,e2[2])
        row.update(ell0_ground=float(ground),ell2_third=float(third),
                   ell0_ground_error=float(ground+1),
                   ell2_third_box_error=float(third+np.longdouble('.04')),
                   ell0_ground_print=f'{ground:.9f}',
                   ell2_third_print=f'{third:.9f}')
        convergence.append(row)
    assert 3.9 < convergence[0]['ell0_ground_error']/convergence[1]['ell0_ground_error'] < 4.1
    assert 3.9 < convergence[1]['ell0_ground_error']/convergence[2]['ell0_ground_error'] < 4.1
    assert 5e-6 < convergence[-1]['ell2_third_box_error'] < 5.4e-6
    assert convergence[-1]['ell2_third_print']=='-0.039994831'
    print(json.dumps({'spectra':data,'b80_grid_convergence':convergence,
      'interpretation':'Refining the radial mesh leaves a nonzero box error for the n=5, ell=2 state; b/a=80 is not the infinite-domain limit.'},ensure_ascii=False,indent=2))

if __name__ == "__main__":
    main()
