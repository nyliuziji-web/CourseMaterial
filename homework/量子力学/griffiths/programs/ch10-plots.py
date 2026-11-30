r"""Scattering profiles, cross sections and partial-wave phases.

Run: python ch10-plots.py
Dependencies: Python 3, NumPy, SciPy, Matplotlib, XeLaTeX and the root preamble.py.
Outputs: 第10章-散射-fig01.pdf through fig04.pdf in the adjacent figures directory.

Laue peaks use N=1,5,10. Hard-disk widths include both signs of angular momentum.
Coulomb exchange profiles use D/C**2 with eta approaching zero or eta=1.
The hard-wall well uses sqrt(2*m*V0)*a/hbar=10 and the phase branch delta(0)=0.
"""

def main():
    from pathlib import Path
    import numpy as np
    from scipy.special import jv,yv
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import sys
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import apply_style, save_figure
    apply_style()

    HERE=Path(__file__).resolve().parent
    OUT=HERE.parent/'figures'
    OUT.mkdir(parents=True,exist_ok=True)


    fig,ax=plt.subplots(1,3,figsize=(9.0, 5.2))
    s=np.linspace(-.5,.5,601)
    for p,N in enumerate([1,5,10]):
        f=(np.sinc(N*s)/np.sinc(s))**2*N*N
        ax[p].plot(s*2*np.pi,f);ax[p].set_title(rf'$N={N}$');ax[p].set_ylim(0,1.1*N*N)
        ax[p].set_xlabel(r'$\xi$');ax[p].set_ylabel(r'$F_N(\xi)$')
        ax[p].set_xticks([-np.pi,0,np.pi],[r'$-\pi$','0',r'$\pi$'])
    fig.tight_layout();save_figure(fig, OUT/'第10章-散射-fig01.pdf', close=False);plt.close(fig)

    xx=np.logspace(-3,2,401);ww=[];tailchecks=[]
    for x in xx:
        n=np.arange(int(np.ceil(x+12*x**(1/3)+30))+1)
        j,y=jv(n,x),yv(n,x)
        ratio=np.divide(j,np.hypot(j,y),out=np.zeros_like(j),where=np.isfinite(y))
        w=4/x*(ratio[0]**2+2*np.sum(ratio[1:]**2))
        ww.append(w);tailchecks.append(float(np.max(np.abs(ratio[-10:]))))
    ww=np.array(ww)
    fig,ax=plt.subplots(figsize=(7, 4.5));ax.loglog(xx,ww);ax.axhline(4,color='gray',ls='--')
    ax.set_xlabel('$ka$');ax.set_ylabel('$w/a$');ax.set_ylim(3,300);fig.tight_layout()
    save_figure(fig, OUT/'第10章-散射-fig02.pdf', close=False);plt.close(fig)
    print('hard-disk truncation maximum last-ten amplitude:',max(tailchecks))

    def mott(theta,eta):
        s=np.sin(theta/2);c=np.cos(theta/2)
        a=np.exp(-1j*eta*np.log(s*s))/(s*s)
        b=np.exp(-1j*eta*np.log(c*c))/(c*c)
        return np.abs(a+b)**2,np.abs(a-b)**2
    tt=np.linspace(.5,179.5,1195);tr=np.deg2rad(tt)
    fig,ax=plt.subplots(1,2,figsize=(9.0, 5.2))
    for p,eta in enumerate([0,1]):
        B,F=mott(tr,eta)
        ax[p].plot(tt,np.log10(B),color='#296699',label='B')
        ax[p].plot(tt,np.log10(F),color='#c45930',ls='--',label='F')
        ax[p].set_ylim(-2,6);ax[p].set_xlim(0,180)
        ax[p].set_xlabel(r'$\theta/{}^\circ$');ax[p].set_ylabel(r'$\log_{10}(D/C^2)$')
        ax[p].set_title(r'$\eta\to0$' if eta==0 else r'$\eta=1$');ax[p].legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False)
    fig.tight_layout();save_figure(fig, OUT/'第10章-散射-fig03.pdf', close=False);plt.close(fig)

    xd=np.linspace(0,20,20001);y=np.sqrt(xd*xd+100)
    z=y*np.cos(y)+1j*xd*np.sin(y)
    S=np.exp(-2j*xd)*z/z.conjugate()
    delta=.5*np.unwrap(np.angle(S))
    assert abs(delta[0])<1e-12
    assert np.max(np.abs(np.exp(2j*delta)-S))<1e-12
    fig,ax=plt.subplots(figsize=(7, 4.5));ax.plot(xd,delta/np.pi)
    ax.set_xlim(0,20);ax.set_ylim(-2.5,.1);ax.set_xlabel('$ka$');ax.set_ylabel(r'$\delta/\pi$')
    fig.tight_layout();save_figure(fig, OUT/'第10章-散射-fig04.pdf', close=False);plt.close(fig)

    print("Wrote 4 vector PDFs to", OUT)

if __name__ == "__main__":
    main()
