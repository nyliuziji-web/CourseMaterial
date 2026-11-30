"""Spherical wells and atomic radial states."""

def main():
    from pathlib import Path
    import numpy as np
    from scipy.optimize import brentq
    from scipy.special import jv,kv,jn_zeros,gammaln
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import sys
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import apply_style, save_figure, style_3d
    apply_style()
    P=Path(__file__).resolve().parent
    fig,ax=plt.subplots(figsize=(6.5, 4.5))
    x=np.linspace(0,15,600)
    ax.plot(x,x,label='$y=x$',color='#204e80')
    for n in range(5):
        x=np.linspace(n*np.pi+1e-5,min((n+.5)*np.pi-1e-3,15),600)
        ax.plot(x,np.tan(x),color='#ac4929',label=r'$y=\tan x$' if n==0 else None)
        if n:
            r=brentq(lambda u:np.tan(u)-u,n*np.pi+1e-7,(n+.5)*np.pi-1e-7)
            ax.plot(r,r,'ko',ms=3)
            ax.annotate(f'{r:.4f}',(r,r),xytext=(-4,8),textcoords='offset points',ha='right',fontsize=15)
    ax.set(xlim=(0,15),ylim=(0,17),xlabel='$x$',ylabel='$y$')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False)
    fig.tight_layout();save_figure(fig, P/'第4章-三维空间中的量子力学-fig01.pdf', close=False);plt.close(fig)

    # Energy versus orbital angular momentum. Dashed branches have
    # a fixed radial node count N; horizontal alignments show accidental degeneracy.
    fig,ax=plt.subplots(figsize=(7, 4.6))
    colors=['#235b86','#bd6231','#43896a','#806195']
    for nr,color in enumerate(colors):
        ls=np.arange(0,7-2*nr)
        es=2*nr+ls+1.5
        ax.plot(ls,es,'--',lw=.9,color=color,label=f'$N={nr}$')
        for ell,e in zip(ls,es):
            ax.hlines(e,ell-.21,ell+.21,color=color,lw=2.8)
    for n in range(7):
        ax.hlines(n+1.5,-.5,6.2,color='#b7b7b7',lw=.45,zorder=0)
        ax.text(6.4,n+1.5,fr'$n={n},\ d={(n+1)*(n+2)//2}$',va='center',fontsize=15)
    ax.set(xlim=(-.5,8.3),ylim=(1,8),xticks=range(7),xlabel=r'$\ell$',
           yticks=np.arange(1.5,8,1),ylabel=r'$E/(\hbar\omega)$')
    ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=4, frameon=False)
    fig.tight_layout();save_figure(fig, P/'第4章-三维空间中的量子力学-fig03.pdf', close=False);plt.close(fig)

    # Matching logarithmic derivatives for shallow/deep 2D wells.
    fig,axes=plt.subplots(1,2,figsize=(9.0, 5))
    j01=jn_zeros(0,1)[0]
    for ax,g in zip(axes,[.5,3.]):
        ymin=np.sqrt(max(g*g-j01*j01,0.))
        y=np.geomspace(1e-6,g,700) if not ymin else np.linspace(ymin+1e-3,g,700)
        x=np.sqrt(np.maximum(g*g-y*y,0.))
        f=x*jv(1,x)/jv(0,x);h=y*kv(1,y)/kv(0,y)
        def eq(z):
            yy=np.exp(z);xx=np.sqrt(max(g*g-yy*yy,0.))
            return xx*jv(1,xx)/jv(0,xx)-yy*kv(1,yy)/kv(0,yy)
        yr=np.exp(brentq(eq,np.log(ymin+1e-10) if ymin else -80,np.log(g)))
        ax.plot(y,f,label=r'$xJ_1(x)/J_0(x)$',color='#235b86')
        ax.plot(y,h,label=r'$yK_1(y)/K_0(y)$',color='#bd6231')
        ax.plot(yr,yr*kv(1,yr)/kv(0,yr),'ko',ms=4)
        ax.set(xlabel=r'$y=\kappa a$',ylabel='Matching function',title=fr'$g={g:g},\ y_*={yr:.6g}$')
        if not ymin:ax.set_xscale('log');ax.set_ylim(0,.5)
        else:ax.set_ylim(0,8)
        ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False)
    fig.tight_layout();save_figure(fig, P/'第4章-三维空间中的量子力学-fig04.pdf', close=False);plt.close(fig)

    # Circular hydrogen states in units r/(n^2 a).  Both panels use
    # normalized functions under the indicated dimensionless radial measure.
    fig,axes=plt.subplots(1,2,figsize=(9.0, 5))
    xi=np.linspace(1e-8,3.5,1400)
    for n,color in zip([1,2,5,15],colors):
        logR=.5*((2*n+1)*np.log(2/n)-gammaln(2*n+1))
        logR+=(n-1)*np.log(n*n*xi)-n*xi+3*np.log(n)
        rscaled=np.exp(logR)
        axes[0].plot(xi,rscaled,label=f'$n={n}$',color=color)
        axes[1].plot(xi,xi**2*rscaled**2,label=f'$n={n}$',color=color)
    axes[0].set(xlabel=r'$\xi=r/(n^2a)$',ylabel=r'$(n^2a)^{3/2}R_{n,n-1}(n^2a\xi)$',xlim=(0,3.5))
    axes[1].set(xlabel=r'$\xi=r/(n^2a)$',ylabel=r'$P_\xi(\xi)$',xlim=(0,3.5))
    axes[0].legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=2, frameon=False)
    axes[1].legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=2, frameon=False)
    fig.tight_layout();save_figure(fig, P/'第4章-三维空间中的量子力学-fig05.pdf', close=False);plt.close(fig)

if __name__ == "__main__":
    main()
