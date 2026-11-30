"""Reproduce the dimensionless Chapter 1 plots and the 10,000-time experiment."""

def main():
    from pathlib import Path
    import numpy as np
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import sys
    PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(PROJECT))
    from preamble import apply_style, save_figure, style_3d
    apply_style()
    from scipy.stats import kstest
    P=Path(__file__).resolve().parent
    def finish(fig,name):
     fig.tight_layout();save_figure(fig, P/name, close=False);plt.close(fig)
    z=np.linspace(-3,3,700)
    f,a=plt.subplots(figsize=(6.4, 4.5))
    a.plot(z,np.exp(-z*z)/np.sqrt(np.pi),color='#225588')
    a.set(xlabel=r'$\sqrt{\lambda}(x-a)$',ylabel=r'$\rho/\sqrt{\lambda}$',ylim=(0,.65))
    a.axvline(0,color='.6',ls=':',lw=.8,label=r'$x=a$')
    for sign in [-1,1]:
        a.axvline(sign/np.sqrt(2),color='#b34b35',ls='--',lw=1,
                  label=r'$x=a\pm\sigma_x$' if sign==1 else None)
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False)
    finish(f,'第1章-波函数-fig01.pdf')
    f,a=plt.subplots(figsize=(6.4, 4.5));a.plot([-.12,0,.4,1,1.12],[0,0,1,0,0],color='#225588');a.set_xticks([0,.4,1],['$0$','$a$','$b$']);a.set_yticks([0,1],['$0$','$A$']);a.set(xlabel='$x$',ylabel=r'$\Psi(x,0)$',ylim=(-.04,1.15));finish(f,'第1章-波函数-fig02.pdf')
    z=np.linspace(-3,3,801);f,a=plt.subplots(figsize=(6.4, 4.5));a.plot(z,np.exp(-2*np.abs(z)),color='#225588');a.axvline(-1/np.sqrt(2),color='#b34b35',ls='--');a.axvline(1/np.sqrt(2),color='#b34b35',ls='--');a.set_xticks([-1/np.sqrt(2),0,1/np.sqrt(2)],[r'$-1/\sqrt{2}$','$0$',r'$1/\sqrt{2}$']);a.set(xlabel=r'$\lambda x$',ylabel=r'$|\Psi|^2/\lambda$',ylim=(0,1.1));finish(f,'第1章-波函数-fig03.pdf')
    z=np.linspace(-.998,.998,1200);f,a=plt.subplots(figsize=(6.4, 4.5));a.plot(z,1/(np.pi*np.sqrt(1-z*z)),color='#225588');a.set(xlabel='$x/A$',ylabel=r'$A\rho(x)$',ylim=(0,3.2),xlim=(-1.05,1.05));a.axvline(-1,color='.6',ls=':',lw=.8);a.axvline(1,color='.6',ls=':',lw=.8);finish(f,'第1章-波函数-fig04.pdf')
    rng=np.random.default_rng(20261122);x=np.cos(rng.uniform(0,2*np.pi,10000));f,a=plt.subplots(figsize=(6.4, 4.5));a.hist(x,bins=100,range=(-1,1),density=True,alpha=.5,color='#92b6cf',label='10,000 sampled times');a.plot(z,1/(np.pi*np.sqrt(1-z*z)),color='#a3442a',label=r'$1/(\pi\sqrt{1-\xi^2})$');edges=np.linspace(-1,1,101);centres=(edges[:-1]+edges[1:])/2;average=np.diff(np.arcsin(edges))/(np.pi*np.diff(edges));a.plot(centres,average,'o',mfc='none',mec='#a3442a',ms=3,label='Exact bin-averaged density');a.set(xlabel=r'$\xi=x/A$',ylabel=r'$f(\xi)$',ylim=(0,5.5));a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False);finish(f,'第1章-波函数-fig05.pdf')
    cdf=lambda z:.5+np.arcsin(np.clip(z,-1,1))/np.pi
    print({'sample_mean':float(x.mean()),'sample_second_moment':float(np.mean(x*x)),'ks_distance':float(kstest(x,cdf).statistic),'seed':20261122})

if __name__ == "__main__":
    main()
