r"""Monte Carlo calculations with NumPy and SciPy.

Run from any directory: python reproduce_statistics.py
Chapter 3 ROOT programs: root -l -b -q ch03_01.C (and the matching macros).
Seeds and replication counts are specified below. Histograms use the full
sample count for normalization, including observations outside plot limits.
"""


def main():
    from pathlib import Path
    import json
    import numpy as np
    from scipy import stats, optimize
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import sys
    ROOT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
    sys.path.insert(0, str(ROOT))
    from preamble import apply_style, save_figure, COLORS
    BASE = Path(__file__).resolve().parent.parent
    def save_publication(fig, filename, rect=None):
        options = dict(h_pad=.10, w_pad=.10, hspace=.12, wspace=.10)
        if rect is not None:
            options['rect'] = rect
        fig.set_layout_engine('constrained', **options)
        save_figure(fig, BASE / 'figures' / filename)
    apply_style()

    BASE = Path(__file__).resolve().parent.parent
    FIG = BASE / 'figures'
    RESULTS = {}

    def density(ax, x, bins, label=None):
        count, edges = np.histogram(x, bins=bins)
        ax.stairs(count/(len(x)*np.diff(edges)), edges, label=label)

    def save(fig, name, rect=None):
        save_publication(fig, name, rect=rect)

    rng = np.random.default_rng(20261122)
    x = rng.random(10000)
    fig, ax = plt.subplots(figsize=(6.6,4.6))
    ax.hist(x, bins=100, range=(0,1), histtype='step')
    ax.axhline(100, ls='--', color='gray')
    ax.set(xlabel='$x$', ylabel='Count', title='$N=10^4$')
    save(fig, '第3章-蒙特卡罗方法-fig01.pdf')
    RESULTS['ch03_01'] = {'mean': float(x.mean()), 'variance': float(x.var(ddof=1))}

    counts = []
    for rep in range(100):
        sample = np.random.default_rng(20261122+rep).random(100)
        counts.append(np.histogram(sample, bins=np.linspace(0,1,6))[0])
    counts = np.array(counts)
    fig, axes = plt.subplots(1,2,figsize=(8.8,4.8))
    axes[0].hist(counts[:,2], bins=np.arange(4.5,36.5), histtype='step')
    axes[0].set(xlabel='Bin 3 count',ylabel='Replicate count')
    axes[1].scatter(counts[:,0],counts[:,1],s=18,alpha=.6)
    axes[1].set(xlabel='Bin 1 count',ylabel='Bin 2 count')
    save(fig, '第3章-蒙特卡罗方法-fig02.pdf')
    RESULTS['ch03_02'] = {'repetitions': 100, 'mean3': float(counts[:,2].mean()),
     'sd3': float(counts[:,2].std(ddof=1)),
     'cov12': float(np.cov(counts[:,0],counts[:,1])[0,1])}

    rng = np.random.default_rng(20261123)
    xinv = np.sqrt(rng.random(10000)); accepted = []
    while len(accepted) < 10000:
        cand = rng.random(10000); u = rng.random(10000)
        accepted.extend(cand[u < cand].tolist())
    fig, ax = plt.subplots(figsize=(6.6,4.6))
    edges = np.linspace(0,1,51)
    density(ax,xinv,edges,'Inverse CDF'); density(ax,np.array(accepted[:10000]),edges,'Rejection')
    ax.plot(edges,2*edges,label='Density $2x$');ax.legend(loc="lower center",bbox_to_anchor=(.5,1.03),ncol=1);ax.set(xlabel='$x$',ylabel='Density')
    save(fig, '第3章-蒙特卡罗方法-fig03.pdf')

    rng = np.random.default_rng(20261124)
    grid = np.linspace(-4,4,300)
    for n_start, n_stop, rows, number in [(1,13,3,4),(13,21,2,5)]:
        fig, axes = plt.subplots(rows,4,figsize=(8.5,2.6*rows),sharex=True,sharey=True)
        for n, ax in zip(range(n_start,n_stop),axes.flat):
            z=(rng.random((10000,n)).sum(axis=1)-n/2)/np.sqrt(n/12)
            density(ax,z,np.linspace(-4,4,65))
            ax.plot(grid,stats.norm.pdf(grid),'--',lw=1)
            ax.set_title(f'$n={n}$')
            ax.set_xticks([-4, 0, 4])
            ax.set_yticks([0, .2, .4])
        fig.supxlabel('Standardized sum $z$');fig.supylabel('Density')
        save(fig, f'第3章-蒙特卡罗方法-fig{number:02d}.pdf')

    rng = np.random.default_rng(20261125)
    fig,axes=plt.subplots(1,3,figsize=(8.5,5.0))
    for tau,ax in zip([1,.05,5],axes):
        y=rng.exponential(tau,10000)+rng.normal(0,.5,10000)
        density(ax,y,np.linspace(-2,8*tau+2,101))
        ax.set(title=fr'$\tau={tau}\,\mathrm{{s}}$',xlabel=r'$y$ ($\mathrm{s}$)',ylabel=r'Density ($\mathrm{s}^{-1}$)')
    save(fig, '第3章-蒙特卡罗方法-fig06.pdf')

    rng = np.random.default_rng(20261126)
    x=np.tan(np.pi*(rng.random(10000)-.5))
    means=np.tan(np.pi*(rng.random((10000,10))-.5)).mean(axis=1)
    fig,ax=plt.subplots(figsize=(6.6,4.6));edges=np.linspace(-10,10,101)
    density(ax,x,edges,'Single Cauchy variable');density(ax,means,edges,'Mean of 10 Cauchy variables')
    grid=np.linspace(-10,10,400);ax.plot(grid,stats.cauchy.pdf(grid),'--',label='Standard Cauchy density')
    ax.legend(loc="lower center",bbox_to_anchor=(.5,1.03),ncol=1);ax.set(xlabel='$x$',ylabel='Density')
    save(fig, '第3章-蒙特卡罗方法-fig07.pdf')

    def simulate_pmt(rng,nu,M):
        z=np.ones(M,dtype=np.int64)
        for v in nu: z=rng.poisson(v*z)
        return z
    rng=np.random.default_rng(20261127)
    fig,axes=plt.subplots(1,3,figsize=(8.5,5.0))
    for nu,M,ax in zip([[3]*6,[6]+[3]*5,[6]+[3]*11],[1000,1000,10000],axes):
        z=simulate_pmt(rng,nu,M);key=f'{len(nu)}_{nu[0]}'
        RESULTS['pmt_'+key]={'M':M,'mean':float(z.mean()),'variance':float(z.var(ddof=1)),
          'relative_sd':float(z.std(ddof=1)/z.mean())}
        ax.hist(z,bins=50,histtype='step');ax.set(title=fr'$N={len(nu)},\ \nu_1={nu[0]}$',
          xlabel='Output electrons',ylabel='Event count');ax.ticklabel_format(axis='x',style='plain',useOffset=False)
        if ax.get_xlim()[1] >= 1e5:
            ax.xaxis.set_major_formatter(lambda x, pos: f'{x/1e6:g}')
            ax.set_xlabel('Output electrons\n'+r'($10^6$)')
    save(fig,'第3章-蒙特卡罗方法-fig09.pdf')

    obs=np.array([1,0,3,4,6,3,3,4,5,7,4,5,2,0,1,0,0,1,0,0])
    models=[np.array(v) for v in [
     [.2,1.2,1.9,3.2,4,4.5,4.7,4.8,4.8,4.5,4.1,3.5,3,2.4,1.6,.9,.5,.3,.2,.1],
     [.2,.7,1.1,1.6,1.9,2.2,2.7,3.3,3.6,3.9,4,4,3.9,3.5,3.2,2.8,2.2,1.5,1,.5]]]
    rng=np.random.default_rng(20261128);B=1000000
    fig,axes=plt.subplots(1,2,figsize=(8.5,5.3))
    for j,(nu,ax) in enumerate(zip(models,axes),1):
        qobs=float(np.sum((obs-nu)**2/nu));samples=[]
        for _ in range(B//10000):
            n=rng.poisson(nu,size=(10000,20))
            samples.append(np.sum((n-nu)**2/nu,axis=1))
        q=np.concatenate(samples);p=float(np.mean(q>=qobs))
        RESULTS[f'ch04_04_theory{j}']={'q':qobs,'B':B,'p_MC':p,
          'MC_se':float(np.sqrt(p*(1-p)/B)),'p_chi2':float(stats.chi2.sf(qobs,20))}
        density(ax,q,np.linspace(0,100,101),'Monte Carlo')
        xx=np.linspace(0,100,500);ax.plot(xx,stats.chi2.pdf(xx,20),'--',label=r'$\chi^2_{20}$')
        ax.axvline(qobs,color='black',ls=':');ax.set(xlabel=f'Model {j}: Pearson statistic $Q$',ylabel='Density');ax.legend(loc='lower center',bbox_to_anchor=(.5,1.02))
    save(fig,'第4章-统计检验-fig04.pdf')

    m=np.arange(15);nm=np.array([57,203,383,525,532,408,273,139,45,27,10,4,0,1,1])
    N=int(nm.sum());mean=float((m*nm).sum()/N)
    tobs=float(np.sum(nm*(m-mean)**2)/(N-1)/mean)
    rng=np.random.default_rng(20261129);B=100000;samples=[]
    for _ in range(B//1000):
        sample=rng.poisson(mean,size=(1000,N))
        samples.append(sample.var(axis=1,ddof=1)/sample.mean(axis=1))
    ts=np.concatenate(samples);plo=float(np.mean(ts<=tobs));pup=float(np.mean(ts>=tobs))
    RESULTS['ch04_05']={'N':N,'B':B,'mean':mean,'t':tobs,'p_lower_MC':plo,
     'p_upper_MC':pup,'p_two_MC':min(1.,2*min(plo,pup)),
     'MC_se_lower':float(np.sqrt(plo*(1-plo)/B))}
    fig,axes=plt.subplots(1,2,figsize=(8.5,5.5))
    ax=axes[0]
    density(ax,ts,np.linspace(.85,1.15,81),'Monte Carlo')
    xx=np.linspace(.85,1.15,500);ax.plot(xx,(N-1)*stats.chi2.pdf((N-1)*xx,N-1),'--',label='Scaled chi-square')
    ax.axvline(tobs,color='black',ls=':',label='Observed')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.02));ax.set(xlabel=r'Dispersion $t=s^2/\bar m$',ylabel='Density')
    ax=axes[1];scaled=(N-1)*ts;dd=np.linspace(.85*(N-1),1.15*(N-1),500)
    density(ax,scaled,np.linspace(.85*(N-1),1.15*(N-1),81),'Monte Carlo')
    ax.plot(dd,stats.norm.pdf(dd,loc=N-1,scale=np.sqrt(2*(N-1))),'--',label='Gaussian')
    ax.axvline((N-1)*tobs,color='black',ls=':',label='Observed')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.02));ax.set(xlabel='$D=(N-1)t$',ylabel='Density')
    save(fig,'第4章-统计检验-fig05.pdf')

    rng=np.random.default_rng(20261130)
    fig,axes=plt.subplots(1,3,figsize=(8.5,5.5))
    for n,ax in zip([5,10,100],axes):
        times=rng.exponential(1,size=(1000,n));tauhat=times.mean(axis=1);ratehat=1/tauhat
        RESULTS[f'ch06_07_n{n}']={'M':1000,'tau_mean':float(tauhat.mean()),
          'rate_mean':float(ratehat.mean()),'bias_MC':float(ratehat.mean()-1),
          'bias_exact':1/(n-1)}
        density(ax,tauhat,np.linspace(0,3,61),r'$\widehat\tau/\tau$');density(ax,ratehat,np.linspace(0,3,61),r'$\widehat\lambda/\lambda$')
        ax.set(title=f'$n={n}$',xlabel='Estimate /\ntrue value',ylabel='Density')
    handles,labels=axes[0].get_legend_handles_labels()
    fig.legend(handles,labels,loc='upper center',ncol=2,frameon=False)
    save(fig,'第6章-最大似然法-fig01.pdf',rect=(0,0,1,.86))

    z=np.array([0,6,12,18.])*1.e-6;counts=np.array([1880,940,530,305.]);S=counts.sum()
    def score(b):
        w=np.exp(-b*z)
        return (z*w).sum()/w.sum()-(z*counts).sum()/S
    b=optimize.brentq(score,0,1.e6);nu0=S/np.exp(-b*z).sum();nu=nu0*np.exp(-b*z)
    k=4*np.pi*(.52e-6)**3*63*9.80/(3*293*b)
    D=2*np.sum(counts*np.log(counts/nu)+nu-counts)
    RESULTS['ch06_11']={'b_per_m':b,'nu0':nu0,'k_J_per_K':k,
     'NA_per_mol':8.32/k,'deviance':D,'p_chi2_df2':float(stats.chi2.sf(D,2))}
    # Empirical six-stage blocks: retain every stored output, including zero and tails.
    rng_blocks=np.random.default_rng(20261201)
    front=simulate_pmt(rng_blocks,[6]+[3]*5,100000)
    back=simulate_pmt(rng_blocks,[3]*6,100000)
    parents=rng_blocks.choice(front,size=10000)
    joined=np.array([rng_blocks.choice(back,size=int(k)).sum() for k in parents])
    RESULTS['pmt_empirical_blocks']={
        'library_size':len(front),'M':len(joined),
        'front_mean':float(front.mean()),'back_mean':float(back.mean()),
        'mean':float(joined.mean()),'variance':float(joined.var(ddof=1)),
        'relative_sd':float(joined.std(ddof=1)/joined.mean())}
    fig,axes=plt.subplots(1,3,figsize=(8.5,5.0))
    for values,ax,title,xmax in zip([front,back,joined],axes,
        ['First six stages','Last six stages','12-stage composition'],[5000,5000,5.e6]):
        ax.hist(values,bins=50,range=(0,xmax),histtype='step')
        ax.set(title=title,xlabel='Output electrons',ylabel='Event count')
        ax.ticklabel_format(axis='x',style='plain',useOffset=False)
        if ax.get_xlim()[1] >= 1e5:
            ax.xaxis.set_major_formatter(lambda x, pos: f'{x/1e6:g}')
            ax.set_xlabel('Output electrons\n'+r'($10^6$)')
    save(fig,'第3章-蒙特卡罗方法-fig10.pdf')

    (BASE/'programs'/'reproduction_results.json').write_text(json.dumps(RESULTS,indent=2))
    print(json.dumps(RESULTS,indent=2))


if __name__ == "__main__":
    main()
