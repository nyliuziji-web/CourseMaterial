"""Generate the named vector figures reproducibly.

Requires Python 3, NumPy, SciPy and Matplotlib. Run from any directory.
All mathematical inputs and deterministic seeds are specified below.
"""


def main():
    from pathlib import Path
    import numpy as np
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
    from matplotlib.patches import Rectangle, Circle, FancyArrowPatch, Arc
    from scipy import stats, optimize

    FIG = Path(__file__).resolve().parent
    FIG.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(20260611)

    def save(name):
        save_publication(plt.gcf(), name)

    # 3.7 PMT schematic
    plt.figure(figsize=(8.0,3.6))
    ax=plt.gca(); ax.set_xlim(-0.9,10.1); ax.set_ylim(-0.2,3.35); ax.axis('off')
    ax.add_patch(Rectangle((0.6,0.7),0.25,1.6,fill=False,linewidth=1.5))
    ax.text(0.725,2.95,'Photocathode',ha='center')
    for i in range(6):
        x0=1.8+i*1.15
        ax.add_patch(Rectangle((x0,0.6+0.15*(i%2)),0.28,1.4,fill=False,linewidth=1.2))
        ax.text(x0-0.15,2.35,fr'$D_{i+1}$')
    ax.add_patch(Rectangle((9.0,0.8),0.35,1.2,fill=False,linewidth=1.5))
    ax.text(9.15,2.95,'Anode',ha='center')
    for i in range(8):
        x1=0.0 if i==0 else 0.85+(i-1)*1.15
        x2=0.7 if i==0 else (1.8+(i-1)*1.15 if i<7 else 9.05)
        y1=1.5; y2=1.4+0.2*((i+1)%2)
        ax.add_patch(FancyArrowPatch((x1+0.15,y1),(x2,y2),arrowstyle='->',mutation_scale=10,linewidth=1.0))
    ax.text(-0.2,1.9,'Photon',ha='center')
    ax.text(5.0,0.02,'Secondary-electron cascade',ha='center',va='top')
    save('第3章-蒙特卡罗方法-fig08.pdf')

    # 4.1 e/pi test
    xgrid=np.linspace(-5,5,800)
    plt.figure(figsize=(6.6,4.6))
    plt.plot(xgrid, stats.norm.pdf(xgrid,0,1), label='Electron: $N(0,1)$')
    plt.plot(xgrid, stats.norm.pdf(xgrid,2,1), label='Pion: $N(2,1)$')
    plt.axvline(1, linestyle='--', linewidth=1.0, label='Selection: $t=1$')
    plt.axvline(-2.5153, linestyle=':', linewidth=1.0, label='95% purity threshold')
    plt.fill_between(xgrid,0,stats.norm.pdf(xgrid,0,1),where=xgrid<1,alpha=0.25)
    plt.fill_between(xgrid,0,stats.norm.pdf(xgrid,2,1),where=xgrid<1,alpha=0.18)
    plt.xlabel('$t$')
    plt.ylabel('Density')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第4章-统计检验-fig01.pdf')

    # 4.3 Poisson tail
    k=np.arange(0,25)
    pmf=stats.poisson.pmf(k,3.9)
    plt.figure(figsize=(6.6,4.6))
    plt.bar(k,pmf,width=0.85)
    plt.bar(k[k>=16],pmf[k>=16],width=0.85)
    plt.axvline(16, linestyle='--', linewidth=1)
    plt.xlabel('$n$')
    plt.ylabel(r'$P(n\mid3.9)$')
    plt.yscale('log')
    plt.ylim(1e-11, .3)
    save('第4章-统计检验-fig02.pdf')

    # 4.4 data and chi2 contributions
    xmin=np.arange(0,10,0.5); xmax=xmin+0.5; centers=(xmin+xmax)/2
    obs=np.array([1,0,3,4,6,3,3,4,5,7,4,5,2,0,1,0,0,1,0,0])
    th1=np.array([0.2,1.2,1.9,3.2,4.0,4.5,4.7,4.8,4.8,4.5,4.1,3.5,3.0,2.4,1.6,0.9,0.5,0.3,0.2,0.1])
    th2=np.array([0.2,0.7,1.1,1.6,1.9,2.2,2.7,3.3,3.6,3.9,4.0,4.0,3.9,3.5,3.2,2.8,2.2,1.5,1.0,0.5])
    plt.figure(figsize=(6.8,4.8))
    plt.stairs(obs, np.append(xmin,xmax[-1]), label='Data')
    plt.plot(centers, th1, marker='o', linewidth=1, label='Model 1')
    plt.plot(centers, th2, marker='s', linewidth=1, label='Model 2')
    plt.xlabel('$x$')
    plt.ylabel('Observed / expected count')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第4章-统计检验-fig03.pdf')
    # 6.11 Perrin schematic
    plt.figure(figsize=(6.2,4.5))
    ax=plt.gca(); ax.set_xlim(0,6); ax.set_ylim(0,5); ax.axis('off')
    ax.add_patch(Rectangle((1.2,0.7),3.5,3.1,fill=False,linewidth=1.4))
    for yy, number in zip([1.0,1.8,2.6,3.4],[18,9,5,3]):
        ax.plot([1.2,4.7],[yy,yy],linestyle=':',linewidth=0.8)
        for xx in np.linspace(1.5,4.4,number):
            ax.add_patch(Circle((xx+rng.normal(0,0.05), yy+rng.normal(0,0.08)),0.04,fill=True))
    ax.add_patch(FancyArrowPatch((5.2,0.8),(5.2,3.7),arrowstyle='<->',mutation_scale=12))
    ax.text(5.35,2.2,'z')
    ax.add_patch(Rectangle((2.2,4.0),1.5,0.4,fill=False,linewidth=1.2))
    ax.text(2.95,4.55,'Microscope focal plane',ha='center')
    ax.text(2.95,0.25,'Particle suspension',ha='center')
    save('第6章-最大似然法-fig02.pdf')

    # Perrin fit
    z_m=np.array([0,6,12,18],dtype=float)*1e-6
    n=np.array([1880,940,530,305],dtype=float)
    r_m=0.52e-6; drho=63.; g=9.80; T=293; R=8.32

    C=4*np.pi*r_m**3*drho*g/(3*T)
    def profile_score(b):
        weights=np.exp(-b*z_m)
        return np.dot(z_m,weights)/weights.sum()-np.dot(z_m,n)/n.sum()
    bhat=optimize.brentq(profile_score,0,1e6,xtol=1e-8)
    nu0hat=n.sum()/np.exp(-bhat*z_m).sum();khat=C/bhat
    zz=np.linspace(0,18e-6,200); fit=nu0hat*np.exp(-C*zz/khat)
    plt.figure(figsize=(6.6,4.6))
    plt.errorbar(z_m,n,yerr=np.sqrt(n),fmt='o',label='Data')
    plt.plot(zz,fit,label='Poisson fit')
    plt.yscale('log')
    plt.xlabel(r'$z$ ($\mu\mathrm{m}$)')
    plt.gca().xaxis.set_major_formatter(lambda x, pos: f'{x*1e6:g}')
    plt.ylabel('Particle count')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第6章-最大似然法-fig03.pdf')

    # 7.1 Galileo fit
    h=np.array([1,.828,.800,.600,.300]); d=np.array([1.5,1.340,1.328,1.172,.800]); sigma=.015
    alpha_sqrt=(d*np.sqrt(h)).sum()/h.sum()
    # power fit
    def chi_power(p):
        a,b=np.exp(p)
        return np.sum(((d-a*h**b)/sigma)**2)
    res=optimize.minimize(chi_power,np.log([1.49,0.5]))
    a_pow,b_pow=np.exp(res.x)
    xx=np.linspace(0,1.05,300)
    plt.figure(figsize=(6.6,4.6))
    plt.errorbar(h,d,yerr=sigma,fmt='o',label='Data')
    plt.plot(xx,alpha_sqrt*np.sqrt(xx),label=r'$\alpha\sqrt{h}$')
    plt.plot(xx,a_pow*xx**b_pow,label=r'$\alpha(h/h_0)^\beta$')
    plt.xlabel(r'$h$ ($\mathrm{m}$)')
    plt.ylabel(r'$d$ ($\mathrm{m}$)')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第7章-最小二乘法-fig02.pdf')

    # 7.2 Ptolemy schematic and fit
    plt.figure(figsize=(5.6,5.2))
    ax=plt.gca(); ax.set_xlim(-1.2,1.2); ax.set_ylim(-1.2,1.4); ax.set_aspect('equal'); ax.axis('off')
    ax.add_patch(Circle((0,0),1,fill=False,linewidth=1.2))
    ax.plot([-1,1],[0,0],linewidth=1.4)
    ax.text(0.55,0.32,'Air',ha='center'); ax.text(-0.55,-0.32,'Water',ha='center')
    # incident and refracted rays
    ang_i=np.deg2rad(55); ang_r=np.deg2rad(37)
    ax.plot([0,0],[-1.05,1.05],'--',linewidth=0.9,color='gray')
    ax.text(0,1.12,'Normal',ha='center',va='bottom')
    ax.add_patch(FancyArrowPatch((-np.sin(ang_i),np.cos(ang_i)),(0,0),arrowstyle='->',mutation_scale=12,linewidth=1.4))
    ax.add_patch(FancyArrowPatch((0,0),(np.sin(ang_r),-np.cos(ang_r)),arrowstyle='->',mutation_scale=12,linewidth=1.4))
    ax.add_patch(Arc((0,0),0.6,0.6,theta1=90,theta2=90+55))
    ax.add_patch(Arc((0,0),0.45,0.45,theta1=270,theta2=270+37))
    ax.text(-0.18,0.50,r'$\theta_i$',ha='center')
    ax.text(0.15,-0.45,r'$\theta_r$',ha='center')
    save('第7章-最小二乘法-fig03.pdf')
    ti=np.array([10,20,30,40,50,60,70,80],float)*np.pi/180; tr=np.array([8,15.5,22.5,29,35,40.5,45.5,50],float)*np.pi/180; sig=np.pi/360
    alpha=(ti*tr).sum()/(ti*ti).sum()
    X=np.vstack([ti,-ti**2]).T
    params=np.linalg.lstsq(X,tr,rcond=None)[0]
    def chi_r(r):
        pred=np.arcsin(np.sin(ti)/r)
        return np.sum(((tr-pred)/sig)**2)
    res=optimize.minimize_scalar(chi_r,bounds=(1.01,2.5),method='bounded')
    rhat=res.x
    xx=np.linspace(0,85*np.pi/180,300)
    plt.figure(figsize=(6.6,4.6))
    plt.errorbar(ti,tr,yerr=sig,fmt='o',label='Data')
    plt.plot(xx,alpha*xx,label='Linear')
    plt.plot(xx,params[0]*xx-params[1]*xx**2,label='Quadratic')
    plt.plot(xx,np.arcsin(np.sin(xx)/rhat),label=fr'Snell: $r={rhat:.3f}$')
    plt.xlabel('Incident angle (rad)')
    plt.ylabel('Refracted angle (rad)')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第7章-最小二乘法-fig04.pdf')

    # 8.1 decay schematic and density
    plt.figure(figsize=(5.8,4.6))
    ax=plt.gca(); ax.set_xlim(-1.3,1.5); ax.set_ylim(-1.1,1.1); ax.axis('off'); ax.set_aspect('equal')
    ax.add_patch(FancyArrowPatch((-1.1,0),(1.2,0),arrowstyle='->',mutation_scale=12,linewidth=1.2))
    ax.text(0.1,-0.97,r'Lab flight axis of $\rho^0$',ha='center')
    ang=np.deg2rad(38)
    ax.add_patch(FancyArrowPatch((0,0),(np.cos(ang),np.sin(ang)),arrowstyle='->',mutation_scale=12,linewidth=1.3))
    ax.add_patch(FancyArrowPatch((0,0),(-np.cos(ang),-np.sin(ang)),arrowstyle='->',mutation_scale=12,linewidth=1.3))
    ax.add_patch(Arc((0,0),0.55,0.55,theta1=0,theta2=38))
    ax.text(0.54,0.11,r'$\theta$',ha='center',va='bottom'); ax.text(0.85,0.72,r'$\pi^+$'); ax.text(-0.95,-0.75,r'$\pi^-$')
    save('第8章-矩方法-fig01.pdf')
    # 9.1 Gaussian confidence belt
    sigma=1; alpha=beta=0.159; th=np.linspace(-3,3,300)
    u=th+stats.norm.ppf(1-alpha)*sigma; v=th+stats.norm.ppf(beta)*sigma
    plt.figure(figsize=(6.6,4.6))
    plt.plot(th,u,label=r'$u_\alpha(\theta)$')
    plt.plot(th,v,label=r'$v_\beta(\theta)$')
    plt.fill_between(th,v,u,alpha=0.20)
    plt.plot(th,th,linestyle='--',linewidth=1,label=r'$\hat\theta=\theta$')
    plt.xlabel(r'$\theta$')
    plt.ylabel(r'$\hat\theta$')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第9章-统计误差置信区间和极限-fig01.pdf')

    # 9.2 exponential confidence belt
    n=5; alpha=beta=0.159; xi=np.linspace(0,3,300)
    qlo=stats.chi2.ppf(beta,2*n); qhi=stats.chi2.ppf(1-alpha,2*n)
    ualpha=xi*qhi/(2*n); vbeta=xi*qlo/(2*n)
    plt.figure(figsize=(6.6,4.6))
    plt.plot(xi,ualpha,label=r'$u_\alpha(\xi)$')
    plt.plot(xi,vbeta,label=r'$v_\beta(\xi)$')
    plt.axhline(1.0,linestyle='--',linewidth=1,label=r'Observed $\hat\xi=1$')
    a=2*n*1/qhi; b=2*n*1/qlo
    plt.axvline(a,linestyle=':',linewidth=1); plt.axvline(b,linestyle=':',linewidth=1)
    plt.xlabel(r'$\xi$')
    plt.ylabel(r'$\hat\xi$')
    plt.legend(loc='lower center', bbox_to_anchor=(0.5, 1.02), ncol=2)
    save('第9章-统计误差置信区间和极限-fig02.pdf')

    # 9.7 detector geometry and transformed interval
    plt.figure(figsize=(6.2,4.5))
    ax=plt.gca(); ax.set_xlim(-0.5,5); ax.set_ylim(-0.3,2.3); ax.axis('off')
    ax.plot([0,4.2],[0,0],linewidth=1.2); ax.plot([4.2,4.2],[0,1.8],linewidth=1.2)
    ax.add_patch(FancyArrowPatch((0,0),(4.2,1.2),arrowstyle='->',mutation_scale=12,linewidth=1.3))
    ax.plot([4.2,4.6],[1.2,1.2],':',linewidth=.8,color='gray')
    ax.plot([4.2,4.6],[0,0],':',linewidth=.8,color='gray')
    ax.add_patch(FancyArrowPatch((4.55,0),(4.55,1.2),arrowstyle='<->',mutation_scale=11,linewidth=1.1))
    ax.add_patch(Arc((0,0),1.0,1.0,theta1=0,theta2=np.degrees(np.arctan(1.2/4.2))))
    ax.text(0.95,0.06,r'$\theta$',ha='center',va='bottom'); ax.text(2.0,-0.2,'$d$'); ax.text(4.68,0.6,'$x$'); ax.text(0,-0.20,'Vertex',ha='right',va='top')
    save('第9章-统计误差置信区间和极限-fig03.pdf')
    # 11.2 First-difference Tikhonov matrix
    M=8
    G=np.zeros((M,M))
    for i in range(M):
        if i==0 or i==M-1: G[i,i]=1
        else: G[i,i]=2
        if i<M-1: G[i,i+1]=G[i+1,i]=-1
    plt.figure(figsize=(5.6,5.0),layout="constrained")
    plt.imshow(G,origin='upper')
    plt.xticks(np.arange(M),np.arange(1,M+1))
    plt.yticks(np.arange(M),np.arange(1,M+1))
    plt.colorbar(label='$G_{ij}$')
    plt.xlabel('$j$'); plt.ylabel('$i$')
    save('第11章-解谱法-fig01.pdf')
    print(f'Wrote figures to {FIG}') 


if __name__ == "__main__":
    main()
