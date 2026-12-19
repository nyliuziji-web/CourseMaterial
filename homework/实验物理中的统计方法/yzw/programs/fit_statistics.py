"""Numerical fits and confidence limits used in Chapters 7 and 9.
Run with Python, NumPy, SciPy and Matplotlib installed.
"""


def main():
    from pathlib import Path
    import json
    import numpy as np
    from scipy import optimize, stats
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
    from matplotlib.patches import Arc, Circle

    BASE=Path(__file__).resolve().parent.parent
    out={}
    h=np.array([1,.828,.800,.600,.300]);d=np.array([1.5,1.340,1.328,1.172,.800])
    for key,X in [('linear',h[:,None]),('quadratic',np.column_stack([h,h*h])),
                  ('sqrt',np.sqrt(h)[:,None])]:
        a=np.linalg.lstsq(X,d,rcond=None)[0];q=np.sum(((d-X@a)/.015)**2)
        out['galileo_'+key]={'parameters':a.tolist(),'chi2':q,'p':stats.chi2.sf(q,len(h)-X.shape[1])}
    def power_res(v): return (d-np.exp(v[0])*h**np.exp(v[1]))/.015
    res=optimize.least_squares(power_res,[np.log(1.5),np.log(.51)],xtol=1e-13,ftol=1e-13,gtol=1e-13)
    q=np.sum(res.fun**2)
    out['galileo_power']={'alpha':np.exp(res.x[0]),'beta':np.exp(res.x[1]),'chi2':q,'p':stats.chi2.sf(q,3)}

    x=np.arange(10,81,10.)*np.pi/180;y=np.array([8,15.5,22.5,29,35,40.5,45.5,50.])*np.pi/180
    for key,X in [('linear',x[:,None]),('quadratic',np.column_stack([x,-x*x]))]:
        a=np.linalg.lstsq(X,y,rcond=None)[0];q=np.sum(((y-X@a)/(np.pi/360))**2)
        out['ptolemy_'+key]={'parameters':a.tolist(),'chi2':q,'p':stats.chi2.sf(q,len(x)-X.shape[1])}
    def snell_q(r):return np.sum(((y-np.arcsin(np.sin(x)/r))/(np.pi/360))**2)
    res=optimize.minimize_scalar(snell_q,bounds=(1.001,2),method='bounded',options={'xatol':1e-13})
    out['ptolemy_snell']={'r':res.x,'chi2':res.fun,'p':stats.chi2.sf(res.fun,7)}

    z=np.array([0,6,12,18.])*1e-6;n=np.array([1880,940,530,305.])
    for method in ['Pearson','Neyman']:
        def profile(b):
            w=np.exp(-b*z)
            a=np.sqrt(np.sum(n*n/w)/w.sum()) if method=='Pearson' else w.sum()/np.sum(w*w/n)
            nu=a*w;denom=nu if method=='Pearson' else n
            return np.sum((n-nu)**2/denom),a
        res=optimize.minimize_scalar(lambda b:profile(b)[0],bounds=(5.e4,2.e5),method='bounded',options={'xatol':1e-13})
        q,a=profile(res.x);k=4*np.pi*(.52e-6)**3*63*9.80/(3*293*res.x)
        out['perrin_'+method]={'nu0':a,'b_per_m':res.x,'k_J_per_K':k,'NA':8.32/k,'chi2':q,'p':stats.chi2.sf(q,2)}

    tail=(1-.683)/2
    out['exp_interval']={'q_lower':stats.chi2.ppf(.159,10),'q_upper':stats.chi2.ppf(.841,10),
     'lo':10/stats.chi2.ppf(.841,10),'hi':10/stats.chi2.ppf(.159,10)}
    for N,n in [(212,64),(10,2)]:
        lo=stats.beta.ppf(tail,n,N-n+1);hi=stats.beta.ppf(1-tail,n+1,N-n)
        out[f'binom_{N}_{n}']={'lo':lo,'hi':hi,'ratio_lo':lo/(1-lo),'ratio_hi':hi/(1-hi)}
    for n in [2,10]:
        out[f'poisson_{n}']={'lo':.5*stats.chi2.ppf(tail,2*n),'hi':.5*stats.chi2.ppf(1-tail,2*(n+1))}
    N=1002;n=2
    qlo=stats.beta.ppf(tail,n,N-n+1);qhi=stats.beta.ppf(1-tail,n+1,N-n)
    out['independent_poisson_ratio']={'second_count':1000,'p_hat':.2,
     'standard_error':.2*np.sqrt(.5+.001),'lo':100*qlo/(1-qlo),'hi':min(1.,100*qhi/(1-qhi))}
    def folded_cdf(y,mu):return stats.norm.cdf((y-mu)/.001)-stats.norm.cdf((-y-mu)/.001)
    for confidence in [.683,.95]:
        a=(1-confidence)/2;y=.002
        mu_lo=0. if folded_cdf(y,0)<=1-a else optimize.brentq(lambda mu:folded_cdf(y,mu)-(1-a),0,.01)
        mu_hi=optimize.brentq(lambda mu:folded_cdf(y,mu)-a,0,.01)
        zc=stats.norm.ppf(1-a);xmin=y-.001*zc;xmax=y+.001*zc
        out[f'cos_{confidence}']={'folded_mu_lo':mu_lo,'folded_mu_hi':mu_hi,
          'folded_c_lo':1/np.hypot(1,mu_hi),'folded_c_hi':1/np.hypot(1,mu_lo),
          'image_lo':1/np.hypot(1,max(abs(xmin),abs(xmax))),
          'image_hi':1. if xmin<=0<=xmax else 1/np.hypot(1,min(abs(xmin),abs(xmax)))}

    fig,ax=plt.subplots(figsize=(7.6,3.4));ax.set_xlim(-.7,9.2);ax.set_ylim(-.55,4.75);ax.axis('off')
    ax.plot([.7,3.4,4.3],[4.5,2.7,2.7],lw=2,color=COLORS[5])
    ax.plot([3.4,8.2],[0,0],lw=1,color=COLORS[5])
    release_y=4.5-(1.2-.7)*(4.5-2.7)/(3.4-.7)
    ax.plot(1.2,release_y,'o',color=COLORS[0],markersize=5)
    t=np.linspace(0,1,100);ax.plot(4.3+3*t,2.7*(1-t*t),'--',color=COLORS[0])
    ax.plot([.2,1.15],[release_y,release_y],':',color=COLORS[5]);ax.plot([.2,3.4],[2.7,2.7],':',color=COLORS[5])
    ax.annotate('',(.3,release_y),(.3,2.7),arrowprops={'arrowstyle':'<->'})
    ax.text(-.05,3.6,'$h$',ha='right',va='center')
    ax.annotate('',(3.65,2.7),(3.65,0),arrowprops={'arrowstyle':'<->'})
    ax.text(3.9,1.4,'$H$',va='center')
    ax.plot([4.3,4.3],[0,2.7],':',color=COLORS[5])
    ax.annotate('',(7.3,-.2),(4.3,-.2),arrowprops={'arrowstyle':'<->'})
    ax.text(5.8,-.48,'$d$',ha='center',va='top')
    ax.text(4.4,2.9,'Horizontal exit')
    save_publication(fig,'第7次作业-fig01.pdf')
    (BASE/'programs'/'fit_results.json').write_text(json.dumps(out,indent=2))
    print(json.dumps(out,indent=2))


if __name__ == "__main__":
    main()
