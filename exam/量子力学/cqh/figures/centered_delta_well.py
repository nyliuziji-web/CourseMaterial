"""Exact normalized central point-interaction states in a hard-wall box.

Run: python centered_delta_well.py. Requires NumPy, SciPy, Matplotlib.
u=x/a, gamma=m*alpha*a/hbar^2, E_star=hbar^2/(2*m*a^2).
Output: the adjacent vector PDF and a JSON record of eigenvalues and norms.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.tex').exists())
SPEC=importlib.util.spec_from_file_location('coursematerial_figure_preamble',ROOT/'preamble.py')
STYLE=importlib.util.module_from_spec(SPEC);SPEC.loader.exec_module(STYLE)
import matplotlib.pyplot as plt

def state(u,gamma,repulsive=False):
    if repulsive:
        k=brentq(lambda k:k/np.tan(k)+gamma,np.pi/2+1e-12,np.pi-1e-12)
    elif gamma<1:
        k=brentq(lambda k:k/np.tan(k)-gamma,1e-6,np.pi/2-1e-12)
    elif gamma==1:
        return np.sqrt(1.5)*(1-abs(u)),0.
    else:
        kappa=brentq(lambda k:k/np.tanh(k)-gamma,1e-6,2*gamma)
        return np.sinh(kappa*(1-abs(u)))/np.sqrt(np.sinh(2*kappa)/(2*kappa)-1),-kappa*kappa
    return np.sin(k*(1-abs(u)))/np.sqrt(1-np.sin(2*k)/(2*k)),k*k

def main():
    STYLE.apply_style();u=np.linspace(-1,1,4001)
    fig,axs=plt.subplots(1,3,figsize=(9.0, 5.2));records=[]
    for gamma,linestyle in [(.5,'-'),(1.,'--'),(2.,'-.')]:
        wave,energy=state(u,gamma)
        axs[0].plot(u,wave,ls=linestyle,label=rf'$\gamma a={gamma:g}$')
        records.append({'attractive':True,'gamma_a':gamma,'E_Estar':energy,'norm':float(simpson(wave*wave,x=u))})
    wave,energy=state(u,2.,True)
    axs[1].plot(u,wave,label=r'$\gamma a=2$')
    axs[1].plot(u,abs(np.sin(np.pi*u)),'--',label=r'$\gamma a\to\infty$')
    records.append({'attractive':False,'gamma_a':2.,'E_Estar':energy,'norm':float(simpson(wave*wave,x=u))})
    axs[2].plot(u,np.sin(np.pi*u),color=STYLE.COLORS[2],label=r'$E_1/E_*=\pi^2$')
    for ax,title in zip(axs,['Attractive\nground state','Repulsive\nground state','First excited\nstate']):
        ax.axhline(0,color='.6',lw=.6);ax.set(xlabel=r'$x/a$',title=title,xlim=(-1,1));ax.legend(loc='upper center', bbox_to_anchor=(0.5, -0.31), ncol=1, frameon=False)
    axs[0].set_ylabel(r'$\sqrt{a}\,\psi$')
    for record in records:assert abs(record['norm']-1)<1e-10
    fig.tight_layout()
    out=Path(__file__).resolve().parent
    STYLE.save_figure(fig,out/'量子力学-cqh-22春-期中-fig01.pdf')
    (out/'centered_delta_well_results.json').write_text(json.dumps(records,indent=2)+'\n')
    print(json.dumps(records,indent=2))

if __name__=='__main__':main()
