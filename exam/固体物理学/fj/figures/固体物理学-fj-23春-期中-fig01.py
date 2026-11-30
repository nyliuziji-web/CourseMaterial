"""Particle-hole continuum for a doped, massless two-dimensional Dirac cone.
Run directly with Python; requires NumPy and Matplotlib. Axes are q/kF and
omega/(v*kF). Boundaries follow energy conservation and Pauli exclusion.
"""
from pathlib import Path
import importlib.util
import numpy as np
HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'preamble.tex').is_file())
spec=importlib.util.spec_from_file_location('course_preamble',ROOT/'preamble.py')
style=importlib.util.module_from_spec(spec);spec.loader.exec_module(style);style.apply_style()
import matplotlib.pyplot as plt

def main():
    q=np.linspace(0,3.6,721)
    intra=np.maximum(0,q-2); inter=np.maximum(q,2-q)
    assert np.all(intra<=q) and np.all(inter>=q)
    fig,ax=plt.subplots(figsize=(6.8,5.0),layout='constrained')
    ax.fill_between(q,intra,q,color=style.COLORS[0],alpha=.22,label='Intraband')
    ax.fill_between(q,inter,4.2,color=style.COLORS[1],alpha=.22,label='Interband')
    ax.plot(q,q,color='black',lw=1)
    ax.plot(q,intra,color=style.COLORS[0]);ax.plot(q,inter,color=style.COLORS[1])
    ax.set(xlim=(0,3.6),ylim=(0,4.2),xticks=[0,1,2,3],yticks=[0,1,2,3,4],xlabel=r'$q/k_{\mathrm{F}}$',ylabel=r'$\omega/(vk_{\mathrm{F}})$')
    ax.legend(loc='lower center',bbox_to_anchor=(.5,1.04),ncol=2)
    style.save_figure(fig,HERE/'固体物理学-fj-23春-期中-fig01.pdf')
    print('Continuum boundaries: 721 points; all inequalities satisfied.')
if __name__=='__main__':main()
