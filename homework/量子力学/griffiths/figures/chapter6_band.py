"""Cosine-potential band from Hermitian covariant second differences."""
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
PROJECT = next(p for p in Path(__file__).resolve().parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(PROJECT))
from preamble import apply_style, save_figure, style_3d
apply_style()
OUT=Path(__file__).resolve().parent

def lowest(qbar,n):
    # qbar=qa/pi; energy in E_R=pi^2*hbar^2/(2*m*a^2).
    j=np.arange(n);t=n*n/np.pi**2
    h=np.diag(2*t+np.cos(2*np.pi*j/n)).astype(complex)
    for k in range(n):
        h[k,(k+1)%n]=-t*np.exp(1j*np.pi*qbar/n)
        h[(k+1)%n,k]=-t*np.exp(-1j*np.pi*qbar/n)
    return eigh(h,subset_by_index=[0,0],check_finite=False)[0][0]
if __name__=='__main__':
    q=np.linspace(-1,1,161);es=np.array([lowest(z,128) for z in q])
    fig,ax=plt.subplots(figsize=(6.4, 4.5),layout='constrained')
    ax.plot(q,es,color='#245b80',lw=1.8)
    ax.set(xlabel=r'$qa/\pi$',ylabel=r'$E_1(q)/E_R$',xlim=(-1,1))
    ax.set_xticks([-1,-.5,0,.5,1]);ax.grid(alpha=.2)
    save_figure(fig, OUT/'第6章-对称性和守恒律-fig01.pdf', close=False);plt.close(fig)
    for q0 in [0,.5,1]:print(q0,lowest(q0,128),lowest(q0,256))
