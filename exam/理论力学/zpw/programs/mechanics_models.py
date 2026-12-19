"""Reproduce the ZPW mock-exam relative-orbit and cycloid figures.

Run: python programs/mechanics_models.py
Dependencies: Python 3, numpy, scipy, matplotlib; project-root preamble.py.
The plotted variables are explicitly dimensionless.  The CW trajectory uses
x(0)/A=1, y(0)/A=0, vx(0)/(Omega*A)=0, vy(0)/(Omega*A)=-2.
The stationary-time cycloid has X/Y=1 and is obtained by a bracketed root solve.
Outputs: two vector PDFs and their CSV data beside this course directory.
"""
from pathlib import Path
import json
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad
ROOT = next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS, outside_legend
import matplotlib.pyplot as plt

TEACHER = Path(__file__).resolve().parents[1]


def build():
    apply_style()
    figures = TEACHER/'figures'
    data = TEACHER/'data'
    figures.mkdir(exist_ok=True)
    data.mkdir(exist_ok=True)
    phase = np.linspace(0.0, 2*np.pi, 1001)
    x = np.cos(phase)
    y = -2*np.sin(phase)
    # Independent differential residuals of the dimensionless CW equations.
    vx, vy = -np.sin(phase), -2*np.cos(phase)
    ax, ay = -np.cos(phase), 2*np.sin(phase)
    cw_residual = max(np.max(np.abs(ax-2*vy-3*x)), np.max(np.abs(ay+2*vx)))
    assert cw_residual < 2e-14
    assert np.max(np.abs(x*x+y*y/4-1)) < 2e-14
    name = '理论力学-zpw-模拟题3-期中-fig01'
    np.savetxt(data/(name+'.csv'), np.column_stack([phase,x,y]), delimiter=',',
               header='Omega_t,x_over_A,y_over_A', comments='')
    fig, axp = plt.subplots(figsize=(3.0,3.8),layout="constrained")
    axp.plot(x,y,color=COLORS[0])
    phi=.50
    axp.annotate('',xy=(np.cos(phi+.13),-2*np.sin(phi+.13)),
                 xytext=(np.cos(phi-.13),-2*np.sin(phi-.13)),
                 arrowprops={'arrowstyle':'->','color':COLORS[0],'lw':1.6})
    axp.scatter([1],[0],s=15,color=COLORS[5],zorder=3)
    axp.annotate('Initial state',xy=(1,0),xytext=(0.35,.75),ha='right',arrowprops={'arrowstyle':'-','color':COLORS[5],'lw':.8})
    axp.set(xlabel=r'$x/A$',ylabel=r'$y/A$',xlim=(-1.2,1.2),ylim=(-2.2,2.2))
    axp.set_aspect('equal',adjustable='box')
    axp.set_xticks([-1,0,1]);axp.set_yticks([-2,-1,0,1,2])
    save_figure(fig,figures/(name+'.pdf'))
    plt.close(fig)

    def ratio(theta):
        return (theta-np.sin(theta))/(1-np.cos(theta))
    theta_f = brentq(lambda theta:ratio(theta)-1, .10, np.pi, xtol=5e-15)
    radius = 1/(1-np.cos(theta_f))
    theta = np.linspace(0,theta_f,1001)
    x = radius*(theta-np.sin(theta))
    y = radius*(1-np.cos(theta))
    T = np.sqrt(radius)*theta_f
    # Direct parametric arc-speed integral; limiting value at the cusp is finite.
    def dt(theta):
        if abs(theta)<1e-7:return np.sqrt(radius)
        dx=radius*(1-np.cos(theta));dy=radius*np.sin(theta)
        speed=np.sqrt(2*radius*(1-np.cos(theta)))
        return np.hypot(dx,dy)/speed
    Tint,error = quad(dt,0,theta_f,epsabs=2e-12,epsrel=2e-12)
    assert abs(ratio(theta_f)-1)<2e-13
    assert abs(Tint-T)<2e-11
    assert max(abs(x[-1]-1),abs(y[-1]-1))<2e-13
    name = '理论力学-zpw-模拟题4-期中-fig01'
    np.savetxt(data/(name+'.csv'),np.column_stack([theta,x,y,np.sqrt(radius)*theta]),
               delimiter=',',header='theta,x_over_Y,y_over_Y,time_over_sqrt_Y_over_g',comments='')
    fig,axp=plt.subplots(figsize=(3.6,3.4),layout="constrained")
    axp.plot(x,y,label='Stationary-time arc',color=COLORS[0])
    axp.plot([0,1],[0,1],'--',label='Straight guide',color=COLORS[1])
    axp.scatter([0,1],[0,1],color=COLORS[5],s=13,zorder=3)
    axp.set(xlabel=r'$x/Y$',ylabel=r'$y/Y$',xlim=(-.035,1.035),ylim=(1.035,-.035))
    axp.set_aspect('equal',adjustable='box')
    outside_legend(axp, columns=1, side='top')
    save_figure(fig,figures/(name+'.pdf'))
    plt.close(fig)
    return {'cw_differential_residual':float(cw_residual),
            'cycloid_theta_f':theta_f,'cycloid_a_over_Y':radius,
            'cycloid_time_over_sqrt_Y_over_g':T,'direct_integral':Tint,
            'quadrature_estimate':error,'time_ratio_to_straight':T/2}

if __name__ == '__main__':
    print(json.dumps(build(),ensure_ascii=False,indent=2))
