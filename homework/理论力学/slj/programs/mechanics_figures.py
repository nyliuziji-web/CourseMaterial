"""Geometric mechanics figures; Python 3.10+, NumPy, Matplotlib.

Run: python homework/理论力学/slj/programs/mechanics_figures.py
The model schematics use explicit projections and circle-contact geometry.
Outputs: three same-stem vector PDFs in ../figures; geometry checks on stdout.
"""
from pathlib import Path
import json
import sys
import numpy as np
from matplotlib.colors import to_rgba
from matplotlib.patches import Circle, Arc

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / 'preamble.py').is_file())
sys.path.insert(0, str(ROOT))
from preamble import apply_style, save_figure, COLORS
import matplotlib.pyplot as plt

OUT = HERE.parent / 'figures'
BLUE, ORANGE = COLORS[:2]

def canvas(width, height):
    fig, ax = plt.subplots(figsize=(width, height))
    ax.set_aspect('equal')
    ax.axis('off')
    return fig, ax


def sphere_ring():
    # Orthographic projection: screen (x, z*cos(beta)-y*sin(beta)).
    # The camera is tilted beta above the horizontal y direction.
    beta, theta = np.deg2rad([20., 55.])
    phi = np.linspace(0, 2*np.pi, 801)
    radius, height = np.sin(theta), np.cos(theta)
    X = radius*np.cos(phi)
    Y = height*np.cos(beta)-radius*np.sin(phi)*np.sin(beta)
    fig, ax = canvas(4.8, 4.8)
    ax.add_patch(Circle((0, 0), 1, facecolor=to_rgba(BLUE, .06), edgecolor=COLORS[5], lw=1.0))
    # z-axis, obscured lower segment, and the actual projected latitude.
    ax.plot([0, 0], [-.92, 0], '--', color=COLORS[5], lw=.8)
    ax.annotate('', xy=(0, 1.24), xytext=(0, 0), arrowprops=dict(arrowstyle='->', lw=.9, color=COLORS[5]))
    ax.text(.055, 1.22, r'$z$', va='center')
    far = np.sin(phi) <= 0
    near = ~far
    ax.plot(np.where(far, X, np.nan), np.where(far, Y, np.nan), '--', color=BLUE, lw=1.7)
    ax.plot(np.where(near, X, np.nan), np.where(near, Y, np.nan), '-', color=BLUE, lw=1.9)
    end = np.array([radius, height*np.cos(beta)])
    ax.plot([0, end[0]], [0, end[1]], color=COLORS[5], lw=.9)
    ax.plot([0, end[0]], [end[1], end[1]], ':', color=COLORS[5], lw=.8)
    ax.text(.61, .20, r'$R$', ha='center', va='center')
    th = np.linspace(0, theta, 100)
    ax.plot(.27*np.sin(th), .27*np.cos(th)*np.cos(beta), color=COLORS[5], lw=.9)
    ax.text(.24, .36, r'$\theta$', ha='center', va='center')
    ax.scatter([0], [0], c=COLORS[5], s=9, zorder=5)
    ax.text(-.08, -.075, r'$O$', ha='right', va='top')
    ax.annotate('Elastic ring', xy=(-.64, .72), xytext=(-1.02, 1.20),
                ha='center', va='bottom', arrowprops=dict(arrowstyle='-', color=COLORS[5], lw=.8))
    ax.set_xlim(-1.5, 1.22); ax.set_ylim(-1.10, 1.34)
    save_figure(fig, OUT / '第1次作业-fig01.pdf')
    # All pre-projection ring points lie on the unit sphere.
    residual = float(np.max(np.abs((radius*np.cos(phi))**2+(radius*np.sin(phi))**2+height**2-1)))
    assert residual < 1e-14
    return {'sphere_surface_residual': residual, 'theta_degrees': 55., 'camera_elevation_degrees': 20.}


def cylinders():
    R, r = 3., 1.
    theta1, theta2 = np.deg2rad([20., 40.])
    a = R-r
    c1 = a*np.array([-np.sin(theta1), -np.cos(theta1)])
    c2 = a*np.array([ np.sin(theta2), -np.cos(theta2)])
    errors = [abs(np.linalg.norm(c1)+r-R), abs(np.linalg.norm(c2)+r-R),
              abs(np.linalg.norm(c2-c1)-2*r)]
    assert max(errors) < 1e-14
    fig, ax = canvas(7.5, 5.05)
    ax.add_patch(Arc((0,0),2*R,2*R,theta1=180,theta2=360,lw=1.3,color=COLORS[5]))
    for j, centre in enumerate((c1,c2), 1):
        ax.add_patch(Circle(centre,r,facecolor=to_rgba(BLUE, .06),edgecolor=BLUE,lw=1.3))
        ax.text(centre[0]-.10,centre[1]-(.37 if j==2 else .08),rf'$M_{j}$',ha='center',va='center')
    ax.scatter([0],[0],s=9,c=COLORS[5])
    ax.text(-.13,.13,r'$O$',ha='center',va='center')
    ax.plot([0,2.35],[0,0],'--',lw=.8,c=COLORS[5])
    ax.plot([0,c2[0]],[0,c2[1]],'--',lw=.8,c=COLORS[5])
    ax.add_patch(Arc((0,0),1.05,1.05,theta1=-50,theta2=0,lw=.8,color=COLORS[5]))
    ax.text(.73,-.30,r'$\phi$',ha='center',va='center')
    ax.annotate('',xy=(-2.30,-1.927),xytext=(0,0),arrowprops=dict(arrowstyle='<->',lw=.8,color=COLORS[5]))
    ax.text(-1.44,-.67,r'$R$',ha='center',va='center')
    ax.annotate('',xy=(c2[0]+r,c2[1]),xytext=c2,arrowprops=dict(arrowstyle='<->',lw=.8,color=COLORS[5]))
    ax.text(c2[0]+.54,c2[1]+.17,r'$r$',ha='center',va='bottom')
    ax.set_xlim(-3.3,3.3); ax.set_ylim(-3.22,.45)
    save_figure(fig,OUT/'第1次作业-fig02.pdf')
    # Positive weights can sustain this exact illustrated contact configuration.
    ratio = np.sin(theta2)/np.sin(theta1)
    return {'max_contact_residual': max(errors), 'R_over_r':3., 'M1_over_M2':float(ratio)}


def spring(ax,x1,x2,y=0,turns=7):
    lead=.12*(x2-x1)
    x=np.linspace(x1+lead,x2-lead,4*turns+1)
    zig=.13*np.sin(np.arange(len(x))*np.pi/2)
    ax.plot(np.r_[x1,x1+lead,x,x2-lead,x2],np.r_[y,y,y+zig,y,y],c=BLUE,lw=1.3)


def two_springs():
    # Current mass position is x=3.0; natural lengths l1=2.4, l2=2.6.
    a, l1, mass_x = 5.,2.4,3.
    fig, ax=canvas(9.3,4.1)
    for wall in (0.,a):
        ax.plot([wall,wall],[-.39,.39],color=COLORS[5],lw=1.2)
        side=-1 if wall==0 else 1
        for y in np.linspace(-.32,.32,5):ax.plot([wall,wall+.16*side],[y,y+.12],c=COLORS[5],lw=.8)
    spring(ax,0,mass_x-.12);spring(ax,mass_x+.12,a)
    ax.scatter([mass_x],[0],s=65,c=ORANGE,zorder=5)
    ax.text(mass_x,.27,r'$m$',ha='center',va='bottom')
    ax.text(1.3,.28,r'$k_1$',ha='center',va='bottom')
    ax.text(4.,.28,r'$k_2$',ha='center',va='bottom')
    ax.plot([l1,l1],[-.60,.12],ls=':',c=COLORS[5],lw=.8)
    ax.text(l1,-.84,r'$x=l_1$',ha='center',va='center')
    ax.annotate('',xy=(mass_x,-.45),xytext=(0,-.45),arrowprops=dict(arrowstyle='<->',lw=.8,color=COLORS[5]))
    ax.text(1.1,-.54,r'$x$',ha='center',va='top')
    ax.annotate('',xy=(a,.77),xytext=(0,.77),arrowprops=dict(arrowstyle='<->',lw=.8,color=COLORS[5]))
    ax.text(a/2,.86,r'$a=l_1+l_2$',ha='center',va='bottom')
    ax.set_xlim(-.28,a+.28);ax.set_ylim(-1.16,1.2)
    save_figure(fig,OUT/'第3次作业-fig01.pdf')
    assert 0<l1<mass_x<a
    return {'left_extension':mass_x-l1,'right_extension':l1-mass_x,
            'opposite_extensions_sum':0.}


def main():
    apply_style()
    OUT.mkdir(parents=True,exist_ok=True)
    print(json.dumps({'sphere_ring':sphere_ring(),'cylinders':cylinders(),
                      'two_springs':two_springs()},indent=2,ensure_ascii=False))

if __name__ == '__main__': main()
