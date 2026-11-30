"""Exact Fermi contours of E/t=-2(cos(kx*a)+cos(ky*a)).
Run: python 第6次作业-fig02.py. Requires NumPy and Matplotlib.
Outputs a vector PDF and matching standalone TikZ source beside this script.
The axes use dimensionless k_i*a/pi; each curve is evaluated analytically.
"""
from pathlib import Path
import importlib.util
import numpy as np
HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p/'preamble.tex').is_file())
spec = importlib.util.spec_from_file_location('course_preamble', ROOT/'preamble.py')
style = importlib.util.module_from_spec(spec); spec.loader.exec_module(style)
style.apply_style()
import matplotlib.pyplot as plt

def curves(energy, samples=401):
    if energy == -2:
        x = np.linspace(-np.pi/2, np.pi/2, samples)
        y = np.arccos(np.clip(1-np.cos(x),-1,1))
        return [(np.r_[x,x[::-1]]/np.pi,np.r_[y,-y[::-1]]/np.pi)]
    if energy == 0:
        return [(np.array([1,0,-1,0,1]),np.array([0,1,0,-1,0]))]
    x = np.linspace(np.pi/2,np.pi,samples)
    y = np.arccos(np.clip(-1-np.cos(x),-1,1))
    return [(sx*x/np.pi,sy*y/np.pi) for sx in (-1,1) for sy in (-1,1)]

def main():
    fig, axs=plt.subplots(1,3,figsize=(8.15,4.5),layout='constrained')
    tex=[r'\documentclass[border=4pt]{standalone}',r'\def\CourseFigureStandalone{1}',r'\input{../../../../preamble.tex}',r'\begin{document}',r'\begin{tikzpicture}[x=1cm,y=1cm,line cap=round,line join=round]']
    worst=0.0
    for j,(ax,e) in enumerate(zip(axs,[-2,0,2])):
        tex += [r'\begin{scope}[shift={(%.3f,0)}]'%(5.0*j),r'\node at (0,2.65) {$E_{\mathrm{F}}/t=%s$};'%e,r'\draw[CourseGray] (-1.75,-1.75) rectangle (1.75,1.75);']
        for x,y in curves(e):
            residual=np.max(np.abs(-2*(np.cos(np.pi*x)+np.cos(np.pi*y))-e))
            worst=max(worst,float(residual))
            assert residual<1e-12
            ax.plot(x,y,color=style.COLORS[0])
            coords=' '.join('(%.8f,%.8f)'%(1.75*u,1.75*v) for u,v in zip(x,y))
            tex.append(r'\draw[CourseBlue,thick] plot coordinates {'+coords+'};')
        ax.plot([-1,1,1,-1,-1],[-1,-1,1,1,-1],color='0.35',lw=.7)
        ax.plot([-1,1],[0,0],color='0.75',ls=':',lw=.6);ax.plot([0,0],[-1,1],color='0.75',ls=':',lw=.6)
        for name,xy,offset in [(r'$\Gamma$',(0,0),(-12,-16)),('$X$',(1,0),(9,-5)),('$Y$',(0,1),(-5,10)),('$M$',(1,1),(0,10))]:
            ax.plot(*xy,'o',ms=2.5,color='black');ax.annotate(name,xy,xytext=offset,textcoords='offset points',ha='center' if name=='$M$' else 'left')
        for name,x,y,anchor in [(r'\Gamma',0,0,'north east'),('X',1.75,0,'west'),('Y',0,1.75,'south'),('M',1.75,1.75,'south')]:
            tex.append(r'\fill (%.4f,%.4f) circle(1.3pt) node[anchor=%s,font=\FigureFont] {$%s$};'%(x,y,anchor,name))
        tex.append(r'\node at (0,-2.25) {$k_xa/\pi$};\node[rotate=90] at (-2.3,0) {$k_ya/\pi$};\end{scope}')
        ax.set(xlim=(-1.12,1.22),ylim=(-1.12,1.30),xticks=[-1,0,1],yticks=[-1,0,1],xlabel=r'$k_xa/\pi$',ylabel=r'$k_ya/\pi$',aspect='equal')
        ax.set_title(rf'$E_{{\mathrm{{F}}}}/t={e}$',pad=20)
    style.save_figure(fig,HERE/'第6次作业-fig02.pdf')
    tex += [r'\end{tikzpicture}',r'\end{document}']
    (HERE/'第6次作业-fig02.tex').write_text('\n'.join(tex)+'\n')
    print('Maximum contour energy residual:',worst)

if __name__=='__main__':main()
