#!/usr/bin/env python3
"""Rebuild the group-theory vector figures, including exact diamond/cBN cells.

Run: python homework/群论I/zy/figures/render_group_figures.py
Dependencies: Python >= 3.10, NumPy, XeLaTeX with TikZ and standalone.
The two crystal-cell figures use exact fractional coordinates: an fcc set plus
(1/4,1/4,1/4). Bonds connect nearest neighbours at sqrt(3)*a/4. All drawing
coordinates are obtained by a documented orthographic projection, with a
fixed view chosen to separate the projected atomic centres.
"""
from __future__ import annotations
from pathlib import Path
from itertools import product, combinations
import argparse
import math
import shutil
import subprocess
import tempfile
import numpy as np

HERE = Path(__file__).resolve().parent

def lattice():
    first = np.array([np.array(n)/2 for n in product(range(3), repeat=3) if sum(n)%2 == 0])
    second = np.array([p+.25 for p in first if np.all(p+.25 <= 1)])
    positions = np.vstack((first, second))
    bonds = [(i, j) for i in range(len(first)) for j in range(len(first), len(positions))
             if np.isclose(np.dot(positions[i]-positions[j], positions[i]-positions[j]), 3/16)]
    assert (len(first), len(second), len(bonds)) == (14,4,16)
    assert all(sum(i==k or j==k for i,j in bonds)==4 for k in range(14,18))
    return positions, len(first), bonds

def camera(azimuth=31., elevation=10.):
    a,b=map(math.radians,(azimuth,elevation))
    return np.array([[-math.sin(a),math.cos(a),0],
                     [-math.sin(b)*math.cos(a),-math.sin(b)*math.sin(a),math.cos(b)],
                     [math.cos(b)*math.cos(a),math.cos(b)*math.sin(a),math.sin(b)]])

def crystal_tex():
    xyz, first, bonds = lattice()
    # Fixed non-symmetric view: no two atomic centres coincide in projection.
    rotation = camera(31.,10.)
    view=(xyz-.5) @ rotation.T
    projected=view[:,:2]*3.65
    minimum=min(np.linalg.norm(projected[i]-projected[j]) for i,j in combinations(range(len(xyz)),2))
    assert minimum > .21, minimum
    corners=np.array(list(product([0.,1.],repeat=3)))
    cv=(corners-.5)@rotation.T*3.65
    def xy(p):return f'({p[0]:.5f},{p[1]:.5f})'
    lines=[r'\documentclass[border=5pt]{standalone}',r'\def\CourseFigureStandalone{1}',r'\input{../../../../preamble.tex}',r'\begin{document}',
           r'\begin{tikzpicture}',r'\path[use as bounding box] (-6.45,-3.10) rectangle (6.45,3.05);']
    for panel,shift in enumerate([-3.3,3.3]):
        lines.append(r'\begin{scope}[xshift='+f'{shift}cm'+']')
        for i,j in combinations(range(8),2):
            if np.count_nonzero(corners[i]!=corners[j])==1:
                lines.append(r'\draw[black!28,line width=.55pt] '+xy(cv[i])+'--'+xy(cv[j])+';')
        for i,j in bonds:
            lines.append(r'\draw[black!60,line width=.85pt] '+xy(projected[i])+'--'+xy(projected[j])+';')
        for i in np.argsort(view[:,2]):
            color='black!56' if panel==0 else ('blue!72!black' if i<first else 'white')
            lines.append(r'\shade[ball color='+color+r',draw=black!65,line width=.35pt] '+xy(projected[i])+r' circle (.090cm);')
        title='(a) Diamond' if panel==0 else '(b) cBN'
        lines.append(r'\node at (0,2.70) {'+title+'};')
        legend=[(-.2,'black!56','C')] if panel==0 else [(-.8,'blue!72!black','B'),(.55,'white','N')]
        for x,color,label in legend:
            lines.append(r'\shade[ball color='+color+r',draw=black!65] '+f'({x},-2.7)'+r' circle (.09cm);')
            lines.append(r'\node[anchor=west] at '+f'({x+.18},-2.7)'+' {'+label+'};')
        lines.append(r'\end{scope}')
    lines += [r'\end{tikzpicture}',r'\end{document}']
    return '\n'.join(lines)+'\n'

def distortion_tex():
    """Three geometric models: alternating radial displacements and axial strain.

    a=1; q=s_x*s_y*s_z labels the two interlaced tetrahedra.
    Radial positions are (1+epsilon*q)*s, epsilon=.18.
    Axial positions are (I+delta*n*n.T)*s, n=(1,1,1)/sqrt(3),
    delta=.34 and -.27.  The first model retains T, the latter two D3.
    """
    vertices=np.array(list(product([-1.,1.],repeat=3)))
    q=np.prod(vertices,axis=1)
    axis=np.ones(3)/np.sqrt(3)
    rotation=camera(31.,24.)
    projection=lambda points:points@rotation.T*.88
    original=projection(vertices)
    radial=vertices*(1+.18*q[:,None])
    axial_plus=vertices@ (np.eye(3)+.34*np.outer(axis,axis)).T
    axial_minus=vertices@ (np.eye(3)-.27*np.outer(axis,axis)).T
    # Coordinate-based invariant checks precede the drawing.
    assert np.allclose(np.linalg.norm(radial[q==1],axis=1),np.sqrt(3)*1.18)
    assert np.allclose(np.linalg.norm(radial[q==-1],axis=1),np.sqrt(3)*.82)
    edges=[(i,j) for i,j in combinations(range(8),2) if np.count_nonzero(vertices[i]!=vertices[j])==1]
    def xy(point): return f'({point[0]:.5f},{point[1]:.5f})'
    lines=[r'\documentclass[border=5pt]{standalone}',r'\def\CourseFigureStandalone{1}',r'\input{../../../../preamble.tex}',r'\begin{document}',r'\begin{tikzpicture}[line cap=round,line join=round,>=Latex]',
           r'\path[use as bounding box] (-7.65,-2.55) rectangle (7.65,2.3);']
    panels=[(radial,-5.05,r'Radial: $\varepsilon=0.18$, $T$'),
            (axial_plus,0.,r'Axial: $\delta=0.34$, $D_3$'),
            (axial_minus,5.05,r'Axial: $\delta=-0.27$, $D_3$')]
    for panel,(positions,shift,title) in enumerate(panels):
        view=projection(positions)
        assert min(np.linalg.norm(view[i,:2]-view[j,:2]) for i,j in combinations(range(8),2))>.22
        lines.append(r'\begin{scope}[xshift='+f'{shift}cm'+']')
        for i,j in edges:
            lines.append(r'\draw[black!19,densely dashed,line width=.45pt] '+xy(original[i])+'--'+xy(original[j])+';')
        # Dashed rear edges are selected by actual camera depth.
        for i,j in edges:
            rear=(view[i,2]+view[j,2])/2<-.15
            style='black!44,dashed,line width=.65pt' if rear else 'black!77,line width=.85pt'
            lines.append(r'\draw['+style+'] '+xy(view[i])+'--'+xy(view[j])+';')
        if panel==0:
            for i in range(8):
                direction=view[i,:2]/np.linalg.norm(view[i,:2])
                start=original[i,:2] if q[i]>0 else original[i,:2]+.13*direction
                finish=view[i,:2]+(.16 if q[i]>0 else -.15)*direction
                lines.append(r'\draw[-{Latex[length=1.4mm,width=1.0mm]},black!55,line width=.6pt] '+xy(start)+'--'+xy(finish)+';')
        else:
            projected_axis=projection(np.array([axis]))[0]
            projected_axis=projected_axis/np.linalg.norm(projected_axis[:2])
            lines.append(r'\draw[-{Latex[length=1.8mm,width=1.3mm]},CourseBlue,line width=.85pt] '+xy(-.45*projected_axis)+'--'+xy(1.90*projected_axis)+';')
            lines.append(r'\node[font=\FigureFont,anchor=south,inner sep=2pt] at '+xy(2.30*projected_axis)+r' {$[111]$};')
        for i in np.argsort(view[:,2]):
            color=('red!76!black' if q[i]>0 else 'blue!75!black') if panel==0 else 'black!48'
            lines.append(r'\shade[ball color='+color+r',draw=black!60,line width=.3pt] '+xy(view[i])+r' circle (.105cm);')
        lines.append(r'\node[font=\FigureFont] at (0,-2.12) {'+title+'};')
        lines.append(r'\end{scope}')
    lines.extend([r'\end{tikzpicture}',r'\end{document}'])
    return '\n'.join(lines)+'\n'

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--sources-only',action='store_true',help='regenerate analytic crystal and distortion TikZ sources without compiling')
    args=parser.parse_args()
    source=crystal_tex()
    for filename in ['第3次作业-fig03.tex','第4次作业-fig03.tex']:
        (HERE/filename).write_text(source,encoding='utf-8')
    (HERE/'第4次作业-fig01.tex').write_text(distortion_tex(),encoding='utf-8')
    if args.sources_only:return
    executable=shutil.which('xelatex')
    if not executable:raise SystemExit('XeLaTeX is required to rebuild the vector figures.')
    targets=sorted(HERE.glob('第*次作业-fig*.tex'))
    with tempfile.TemporaryDirectory(prefix='group-figures-') as tmp:
        for path in targets:
            result=subprocess.run([executable,'-interaction=nonstopmode','-halt-on-error',f'-output-directory={tmp}',path.name],
                                  cwd=HERE,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
            if result.returncode:
                raise RuntimeError(f'{path.name}:\n{result.stdout[-6000:]}')
            log=(Path(tmp)/(path.stem+'.log')).read_text(errors='replace')
            if 'Missing character:' in log:raise RuntimeError(f'Missing character in {path.name}')
            shutil.copyfile(Path(tmp)/(path.stem+'.pdf'),HERE/(path.stem+'.pdf'))
            print(f'Rebuilt {path.stem}.pdf')
    print('Exact geometry checks: 14 fcc sites, 4 shifted sites, 16 nearest-neighbour bonds; radial and axial distortion coordinates; all passed.')

if __name__=='__main__':main()
