"""Reduced van der Waals isotherms and local stability, chapter 3.

Run from any directory. Dependencies: NumPy, SciPy, Matplotlib.
The independent coordinates are x=v/b and tau=T/Tc; y=p*b**2/a.
This writes a same-stem vector PDF and CSV. All curves and stability boundaries
come from the analytic equation of state, with independently bracketed roots.
"""
from pathlib import Path
import sys,json
import numpy as np
from scipy.optimize import brentq
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.py').is_file())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure,COLORS,outside_legend
import matplotlib.pyplot as plt


def pressure(x,tau):return 8*tau/(27*(x-1))-1/x**2

def slope(x,tau):return -8*tau/(27*(x-1)**2)+2/x**3

def spinodal_temperature(x):return 27*(x-1)**2/(4*x**3)

def spinodal_pressure(x):return (x-2)/x**3


def main():
    apply_style()
    tau=.76
    xj=brentq(lambda x:spinodal_temperature(x)-tau,1+1e-9,3)
    xn=brentq(lambda x:spinodal_temperature(x)-tau,3,30)
    assert max(abs(slope(xj,tau)),abs(slope(xn,tau)))<1e-12
    for x in np.linspace(1.01,20,30):
        assert abs(pressure(x,spinodal_temperature(x))-spinodal_pressure(x))<1e-12
    x=np.linspace(1.24,10,1700)
    stem=Path(__file__).with_suffix('')
    np.savetxt(stem.with_suffix('.csv'),np.column_stack((x,pressure(x,tau),pressure(x,1),pressure(x,1.16),spinodal_pressure(x),slope(x,tau))),delimiter=',',header='v_over_b,p_scaled_T076,p_scaled_T100,p_scaled_T116,spinodal_p_scaled,dp_scaled_dx_T076',comments='')
    fig,(ax,bx)=plt.subplots(1,2,figsize=(6.05,2.75),layout='constrained')
    for t in [.76,1.,1.16]:ax.plot(x,pressure(x,t),label=rf'$T/T_c={t:g}$')
    ax.plot(x,spinodal_pressure(x),'--',color=COLORS[3],label='Spinodal')
    ax.scatter([xj,xn,3],[spinodal_pressure(xj),spinodal_pressure(xn),1/27],s=25,color=COLORS[5],zorder=5)
    ax.annotate('$J$',xy=(xj,spinodal_pressure(xj)),xytext=(2.5,-.052),ha='center',arrowprops={'arrowstyle':'-','color':COLORS[5],'lw':.7})
    ax.annotate('$N$',xy=(xn,spinodal_pressure(xn)),xytext=(7.3,-.040),ha='center',arrowprops={'arrowstyle':'-','color':COLORS[5],'lw':.7})
    ax.annotate('$C$',xy=(3,1/27),xytext=(4.5,.080),arrowprops={'arrowstyle':'-','color':COLORS[5]},ha='center')
    ax.axhline(0,color=COLORS[5],linewidth=.6)
    ax.set(xlim=(1.24,10),ylim=(-.065,.18),ylabel=r'$y=pb^2/a$')
    outside_legend(ax,columns=2)
    bx.axhline(0,color=COLORS[5],linewidth=.8)
    bx.axvspan(xj,xn,color=COLORS[1],alpha=.09)
    bx.plot(x,slope(x,tau),color=COLORS[0])
    for xx in [xj,xn]:bx.axvline(xx,color=COLORS[5],linestyle=':',linewidth=.9)
    for xx,txt in [(1.5,'I'),((xj+xn)/2,'II'),((xn+10)/2,'III')]:bx.text(xx,.047,txt,ha='center')
    bx.set_title(r'$T/T_c=0.76$')
    bx.set(xlim=(1.24,10),ylim=(-.13,.10),ylabel=r'$(\partial y/\partial x)_T$')
    for a in (ax,bx):a.grid(False)
    fig.supxlabel(r'$x=v/b$')
    save_figure(fig,stem.with_suffix('.pdf'))
    print(json.dumps({'tau':tau,'x_J':xj,'x_N':xn,'p_J_scaled':spinodal_pressure(xj),'p_N_scaled':spinodal_pressure(xn),'root_error':max(abs(slope(xj,tau)),abs(slope(xn,tau))),'samples':len(x),'pdf':str(stem.with_suffix('.pdf'))}))
if __name__=='__main__':main()
