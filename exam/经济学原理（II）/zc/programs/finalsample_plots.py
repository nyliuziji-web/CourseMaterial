#!/usr/bin/env python3
"""Rebuild the final sample's seven vector figures from supplied data/models.

Run from any directory: python finalsample_plots.py
Dependencies: NumPy, Matplotlib (Python >=3.10). No network access is needed.
Dataset units and descriptions are in ../data/sources.json. Monthly unemployment is averaged only over
complete quarters: a missing month is not interpolated or silently dropped.
"""
from pathlib import Path
import sys,csv
import numpy as np
ROOT=next(p for p in Path(__file__).resolve().parents if (p/'preamble.tex').exists())
sys.path.insert(0,str(ROOT))
from preamble import apply_style,save_figure,COLORS
import matplotlib.pyplot as plt
BASE=Path(__file__).resolve().parent.parent
FIG=BASE/'figures'
PREFIX='经济学原理（II）-zc-期末样题-'

def save(fig,name):save_figure(fig,FIG/(PREFIX+name+'.pdf'))

def read_rates(name):
    with (BASE/'data'/name).open() as f:
        return {r['date']:np.nan if r['percent']=='.' else float(r['percent']) for r in csv.DictReader(f)}

def axis(ax,xmax,ymax,xlabel,ylabel):
    ax.set(xlim=(0,xmax),ylim=(0,ymax),xlabel=xlabel,ylabel=ylabel)
    ax.set_xticks([]);ax.set_yticks([])
    ax.spines[['top','right']].set_visible(False)

def main():
    apply_style()
    p=np.genfromtxt(BASE/'data/participation_example.csv',delimiter=',',names=True)
    fig,ax=plt.subplots(figsize=(7.2,4.7),layout='constrained')
    ax.plot(p['age_year'],p['first_generation_percent'],label='First generation')
    ax.plot(p['age_year'],p['second_generation_percent'],'--',label='Second generation')
    ax.set(xlabel='Age (year)',ylabel='Labour-force participation (%)',xlim=(16,55),ylim=(20,100))
    ax.set_xticks([16,20,25,30,35,40,45,50,55]);ax.legend(loc='lower center',bbox_to_anchor=(.5,1.03),ncol=2)
    save(fig,'fig01')

    monthly=read_rates('us_unemployment_monthly.csv');natural=read_rates('us_noncyclical_quarterly.csv')
    dates=sorted(natural);actual=[];times=[]
    for date in dates:
        yy,mm,_=map(int,date.split('-'))
        values=[monthly[f'{yy:04d}-{m:02d}-01'] for m in range(mm,mm+3)]
        actual.append(np.mean(values) if np.isfinite(values).all() else np.nan)
        times.append(yy+(mm-1)/12)
    assert len(actual)==105 and sum(np.isnan(actual))==1
    assert np.isnan(actual[dates.index('2025-10-01')])
    assert abs(actual[dates.index('2020-04-01')]-(14.4+13+11.2)/3)<1e-12
    fig,ax=plt.subplots(figsize=(8.6,4.9),layout='constrained')
    ax.plot(times,actual,label='Unemployment (quarterly mean)')
    ax.plot(times,[natural[x] for x in dates],'--',label='Noncyclical rate')
    ax.set(xlabel='Year',ylabel='Rate (%)',xlim=(2000,2026.2),ylim=(2.5,14))
    ax.set_xticks(np.arange(2000,2027,4));ax.grid(axis='y',alpha=.18);ax.legend(loc='lower center',bbox_to_anchor=(.5,1.03),ncol=2)
    save(fig,'fig02')

    fig,axs=plt.subplots(1,3,figsize=(9.0,4.2),layout='constrained')
    for ax,xlab,ylab,title in zip(axs,['$I+NCO$','$NCO$',r'$NX,\ NCO$'],['$r$','$r$','$q$'],['Loanable funds','Net capital outflow','Foreign exchange']):
        axis(ax,10,8,xlab,ylab);ax.set_title(title)
    save(fig,'fig03')

    # Coherent comparative-statics model: S=80, I0=60-2r, I1=70-2r,
    # NCO=40-3r, NX=60-20q. r is in percentage-point coordinates;
    # all flows share one annual accounting unit. The displayed ticks show
    # only equilibrium labels, so no extra numerical data are required.
    rates=np.linspace(0,10,101);S=80
    r0,r1=4.,6.;n0,n1=28.,22.;q0,q1=1.6,1.9
    assert S==(60-2*r0)+n0==(70-2*r1)+n1
    assert n0==40-3*r0==60-20*q0 and n1==40-3*r1==60-20*q1
    fig,axs=plt.subplots(1,3,figsize=(8.3,4.2),layout='constrained')
    a=axs[0];axis(a,120,10,'$I+NCO$','$r$');a.set_title('Loanable funds',pad=55)
    a.axvline(S,color=COLORS[3]);a.plot(100-5*rates,rates,label='$D_0$');a.plot(110-5*rates,rates,'--',label='$D_1$')
    a.text(S+5,9.3,'$S$',va='center');a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=2)
    for rr,lab in [(r0,'$r_0$'),(r1,'$r_1$')]:
        a.plot([0,S],[rr,rr],':',color='.5');a.scatter(S,rr,c='black',s=18)
    a.set_yticks([r0,r1],['$r_0$','$r_1$']);a.set_xticks([S],['$S$'])
    a=axs[1];axis(a,42,10,'$NCO$','$r$');a.set_title('Capital outflow',pad=55);a.plot(40-3*rates,rates)
    for rr,nn in [(r0,n0),(r1,n1)]:
        a.plot([0,nn,nn],[rr,rr,0],':',color='.5');a.scatter(nn,rr,c='black',s=18)
    a.set_xticks([n1,n0],['$N_1$','$N_0$']);a.set_yticks([r0,r1],['$r_0$','$r_1$'])
    a=axs[2];axis(a,42,3.,r'$NX,\ NCO$','$q$');a.set_title('Foreign exchange',pad=55)
    nn=np.linspace(0,42,100);a.plot(nn,(60-nn)/20,label='$NX(q)$')
    for n,q,lab in [(n0,q0,'$N_0$'),(n1,q1,'$N_1$')]:
        a.vlines(n,0,2.6,color=COLORS[3]);a.text(n,2.68,lab,ha='center');a.plot([0,n],[q,q],':',color='.5');a.scatter(n,q,c='black',s=18)
    a.set_yticks([q0,q1],['$q_0$','$q_1$']);a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=1)
    save(fig,'fig04')

    fig,ax=plt.subplots(figsize=(7.2,5.1),layout='constrained');axis(ax,5.6,4.9,'$Y$','$P$')
    y=np.linspace(.6,4.3,100)
    for b,lab,style in [(3.2,'$AD_1$',':'),(4.6,'$AD_2$','-'),(5.4,'$AD_3$','--')]:
        ax.plot(y,b-.7*y,style,c=COLORS[0]);ax.text(4.38,b-.7*4.3,lab,va='center')
    for b,lab,style in [(.4,'$SRAS_1$','-'),(1.2,'$SRAS_2$','--')]:
        ax.plot(y,b+.7*y,style,c=COLORS[1]);ax.text(4.38,b+.7*4.3,lab,va='center')
    ax.vlines(3,0,4.5,color='.45');ax.text(3,4.6,'$LRAS$',ha='center')
    for yy,pp in [(2,1.8),(3,2.5),(25/7,2.9),(3,3.3)]:
        ax.plot([0,yy,yy],[pp,pp,0],':',c='.6',lw=.8);ax.scatter(yy,pp,c='black',s=18)
    ax.set_xticks([2,3,25/7],['$Y_1$','$Y_2$','$Y_3$']);ax.set_yticks([1.8,2.5,2.9,3.3],['$P_1$','$P_2$','$P_3$','$P_4$'])
    save(fig,'fig05')

    fig,ax=plt.subplots(figsize=(7.2,5.0),layout='constrained');axis(ax,6,5,'$Y$','$P$')
    y=np.linspace(.6,5,100)
    for b,lab,sty in [(4.5,'$AD_0$','-'),(3.5,'$AD_1$','--')]:
        ax.plot(y,b-.5*y,sty,c=COLORS[0]);ax.text(5.08,b-2.5,lab,va='center')
    for b,lab,sty in [(1.5,'$SRAS_0$','-'),(.5,'$SRAS_1$','--')]:
        ax.plot(y,b+.5*y,sty,c=COLORS[1]);ax.text(5.08,b+2.5,lab,va='center')
    ax.vlines(3,0,4.5,color='.45');ax.text(3,4.62,'$LRAS$',ha='center')
    for yy,pp,lab in [(3,3,'A'),(2,2.5,'B'),(3,2,'C')]:
        ax.scatter(yy,pp,c='black',s=18);ax.annotate(lab,(yy,pp),xytext=(-9,13),textcoords='offset points',ha='right',va='bottom')
    ax.set_xticks([2,3],['$Y_s$','$Y^*$']);save(fig,'fig06')

    fig,ax=plt.subplots(figsize=(6.5,4.2),layout='constrained');axis(ax,6,5,'$Y$','$AE$')
    yy=np.linspace(0,4.7,100);ax.plot(yy,yy,c='.45',lw=1);ax.text(4.7,4.8,'$AE=Y$',ha='right')
    yy=np.linspace(0,5,100)
    for b,lab,sty in [(1.5,'$AE_0$','-'),(1,'$AE_1$','--')]:
        ax.plot(yy,b+.5*yy,sty);ax.text(5.08,b+2.5,lab,va='center')
    for yy in [2,3]:ax.plot([yy,yy],[0,yy],':',c='.5');ax.scatter(yy,yy,c='black',s=18)
    ax.set_xticks([2,3],['$Y_1$','$Y_0$']);ax.annotate('',(4,3),(4,3.5),arrowprops={'arrowstyle':'->'});ax.text(4.0,2.3,r'$\Delta I<0$',ha='center',va='top')
    save(fig,'fig07')

if __name__=='__main__':main()
