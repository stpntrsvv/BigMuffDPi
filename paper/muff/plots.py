"""Векторные иллюстрации для англоязычной статьи IEEE."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

HERE = Path(__file__).resolve().parent
EX = HERE.parents[1]/'simulation/experiments'
FIG = HERE/'figures'
FIG.mkdir(exist_ok=True)
plt.rcParams.update({'pdf.fonttype':42,'ps.fonttype':42,'font.family':'DejaVu Sans',
                     'font.size':8,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.linewidth':.6,'axes.titleweight':'bold','axes.titlesize':8.2,
                     'xtick.labelsize':7.2,'ytick.labelsize':7.2,'legend.fontsize':7.1,
                     'lines.linewidth':1.1,'xtick.major.width':.55,'ytick.major.width':.55,
                     'xtick.major.size':2.7,'ytick.major.size':2.7,'axes.labelpad':2,
                     'axes.axisbelow':True,'legend.frameon':False})
navy='#1b3e65'
rust='#ad4618'
sea='#006e64'
gray='#4d5862'


def read(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def save(fig,name):
    for ax in fig.axes:
        ax.grid(axis='y',color='#d1d9df',lw=.45)
    fig.savefig(FIG/(name+'.pdf'),bbox_inches='tight',pad_inches=.025)
    plt.close(fig)


def grid():
    rows=read(HERE/'data/grid.csv')
    fig,axes=plt.subplots(1,2,figsize=(7,2.35))
    x=np.arange(1,163)
    for i,ax in enumerate(axes):
        modes=(['frozen','direct_load_only','load_only'],['both','direct','tracked'])[i]
        for mode,label,style,col in zip(modes,['Frozen','Direct history','Total derivative'],
                                       ['-','--','-.'],[rust,navy,sea]):
            y=np.sort([float(r['rms_mv']) for r in rows if r['mode']==mode])
            ax.semilogy(x,y,style,c=col,label=label)
        ax.set_title(['(a) Joint Q3–Q2 interface','(b) Predicted Q2 base'][i],loc='left')
        ax.set(xlim=(1,162),xticks=[1,40,80,120,162],xlabel='Rank within each method')
        ax.set_ylabel('Output RMS error (mV)')
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=3)
    fig.tight_layout(rect=(0,.105,1,1),pad=.5,w_pad=1.1)
    save(fig,'ablation')


def refine():
    rows=read(HERE/'data/refine.csv')
    fig,ax=plt.subplots(figsize=(3.38,2.34))
    for mode,style,col,label in [('both','o-',rust,'Frozen, 1×'),('tracked','s--',sea,'Tracked, 1×'),
                                  ('1','^:',navy,'Joint, 1×'),('8','x-.',gray,'Joint, 8×')]:
        d=[r for r in rows if r['variant']==mode and r['mv']=='100' and r['against']=='16']
        ax.semilogy([int(r['hz']) for r in d],[float(r['relative_pct']) for r in d],
                    style,c=col,label=label,ms=3.7,markerfacecolor='white')
    ax.set_xscale('log')
    ax.set_xticks([100,440,1000,3000],['100','440','1000','3000'])
    ax.minorticks_off()
    ax.set(xlabel='Sinusoid frequency (Hz)',ylabel='Relative RMS error (%)',ylim=(.0002,13))
    ax.legend(loc='lower right',ncol=1,labelspacing=.15,handlelength=2)
    save(fig,'refine')


def hardware():
    rows=read(EX/'g474_dwt/cycles.csv')
    fig,axes=plt.subplots(2,1,figsize=(3.4,3.25),sharex=True)
    for i,level in enumerate((100,200)):
        ax=axes[i]
        for mode,col,label,style in [('dynamic',rust,'SRAM','-'),('ccm',navy,'CCM','-')]:
            y=np.array([int(r[f'capture_{mode}_{level}']) for r in rows]).reshape(200,30)
            ax.plot((np.arange(200)+.5)/50,y.max(axis=1)/1000,style,color=col,lw=.85,label=label)
        ax.axhline(113.312,color='black',lw=.8,ls='--',label='Budget')
        ax.set(xlim=(0,4),ylim=(78,130),yticks=[80,100,120],ylabel='kcycles / block')
        ax.text(.98,.93,f'({chr(97+i)}) {level} mV',ha='right',va='top',transform=ax.transAxes)
    axes[0].legend(loc='upper left',ncol=3,handlelength=1.3,columnspacing=.8,handletextpad=.4,borderaxespad=.15)
    axes[1].set_xlabel('Chord time (s)')
    fig.tight_layout(pad=.35,h_pad=.4)
    save(fig,'placement')


def dma():
    fig,axes=plt.subplots(1,2,figsize=(7,2.25),sharey=True)
    for ax,level in zip(axes,(100,200)):
        d=np.array([np.loadtxt(EX/f'muff_stream/io_{level}{tag}.csv',delimiter=',',skiprows=1)[:,0]
                    for tag in ('','b','c')]).reshape(48,375)/1000
        time=np.arange(375)*32/48
        ax.plot(time,d.max(axis=0),c=rust,lw=.8,label='Maximum')
        ax.plot(time,np.median(d,axis=0),c=navy,lw=.7,label='Median')
        ax.axhline(113.312,ls='--',c='black',lw=.8,label='Budget')
        ax.set(xlim=(0,250),ylim=(84,117),xlabel='Time within repeated attack (ms)')
        ax.set_title(('(a) ' if level==100 else '(b) ')+f'{level} mV peak',loc='left')
    axes[0].set_ylabel('kcycles / block')
    axes[0].legend(ncol=3,loc='upper left',bbox_to_anchor=(.01,.9),handlelength=1.6,columnspacing=.9)
    fig.tight_layout(pad=.5,w_pad=.9)
    save(fig,'stream')


if __name__=='__main__':
    grid()
    refine()
    hardware()
    dma()
