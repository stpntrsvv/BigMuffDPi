"""Сопоставление спектральной ошибки и уровня негармонических линий."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator
import numpy as np

HERE=Path(__file__).resolve().parent
def read(name):
    with (HERE/'data'/name).open() as f:
        return list(csv.DictReader(f))


def plot():
    (HERE/'figures').mkdir(exist_ok=True)
    plt.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':7.7,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.linewidth':.6,'axes.axisbelow':True,
                         'xtick.labelsize':7,'ytick.labelsize':7,'legend.fontsize':6.9,
                         'lines.linewidth':1,'legend.frameon':False})
    navy,rust,teal,grey='#183f6a','#b24418','#047267','#665478'
    fig,(a,b)=plt.subplots(1,2,figsize=(7.02,2.35),gridspec_kw={'width_ratios':[1,1.24]})
    rows=read('music.csv')
    groups=[(50,20000),(50,1000),(1000,5000),(5000,20000)]
    values={(r['id'],int(r['mv']),r['mode'],int(r['band_lo_hz']),int(r['band_hi_hz'])):float(r['sc_pct']) for r in rows}
    names=['chord','l','r','answer','DI']
    for j,band in enumerate(groups):
        v=[]
        for mv,shift,color,marker in [(100,-.115,navy,'o'),(200,.115,rust,'^')]:
            r=[values[name,mv,'frozen',*band]/values[name,mv,'tracked',*band] for name in names]
            v.extend(r)
            a.scatter(j+shift+np.linspace(-.059,.059,5),r,s=13,marker=marker,color=color,edgecolors='white',
                      linewidths=.27,label=f'{mv} mV' if j==0 else None,zorder=3)
        m=np.median(v)
        a.plot([j-.29,j+.29],[m,m],color='black',lw=1.1,zorder=4,label='Median' if j==0 else None)
    a.set(yscale='log',ylim=(.8,25),xlim=(-.45,3.45),ylabel='Magnitude error ratio',xlabel='Band (kHz)')
    a.set_xticks(range(4),['0.05–20','0.05–1','1–5','5–20'])
    a.set_yticks([1,2,4,8,16],['1','2','4','8','16'])
    a.yaxis.set_minor_locator(FixedLocator([]))
    a.axhline(1,color='#666666',ls='--',lw=.7)
    a.set_title('(a) Frozen / tracked',loc='left',fontsize=8,fontweight='bold',pad=16)
    a.legend(loc='lower left',bbox_to_anchor=(0,1.003),ncol=3,handletextpad=.3,columnspacing=.8,borderaxespad=0,handlelength=1.4)
    d=read('folding.csv')
    for label,key,marker,col,style in [('Tracked','tracked','o',rust,'-'),('1×','joint1','x',navy,'--'),
                                      ('2×','joint2','v',teal,'-'),('4×','joint4','s',grey,':'),('16×','joint16','D','#333333','-.')]:
        pts=[(int(r['hz'])/1000,float(r['level_dbc'])) for r in d if r['model']==key]
        x,y=zip(*pts)
        b.plot(x,y,marker=marker,color=col,ls=style,ms=3.9,mfc='white',mew=.8,label=label)
    b.set(xlabel='Input frequency (kHz)',ylabel='Nonharmonic lines (dBc)',ylim=(-132,-24),xlim=(.29,4.24))
    b.set_xticks([.44,1.1,1.7,2.3,2.9,3.7,4.1])
    b.set_yticks([-120,-100,-80,-60,-40])
    b.set_title('(b) Single tones at 100 mV peak',loc='left',fontsize=8,fontweight='bold',pad=16)
    b.legend(loc='lower left',bbox_to_anchor=(0,1.003),ncol=5,handletextpad=.25,columnspacing=.63,borderaxespad=0,handlelength=1.3)
    for ax in (a,b):
        ax.grid(axis='y',lw=.44,color='#c5ccd4')
        ax.tick_params(axis='both',length=2.5,width=.6)
    fig.tight_layout(pad=.3,w_pad=1.25)
    fig.savefig(HERE/'figures/audio.pdf',bbox_inches='tight',pad_inches=.04)
    plt.close(fig)


if __name__=='__main__':
    plot()
