"""Сравнение времени обработки без усреднения пиков."""
import argparse
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from stream import HERE, RAW, collect

parser=argparse.ArgumentParser()
parser.add_argument('--replay-only',action='store_true',help='Только цифровые стимулы статьи')
replay_only=parser.parse_args().replay_only
fig,axes=plt.subplots(1,2,figsize=(11,4.3),sharey=True)
budget=113312
output='replay.csv' if replay_only else 'summary.csv'
with (HERE/output).open('w') as out:
    w=csv.writer(out,lineterminator='\n')
    w.writerow('mode blocks average p99 max margin overruns period_min period_max'.split())
    for i,mv in enumerate([100,200] if replay_only else [100,200,0]):
        traces=[]
        for suffix in ['', 'b','c']:
            tag=f'io_{mv}{suffix}'
            folder=RAW/tag
            if (folder/'stats.bin').exists():
                collect(folder)
            trace=np.loadtxt(HERE/f'{tag}.csv',delimiter=',',skiprows=1,dtype=int)
            s=np.loadtxt(HERE/f'{tag}_stats.csv',delimiter=',',skiprows=1)
            assert trace.shape==(6000,2) and not any(s[2:13]) and not s[16]
            assert int(s[19])==int(mv>0)
            traces.append(trace)
        t=np.concatenate(traces)[:,0]
        periods=np.array(traces)[:,1:,1]
        w.writerow([mv or 'PB11',len(t),np.mean(t),np.sort(t)[17819],max(t),budget-max(t),
                    sum(t>budget),periods.min(),periods.max()])
        if mv:
            # Для каждой позиции в периоде оставляем максимум 16 повторов на трёх запусках.
            a=axes[i]
            values=t.reshape(48,375)/1000
            x=np.arange(375)*32/48
            a.plot(x,np.max(values,axis=0),color='#047669',lw=1.05,label='Максимум')
            a.plot(x,np.median(values,axis=0),color='#9db2c8',lw=1,label='Медиана')
            a.axhline(budget/1000,color='#b34322',ls='--',lw=1.2,label='Бюджет')
            a.set(xlim=(0,250),ylim=(78,118),xlabel='Время с начала атаки, мс')
            a.set_title(f'Пик входа {mv} мВ',fontweight='bold')
            a.spines[['right','top','left']].set_visible(False)
            a.grid(axis='y',alpha=.25)
axes[0].set_ylabel('Тыс. тактов на блок из 32 отсчётов')
fig.legend(*axes[0].get_legend_handles_labels(),ncol=3,loc='lower center',frameon=False)
fig.tight_layout(rect=(0,.07,1,1),pad=1.5)
fig.savefig(HERE/'stream.png',dpi=150)
