"""Сводка полных прогонов. В таблицах остаются только проверенные по CRC входы."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
TAGS=('left200','right200','answer200')
NAMES=('Left','Right','Answer')
RATE=170000000/3541
BUDGET=113312


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def summary():
    events=read(HERE/'host_events.csv')
    result=[]
    fig,axes=plt.subplots(len(TAGS),1,sharex=True,sharey=True,figsize=(7.05,3.00))
    for name,tag,ax in zip(NAMES,TAGS,axes):
        summary=read(HERE/(tag+'_summary.csv'))[0]
        chunks=np.genfromtxt(HERE/(tag+'_chunks.csv'),delimiter=',',names=True,dtype='i8')
        assert len(chunks)==860 and int(summary['blocks'])==430000
        assert int(summary['chunks'])==860 and int(summary['status'])==2
        assert int(summary['maximum'])==max(chunks['maximum'])
        assert int(summary['overruns'])==chunks['cumulative_overruns'][-1]
        assert not int(summary['wrong_order']) and not int(summary['dma_error'])
        assert abs(int(summary['period_delta']))<BUDGET
        signal=[r for r in events if r['stem']+r['mv']==tag]
        assert len(signal)==len(chunks)
        spikes=np.diff(np.r_[0,chunks['cumulative_overruns']])
        assert np.all((spikes>=0)&(spikes<=500))
        counts=np.array([int(r['other']) for r in signal])
        active=[float(r['rms_code'])>=1 for r in signal]
        peak=np.argmax(spikes)
        mean=chunks['total']/500
        late=int(summary['overruns'])
        result.append([tag,int(summary['blocks']),round(mean.mean(),2),max(chunks['maximum']),
                       late,round(late/len(mean)/5,4),summary['conflicts'],summary['pending'],
                       summary['period_delta'],sum(mean>BUDGET),max(spikes),peak,
                       round(float(np.corrcoef(counts,mean)[0,1]),6),sum(active),
                       int(spikes[active].sum()),int(spikes[~np.array(active)].sum())])
        t=(np.arange(len(chunks))+.5)*16000/RATE
        ax.plot(t,mean/1000,c='#193c62',lw=.75,label='Mean')
        ax.plot(t,chunks['maximum']/1000,c='#b54921',lw=.68,label='Maximum')
        ax.axhline(BUDGET/1000,color='black',ls='--',lw=.8,label='Budget')
        ax.set_ylabel(name,fontsize=8)
        ax.set_yticks([80,110,140])
        ax.tick_params(labelsize=7)
        ax.grid(alpha=.25,ls=':')
        ax.spines[['top','right']].set_visible(False)
        ax.set_xlim(0,287)
    axes[0].legend(frameon=False,ncol=3,loc='lower center',bbox_to_anchor=(.5,1.01),fontsize=8)
    axes[-1].set_xlabel('Elapsed time (s)',fontsize=8)
    fig.supylabel('Block time (thousands of cycles)',fontsize=8)
    fig.tight_layout(pad=.55,h_pad=.30)
    fig.savefig(HERE/'long-timing.pdf',bbox_inches='tight')
    fig.savefig(HERE/'long-timing.png',dpi=160,bbox_inches='tight')
    plt.close(fig)
    with (HERE/'summary.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('tag blocks average maximum overruns pct conflicts pending period_delta chunks_above_budget most_late chunk_index host_event_correlation active_chunks late_active late_low'.split())
        w.writerows(result)
    for row in result:
        print(row)


if __name__=='__main__':
    summary()
