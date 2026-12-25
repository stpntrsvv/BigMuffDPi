"""Время ядра на аккорде с пиком 100 мВ, без аналогового тракта."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
with (HERE / 'cycles.csv').open() as f:
    names = next(csv.reader(f))
    data = np.loadtxt(f, delimiter=',').T
runs = dict(zip(names, data))
plt.rcParams.update({'font.size':10, 'axes.spines.top':False, 'axes.spines.right':False,
                     'axes.spines.left':False, 'axes.titleweight':'bold'})
fig, axes = plt.subplots(2, 1, figsize=(11,6.8), sharex=True)
labels = {'linear':'База', 'dynamic':'Поправка нагрузки', 'guard':'Поправка и строгий порог',
          'trend':'Сглаженный прогноз', 'hold':'Удержание'}
colors = {'linear':'#3762a7', 'dynamic':'#008675', 'guard':'#a54232',
          'trend':'#744799', 'hold':'#d48325'}
for ax, modes, title in zip(axes,[('hold','trend','linear','dynamic'), ('guard',)],
                            ['Четыре варианта без опозданий','Строгий порог для Q4 и Q3']):
    for m in modes:
        t = runs[f'cycles_{m}_100']
        # Каждая точка показывает максимум за 10 мс, включая выбросы.
        y = t.reshape(-1,15).max(axis=1)/1000
        ax.plot((np.arange(len(y))+.5)*.01,y,color=colors[m],lw=1.1,label=labels[m])
    ax.axhline(113.312,color='#172531',ls='--',lw=1.2)
    ax.set_ylabel('Тысяч тактов на 32 отсчёта')
    ax.set_title(title,loc='left',pad=12)
    ax.grid(axis='y',alpha=.15)
    ax.set_xlim(0,4)
    ax.legend(loc='upper right',ncol=2,frameon=False,fontsize=9)
axes[0].set_ylim(94,120)
axes[1].set_ylim(85,210)
axes[1].set_xlabel('Время на записи, с')
fig.text(.08,.018,'Максимумы за каждые 10 мс. Пунктиром показан бюджет 113 312 тактов. Прерывания отключены.',fontsize=10)
fig.tight_layout(rect=(0,.05,1,1),pad=1.5)
fig.savefig(HERE/'cycles.png',dpi=155)
