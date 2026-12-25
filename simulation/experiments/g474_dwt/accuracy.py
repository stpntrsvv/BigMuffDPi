"""Сравнение выхода STM32 с совместным BDF2 и C-ядром на компьютере."""
from tempfile import TemporaryDirectory
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

from collect import HERE, BUILD, BUDGET, load_reference, load, matrix, signals, write
from run import compile_mode, MODES, rms
from pathlib import Path

MODES['split'] = 'COMPOSED_SLOW_SPLIT_REFRESH'
NAMES = {'ccm':'Поправка в CCM','linear':'База', 'dynamic':'Поправка нагрузки', 'guard':'Строгий порог',
         'split':'Раздельное обновление', 'trend':'Сглаженный прогноз', 'hold':'Удержание'}
COLORS = {'ccm':'#8854bb','linear':'#47596e','dynamic':'#008675','split':'#3762a7','guard':'#ad4d28',
          'trend':'#744799','hold':'#d48325'}


def analyze(tmp):
    render = load_reference(tmp)
    a, dc = matrix('mid','joint')
    folders = (HERE/'series.txt').read_text().split()
    rows = []
    for name, level, signal in signals(None):
        mv = round(1000*level)
        runs = [f for f in folders if f.startswith('capture_') and f.endswith(f'_{mv}')]
        if name!='chord' or not runs:
            continue
        x = np.ascontiguousarray(signal,dtype='f')
        ref = np.empty(len(x))
        peak = np.zeros(1)
        if render(a,dc,x,len(x),ref,peak)!=len(x) or not np.isfinite(ref).all():
            raise RuntimeError('Ошибка опорного расчёта')
        fig, axes = plt.subplots(2,1,figsize=(11,6.7),sharex=True)
        for label in runs:
            mode = label.split('_')[1]
            folder = BUILD/label
            cycles, stats = load(folder,x)
            chip = np.fromfile(folder/'output.f32','<f4').astype(float)
            model = mode if mode in MODES else 'linear'
            dynamic = mode in ('dynamic','guard','split','ccm')
            cpu = compile_mode(tmp,True,model,dynamic,True,.125 if mode=='guard' else None)
            host = np.empty_like(x)
            counters = np.zeros(5,dtype=np.uint32)
            cpu(x,host,len(x),counters,np.zeros(1,dtype='f'))
            if counters[3] or not np.isfinite(host).all():
                raise RuntimeError('Ошибка расчёта на компьютере')
            diff = chip-ref
            rows.append([label,1000*rms(diff),1000*rms(host-ref),1000*rms(chip-host),
                         1000*np.max(abs(chip-host)),np.argmax(abs(diff)),int(stats[-1,5]),int(counters[4])])
            times=(np.arange(200)+.5)*.02
            errors=1000*np.sqrt(np.mean(diff.reshape(200,-1)**2,axis=1))
            for ax,y in zip(axes,[errors,cycles.reshape(200,-1).max(axis=1)/1000]):
                ax.plot(times,y,label=NAMES[mode],color=COLORS[mode],lw=1.2,alpha=.88)
        axes[0].set_yscale('log')
        axes[0].set_ylabel('СКО относительно float64, мВ')
        axes[1].axhline(BUDGET/1000,color='#172531',ls='--',lw=1)
        axes[1].set_ylabel('Максимум, тыс. тактов на блок')
        axes[1].set_xlabel('Время на записи, с')
        for ax in axes:
            ax.set_xlim(0,4)
            ax.spines[['right','top','left']].set_visible(False)
            ax.grid(axis='y',alpha=.23)
        fig.suptitle(f'Выход STM32 и время расчёта в окнах по 20 мс. Аккорд {mv} мВ',fontweight='bold')
        fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=min(3,len(runs)),frameon=False)
        fig.tight_layout(rect=(0,.105,1,.98),pad=1.3)
        fig.savefig(HERE/f'accuracy_{mv}.png',dpi=150)
        plt.close(fig)
    if rows:
        write('accuracy.csv','series stm32_rms_mv host_rms_mv difference_rms_mv difference_peak_mv worst_index stm32_adaptive host_adaptive'.split(),rows)


if __name__ == '__main__':
    with TemporaryDirectory() as tmp:
        analyze(Path(tmp))
