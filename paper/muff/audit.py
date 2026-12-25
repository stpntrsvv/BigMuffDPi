"""Проверка таблиц и исходных измерений статьи без подключения контроллера."""
import csv
import hashlib
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
SIM=ROOT/'simulation'
sys.path.insert(0,str(ROOT/'scripts'))
from port_cycles import verify_capture
sys.path.insert(0,str(SIM/'experiments/muff_stream'))
from stream import collect


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


g=read(HERE/'data/grid.csv')
assert len(g)==162*7
pairs={}
for row in g:
    k=tuple(row[q] for q in ('sustain','tone','signal','mv'))
    pairs.setdefault(k,{})[row['mode']]=float(row['rms_mv'])
    assert float(row['residual_v'])<1e-10
assert len(pairs)==162 and all(len(v)==7 for v in pairs.values())
ratios=np.array([d['both']/d['tracked'] for d in pairs.values()])
assert np.sum(ratios>1)==162
assert round(float(ratios.min()),2)==5.05 and round(float(np.median(ratios)),2)==18.86
assert tuple(map(float,list(pairs)[ratios.argmin()]))==(0.8,0.5,3000,200)
assert sum(r['direct']<r['tracked'] for r in pairs.values())==82
assert max(float(d['max_abs_S']) for d in read(HERE/'data/derivatives.csv'))<2e-15
grid=SIM/'experiments/g474_dwt'
raw=SIM/'raw/g474_dwt/complete'
info=read(grid/'metrics.csv')
t=read(grid/'cycles.csv')
assert len(t)==6000
for row in info:
    if row['test']!='capture':
        continue
    tag='capture_'+row['mode']+'_'+row['mv']
    path=raw/tag
    verify_capture(path)
    y=b''.join((path/f'out{i}.bin').read_bytes() for i in range(16))
    assert len(y)==192000*4 and y==(path/'output.f32').read_bytes()
    assert hashlib.sha256(y).hexdigest()==row['output_sha256']
    dt=np.frombuffer(b''.join((path/f'cycles{i}.bin').read_bytes() for i in range(16)),dtype='<u4')
    np.testing.assert_array_equal(dt,[int(r[tag]) for r in t])
    assert np.mean(dt)==float(row['mean']) and max(dt)==int(row['maximum'])
    assert sum(dt>113312)==int(row['overruns'])
    if row['mode']=='ccm':
        assert y==(raw/('capture_dynamic_'+row['mv'])/'output.f32').read_bytes()
for mv in (100,200):
    for suff in ('','b','c'):
        collect(SIM/'raw/muff_stream'/f'io_{mv}{suff}')
print('Проверены 162 режима, восемь записей выхода STM32 и шесть запусков DMA с цифровым входом.')

stems=read(HERE/'data/guitars.csv')
assert len(stems)==16
for frozen,tracked in zip(stems[::2],stems[1::2]):
    assert frozen['sha256']==tracked['sha256'] and frozen['mv']==tracked['mv']
    assert frozen['mode']=='frozen' and tracked['mode']=='tracked'
    assert float(tracked['rms_mv'])<float(frozen['rms_mv'])
    assert float(tracked['peak_mv'])<float(frozen['peak_mv'])
    for row in (frozen,tracked):
        assert row['holds']==row['clips']=='0' and row['finite']=='True'

sp=read(HERE/'data/spice.csv')
conv=read(HERE/'data/spice_convergence.csv')
assert len(sp)==121 and len(conv)==55
for item in conv:
    if item['factor']=='1':
        row=next(r for r in sp if r['stimulus']==item['stimulus'] and r['mv']==item['mv']
                 and r['candidate']=='ten' and r['reference']=='matched32')
        np.testing.assert_allclose(float(row['relative_pct']),float(item['relative_pct']),rtol=1.e-5)
for ref in ('matched32','native32'):
    for guitar in ('l','r','answer'):
        err={r['candidate']:float(r['relative_pct']) for r in sp if r['stimulus']==guitar and r['reference']==ref}
        assert err['tracked']>err['frozen']
assert max(float(r['relative_pct']) for r in conv if r['factor']=='32')<.0256
print('Сверены 16 длинных прогонов, 11 входов ngspice и 55 расчётов с уточнением шага.')

# Восстанавливаем байты счётчиков и таблиц в порядке записи на МК.
import zlib
long_dir=SIM/'experiments/muff_long'
short_dir=SIM/'experiments/muff_stream'
def check_crc(values, expected):
    words=np.array([int(v) & 0xffffffff for v in values],dtype='<u4')
    assert zlib.crc32(words)==int(expected)


sys.path.insert(0,str(long_dir))
from queue_checks import PAIRS, check_queue, compare

totals=[]
for path in sorted(long_dir.glob('*_summary.csv')):
    tag=path.name.removesuffix('_summary.csv')
    s,=read(path)
    source=next(r for r in stems if r['id']==s['stem'] and r['mv']==s['mv'])
    assert s['source_hash']==source['sha256']
    names=list(s)
    check_crc([s[k] for k in names[names.index('blocks'):names.index('crc_summary')]],s['crc_summary'])
    if 'queue_crc' in s:
        check_crc([s[k] for k in names[names.index('produced'):names.index('queue_crc')]],s['queue_crc'])
        check_queue(s)
    if 'phase_crc' in s:
        check_crc([s[k] for k in names[names.index('min_input_margin'):-1]],s['phase_crc'])
    rows=read(long_dir/(tag+'_chunks.csv'))
    check_crc([v for row in rows for v in row.values()],s['crc_log'])
    assert len(rows)==int(s['chunks'])==int(s['count']) and s['status']=='2'
    assert len(rows)*500==int(s['blocks'])
    assert max(int(r['maximum']) for r in rows)==int(s['maximum'])
    assert sum(int(r['total']) for r in rows)/int(s['blocks'])==float(s['average'])
    assert rows[-1]['cumulative_overruns']==s['overruns']
    assert not any(int(s[k]) for k in ('dma_error','dac_error','underrun','adc_overrun','holds','clips','nonfinite','fault'))
    delta=(int(s['time_hi'])<<32)+int(s['time_lo'])-(int(s['blocks'])-1)*113312
    assert delta==int(s['period_delta'])
    if tag in ('earlyanswer','stress1','stress2','recheck'):
        # Не теряем отрицательный результат при проверке целостности.
        assert delta==113312 and int(s['dma_late'])==4 and int(s['wrong_order'])>0
        assert int(s['late_inputs'])>0 and int(s['late_groups'])>0
    else:
        assert abs(delta)<113312 and int(s['dma_late'])==int(s['wrong_order'])==0
    if tag in ('left200','right200','answer200'):
        assert len(rows)==860 and all(int(r['total'])<500*113312 for r in rows)
        totals.append(int(s['overruns']))
assert len(totals)==3 and sum(totals)==77481
controls=read(long_dir/'controls.csv')
assert len(controls)==8
for row in controls:
    tag=row['tag']
    stat,=read(short_dir/(tag+'_stats.csv'))
    check_crc(list(stat.values())[:23],stat['stats_crc'])
    trace=read(short_dir/(tag+'.csv'))
    assert len(trace)==int(row['blocks'])==6000
    for key in ('ticks','period'):
        check_crc([r[key] for r in trace],stat[key+'_crc'])
    ticks=np.array([int(r['ticks']) for r in trace])
    assert np.count_nonzero(ticks>113312)==int(row['late'])==int(stat['overruns'])
    assert np.count_nonzero(ticks[:375]>113312)==int(row['first_late'])
    assert ticks.max()==int(row['maximum']) and ticks.mean()==float(row['mean'])
    assert int(row['conflicts'])==int(stat['conflict'])
print('Сверены контрольные суммы длительных испытаний и восьми опытов без пополнения входа.')

for name in ('left','right','answer'):
    a,b=name+'200','early'+name
    base,=read(long_dir/(a+'_summary.csv'))
    phase,=read(long_dir/(b+'_summary.csv'))
    assert base['code_hash']==phase['code_hash'] and base['source_hash']==phase['source_hash']
    assert phase['blocks']=='430000' and phase['timer']=='3540' and phase['dac_mode']=='3'
    assert int(phase['start'])==0
    if name in ('left','right'):
        assert int(phase['late_inputs'])==int(phase['late_groups'])==0
    else:
        assert int(phase['wrong_order'])==200869
    for kind in ('input','output'):
        count='late_inputs' if kind=='input' else 'late_groups'
        assert (int(phase['min_'+kind+'_margin'])>0)==(int(phase[count])==0)
    assert int(phase['late_blocks'])<=int(phase['late_groups'])<=4*int(phase['late_blocks'])
    assert int(phase['phase_worst_index'])<430000 and int(phase['phase_first']) in (0,8,16,24)
    def checksums(tag):
        return [r['input_crc'] for r in read(long_dir/(tag+'_chunks.csv'))]
    assert checksums(a)==checksums(b)
print('Во всех трёх парах совпали коды входа и контрольные суммы 2580 порций.')

trials=[read(long_dir/(tag+'_summary.csv'))[0] for tag in ('stressbase','stress1','stress2')]
assert len({r['code_hash'] for r in trials})==1
assert all((r['stem'],r['start'],r['count'])==('answer','450','16') for r in trials)
assert [int(r['wrong_order']) for r in trials]==[0,3867,3867]
print('Подтверждён сбой порядка DMA в полной ответной партии и двух отдельных повторах.')

recheck,=read(long_dir/'recheck_summary.csv')
assert recheck['image_hash']==trials[1]['image_hash'] and recheck['code_hash']==trials[1]['code_hash']
assert recheck['wrong_order']==trials[1]['wrong_order']
buffered={tag:compare(tag) for tag in PAIRS}
assert len({r['image_hash'] for r in buffered.values()})==1
assert min(int(buffered[tag]['min_store_margin']) for tag in ('qtest1','qtest2'))==87033
print('Проверены два повтора и три полных прогона с очередью.')

long_runs=[buffered['q'+tag] for tag in ('left','right','answer')]
assert sum(int(r['blocks']) for r in long_runs)==1290000
assert sum(int(r['overruns']) for r in long_runs)==85035
assert min(int(r['min_store_margin']) for r in long_runs)==89061
assert max(int(r['queue_peak']) for r in long_runs)==3
costs={r['mode']:float(r['mean']) for r in info if r['test']=='capture' and r['mv']=='100'}
assert round((costs['dynamic']/costs['linear']-1)*100,2)==0.47

# Проверяем расположение гармоник и пересчитываем уровни из амплитуд.
spec=read(HERE/'data/spectrum.csv')
lines={}
for r in spec:
    f,k,model=int(r['hz']),int(r['order']),r['model']
    assert int(r['mv'])==100 and int(r['original_hz'])==f*k
    assert int(r['observed_hz'])==(f*k if k==7 else 48000-f*k)
    level=20*np.log10(float(r['line_v'])/float(r['fundamental_v']))
    np.testing.assert_allclose(level,float(r['line_dbc']),rtol=0,atol=1e-9)
    lines[f,k,model]=level
assert len(lines)==len(spec)==40
for f in (2900,3100):
    for k in (7,9,11,13):
        for tag in ('tracked','joint1','joint2','joint4','joint16'):
            assert np.isfinite(lines[f,k,tag])
    assert abs(lines[f,11,'tracked']-lines[f,11,'joint1'])<0.5
    assert lines[f,11,'joint2'] < -125
assert round(lines[2900,7,'joint16']-lines[2900,7,'joint1'],1)==4.2
print('Проверены частоты и уровни 40 спектральных линий.')

# В таблице VIII остаются только запуски с заданным цифровым входом.
for mv,mean,p99,peak in ((100,91485,94876,104152),(200,91830,102101,106255)):
    trials=[f'io_{mv}{suffix}' for suffix in ('','b','c')]
    samples=[]
    for tag in trials:
        row,=read(short_dir/(tag+'_stats.csv'))
        assert int(row['replay'])==1 and int(row['period_delta'])==2
        samples.extend(int(r['ticks']) for r in read(short_dir/(tag+'.csv')))
    assert len(samples)==18000 and round(np.mean(samples))==mean
    assert sorted(samples)[17819]==p99 and max(samples)==peak<113312
print('Проверены оба уровня цифровой подачи для таблицы VIII.')
