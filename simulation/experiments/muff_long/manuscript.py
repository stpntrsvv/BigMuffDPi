"""Сгенерировать таблицу измерений двух режимов записи в буфер ЦАП."""
import csv
from pathlib import Path
from queue_checks import compare

HERE=Path(__file__).resolve().parent
PAPER=HERE.parents[2]/'paper/muff'
PARTS=('left','right','answer')


def number(x):
    return f'{int(round(float(x))):,}'.replace(',',r'\,')


def read_run(tag):
    with (HERE/f'{tag}_summary.csv').open() as f:
        r,=csv.DictReader(f)
    assert r['chunks']=='860' and r['start']=='0' and r['mv']=='200'
    assert r['status']=='2' and r['blocks']=='430000'
    assert all(int(r[k])==0 for k in ('nonfinite','holds','clips','dma_error',
                                     'dac_error','underrun','adc_overrun','fault'))
    if not tag.startswith('early'):
        assert not lost_phase(r)
    return r


def lost_phase(r):
    return bool(int(r['dma_late']) or int(r['wrong_order']) or abs(int(r['period_delta']))>=113312)


def table(label,rows,columns):
    lines=[]
    for name,r in zip(PARTS,rows):
        cells=[name.capitalize()]+[number(r[k]) for k in columns]
        if lost_phase(r):
            cells[-2:]=['---','---']
        lines.append(' & '.join(cells)+r'\\')
    return r'\newcommand{'+chr(92)+label+'}{%'+'\n'+'\n'.join(lines)+'}\n'


def make():
    rows=[read_run(tag+'200') for tag in PARTS]
    early=[read_run('early'+tag) for tag in PARTS]
    queued=[compare('q'+tag) for tag in PARTS]
    for group in (rows,early,queued):
        assert len({r['image_hash'] for r in group})==1
    for base,test in zip(rows,early):
        for key in ('code_hash','source_hash','stem','blocks','timer','dac_mode','speed'):
            assert test[key]==base[key]
        assert (int(test['late_groups'])==0)==(int(test['min_output_margin'])>0)
        assert (int(test['late_inputs'])==0)==(int(test['min_input_margin'])>0)
    n=sum(int(r['blocks']) for r in rows)
    missed=sum(int(r['overruns']) for r in rows)
    (PAPER/'long_rows.tex').write_text(
        table('continuousrows',rows,['average','maximum','overruns','conflicts'])+
        table('queuedrows',queued,['average','overruns','min_copy_margin','min_store_margin']))
    (PAPER/'long_numbers.tex').write_text(
        r'\newcommand{\latecount}{'+number(missed)+'}\n'+
        r'\newcommand{\latepercent}{'+f'{100*missed/n:.2f}'+r'\%}'+'\n')
    print(n,missed,100*missed/n)
    for tag,record in zip(PARTS,queued):
        print(tag,'очередь, запас выхода в тактах',record['min_store_margin'])
    for name,r in zip(PARTS,early):
        print(name,'Сбой порядка DMA' if lost_phase(r) else 'Запас в тактах '+r['min_output_margin'])


if __name__=='__main__':
    make()
