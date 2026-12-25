"""Проверка происхождения входа, выдачи стенда и целостности времени."""
import csv
import hashlib
from pathlib import Path
import numpy as np
import sys
import zlib

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(ROOT/'paper/muff'))
from guitars import sources,load
RAW=ROOT/'simulation/raw/muff_long'


def verify(tag):
    folder=RAW/tag
    with (folder/'input.csv').open() as f:
        meta=next(csv.DictReader(f))
    with (HERE/f'{tag}_summary.csv').open() as f:
        summary=next(csv.DictReader(f))
    for k in meta:
        assert summary[k]==meta[k]
    start,n=int(meta['start']),int(meta['count'])
    x,_,sha=load(sources()[meta['stem']])
    assert sha==meta['source_hash']
    if tag in ('left200','right200','answer200','earlyleft','earlyright','earlyanswer','qleft','qright','qanswer'):
        assert start==0 and len(x)==n*16000
    codes=np.asarray(np.rint(2048+x[start*16000:(start+n)*16000]*(int(meta['mv'])*.001*4095/3.3)),dtype='<u2')
    assert hashlib.sha256(codes).hexdigest()==meta['code_hash']
    assert hashlib.sha256((folder/'ram.bin').read_bytes()).hexdigest()==meta['image_hash']
    records=np.fromfile(folder/'blocks.bin','<u4').reshape(-1,4)
    for i in range(n):
        p=np.fromfile(folder/f'in{i}.bin','u1').reshape(-1,9)
        assert zlib.crc32(p)==records[i,0]
        check=1792+p[:,:8].astype(int)+256*np.unpackbits(p[:,8:],bitorder='little',axis=1).astype(int)
        assert np.array_equal(check.ravel(),codes[i*16000:(i+1)*16000])
    assert int(summary['period_delta'])==(int(summary['time_hi'])<<32)+int(summary['time_lo'])-(500*n-1)*113312
    assert int(summary['average'].split('.')[0])==int(records[:,2].sum()/(n*500))
    assert int(summary['minimum_code'])==codes.min() and int(summary['maximum_code'])==codes.max()
    assert int(summary['mean_code'])==int(codes.mean())
    print(tag,n,'порций',len(codes),'отсчётов, совпали исходники, 12-битные коды и контрольные суммы')


def verify_controls():
    base=RAW.parent/'muff_stream'
    with (HERE/'controls.csv').open() as f:
        controls=list(csv.DictReader(f))
    assert len(controls)==8
    for stem in ('l','r','answer'):
        x,_,sha=load(sources()[stem])
        for row in controls:
            if row['stem']!=stem:
                continue
            tag=row['tag']
            start=int(row['start'])
            assert row['source_hash']==sha
            assert (base/tag/'ram.bin').read_bytes()==(base/'io_200/ram.bin').read_bytes()
            codes=np.asarray(np.rint(2048+x[start:start+12000]*(int(row['mv'])*.001*4095/3.3)),dtype='<u2')
            assert codes.tobytes()==(base/tag/'stim.bin').read_bytes()
            assert hashlib.sha256(codes).hexdigest()==row['codes_hash']
    print('Сверены входы и код контроллера для восьми коротких испытаний.')


if __name__=='__main__':
    for tag in sys.argv[1:]:
        if tag=='controls':
            verify_controls()
        else:
            verify(tag)
