"""Расчёт непрерывных партий без экспорта аудио."""
from pathlib import Path
from tempfile import TemporaryDirectory
import csv
import hashlib
import sys
import os

import numpy as np
from scipy.io import wavfile
from scipy.signal import resample_poly

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'simulation/experiments/muff_boundary'))
from reference import matrix, load_reference
from run import compile_mode, rms


def load(path):
    rate, data = wavfile.read(path)
    if data.ndim!=1 or data.dtype!=np.int16 or rate not in (44100,48000):
        raise ValueError(path.name)
    x = data.astype(np.float64)
    if rate==44100:
        x = resample_poly(x,160,147,window=('kaiser',8.6))
    x-=np.mean(x)
    x/=np.max(np.abs(x))
    return x, rate, hashlib.sha256(path.read_bytes()).hexdigest()


def sources():
    if 'MUFF_STEMS' in os.environ:
        folder=Path(os.environ['MUFF_STEMS'])
    else:
        folder=next((ROOT.parent/'superduperrap/tracks').glob('*/Samples/Imported/LP-answer-v05.wav')).parent
    return {**{key:folder/f'LP-{key}-v05.wav' for key in ('l','r','answer')},
            'DI':Path(os.environ.get('MUFF_DI', ROOT.parent/'OrangeDCrush20/dry_48k_mono.wav'))}


def test(tmp):
    render=load_reference(tmp)
    m=matrix('mid','joint')
    engines=[compile_mode(tmp,True,'linear',dynamic,True) for dynamic in (False,True)]
    with (HERE/'data/guitars.tmp').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('id sha256 rate samples mv mode rms_mv relative_pct peak_mv peak_index in_rms_mv out_rms_mv holds clips adaptive finite'.split())
        for key,path in sources().items():
            dry,rate,sha=load(path)
            for mv in (100,200):
                x=np.asarray(dry*(mv/1000),dtype='f')
                ref=np.empty(len(x))
                n=render(*m,x,len(x),ref,np.zeros(1))
                if n!=len(x) or not np.isfinite(ref).all():
                    raise RuntimeError((key,mv,n))
                for j,run in enumerate(engines):
                    y=np.empty_like(x)
                    stats=np.zeros(5,'u4')
                    run(x,y,len(x),stats,np.zeros(1,'f'))
                    e=y-ref
                    i=np.argmax(abs(e))
                    codes=2048+y*np.float32(4095/3.3)
                    count=np.count_nonzero((codes<0)|(codes>4095))
                    row=[key,sha,rate,len(x),mv,['frozen','tracked'][j],rms(e)*1000,100*rms(e)/rms(ref),
                         abs(e[i])*1000,i,rms(x)*1000,rms(y)*1000,stats[3],count,stats[4],np.isfinite(y).all()]
                    w.writerow(row)
                    f.flush()
                    print(key,*row[4:8],*row[12:],flush=True)
    (HERE/'data/guitars.tmp').replace(HERE/'data/guitars.csv')


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        test(Path(tmp))
