"""Проверка нагрузки на одинаковых входных кодах, без оценки тактов по времени ПК."""
from pathlib import Path
import csv
import ctypes as ct
from tempfile import TemporaryDirectory
import hashlib
import subprocess
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
RAW=ROOT/'simulation/raw/muff_long'
sys.path.insert(0,str(ROOT/'paper/muff'))
from guitars import load, sources


def run(tmp):
    so=tmp/'profile.so'
    subprocess.run(['cc','-std=c11','-O3','-ffast-math','-fno-finite-math-only','-ffp-contract=fast',
                    '-DCOMPOSED_WEACT_MID','-DCOMPOSED_PEDAL_HOST','-DCOMPOSED_BDF2','-DMUFF_DYNAMIC_LOAD',
                    '-I',ROOT/'include','-I',ROOT/'src','-fPIC','-shared',HERE/'profile.c','-o',so,'-lm'],check=True)
    sim=ct.CDLL(str(so)).simulate
    sim.argtypes=[ct.c_void_p,ct.c_uint,ct.c_void_p,ct.c_void_p]
    sim.restype=None
    with (HERE/'host_events.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('stem mv chunk first_sample rms_code adaptive large_q1 q2 other refresh holds peak_v'.split())
        for stem,key in [('left','l'),('right','r'),('answer','answer')]:
            x,_,sha=load(sources()[key])
            for mv in (200,100):
                tag=stem+str(mv)
                codes=np.asarray(np.rint(2048+x*(mv*.001*4095/3.3)),dtype='<u2')
                if (RAW/tag/'input.csv').exists():
                    with (RAW/tag/'input.csv').open() as meta:
                        r=next(csv.DictReader(meta))
                        assert sha==r['source_hash'] and hashlib.sha256(codes).hexdigest()==r['code_hash']
                n=len(x)
                y=np.empty(n,'f')
                counts=np.empty((n//32,5),'u4')
                sim(codes.ctypes.data,n,counts.ctypes.data,y.ctypes.data)
                assert np.isfinite(y).all()
                step=np.diff(counts.astype('i8'),axis=0,prepend=np.zeros((1,5),dtype='i8'))
                print(tag,counts[-1],max(abs(y)),flush=True)
                for i,(a,b,c,d,e) in enumerate(step.reshape(-1,500,5).sum(1)):
                    j=i*16000
                    rms=np.sqrt(np.mean((codes[j:j+16000].astype(float)-2048)**2))
                    w.writerow([stem,mv,i,j,rms,a,b,c,a-b-c,d,e,max(abs(y[j:j+16000]))])
                f.flush()


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        run(Path(tmp))
