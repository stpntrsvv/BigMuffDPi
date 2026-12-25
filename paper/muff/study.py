"""Проверка нагрузки в двух границах схемы. Расчёт на компьютере."""
from pathlib import Path
import csv
import sys
import tempfile
import numpy as np
from scipy.signal import resample_poly
HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0,str(ROOT/'simulation/experiments/muff_boundary'))
from reference import load_reference, matrix
from run import rms, signals

MODES=['joint','frozen','direct_load_only','load_only','predicted','both','direct','tracked']


def calc(fn,params,signal):
    x=np.ascontiguousarray(signal,dtype='f')
    y=np.empty(len(x))
    residual=np.zeros(1)
    done=fn(*params,x,len(x),y,residual)
    if done!=len(x) or not np.isfinite(y).all():
        raise ValueError(f'Срыв расчёта, отсчёт {done}')
    return y,residual[0]


def inputs():
    t=np.arange(4800)/48000
    for hz in (100,440,1000,3000):
        yield str(hz),np.sin(2*np.pi*hz*t)
    w=np.sin(2*np.pi*997*t)+np.sin(2*np.pi*1379*t)
    yield 'pair',w/max(abs(w))
    x=next(w for name,v,w in signals(None) if name=='chord')[:4800].astype(float)
    yield 'attack',x/max(abs(x))


def grid(fn):
    with (HERE/'data/grid.tmp').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('sustain tone signal mv mode rms_mv peak_mv relative_pct ref_rms_mv residual_v'.split())
        for s in (.2,.5,.8):
            for t in (.2,.5,.8):
                mats={key:matrix(s,key,tone=t) for key in MODES}
                for name,x in inputs():
                    for mv in (25,100,200):
                        for mode,params in mats.items():
                            y,res=calc(fn,params,x*(mv*.001))
                            if mode=='joint':
                                ref=y
                                continue
                            e=y-ref
                            w.writerow([s,t,name,mv,mode,rms(e)*1000,max(abs(e))*1000,
                                        100*rms(e)/rms(ref),rms(ref)*1000,res])
                f.flush()
                print('Сетка',s,t,flush=True)
    (HERE/'data/grid.tmp').replace(HERE/'data/grid.csv')


def refinement(fn):
    # Синусы вычисляются по аналитической формуле на каждой сетке.
    # Центральные 100 мс после 100 мс установления и до 10 мс запаса фильтра.
    with (HERE/'data/refine.tmp').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('hz mv variant against rms_mv relative_pct'.split())
        factors=(1,2,4,8,16)
        mats={q:matrix(.5,'joint',rate=48000*q) for q in factors}
        for hz in (100,440,1000,3000):
            for mv in (25,100,200):
                y={}
                for q in factors:
                    x=.001*mv*np.sin(2*np.pi*hz*np.arange(10080*q)/(48000*q))
                    sig,_=calc(fn,mats[q],x)
                    y[q]=resample_poly(sig,1,q,window=('kaiser',8.6))[4800:9600] if q>1 else sig[4800:9600]
                    if q==1:
                        for cut in ('both','tracked'):
                            y[cut]=calc(fn,matrix(.5,cut),x)[0][4800:9600]
                for other in (16,1):
                    for tag,value in y.items():
                        if tag==other or (other==1 and tag not in ('both','tracked')):
                            continue
                        diff=value-y[other]
                        w.writerow([hz,mv,tag,other,1000*rms(diff),100*rms(diff)/rms(y[other])])
                print('Частота',hz,mv,flush=True)
    (HERE/'data/refine.tmp').replace(HERE/'data/refine.csv')


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as td:
        fn=load_reference(Path(td))
        grid(fn)
        refinement(fn)
