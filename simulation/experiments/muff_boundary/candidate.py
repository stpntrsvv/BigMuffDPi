"""Сравнение реального алгоритма с совместным расчётом для одного шага 1/48000 с."""
from reference import matrix, load_reference
from run import HERE, signals, compile_mode, rms
import tempfile
from pathlib import Path
import csv
import numpy as np


def test(tmp, di, guard):
    render=load_reference(tmp)
    prefix='guard' if guard else 'candidate'
    path=HERE/(prefix+('_di.csv' if di else '.csv'))
    with path.with_suffix('.tmp').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        fields='preset signal peak_v n fast dynamic rms_mv peak_mv relative_pct index ref_v out_v faults adaptive clips'
        w.writerow((fields.replace('dynamic','limit') if guard else fields).split())
        for preset in ('mid','max'):
            if guard:
                jobs={(True,limit):compile_mode(tmp,preset=='mid','linear',True,True,limit)
                      for limit in (.5,.125)}
            else:
                jobs={(fast,dyn):compile_mode(tmp,preset=='mid','linear',dyn,fast)
                      for fast in (False,True) for dyn in (False,True)}
            a,dc=matrix(preset,'joint')
            for name,v,x in signals(di):
                if di and name!='DI':
                    continue
                x=np.ascontiguousarray(x,dtype='f')
                ref=np.empty(len(x))
                if render(a,dc,x,len(x),ref,np.zeros(1)) != len(x):
                    raise RuntimeError((preset,name,v))
                norm=rms(ref)
                for (fast,dyn),run in jobs.items():
                    y=np.empty_like(x)
                    s=np.zeros(5,dtype=np.uint32)
                    run(x,y,len(x),s,np.zeros(1,dtype='f'))
                    if not np.isfinite(y).all():
                        raise ValueError((preset,name,v,fast,dyn))
                    err=y-ref
                    idx=int(np.argmax(abs(err)))
                    code=2048+y*np.float32(4095/3.3)
                    clips=np.sum((code<0)|(code>4095))
                    w.writerow([preset,name,v,len(x),int(fast),dyn if guard else int(dyn),rms(err)*1000,abs(err[idx])*1000,
                                100*rms(err)/norm,idx,ref[idx],y[idx],s[3],s[4],clips])
                f.flush()
                print(preset,name,v,flush=True)
    path.with_suffix('.tmp').replace(path)


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        import argparse
        parser=argparse.ArgumentParser()
        parser.add_argument('di',nargs='?',type=Path)
        parser.add_argument('--guard',action='store_true')
        args=parser.parse_args()
        test(Path(tmp),args.di,args.guard)
