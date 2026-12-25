"""Сопоставление по одним и тем же временным меткам, без подгонки."""
import argparse
from spice import (HERE,RAW,LABELS,FS,N,RANGE,muff,Model,compile_solver,input_signal,
                   TemporaryDirectory,Path,np,csv,rms)


def run(tmp,tones):
    solver=compile_solver(tmp)
    models={}
    for factor in (1,4,8,16,32):
        circuit=muff(.5)
        # Умножение матрицы ёмкостей увеличивает 3С/(2Т) при той же рабочей точке.
        circuit.C*=factor
        models[factor]=Model(circuit,solver)
    rows=[]
    for s in ([] if tones else list(LABELS))+['100','440','1000','3000']:
        for mv in ((100,) if s in LABELS else (100,200)):
            path=RAW/f'{s}_{mv}_matched_32/result.raw'
            raw=path.read_bytes().partition(b'Binary:\n')[2]
            t,y=np.frombuffer(raw,dtype='<f8').reshape(-1,2).T
            ref=np.interp(np.arange(N)/FS,t,y)[RANGE]
            base=np.asarray(input_signal(s)[0]*(mv*.001),dtype='f').astype(float)
            for factor,model in models.items():
                times=np.arange(N*factor,dtype=float)/factor
                if s in LABELS:
                    x=np.interp(times,np.arange(N),base)
                else:
                    x=(mv*.001)*np.sin(2*np.pi*int(s)*times/FS)
                out,done,res=model.render(x)
                if done!=len(x):
                    raise RuntimeError((s,mv,factor,done))
                e=out[::factor][RANGE]-ref
                rows.append([s,mv,factor,rms(e)*1000,rms(e)/rms(ref)*100,1000*max(abs(e)),res])
            print(s,mv,rows[-1][4],flush=True)
    filename='tones_convergence.csv' if tones else 'spice_convergence.csv'
    with (HERE/'data'/filename).open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('stimulus mv factor rms_mv relative_pct peak_mv residual_v'.split())
        w.writerows(rows)


if __name__=='__main__':
    with TemporaryDirectory() as tmp:
        parser=argparse.ArgumentParser()
        parser.add_argument('--tones-only',action='store_true')
        run(Path(tmp),parser.parse_args().tones_only)
