"""Сверка с двумя независимыми запусками полной схемы ngspice."""
from concurrent.futures import ProcessPoolExecutor
import csv
import argparse
import re
from tempfile import TemporaryDirectory
import subprocess
import numpy as np
from study import ROOT,HERE,calc,matrix,load_reference,Path,rms
from validate import muff,Model,compile_solver
from guitars import load, sources, compile_mode

RAW=ROOT/'simulation/raw/muff_spice'
NET=ROOT/'simulation/ngspice'
FS=48000
N=5760
RANGE=slice(960,5280)
LABELS=('l','r','answer')


def circuit(mode):
    template=(NET/'big_muff_v3.inc').read_text()
    if mode=='native':
        return (NET/'models.lib').read_text()+'\n'+template
    # Заменяем приборы явными токами при той же пассивной сети.
    header=(NET/'frontend_equation_reference.cir').read_text()
    law=header[header.index('.param VT='):header.index('VCC vcc')]
    result=[law]
    for line in template.splitlines():
        if line.startswith('Q'):
            q,c,b,e,_=line.split()
            f=f'IFWD(v({b},{e}))'
            r=f'IREV(v({b},{c}))'
            result.extend([f'B{q}B {b} 0 I={{(1-AF)*{f}+(1-AR)*{r}}}',
                           f'B{q}C {c} 0 I={{AF*{f}-{r}}}',
                           f'B{q}E {e} 0 I={{-{f}+AR*{r}}}'])
        elif line.startswith('D'):
            name,a,b,_=line.split()
            if name in ('D1','D3'):
                result.extend([f'B{name} {a} {b} I={{IDPAIR(v({a},{b}))}}',
                               f'Rleak{name} {a} {b} 1T'])
        else:
            result.append(line)
    return '\n'.join(result)


def input_signal(name):
    if name in LABELS:
        x=load(sources()[name])[0]
        # Наибольшее СКО из неперекрывающихся отрезков по 120 мс.
        data=x[:len(x)//N*N].reshape(-1,N)
        k=int(np.argmax(np.mean(data*data,axis=1)))
        y=data[k].copy()
        y[:240]*=np.linspace(0,1,240)
        return y/max(abs(y)),k*N
    return np.sin(2*np.pi*int(name)*np.arange(N)/FS),0


def spice(name,x,mv,mode,factor):
    folder=RAW/f'{name}_{mv}_{mode}_{factor}'
    folder.mkdir(exist_ok=True,parents=True)
    dt=1/(FS*factor)
    if name in LABELS:
        src='PWL(\n'+'\n'.join(f'+ {i/FS:.16g} {v:.16g}' for i,v in enumerate(x))+'\n+ )'
    else:
        src=f'SIN(0 {mv/1000} {name})'
    deck=f"""Big Muff V3 {mode}
.param SUSTAIN=0.5 TONE=0.5 VOLUME=0.8
VCC vcc 0 9
VIN in 0 DC 0 {src}
{circuit(mode)}
.options temp=27 reltol=1e-6 abstol=1e-12 vntol=1e-8 method=gear maxord=2
.control
set noaskquit
set filetype=binary
save v(out)
tran {dt:.16g} 0.12 0 {dt:.16g}
write result.raw v(out)
quit
.endc
.end
"""
    (folder/'test.cir').write_text(deck)
    raw=folder/'result.raw'
    raw.unlink(missing_ok=True)
    p=subprocess.run(['ngspice','-n','-b','test.cir'],cwd=folder,stdout=subprocess.PIPE,
                     stderr=subprocess.STDOUT,text=True)
    (folder/'run.log').write_text(p.stdout)
    if p.returncode or not raw.exists() or 'aborted' in p.stdout:
        raise RuntimeError(folder)
    info,sep,buffer=raw.read_bytes().partition(b'Binary:\n')
    if not sep or not re.search(rb'No. Variables:\s+2\b',info):
        raise ValueError(info[:500])
    m=np.frombuffer(buffer,dtype='<f8').reshape(-1,2)
    assert m[0,0]==0 and m[-1,0]>=.119999 and np.isfinite(m).all()
    return np.interp(np.arange(N)/FS,m[:,0],m[:,1])


def case(params):
    name,mv=params
    w,idx=input_signal(name)
    x=np.asarray(w*(mv*.001),dtype='f')
    with TemporaryDirectory() as tmp:
        fn=load_reference(Path(tmp))
        ten=Model(muff(.5),compile_solver(Path(tmp)))
        y,done,_=ten.render(x.astype(float))
        assert done==N
        signals={'ten':y,'six':calc(fn,matrix(.5,'joint'),x)[0]}
        for key in ('frozen','tracked'):
            cpu=compile_mode(Path(tmp),True,'linear',key=='tracked',True)
            out=np.empty_like(x)
            stats=np.zeros(5,'u4')
            cpu(x,out,len(x),stats,np.zeros(1,'f'))
            assert not stats[3] and np.isfinite(out).all()
            signals[key]=out.astype(float)
    for mode in ('matched','native'):
        for factor in (16,32):
            signals[mode+str(factor)]=spice(name,x,mv,mode,factor)
    rows=[]
    for ref in ('matched32','native32'):
        for key in ('ten','six','frozen','tracked',ref[:-2]+'16','matched32'):
            if key==ref: continue
            z=signals[ref][RANGE]
            e=signals[key][RANGE]-z
            rows.append([name,idx,mv,ref,key,len(e),rms(z)*1000,rms(e)*1000,
                         rms(e)/rms(z)*100,max(abs(e))*1000])
    return rows


if __name__=='__main__':
    RAW.mkdir(exist_ok=True,parents=True)
    parser=argparse.ArgumentParser()
    parser.add_argument('--tones-only',action='store_true')
    tones=parser.parse_args().tones_only
    tag='tones' if tones else 'spice'
    tests=([(s,100) for s in LABELS] if not tones else [])+[(str(s),v) for s in (100,440,1000,3000) for v in (100,200)]
    with ProcessPoolExecutor(4) as pool,(HERE/f'data/{tag}.tmp').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('stimulus offset mv reference candidate n ref_rms_mv rms_mv relative_pct peak_mv'.split())
        for rows in pool.map(case,tests):
            w.writerows(rows)
            f.flush()
            print(rows[0][:4],round(rows[3][-2],4),round(rows[8][-2],4),flush=True)
    (HERE/f'data/{tag}.tmp').replace(HERE/f'data/{tag}.csv')
