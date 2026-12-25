"""Прогноз напряжения базы Q2. Все варианты используют одну модель и свою историю."""
import csv
import ctypes as ct
from pathlib import Path
import subprocess
import sys
import tempfile
import wave
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
FS = 48000
MODES = {'coupled':'MUFF_PORT_TEST','hold':'MUFF_HOLD','linear':None,'trend':'MUFF_TREND'}


def compile_mode(tmp, mid, mode, dynamic=False, fast=False, limit=None):
    path = tmp / f'{mode}_{mid}_{dynamic}_{fast}_{limit}.so'
    flags = ['COMPOSED_BDF2','COMPOSED_PEDAL_HOST', MODES[mode],
             'COMPOSED_WEACT_MID' if mid else None]
    if dynamic:
        flags.append('MUFF_DYNAMIC_LOAD')
    if limit is not None:
        flags.append(f'MUFF_FRONT_LIMIT={limit}F')
    fp = (['-ffast-math','-fno-finite-math-only','-ffp-contract=fast'] if fast
          else ['-fno-fast-math','-ffp-contract=off'])
    subprocess.run(['cc','-std=c11','-shared','-fPIC','-O3',*fp,
                    *['-D'+s for s in flags if s],'-I',ROOT/'src','-I',ROOT/'include',
                    HERE/'port.c','-o',path,'-lm'],check=True)
    run = ct.CDLL(str(path)).run
    ptr = np.ctypeslib.ndpointer(dtype=np.float32, ndim=1, flags='C_CONTIGUOUS')
    run.argtypes = [ptr,ptr,ct.c_uint,np.ctypeslib.ndpointer(dtype=np.uint32),ptr]
    run.restype = None
    return run


def signals(di):
    with wave.open(str(ROOT/'simulation/samples/e_major_chord/e_major_dry.wav')) as f:
        chord = np.frombuffer(f.readframes(f.getnframes()),'<i2').astype(float)
    chord -= chord.mean()
    chord /= np.max(np.abs(chord))
    t = np.arange(FS)/FS
    for v in (.025,.1,.2):
        yield 'chord',v,chord*v
        for hz in (80,440,1000,3000,6000):
            yield str(hz),v,v*np.sin(2*np.pi*hz*t)
        yield 'two',v,.5*v*(np.sin(2*np.pi*997*t)+np.sin(2*np.pi*1379*t))
        yield 'noise',v,np.random.default_rng(261226).uniform(-v,v,FS)
    if di:
        with wave.open(str(di)) as f:
            assert (f.getframerate(),f.getnchannels(),f.getsampwidth()) == (FS,1,2)
            sig = np.frombuffer(f.readframes(f.getnframes()),'<i2').astype(float)
        sig -= sig.mean()
        sig /= np.max(np.abs(sig))
        for v in (.1,.25,1.):
            yield 'DI',v,sig*v


def rms(x):
    return np.sqrt(np.mean(x*x))


def main(di):
    result = HERE/('di.csv' if di else 'metrics.csv')
    pending = result.with_suffix('.tmp')
    with tempfile.TemporaryDirectory() as tmp, pending.open('w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('preset signal peak_v n mode ref_steps ref_missed ref_peak_uv faults adaptive rms_mv peak_mv relative_pct'.split())
        for mid in (True,False):
            preset = 'mid' if mid else 'max'
            jobs = {name:compile_mode(Path(tmp),mid,name) for name in MODES}
            for name,v,x in signals(di):
                if di and name!='DI':
                    continue
                x = np.ascontiguousarray(x,dtype='f')
                for mode,run in jobs.items():
                    y = np.empty_like(x)
                    s = np.zeros(5,dtype=np.uint32)
                    peak = np.zeros(1,dtype='f')
                    run(x,y,len(x),s,peak)
                    if not np.isfinite(y).all() or s[1]:
                        raise ValueError((preset,name,v,mode,s))
                    if mode=='coupled':
                        ref = y.astype(float)
                        info = [s[0],s[2],float(peak[0])*1e6]
                        continue
                    err = y-ref
                    w.writerow([preset,name,v,len(x),mode,*info,s[3],s[4],
                                rms(err)*1000,np.max(abs(err))*1000,100*rms(err)/rms(ref)])
                f.flush()
                print(preset,name,v,info,flush=True)
    pending.replace(result)


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else None)
