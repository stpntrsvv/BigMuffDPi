"""Негармонические составляющие при когерентном синусоидальном входе."""
import csv
import math
from pathlib import Path
import sys
import tempfile
import numpy as np
from scipy.signal import resample_poly, windows

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'muff'))
from study import calc, load_reference, matrix
from run import compile_mode

FS = 48000
N = FS//10
TONES = (440,1100,1700,2300,2900,3100,3700,4100)
FACTORS = (1,2,4,16)


def spectrum(z, f0):
    # Все частоты в Гц. Анализируем только линии на общей сетке тона и дискретизации.
    g = math.gcd(f0, FS)
    assert g>=40 and g%10==0
    freqs = np.arange(g,20001,g)
    w = windows.hann(len(z), sym=False)
    a = 2*np.abs(np.fft.rfft(w*z.astype(float)))/w.sum()
    first = a[f0//10]
    off = freqs[freqs%f0!=0]
    other = a[off//10]
    k = np.argmax(other)
    return (first, np.linalg.norm(other), 20*np.log10(np.linalg.norm(other)/first),
            off[k], 20*np.log10(other[k]/first), 20*np.log10(a[(FS-11*f0)//10]/first)
            if f0 in (2900,3100) else '')


def measure(tmp):
    host = compile_mode(tmp, True, 'linear', dynamic=True, fast=True)
    render = load_reference(tmp)
    mats = {q:matrix('mid','joint',rate=FS*q) for q in FACTORS}
    for f0 in TONES:
        variants = {}
        native = {}
        for q in FACTORS:
            x = np.asarray(.1*np.sin(2*np.pi*f0*np.arange(6*N*q)/(FS*q)), dtype='f')
            if q==1:
                y = np.empty_like(x)
                stats = np.zeros(5,'u4')
                host(x,y,len(x),stats,np.zeros(1,'f'))
                assert stats[3]==0 and np.isfinite(y).all()
                variants['tracked'] = y
            y,res = calc(render,mats[q],x)
            assert res < 1e-10
            native[f'joint{q}'] = spectrum(y[4*N*q:5*N*q], f0)[2]
            variants[f'joint{q}'] = resample_poly(y,1,q,window=('kaiser',8.6)) if q>1 else y
        for name,z in variants.items():
            values = spectrum(z[4*N:5*N], f0)
            prior = spectrum(z[3*N:4*N], f0)
            yield [f0,name,math.gcd(FS,f0),*values,prior[2],native.get(name,values[2])]


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        rows = list(measure(Path(tmp)))
    with (HERE/'data/folding.csv').open('w') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow('hz model spacing_hz fundamental_v off_grid_norm_v level_dbc largest_hz largest_dbc eleventh_dbc earlier_dbc native_dbc'.split())
        w.writerows(rows)
    for i in range(0,len(rows),5):
        v=rows[i:i+5]
        print(v[0][0],*(round(r[5],2) for r in v),'пик',v[0][6],'Гц')
