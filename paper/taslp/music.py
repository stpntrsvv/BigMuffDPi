"""Спектральная ошибка гитарных партий относительно совместного решения при 48 кГц."""
import argparse
import csv
from pathlib import Path
import sys
import tempfile
import numpy as np
from scipy.signal.windows import hann

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT/'paper/muff'))
from guitars import load, sources, matrix, load_reference, compile_mode

FS, FRAME, HOP = 48000, 1920, 480
BANDS = ((50, 1000), (1000, 5000), (5000, 20000))
FIELDS = ('id sha256 rate samples mv mode frames rms_mv adaptive '
          'band_lo_hz band_hi_hz numerator denominator sc_pct').split()


def magnitudes(x, window, batch=256):
    half = FRAME//2
    frames = (len(x)+HOP-1)//HOP
    for start in range(0, frames, batch):
        end = min(start+batch, frames)
        left, right = start*HOP-half, (end-1)*HOP+half
        z = x[max(0, left):min(len(x), right)]
        z = np.pad(z, (max(0, -left), max(0, right-len(x))))
        block = np.lib.stride_tricks.sliding_window_view(z, FRAME)[::HOP]
        assert len(block) == end-start
        yield np.abs(np.fft.rfft(block*window, axis=1))


def compare(ref, test):
    window = hann(FRAME, sym=False)
    bins = [slice(lo*FRAME//FS, hi*FRAME//FS) for lo,hi in BANDS]
    assert all(f*FRAME % FS == 0 for band in BANDS for f in band)
    energies = np.zeros((len(BANDS), 2))
    frames = 0
    for a,b in zip(magnitudes(ref, window), magnitudes(test, window), strict=True):
        frames += len(a)
        e = b-a
        for i,part in enumerate(bins):
            energies[i,0] += np.sum(e[:,part]**2)
            energies[i,1] += np.sum(a[:,part]**2)
    assert frames == (len(ref)+HOP-1)//HOP
    assert np.isfinite(energies).all() and np.all(energies[:,1] > 0)
    return frames, np.vstack((energies.sum(axis=0), energies))


def evaluate(tmp, public_only):
    render = load_reference(tmp)
    params = matrix('mid', 'joint')
    engines = {mode: compile_mode(tmp, True, 'linear', mode=='tracked', True)
               for mode in ('frozen','tracked')}
    inputs = {'chord': ROOT/'simulation/samples/e_major_chord/e_major_dry.wav'}
    if not public_only:
        inputs.update(sources())
        with (ROOT/'paper/muff/data/guitars.csv').open() as src:
            prior = {(r['id'],int(r['mv']),r['mode']):r for r in csv.DictReader(src)}
    for name,path in inputs.items():
        dry,rate,digest = load(path)
        if name!='chord' and digest != prior[name,100,'frozen']['sha256']:
            raise ValueError(f'Исходная запись {name} отличается от использованной в статье')
        for mv in (100,200):
            x = np.asarray(dry*(mv/1000), dtype='f')
            ref = np.empty(len(x))
            residual = np.zeros(1)
            n = render(*params,x,len(x),ref,residual)
            if n != len(x) or not np.isfinite(ref).all() or residual[0] >= 1e-10:
                raise RuntimeError((name,mv,n,residual[0]))
            for mode,engine in engines.items():
                y = np.empty_like(x)
                stats = np.zeros(5,'u4')
                engine(x,y,len(x),stats,np.zeros(1,'f'))
                if stats[3] or not np.isfinite(y).all():
                    raise RuntimeError((name,mv,mode,stats[3]))
                rms_mv = 1000*np.sqrt(np.mean((y-ref)**2))
                if name!='chord':
                    prev = prior[name,mv,mode]
                    assert int(prev['samples'])==n and int(prev['rate'])==rate
                count,energies = compare(ref,y)
                for (lo,hi),(num,den) in zip(((50,20000),*BANDS),energies,strict=True):
                    yield [name,digest,rate,n,mv,mode,count,rms_mv,stats[4],
                           lo,hi,num,den,100*np.sqrt(num/den)]
                print(name,mv,mode,'средняя квадратическая ошибка, мВ',round(rms_mv,4),
                      file=sys.stderr,flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public-only', action='store_true',
                   help='Рассчитать только тестовый аккорд и вывести CSV в stdout')
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        rows = list(evaluate(Path(tmp), args.public_only))
    if args.public_only:
        csv.writer(sys.stdout,lineterminator='\n').writerows([FIELDS,*rows])
    else:
        (HERE/'data').mkdir(exist_ok=True)
        with (HERE/'data/music.csv').open('w') as out:
            csv.writer(out,lineterminator='\n').writerows([FIELDS,*rows])


if __name__=='__main__':
    main()
