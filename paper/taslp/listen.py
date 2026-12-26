"""Аудиопримеры на одном аккорде. Записи с ядра STM32 и связанное решение."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
import tempfile
import numpy as np
from scipy.io import wavfile

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
sys.path.insert(0,str(HERE.parent/'muff'))
from study import load_reference, matrix, calc
from run import signals

FS=48000
OUT=HERE/'audio'
DATA=ROOT/'simulation/raw/g474_dwt/complete'
LEVELS=(100,200)


def collect(tmp):
    fn=load_reference(tmp)
    params=matrix('mid','joint')
    with (ROOT/'simulation/experiments/g474_dwt/metrics.csv').open() as f:
        hashes={(r['mode'],int(r['mv'])): r['output_sha256'] for r in csv.DictReader(f) if r['test']=='capture'}
    samples={}
    for name,level,x in signals(None):
        mv=round(1000*level)
        if name!='chord' or mv not in LEVELS:
            continue
        stimulus=np.array(x,dtype='<f4')
        samples.setdefault('Dry',stimulus.astype(float))
        samples[f'Joint{mv}']=calc(fn,params,stimulus)[0]
        for key,label in [('linear','Frozen'),('ccm','Tracked')]:
            d=DATA/f'capture_{key}_{mv}'
            assert b''.join((d/f'in{i}.bin').read_bytes() for i in range(16))==stimulus.tobytes()
            data=(d/'output.f32').read_bytes()
            assert sha256(data).hexdigest()==hashes[key,mv]
            samples[f'{label}{mv}']=np.frombuffer(data,'<f4').astype(float)
    return samples


def main():
    OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        samples=collect(Path(tmp))
    assert len(samples)==7
    # Общий коэффициент для шести выходных файлов сохраняет отношения амплитуд.
    gain=.8/max(abs(x).max() for k,x in samples.items() if k!='Dry')
    preview=[]
    with (OUT/'levels.csv').open('w') as f:
        wr=csv.writer(f,lineterminator='\n')
        wr.writerow('name start_s gain_per_volt peak_pcm16 sha256'.split())
        for index,(name,x) in enumerate(samples.items()):
            g=gain if name!='Dry' else .8/abs(x).max()
            assert len(x)==4*FS and np.isfinite(x).all() and max(abs(g*x))<.81
            pcm=np.rint(g*x*32767).astype('<i2')
            path=OUT/(name+'.wav')
            wavfile.write(path,FS,pcm)
            wr.writerow([name,4.5*index,g,int(abs(pcm).max()),sha256(path.read_bytes()).hexdigest()])
            if index: preview.append(np.zeros(FS//2,dtype='<i2'))
            preview.append(pcm)
    wavfile.write(OUT/'Comparison.wav',FS,np.concatenate(preview))


if __name__=='__main__':
    main()
