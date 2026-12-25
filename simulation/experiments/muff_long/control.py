"""Сверка времени на том же отрезке без пополнения очереди по SWD."""
from pathlib import Path
import sys
import hashlib
import numpy as np

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
sys.path.insert(0,str(HERE.parent/'muff_stream'))
sys.path.insert(0,str(ROOT/'paper/muff'))
from guitars import load, sources
from stream import RAW, prepare, collect


def create(tag, stem, mv, start):
    path=RAW/tag
    x,_,sha=load(sources()[stem])
    samples=x[start:start+12000]
    if len(samples)!=12000:
        raise ValueError('Неверное смещение')
    prepare(path,mv)
    y=np.asarray(np.rint(2048+samples*(mv*.001*4095/3.3)),dtype='<u2')
    y.tofile(path/'stim.bin')
    (path/'source.txt').write_text(f'{stem} {sha} {start} {mv} {hashlib.sha256(y).hexdigest()}\n')


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('tag')
    p.add_argument('--stem',choices=('l','r','answer'),default='l')
    p.add_argument('--mv',choices=(100,200),type=int,default=200)
    p.add_argument('--start',type=int,default=4320000)
    a=p.parse_args()
    if not a.tag.isalnum():
        raise ValueError('Неверная метка')
    create(a.tag,a.stem,a.mv,a.start)
