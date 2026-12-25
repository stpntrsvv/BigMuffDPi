"""Контрольный опыт без передачи по SWD в процессе расчёта."""
import csv
from pathlib import Path
import numpy as np
from hashlib import sha256
from zlib import crc32

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[2]
RAW=ROOT/'simulation/raw/muff_stream'


def summarize():
    rows=[]
    for stem in ['fixed','hotl','hotr','hotanswer']:
        for mv in [100,200]:
            tag=f'{stem}{mv}'
            folder=RAW/tag
            if not (folder/'stats.bin').exists():
                continue
            frames=np.fromfile(folder/'ticks.bin','<u4')
            meta=(folder/'stats.bin').read_bytes()
            values=np.frombuffer(meta,'<u4')
            assert [crc32((folder/name).read_bytes()) for name in ['stim.bin','ticks.bin','periods.bin']]+[crc32(meta[:92])]==list(values[20:])
            who,hash_,idx,_,sha=(folder/'source.txt').read_text().split()
            assert sha256((folder/'stim.bin').read_bytes()).hexdigest()==sha
            assert not values[3:11].any() and values[16]==0 and len(frames)==6000
            assert values[0]==6000 and max(frames)==values[1] and sum(frames>113312)==values[2]
            rows.append([tag,who,idx,mv,len(frames),frames.mean(),max(frames),values[2],values[11],values[12],
                         max(frames[:375]),sum(frames[:375]>113312),hash_,sha,sha256((folder/'ram.bin').read_bytes()).hexdigest()])
    with (HERE/'controls.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow('tag stem start mv blocks mean maximum late conflicts pending first_peak first_late source_hash codes_hash image_hash'.split())
        w.writerows(rows)
    for r in rows:
        print(*r[:12])


if __name__=='__main__':
    summarize()
