"""Сверка результатов аудиоэкспериментов с первичными измерениями."""
import csv
import hashlib
from pathlib import Path
import numpy as np
from scipy.io import wavfile

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/'muff/data'


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def magnitude():
    records = rows(HERE/'data/music.csv')
    previous = {(x['id'],x['mv'],x['mode']):x for x in rows(BASE/'guitars.csv')}
    assert len(records)==80
    table={}
    for row in records:
        key=row['id'],row['mv'],row['mode']
        if row['id']!='chord':
            old=previous[key]
            assert row['sha256']==old['sha256']
            np.testing.assert_allclose(float(row['rms_mv']),float(old['rms_mv']),rtol=1e-7)
        assert int(row['frames'])==(int(row['samples'])+479)//480
        en=np.array([float(row[k]) for k in ('numerator','denominator')])
        assert np.all(en>0)
        np.testing.assert_allclose(100*np.sqrt(en[0]/en[1]),float(row['sc_pct']))
        band=int(row['band_lo_hz']),int(row['band_hi_hz'])
        table.setdefault(key,{})[band]=en
    assert len(table)==20
    for value in table.values():
        np.testing.assert_allclose(value[50,20000],value[50,1000]+value[1000,5000]+value[5000,20000])
    for band,expected in [((50,20000),3.31),((50,1000),5.58),((1000,5000),2.20),((5000,20000),1.61)]:
        ratios=[]
        for name in ('chord','l','r','answer','DI'):
            for mv in ('100','200'):
                e0=table[name,mv,'frozen'][band]
                e1=table[name,mv,'tracked'][band]
                assert e0[1]==e1[1]
                ratios.append(np.sqrt(e0[0]/e1[0]))
        assert min(ratios)>1 and round(float(np.median(ratios)),2)==expected
    print('Сверены 10 пар для четырёх диапазонов STFT.')


def imd():
    data=rows(HERE/'data/imd.csv')
    assert len(data)==24
    for mv,model,e2,e3 in [(100,'frozen',1.605,2.197),(100,'tracked',1.661,1.265),
                            (200,'frozen',3.276,1.666),(200,'tracked',3.407,1.223)]:
        for order,expected in [(2,e2),(3,e3)]:
            lines={}
            for r in data:
                if (int(r['mv']),r['model'],int(r['order']))!=(mv,model,order):
                    continue
                m,n=int(r['m']),int(r['n'])
                hz=int(r['hz'])
                assert hz==997*m+1379*n and abs(m)+abs(n)==order
                def z(name):
                    return complex(float(r[name+'_real_v']),float(r[name+'_imag_v']))
                error=1000*abs(z('model')-z('joint'))
                np.testing.assert_allclose(error,float(r['peak_error_mv']))
                lines[hz]=error**2/2
            assert set(lines)==({382,2376} if order==2 else {615,1761,3373,3755})
            if order==2:
                assert lines[382]/sum(lines.values())>=.88
            assert round(np.sqrt(sum(lines.values())),3)==expected
    print('Сверены 24 комплексные амплитуды интермодуляции.')


def folding():
    data=rows(HERE/'data/folding.csv')
    assert len(data)==40
    old={(int(r['hz']),r['model']):float(r['line_dbc']) for r in rows(BASE/'spectrum.csv') if r['order']=='11'}
    levels={}
    for r in data:
        f=int(r['hz'])
        assert np.gcd(f,48000)==int(r['spacing_hz'])
        assert 0<int(r['largest_hz'])<=20000 and int(r['largest_hz'])%f
        val=20*np.log10(float(r['off_grid_norm_v'])/float(r['fundamental_v']))
        np.testing.assert_allclose(val,float(r['level_dbc']))
        assert abs(val-float(r['earlier_dbc']))<.1
        levels[f,r['model']]=val
        if f in (2900,3100):
            np.testing.assert_allclose(float(r['eleventh_dbc']),old[f,r['model']],atol=.005)
        if f==4100 and r['model']=='joint16':
            assert int(r['largest_hz'])==19300 and float(r['native_dbc'])< -150 and round(val,1)==-68.9
    v=np.array([[levels[f,m] for m in ('tracked','joint1','joint2','joint4','joint16')]
                for f in sorted({h for h,_ in levels})])
    assert v.shape==(8,5) and np.max(np.abs(v[:,0]-v[:,1]))<1.
    np.testing.assert_array_equal(np.round(np.median(v[:,1,None]-v[:,2:],axis=0),1),[22.3,50.1,53.5])
    print('Сверены 40 спектров, уровни отдельных линий и медианы по восьми тонам.')


def audio():
    sequence=[]
    records=rows(HERE/'audio/levels.csv')
    assert [r['name'] for r in records]==['Dry','Joint100','Frozen100','Tracked100','Joint200','Frozen200','Tracked200']
    assert len({r['gain_per_volt'] for r in records[1:]})==1
    for i,r in enumerate(records):
        p=HERE/'audio'/(r['name']+'.wav')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==r['sha256']
        fs,x=wavfile.read(p)
        assert x.shape==(192000,) and x.dtype==np.int16 and fs==48000
        assert int(r['peak_pcm16'])==abs(x).max()<32767
        if i:
            sequence.append(np.zeros(24000,dtype=np.int16))
        assert float(r['start_s'])==i*4.5
        sequence.append(x)
    fs,x=wavfile.read(HERE/'audio/Comparison.wav')
    assert fs==48000
    np.testing.assert_array_equal(x,np.concatenate(sequence))
    print('Сверены семь аудиопримеров и их последовательность длительностью 31,5 с.')


if __name__=='__main__':
    for check in (magnitude,imd,folding,audio):
        check()
