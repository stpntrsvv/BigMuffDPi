"""Сводка по законченным сериям SRAM и сравнение выхода с совместным BDF2."""
import csv
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np

HERE = Path(__file__).resolve().parent
BUILD = HERE.parents[2] / 'build' / 'g474'
sys.path.insert(0, str(HERE.parent / 'muff_boundary'))
from reference import load_reference, matrix
from run import signals
sys.path.insert(0, str(HERE.parents[2] / 'scripts'))
from port_cycles import verify_capture

BUDGET = 113312
MODES = ('linear', 'hold', 'trend', 'dynamic', 'guard', 'split', 'ccm')


def load(folder, x):
    raw = b''.join((folder/f'in{i}.bin').read_bytes() for i in range(16))
    if raw != x.tobytes():
        raise ValueError(f'Различается вход в {folder}')
    t = np.loadtxt(folder/'cycles.csv', skiprows=1, dtype=int)
    s = np.loadtxt(folder/'stats.csv', delimiter=',', skiprows=1, dtype=int)
    if t.shape != (6000,) or s.shape != (16, 6) or t.min() < 1:
        raise ValueError(f'Не хватает измерений в {folder}')
    if not np.array_equal(s[:, 0], np.arange(1, 17)) or (np.diff(s[:, 5]) < 0).any():
        raise ValueError(f'Ошибка последовательности в {folder}')
    if np.any(s[:, 1:4]):
        raise ValueError(f'Сбой вычислений в {folder}')
    if folder.name.startswith('capture_'):
        verify_capture(folder)
        def joined(name):
            return b''.join((folder/f'{name}{i}.bin').read_bytes() for i in range(16))
        if (joined('out') != (folder/'output.f32').read_bytes()
                or joined('cycles') != t.astype('<u4').tobytes()
                or joined('stats') != s.astype('<u4').tobytes()):
            raise ValueError(f'Сводные данные не совпали с проверенными в {folder}')
    return t, s


def metrics(render, folders):
    rows, blocks, stats, checks = [], {}, [], []
    a, dc = matrix('mid', 'joint')
    for name, level, signal in signals(None):
        if name != 'chord':
            continue
        mv = round(level*1000)
        x = np.ascontiguousarray(signal, dtype='<f4')
        ref = np.empty(len(x))
        peak = np.zeros(1)
        if render(a, dc, x, len(x), ref, peak) != len(x) or not np.isfinite(ref).all():
            raise RuntimeError('Не сошёлся совместный расчёт')
        for test in ('cycles', 'capture'):
            for mode in MODES:
                label = f'{test}_{mode}_{mv}'
                folder = BUILD / label
                if label not in folders:
                    continue
                t, s = load(folder, x)
                stats.extend([[label, *v] for v in s.tolist()])
                blocks[label] = t
                image_hash = sha256((folder/'ram.bin').read_bytes()).hexdigest()
                quality = ['', '', '', '']
                if test == 'capture':
                    y = np.fromfile(folder/'output.f32', '<f4')
                    if y.shape != ref.shape or not np.isfinite(y).all():
                        raise ValueError(f'Повреждён выход в {folder}')
                    for i in range(16):
                        crc = np.fromfile(folder/f'crc{i}.bin', '<u4')
                        checks.append([label,i+1,*[f'{v:08x}' for v in crc]])
                    err = y-ref
                    quality = [1000*np.sqrt(np.mean(err**2)), 1000*np.max(abs(err)),
                               100*np.linalg.norm(err)/np.linalg.norm(ref),
                               sha256(y.tobytes()).hexdigest()]
                rows.append([test, mode, mv, t.size, t.mean(), int(np.sort(t)[5939]),
                             t.max(), t.argmax(), BUDGET-t.max(), (t>BUDGET).sum(),
                             s[-1, 1], s[:, 3].sum(), s[:, 4].sum(), s[-1, 5],
                             *quality, image_hash])
    if set(blocks) != set(folders):
        raise ValueError('Проверьте названия серий')
    write('metrics.csv', 'test mode mv blocks mean p99 maximum worst_index spare overruns resets nonfinite clips adaptive rms_mv peak_mv relative_pct output_sha256 ram_sha256'.split(), rows)
    if checks:
        write('crc.csv', 'series chunk input output cycles stats'.split(), checks)
    write('cycles.csv', list(blocks), zip(*blocks.values()))
    write('stats.csv', 'series chunk resets fault nonfinite clips adaptive'.split(), stats)


def write(filename, header, data):
    with (HERE/filename).open('w') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(header)
        w.writerows(data)


if __name__ == '__main__':
    folders = (HERE/'series.txt').read_text().split()
    with TemporaryDirectory() as tmp:
        metrics(load_reference(Path(tmp)), folders)
