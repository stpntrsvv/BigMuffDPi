"""Спектральные линии на выходе модели. Две частоты разделяют гармоники и их отражения."""
import csv
from pathlib import Path
import tempfile

import numpy as np
from scipy.signal import resample_poly, windows

from study import HERE, calc, load_reference, matrix
from run import compile_mode

FS = 48000
WINDOW = FS // 10
PEAK = 0.1


def spectrum(y, factor=1):
    # Срез 400–500 мс. При любой частоте дискретизации шаг спектра равен 10 Гц.
    x = y[4*WINDOW*factor:5*WINDOW*factor].astype(float)
    window = windows.hann(len(x), sym=False)
    return 2 * abs(np.fft.rfft(x * window)) / window.sum()


def measure(tmp):
    host = compile_mode(tmp, True, 'linear', dynamic=True, fast=True)
    coupled = load_reference(tmp)
    params = {q: matrix('mid', 'joint', rate=FS*q) for q in (1, 2, 4, 16)}
    for f0 in (2900, 3100):
        lines = {}
        for q, model in params.items():
            x = np.asarray(PEAK * np.sin(2*np.pi*f0*np.arange(6*WINDOW*q)/(FS*q)), dtype='f')
            if q == 1:
                y = np.empty_like(x)
                stats = np.zeros(5, 'u4')
                host(x, y, len(x), stats, np.zeros(1, 'f'))
                assert not stats[3] and np.isfinite(y).all()
                lines['tracked'] = spectrum(y)
            y, residual = calc(coupled, model, x)
            assert residual < 1e-10
            if q == 16:
                fine = spectrum(y, q)
            if q > 1:
                y = resample_poly(y, 1, q, window=('kaiser', 8.6))
            lines[f'joint{q}'] = spectrum(y)
        for order in (7, 9, 11, 13):
            original = order*f0
            observed = min(original, FS-original)
            assert observed % 10 == 0 and (original == observed or observed % f0)
            for tag, amps in lines.items():
                ref = amps[f0//10]
                peak = amps[observed//10]
                yield (f0, round(1000*PEAK), order, original, observed, tag, ref, peak,
                       20*np.log10(peak/ref), 20*np.log10(fine[original//10]/fine[f0//10]))


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        rows = list(measure(Path(tmp)))
    with (HERE/'data/spectrum.csv').open('w') as stream:
        w = csv.writer(stream, lineterminator='\n')
        w.writerow('hz mv order original_hz observed_hz model fundamental_v line_v line_dbc native16_dbc'.split())
        w.writerows(rows)
