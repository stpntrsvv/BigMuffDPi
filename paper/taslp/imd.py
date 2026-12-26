"""Двухтональный тест. Измеряем ошибку воспроизведения продуктов интермодуляции."""
import csv
from pathlib import Path
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / 'paper/muff'))
sys.path.insert(0, str(ROOT / 'simulation/experiments/muff_boundary'))
from study import calc, load_reference, matrix
from run import compile_mode

FS = 48000
F1, F2 = 997, 1379
# Частоты |m*f1+n*f2| без гармоник самих входных тонов.
PAIRS = ((-1, 1), (1, 1), (2, -1), (-1, 2), (2, 1), (1, 2))
BINS = np.array([m*F1 + n*F2 for m, n in PAIRS])
ORDER = np.array([abs(m) + abs(n) for m, n in PAIRS])
assert len(set(BINS)) == len(BINS) and np.all((BINS > 0) & (BINS < FS//2))
assert not np.any((BINS % F1 == 0) | (BINS % F2 == 0))


def coefficients(y):
    # Прямоугольное окно 1 с даёт шаг 1 Гц. Коэффициенты задают пиковые амплитуды.
    assert len(y) == FS
    return (2.0 / FS) * np.fft.rfft(y.astype(float))[BINS]


def extract(y):
    z = coefficients(y[4*FS:5*FS])
    drift = np.abs(z - coefficients(y[3*FS:4*FS]))
    # Сверка с независимыми проекциями на синус и косинус.
    t = np.arange(FS) / FS
    for f, value in zip(BINS, z):
        direct = 2.0 * np.mean(y[-FS:] * np.exp(-2j*np.pi*f*t))
        np.testing.assert_allclose(direct, value, rtol=1e-9, atol=1e-12)
    return z, drift


def measure(tmp):
    ref = load_reference(tmp)
    joint = matrix('mid', 'joint')
    solvers = {name: compile_mode(tmp, True, 'linear', dynamic=flag, fast=True)
               for name, flag in [('frozen', False), ('tracked', True)]}
    t = np.arange(FS) / FS
    pair = np.sin(2*np.pi*F1*t) + np.sin(2*np.pi*F2*t)
    for mv in (100, 200):
        x = np.tile(pair / np.max(np.abs(pair)) * mv * .001, 5).astype('f')
        assert max(np.abs(coefficients(x[:FS]))) < 1e-9
        target, residual = calc(ref, joint, x)
        assert residual < 1e-10
        reference, ref_drift = extract(target)
        for name, solve in solvers.items():
            output = np.empty_like(x)
            stats = np.zeros(5, 'u4')
            solve(x, output, len(x), stats, np.zeros(1, 'f'))
            assert stats[3] == 0 and np.isfinite(output).all()
            observed, drift = extract(output)
            errors = np.abs(observed - reference)*1e3
            for k, (m, n) in enumerate(PAIRS):
                yield (mv, name, ORDER[k], m, n, BINS[k],
                       reference[k].real, reference[k].imag, observed[k].real,
                       observed[k].imag, errors[k], ref_drift[k]*1e6, drift[k]*1e6)
            rms = [np.linalg.norm(errors[ORDER == order]) / np.sqrt(2) for order in (2, 3)]
            print(mv, name, 'СКО по группам, мВ', *[round(v, 5) for v in rms])


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        rows = list(measure(Path(tmp)))
    assert len(rows) == 24
    (HERE/'data').mkdir(exist_ok=True)
    with (HERE/'data/imd.csv').open('w', newline='') as f:
        w = csv.writer(f, lineterminator='\n')
        w.writerow(('mv model order m n hz joint_real_v joint_imag_v model_real_v '
                    'model_imag_v peak_error_mv joint_drift_uv model_drift_uv').split())
        w.writerows(rows)
