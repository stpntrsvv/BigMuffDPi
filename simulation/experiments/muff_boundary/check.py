"""Сравнивает независимый узловой расчёт по 25 переменным с приведённым ядром."""
import tempfile
from pathlib import Path
import numpy as np
from reference import matrix, load_reference, prepare_complete, operating_point, nonlinear_terms, OUTPUT


def nodal(pos, x):
    r = prepare_complete(pos,pos,.8,1/48000,integration_scale=1.5)
    v,dc = operating_point(pos,pos,.8,r.parameters)
    caps = r.capacitor_incidence
    old = now = caps.T@v
    y = np.empty(len(x))
    for idx,sample in enumerate(x):
        history = (4*now-old)/3
        b = r.source+r.input_vector*sample+caps@(r.capacitor_conductance*history)
        for _ in range(40):
            current,slope = nonlinear_terms(r.voltage@v,r.parameters,'hybrid',dc)
            residual = r.linear_matrix@v+r.injection@current-b
            jac = r.linear_matrix+(r.injection*slope)@r.voltage
            correction = np.linalg.solve(jac,residual)
            v -= correction
            if np.max(abs(correction)) < 1e-11:
                break
        else:
            raise RuntimeError(idx)
        y[idx] = v[OUTPUT]
        old,now = now,caps.T@v
    return y


with tempfile.TemporaryDirectory() as tmp:
    render=load_reference(Path(tmp))
    t=np.arange(960)/48000
    x=np.asarray(.025*np.sin(2*np.pi*440*t)+.006*np.sin(2*np.pi*971*t),dtype='f')
    for preset,pos in [('mid',.5),('max',1.)]:
        y=np.empty(len(x))
        peak=np.zeros(1)
        if render(*matrix(preset,'joint'),x,len(x),y,peak)!=len(x):
            raise RuntimeError(preset)
        err=np.max(abs(y-nodal(pos,x)))
        print(f'{preset}, максимум расхождения {err*1e6:.6f} мкВ')
        np.testing.assert_allclose(err,0,atol=1e-6)
