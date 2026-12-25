"""Оценка раздельного вклада двух границ в приведённой схеме Маффа."""
import ctypes as ct
import csv
from pathlib import Path
import subprocess
import sys
import tempfile
import numpy as np
from run import HERE, ROOT, signals, rms, compile_mode
sys.path.insert(0,str(ROOT/'simulation'))
from muff_complete_model import prepare_complete, operating_point, nonlinear_terms, OUTPUT
from muff_frontend_model import Q2_BASE, Q2_DRIVE, Q2_COLLECTOR
from muff_multirate_model import SLOW_NODES, Q1_NONLINEAR, slow_step
from generate_port_multirate_fixture import slow_affine

ACTIVE = [0,3,5,8,9,10]


def matrix(preset, mode, *, tone=None, rate=48000):
    if isinstance(preset,str):
        pos = {'mid':.5,'max':1.}[preset]
    else:
        pos = float(preset)
    if tone is None:
        tone=pos
    r = prepare_complete(pos,tone,.8,1/rate,integration_scale=1.5)
    p = r.parameters
    v,q = operating_point(pos,tone,.8,p)
    i,d = nonlinear_terms(q,p,'hybrid',q)
    d[ACTIVE]=0
    i[ACTIVE]=0
    g = r.linear_matrix + (r.injection*d) @ r.voltage
    rhs = r.source-r.injection@(i-d*q)
    hist = r.capacitor_incidence*r.capacitor_conductance
    boundary = np.zeros_like(rhs)
    if mode in ('predicted','both','tracked','direct'):
        assert np.isclose(g[Q2_DRIVE,Q2_BASE],-1e-4)
        g[Q2_DRIVE,Q2_BASE]=0
        boundary[Q2_DRIVE]=1e-4
    if mode in ('frozen','both','tracked','direct','load_only','direct_load_only'):
        slow, data = slow_affine(p,tone,.8,1.5*rate)
        caps = slow.incidence.T @ v[np.r_[Q2_COLLECTOR,SLOW_NODES]]
        _,_,_,_,current,conductance = slow_step(slow,caps,q[Q1_NONLINEAR],v[Q2_COLLECTOR],True)
        feedback = np.zeros(4)
        if mode in ('direct','direct_load_only'):
            feedback=data['current_state']
        if mode in ('tracked','load_only'):
            # Производная тока нагрузки по истории четырёх конденсаторов.
            _,der = nonlinear_terms(q,p,'hybrid',q)
            slope = der[Q1_NONLINEAR]
            jac = np.eye(2)+data['active_influence']*slope
            dq = np.linalg.solve(jac,data['active_state'])
            feedback = data['current_state']+(data['current_active']*slope)@dq
        j = Q2_COLLECTOR
        g[j,j] += conductance - 1/39000 - r.capacitor_conductance[9]
        g[j,SLOW_NODES] = 0
        hist[j,9:] = -feedback
        rhs[j] -= current-conductance*v[j]-feedback@caps
    nodes = np.linalg.solve(g,np.column_stack([rhs,r.input_vector,boundary,hist,-r.injection[:,ACTIVE]]))
    a = np.vstack([r.voltage[ACTIVE]@nodes,r.capacitor_incidence.T@nodes,nodes[[Q2_BASE,OUTPUT]]])
    dc = np.r_[q[ACTIVE],r.capacitor_incidence.T@v,v[Q2_BASE],v[OUTPUT]]
    ii = nonlinear_terms(q,p,'hybrid',q)[0][ACTIVE]
    assert a.shape==(21,22)
    np.testing.assert_allclose(a@np.r_[1,0,v[Q2_BASE],dc[6:19],ii],dc,atol=1e-8,rtol=0)
    return a,dc


def load_reference(tmp):
    lib=tmp/'reference.so'
    subprocess.run(['cc','-std=c11','-O3','-ffp-contract=off','-Wall','-Werror','-shared','-fPIC',
                    HERE/'reference.c','-o',lib,'-lm'],check=True)
    render=ct.CDLL(str(lib)).render
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    render.argtypes=[ptr,ptr,np.ctypeslib.ndpointer(dtype=np.float32,flags='C_CONTIGUOUS'),ct.c_int,ptr,ptr]
    return render


def main(tmp,di):
    render=load_reference(tmp)
    path=HERE/('double_di.csv' if di else 'double.csv')
    with path.with_suffix('.tmp').open('w') as stream:
        w=csv.writer(stream,lineterminator='\n')
        w.writerow('preset signal peak_v mode vs n residual_v rms_mv relative_pct peak_mv index'.split())
        for preset in ('mid','max'):
            cpu=compile_mode(tmp,preset=='mid','linear')
            models={m:matrix(preset,m) for m in ('joint','predicted','frozen','both','tracked')}
            for name,v,x in signals(di):
                if di and (name!='DI' or v!=.25):
                    continue
                x=np.ascontiguousarray(x,dtype='f')
                ref={}
                for mode,(a,dc) in models.items():
                    y=np.empty(len(x))
                    peak=np.zeros(1)
                    k=render(a,dc,x,len(x),y,peak)
                    if k!=len(x):
                        raise RuntimeError((preset,name,v,mode,k))
                    ref[mode]=y
                    if mode=='joint':
                        continue
                    compare(w,preset,name,v,mode,'joint',ref,float(peak[0]))
                out=np.empty_like(x)
                stats=np.zeros(5,dtype=np.uint32)
                cpu(x,out,len(x),stats,np.zeros(1,dtype='f'))
                assert not stats[3] and np.isfinite(out).all()
                ref['firmware']=out
                for other in ('joint','both'):
                    compare(w,preset,name,v,'firmware',other,ref,'')
                print(preset,name,v,flush=True)
                stream.flush()
    path.with_suffix('.tmp').replace(path)


def compare(w,preset,name,v,mode,other,ref,peak):
    e=ref[mode]-ref[other]
    idx=int(np.argmax(abs(e)))
    w.writerow([preset,name,v,mode,other,len(e),peak,rms(e)*1000,100*rms(e)/rms(ref[other]),abs(e[idx])*1000,idx])


if __name__=='__main__':
    with tempfile.TemporaryDirectory() as tmp:
        main(Path(tmp),Path(sys.argv[1]) if len(sys.argv)>1 else None)
