"""Независимые проверки производных, опорной схемы и таблиц статьи."""
from study import *
from reference import operating_point, prepare_complete, nonlinear_terms
from muff_multirate_model import Q1_NONLINEAR,SLOW_NODES,Q2_COLLECTOR,slow_step
from generate_port_multirate_fixture import slow_affine

sys.path.insert(0,str(ROOT/'simulation/experiments/tangent_split'))
from experiment import Model, compile_solver
from circuits import muff


def check_derivatives():
    with (HERE/'data/derivatives.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('tone port_v current_a G L9 L8 L3 L2 max_abs_S'.split())
        for tone in (.2,.5,.8):
            p=prepare_complete(.5,tone,.8,None).parameters
            v,q=operating_point(.5,tone,.8,p)
            slow,load=slow_affine(p,tone,.8,72000)
            hist=slow.incidence.T@v[np.r_[Q2_COLLECTOR,SLOW_NODES]]
            initial=np.r_[v[Q2_COLLECTOR],hist]
            def run(z):
                *_,cur,g=slow_step(slow,z[1:],q[Q1_NONLINEAR],z[0],True)
                return cur,g
            current,g=run(initial)
            d=nonlinear_terms(q,p,'hybrid',q)[1][Q1_NONLINEAR]
            jac=np.eye(2)+load['active_influence']*d
            L=load['current_state']+(load['current_active']*d)@np.linalg.solve(jac,load['active_state'])
            delta=1e-4
            fd=np.array([(run(initial+e*delta)[0]-run(initial-e*delta)[0])/(2*delta) for e in np.eye(5)])
            diff=max(abs(fd-np.r_[g,L]))
            assert diff<1e-10, (fd,g,L,diff)
            writer.writerow([tone,initial[0],current,g,*L,diff])


def full_comparison(tmp):
    solver=compile_solver(tmp)
    render=load_reference(tmp)
    full=Model(muff(.5),solver)
    joint=matrix('mid','joint')
    root=ROOT/'simulation/raw/g474_dwt/complete'
    with (HERE/'data/physical_reduction.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow('mv candidate reference rms_mv relative_pct max_mv'.split())
        for name,mv,x in signals(None):
            if name!='chord' or mv not in (.1,.2):
                continue
            x=np.asarray(x,dtype='f')
            z,n,_=full.render(x.astype(float))
            assert n==len(x)
            y,_=calc(render,joint,x)
            streams={'six':y}
            for key in ('linear','dynamic','ccm'):
                folder=root/f'capture_{key}_{int(mv*1000)}'
                assert b''.join((folder/f'in{i}.bin').read_bytes() for i in range(16))==x.tobytes()
                streams[key]=np.fromfile(folder/'output.f32','<f4').astype(float)
            np.testing.assert_array_equal(streams['ccm'],streams['dynamic'])
            for a,out in streams.items():
                for b,ref in [('ten',z),('six',y)]:
                    if a==b:
                        continue
                    err=out-ref
                    writer.writerow([int(mv*1000),a,b,rms(err)*1000,100*rms(err)/rms(ref),max(abs(err))*1000])


if __name__=='__main__':
    check_derivatives()
    with tempfile.TemporaryDirectory() as td:
        full_comparison(Path(td))
