"""Проверка порядка по амплитуде, прогноза ошибки и поведения при перегрузе."""
from pathlib import Path
import csv
import ctypes as ct
import subprocess
import tempfile
import wave
import numpy as np
from circuits import HERE, FS, muff, bd2

LEVELS = [2.,4.,8.,16.,32.,64.,128.,256.,512.,1000.,5000.,25000.,100000.,200000.]
CUTS = ['A|B|C','AB|C','A|BC']
RAW = HERE.parents[1]/'raw'/HERE.name


def compile_solver(folder):
    so=Path(folder)/'solver.so'
    subprocess.run(['cc','-std=c11','-O3','-ffp-contract=off','-Wall','-Wextra','-Werror',
                    '-shared','-fPIC',HERE/'solver.c','-o',so,'-lm'],check=True)
    fn=ct.CDLL(str(so)).run
    ptr=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
    fn.argtypes=[ct.c_int]*4+[np.ctypeslib.ndpointer(dtype=np.int32),ct.c_int]+[ptr]*4+[ct.c_int,ptr,ptr,ct.c_void_p]
    fn.restype=ct.c_int
    return fn


def signals():
    n=4800
    t=np.arange(n)/FS
    for hz in (100,1000,3000):
        yield str(hz),np.sin(2*np.pi*hz*t)
    w=np.sin(2*np.pi*997*t)+np.sin(2*np.pi*1379*t)
    yield 'two',w/np.max(abs(w))
    with wave.open(str(HERE.parents[1]/'samples/e_major_chord/e_major_dry.wav')) as f:
        assert f.getframerate()==FS and f.getsampwidth()==2 and f.getnchannels()==1
        w=np.frombuffer(f.readframes(n),'<i2').astype(float)
    w-=w.mean()
    yield 'chord',w/np.max(abs(w))


def rms(y):
    return np.linalg.norm(y)/np.sqrt(len(y))


class Model:
    def __init__(self, circuit, fn):
        self.fn=fn
        self.c=circuit
        self.nx=len(circuit.G)
        self.nq=len(circuit.V)
        a,b,self.law,self.hess,self.dc,self.rho=circuit.compile()
        self.a,self.b=(np.ascontiguousarray(np.roll(matrix,self.nq,axis=1)) for matrix in (a,b))
        a1,b1,n=np.cumsum(circuit.groups)
        self.cuts={k:np.array(v,np.int32) for k,v in zip(
            ['ABC',*CUTS],[[n],[a1,b1,n],[b1,n],[a1,n]])}

    def render(self, x, cut='ABC', kind=0, trace=None):
        peak=np.zeros(1)
        y=np.full(len(x),np.nan)
        e=self.cuts[cut]
        k=self.fn(self.nx,self.nq,self.c.out,kind,e,len(e),self.a,self.b,self.law,
                  x,len(x),y,peak,None if trace is None else trace.ctypes.data)
        if k<0:
            raise ValueError('Размерность модели')
        return y,k,peak[0]

    def predict(self, x):
        # Четыре столбца - линейная траектория и три коэффициента ошибки.
        u=np.zeros((self.nq+self.nx+1,4))
        prev=now=np.zeros((self.nx,4))
        y=np.empty((len(x),4))
        upper=[]
        for cut in CUTS:
            m=np.zeros((self.nq,self.nq))
            lo=0
            for end in self.cuts[cut]:
                m[lo:end,end:]=self.b[lo:end,end:self.nq]
                lo=end
            upper.append(m)
        upper=np.stack(upper)
        for k,value in enumerate(x):
            u[self.nq,0]=value
            u[self.nq+1:]=(4*now-prev)/3
            q=self.b@u[:,0]
            missing=-upper@(.5*self.hess*q*q)
            u[:self.nq,1:]=missing.T*(self.hess*q)[:,None]
            prev,now=now,self.a@u
            y[k]=now[self.c.out]
        return y


def main():
    RAW.mkdir(exist_ok=True,parents=True)
    with tempfile.TemporaryDirectory() as tmp, (RAW/'metrics.csv').open('w') as f:
        fn=compile_solver(tmp)
        w=csv.writer(f,lineterminator='\n')
        w.writerow('pedal signal uv cut mode samples ref_samples residual_v reference_rms_v rms_v peak_v estimated_v relative_forecast_error'.split())
        for pedal,circuit in [('Muff',muff()),('BD2',bd2())]:
            model=Model(circuit,fn)
            print(pedal,model.dc,model.rho,flush=True)
            for sig,x in signals():
                pred=model.predict(x)
                for uv in LEVELS:
                    level=uv*1e-6
                    ref,k0,res=model.render(x*level)
                    for cut,kind in [('ABC',2)]+[(c,k) for c in CUTS for k in (0,1)]:
                        y,k,peak=model.render(x*level,cut,kind)
                        row=[pedal,sig,uv,cut,['pass','correct','linear'][kind],k,k0,max(peak,res)]
                        forecast=pred[:,1+CUTS.index(cut)]*level**3 if kind==0 else None
                        success=k0==k==len(x)
                        err=y-ref
                        w.writerow(row+[rms(ref) if k0==len(x) else '',rms(err) if success else '',
                                       max(abs(err)) if success else '',rms(forecast) if kind==0 else '',
                                       rms(err-forecast)/rms(err) if success and kind==0 and rms(err)>0 else ''])
                f.flush()
                print(pedal,sig,flush=True)
    (HERE/'metrics.csv').write_bytes((RAW/'metrics.csv').read_bytes())


if __name__=='__main__':
    main()
