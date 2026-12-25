"""Узловые уравнения двух схем. Напряжения отсчитываются от рабочей точки."""
from dataclasses import dataclass
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import root

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from muff_complete_model import prepare_complete, operating_point, OUTPUT

FS = 48000
VT = .0258649


@dataclass
class Circuit:
    G: np.ndarray  # проводимости без конденсаторов
    b: np.ndarray  # независимые источники
    e: np.ndarray  # возбуждение
    C: np.ndarray  # узловая матрица ёмкостей
    U: np.ndarray  # распределение токов
    V: np.ndarray  # напряжения нелинейных ветвей
    out: int
    groups: tuple
    laws: np.ndarray  # масштаб, прямой и обратный токи, коэффициент квадрата
    op: np.ndarray
    shift: object = 0.0

    def evaluate(self, q):
        scale, a, b, k = self.laws.T
        z = np.clip(q/scale, -150, 150)
        qp = np.maximum(q, 0)
        current = a*np.expm1(z) - b*np.expm1(-z) + k*qp**2
        slope = (a*np.exp(z)+b*np.exp(-z))/scale + 2*k*qp
        return current, slope

    def compile(self):
        q = self.V @ self.op + self.shift
        i, slope = self.evaluate(q)
        residual = np.max(abs(self.G @ self.op - self.b + self.U @ i))
        if residual > 1e-11:
            raise ValueError(f'Невязка покоя {residual} А')
        cap = 1.5*FS*self.C
        jac = self.G + cap + (self.U*slope) @ self.V
        # x = D u + T h - W r, h = (4 x_old - x_older)/3
        m = np.linalg.solve(jac, np.column_stack([self.e, cap, -self.U]))
        scale, a, b, k = self.laws.T
        if np.any((k != 0) & (abs(q) < 1e-8)):
            raise ValueError('Рабочая точка на изломе закона JFET')
        law = np.column_stack([q, scale, a*np.exp(q/scale), b*np.exp(-q/scale), k])
        hessian = (law[:,2]-law[:,3])/scale**2 + 2*k*(q>0)
        # Проверяем устойчивость линейной рекурсии двух слоёв BDF2.
        T = m[:,1:1+len(jac)]
        companion = np.block([[4*T/3, -T/3], [np.eye(len(T)), np.zeros_like(T)]])
        rho = np.max(abs(np.linalg.eigvals(companion)))
        if rho >= 1:
            raise ValueError(f'Радиус спектра {rho}')
        return np.ascontiguousarray(m), np.ascontiguousarray(self.V@m), law, hessian, residual, rho


def muff(pos=.5):
    r = prepare_complete(pos, pos, .8, None)
    op, _ = operating_point(pos, pos, .8, r.parameters)
    # Все четыре транзистора с обоими переходами. Q2 не линеаризован заранее.
    active = [0,1,3,4,5,6,7,8,9,10]
    pair = [(VT,10.025e-15,0,0), (VT,12e-15,0,0)]
    diode = [(1.9*VT,2e-9,2e-9,0)]
    laws = pair + pair + diode + pair + diode + pair
    cap = (r.capacitor_incidence*r.capacitance) @ r.capacitor_incidence.T
    return Circuit(r.linear_matrix,r.source,r.input_vector,cap,r.injection[:,active],
                   r.voltage[active],OUTPUT,(5,3,2),np.array(laws),op)


def bd2(gain=.5):
    # Фрагмент от источника перед C18 до коллектора Q12.
    # Узел drive задаётся сопротивлением источника 100 Ом.
    names = ('drive g10 s1 b9 a g11 f1 top mid low clip g14 s2 b12 b g13 f2 '
             'tone hi w lo').split()
    n = len(names)
    eye = np.eye(n)
    zero = np.zeros(n)
    fixed = {'0':0.,'supply':8.,'bias':4.}
    def row(node):
        return zero if node in fixed else eye[names.index(node)]
    def branch(a,b):
        return row(a)-row(b)
    G = np.zeros((n,n))
    C = np.zeros_like(G)
    dc = np.zeros(n)
    def resistor(a,b,r):
        d = branch(a,b)
        G[:] += np.outer(d,d)/r
        dc[:] -= d*(fixed.get(a,0)-fixed.get(b,0))/r
    def capacitor(a,b,c):
        d = branch(a,b)
        C[:] += c*np.outer(d,d)

    u, v, laws = [], [], []
    def law(injection, voltage, params):
        u.append(injection)
        v.append(voltage)
        laws.append(params)

    def jfet(d,g,s):
        # Два квадратичных тока задают симметричную канальную модель.
        for end, sign in [(s,1),(d,-1)]:
            law(sign*branch(d,s),branch(g,end),(1.,0.,0.,.003))
        capacitor(g,s,4e-12)
        capacitor(g,d,2e-12)

    def pnp(c,b):
        law(-row(b)/301-row(c)*300/301,-row(b),(VT,1e-14,0.,0.))
        law(row(c)-row(b)/6,branch(c,b),(VT,1e-14,0.,0.))
        capacitor(b,'supply',10e-12)
        capacitor(c,b,4e-12)

    resistor('drive','0',100)
    capacitor('drive','g10',100e-9)
    resistor('g10','bias',220e3)
    for first in [True, False]:
        gate,s,b,out,inv,f = (('g10','s1','b9','a','g11','f1') if first else
                              ('g14','s2','b12','b','g13','f2'))
        jfet(b,gate,s)
        jfet('supply',inv,s)
        pnp(out,b)
        resistor(s,'0',4700)
        resistor(b,'supply',2200)
        resistor(out,'0',2200)
        capacitor(b,out,47e-12 if first else 100e-12)
        capacitor(out,inv,47e-12 if first else 100e-12)
        resistor(inv,f,1500 if first else 2200)
        capacitor(f,'0',150e-9 if first else 1e-6)
        resistor(inv,out,(22e3 if first else 33e3)+250e3*gain)
        if first:
            capacitor('a','top',220e-12)
            resistor('top','clip',330e3)
            resistor('a','mid',100e3)
            capacitor('mid','clip',100e-9)
            capacitor('mid','low',47e-9)
            resistor('clip','low',1e6)
            resistor('low','0',15e3)
            law(row('clip'),row('clip'),(2*1.85*VT,2e-9,2e-9,0.))
            capacitor('clip','g14',2.2e-9)
            resistor('g14','bias',1e6)
    resistor('b','tone',5600)
    capacitor('b','tone',6.8e-9)
    capacitor('tone','0',5.6e-9)
    capacitor('tone','hi',18e-9)
    resistor('hi','w',5e3)
    resistor('w','lo',5e3)
    capacitor('lo','0',18e-9)
    resistor('w','0',100e3)
    # Константы напряжений приборов от источников и порогов не входят в V x.
    shift = np.array([1.2,1.2,1.2,1.2-8,8,0,0,1.2,1.2,1.2,1.2-8,8,0])
    model = Circuit(G,dc,row('drive')/100,C,np.array(u).T,np.array(v),
                    names.index('b'),(6,1,6),np.array(laws),zero)
    start = np.array([0,4,4.8,7.35,4,4,4,0,4,0,0,4,4.8,7.35,4,4,4,4,0,0,0.])
    def op_eq(x):
        i, slope = model.evaluate(model.V@x + shift)
        return G@x-dc+model.U@i, G+(model.U*slope)@model.V
    sol = root(op_eq,start,jac=True,tol=1e-11)
    if not sol.success:
        raise ValueError(sol.message)
    model.op=sol.x
    model.shift=shift
    return model


def ladder(r12=2200., r23=2200.):
    """Три RC-узла с шунтирующими диодными парами. Источник через 1 кОм."""
    u=np.eye(3)
    src=u[0]/1000.
    g=u/100000.+np.outer(src,u[0])
    for k,r in enumerate((r12,r23)):
        b=u[k]-u[k+1]
        g+=np.outer(b,b)/r
    c=np.diag([10e-9,22e-9,4.7e-9])
    laws=np.array([(1.9*VT,i,i,0.) for i in (2e-9,5e-9,1e-9)])
    return Circuit(g,np.zeros(3),src,c,u,u,2,(1,1,1),laws,np.zeros(3))
