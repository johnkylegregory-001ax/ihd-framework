"""Symbolic audit: frozen versus relaxing information-state coordinates.

Conditional constitutive calculation, not a derived IHD microscopic law.
Requires sympy. Run: python state_relaxation.py
"""
from pathlib import Path
import json
import sympy as sp

n,n0,E0=sp.symbols('n n0 E0',positive=True)
xi=sp.symbols('xi',real=True)
u=sp.log(n/n0)/3+xi
energy=n*E0*sp.sqrt(sp.cosh(2*u))
eq={n:n0,xi:0}
en=sp.simplify(sp.diff(energy,n).subs(eq))
enn=sp.simplify(sp.diff(energy,n,2).subs(eq))
enxi=sp.simplify(sp.diff(energy,n,xi).subs(eq))
exixi=sp.simplify(sp.diff(energy,xi,2).subs(eq))
q_frozen=sp.simplify(n0*enn/en)
q_relaxed=sp.simplify(n0*(enn-enxi**2/exixi)/en)
relaxed_energy=sp.simplify(energy.subs(xi,-sp.log(n/n0)/3))
assert q_frozen==sp.Rational(2,9)
assert q_relaxed==0
assert relaxed_energy==n*E0
assert sp.simplify((n*sp.diff(energy,n)-energy).subs(eq))==0

# Linear relaxation of an internal state: tau xi_dot + xi = -b d/h.
tau,h=sp.symbols('tau h',positive=True)
omega,b,d=sp.symbols('omega b d',real=True)
dx=-b*d/(h*(1-sp.I*omega*tau))
Kf=sp.symbols('Kf',positive=True)
dp=Kf*d/n0+n0*b*dx
K=sp.simplify(dp*n0/d)
Delta=n0**2*b*b/h
assert sp.simplify(K-(Kf-Delta/(1-sp.I*omega*tau)))==0
assert sp.simplify(sp.limit(K,omega,0)-(Kf-Delta))==0
assert sp.simplify(sp.limit(K,omega,sp.oo)-Kf)==0
assert sp.simplify(sp.diff(K,omega).subs(omega,0)+sp.I*Delta*tau)==0

# Relaxation energy becomes internal heat in the stated thermodynamic closure.
Gamma,T,A=sp.symbols('Gamma T A',positive=True)
xi_dot=-Gamma*A
sigma_dot=Gamma*A*A/(n0*T)
assert sp.simplify(n0*T*sigma_dot+A*xi_dot)==0

# Growing perturbations test the Laplace response, not just real-frequency storage modulus.
growth=sp.symbols('growth',positive=True)
q_growth=sp.simplify((sp.Rational(2,9)-sp.Rational(2,9)/(1-sp.I*omega*tau)).subs(omega,sp.I*growth))
assert sp.simplify(q_growth-sp.Rational(2,9)*growth*tau/(1+growth*tau))==0

result={
 'frozen_compression_derivative':str(q_frozen),
 'fully_relaxed_compression_derivative':str(q_relaxed),
 'relaxed_energy_density':str(relaxed_energy),
 'growing_mode_compression_derivative':str(q_growth),
 'general_modulus':'K(omega)=K_frozen - DeltaK/(1-i omega tau)',
 'energy_accounting':'n T sigma_dot + energy_xi xi_dot = 0',
 'scope':'Fixed-geometry shell-state relaxation diagnostic; no microscopic generator, physical IHD charge, NETP normalization, or metric-source prediction supplied.'}
out=Path(__file__).resolve().parent
(out/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
