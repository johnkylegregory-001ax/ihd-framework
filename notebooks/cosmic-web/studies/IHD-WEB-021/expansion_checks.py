"""Restore the inspected IHD background and clock identities; no scalar/shear fit."""
from pathlib import Path
import json
import numpy as np
from scipy.optimize import brentq
import sympy as sp

ROOT=Path(__file__).resolve().parent
H0=67.8134755
OM=.307546469
OR=.00009
L=73.9474
checks=[]
def check(name,value,tolerance):
    checks.append({'name':name,'error':float(value),'tolerance':tolerance})
    assert value<tolerance,name
def F(d): return 1-(np.arctanh(d)+d)/L
alpha=brentq(lambda a:a*F(np.sqrt(a/(1+a)))-(1-OM-OR),.6,.9,xtol=1e-14)
def background(n):
    m=OM*np.exp(-3*n);r=OR*np.exp(-4*n)
    u=brentq(lambda x:x-m-r-alpha*F(np.sqrt(alpha/(alpha+x))),m+r,m+r+alpha,xtol=1e-13)
    d=np.sqrt(alpha/(alpha+u))
    eh=(3*m+4*r)/(2*u-alpha*d*(2-d*d)/L)
    return u,d,eh,m,r

check('present normalization',abs(background(0)[0]-1),1e-12)
check('published active alpha reproduced',abs(alpha-.7057919951),2e-11)
rows=[]
for z in [0,.5,1,2]:
    n=-np.log1p(z);u,d,eh,m,r=background(n)
    dn=1e-4
    # Independent five-point derivative of the numerically solved implicit background.
    def logh(x): return .5*np.log(background(x)[0])
    derivative=(logh(n-2*dn)-8*logh(n-dn)+8*logh(n+dn)-logh(n+2*dn))/(12*dn)
    check(f'implicit H derivative z={z}',abs(derivative+eh),1e-8)
    check(f'Friedmann residual z={z}',abs(u-m-r-alpha*F(d)),1e-11)
    rows.append({'z':z,'H_km_s_Mpc':H0*np.sqrt(u),'epsilon_H':eh,'Delta':d,'f_prime':d*eh/L})

# Independent symbolic clock/partition checks. g is gamma_I; f and C are functions.
e,xstar,xm=sp.symbols('epsilon_H chi_star chi_M')
B=3-e+(e-xstar+xm)
assert sp.simplify(B-(3-xstar+xm))==0
n=sp.symbols('N');f=sp.Function('f')(n);C=sp.Function('C')(n);gam=sp.Function('gamma')(n)
expr=sp.diff(f*(1-C),n).subs(sp.diff(C,n),-gam*C)
assert sp.simplify(expr-(sp.diff(f,n)*(1-C)+f*gam*C))==0
gamma=29/(50*np.log(24))
result={'study':'IHD-WEB-021','status':'Expansion-first restoration; scalar extension paused; no shear evolution computed',
 'branch':'IHD_THEORY_R10P2 bridge-normalized background; NOT IHD_REDSHIFT_SOP_FROZEN',
 'parameters':{'H0':H0,'Omega_m0':OM,'Omega_r0':OR,'L_log':L,'alpha_I':alpha},
 'frozen_sop_unchanged':{'H0':67.777941,'Omega_m0':.307511457,'Omega_I0':.692398543,'Omega_r0':.00009},
 'rows':rows,'archived_benchmark_only':{'gamma_I':gamma,'C_after_one_efold':np.exp(-gamma),'decohered_fraction_of_accessible_after_one_efold':-np.expm1(-gamma)},
 'numeric_checks':checks,'symbolic_checks':['N-clock inertia cancellation','decoherence fraction product rule']}
(ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
