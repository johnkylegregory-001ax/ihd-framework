"""WEB-008: forced solutions, constitutive ODE, and coupled dust modes.
Analytic/control calculations only; no new fit or IHD background integration.
Run with numpy, scipy, sympy, matplotlib.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sy
from scipy.integrate import solve_ivp, quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks=[]
def check(name, condition):
    assert bool(condition),name
    checks.append(name)

t,n,q,n0,e0,C0=sy.symbols('t n q n0 e0 C0',positive=True)
energy=C0+e0*n0/(1+q)*(n/n0)**(1+q)
check('constant-compressibility constitutive solution',sy.simplify(n*sy.diff(energy,n,2)/sy.diff(energy,n)-q)==0)
pressure=sy.simplify(n*sy.diff(energy,n)-energy)
check('constant floor pressure relation',sy.simplify(pressure-q*energy+(1+q)*C0)==0)
check('dust plus constant limit',sy.simplify(energy.subs(q,0)-(C0+e0*n))==0)
check('zero-pressure fixes additive constant',sy.simplify(pressure.subs(q,0)+C0)==0)
# Variable q(n)=beta*n/n0: independent numerical constitutive solution.
beta=.02
enerfun=lambda nn: .7+np.exp(-beta)*np.expm1(beta*nn)/beta
epfun=lambda nn: np.exp(beta*(nn-1))
solc=solve_ivp(lambda nn,y:[y[1],beta*y[1]],(.1,8),[enerfun(.1),epfun(.1)],rtol=2e-12,atol=2e-13,dense_output=True)
ngrid=np.geomspace(.1,8,70)
constitutive_error=float(np.max(abs(solc.sol(ngrid)[0]-enerfun(ngrid))))
check('variable-compressibility quadrature versus ODE',constitutive_error<1e-9)

# Constant coefficient particular solutions, including both simple resonances.
def Lop(y):return sy.diff(y,t,2)+sy.diff(y,t)/2-sy.Rational(3,2)*y
for sigma in [sy.Rational(3,10),sy.Integer(1),-sy.Rational(3,2)]:
    den=sigma**2+sigma/2-sy.Rational(3,2)
    yp=sy.exp(sigma*t)/den if den!=0 else t*sy.exp(sigma*t)/(2*sigma+sy.Rational(1,2))
    check('particular solution for exponent '+str(sigma),sy.simplify(Lop(yp)-sy.exp(sigma*t))==0)
check('double-root resonant particular solution',sy.simplify(sy.diff(t*t*sy.exp(-t)/2,t,2)+2*sy.diff(t*t*sy.exp(-t)/2,t)+t*t*sy.exp(-t)/2-sy.exp(-t))==0)

# Variable-coefficient Green solution compared with direct forced evolution.
P=lambda z:.5+.1*np.sin(z)
Q=lambda z:1.5+.1*np.cos(z)
S=lambda z:np.exp(.2*z)
def rhs(z,y):return [y[1],-P(z)*y[1]+Q(z)*y[0],y[3],-P(z)*y[3]+Q(z)*y[2],y[5],-P(z)*y[5]+Q(z)*y[4]+S(z)]
sol=solve_ivp(rhs,(0,2),[1,0,0,1,0,0],rtol=2e-12,atol=1e-13,dense_output=True)
times=np.linspace(0,2,35)
vals=sol.sol(times); W=vals[0]*vals[3]-vals[1]*vals[2]
Wexact=np.exp(-.5*times-.1*(1-np.cos(times)))
check('Abel identity for variable-coefficient basis',np.max(abs(W-Wexact))<2e-10)
def G(z,s):
    yz=sol.sol(z); ys=sol.sol(s)
    return (ys[0]*yz[2]-ys[2]*yz[0])/np.exp(-.5*s-.1*(1-np.cos(s)))
yg=np.array([quad(lambda ss:G(z,ss)*S(ss),0,z,epsabs=2e-11,epsrel=2e-11)[0] for z in times])
green_error=float(np.max(abs(yg-vals[4])))
check('retarded quadrature versus forced ODE',green_error<2e-9)
check('Green function vanishes at source event',max(abs(G(z,z)) for z in times)==0)

# Matter-era two-component response, same total mean for both IC choices.
OB=.04828194966393781; OM=.307511457
fb=OB/OM; fc=1-fb
Bb=1.5*fb; BC=1.5*fc
T=np.log(10)
def rhsdust(z,y,J=0):
    db,vb,dc,vc=y
    grav=Bb*db+BC*dc
    return [vb,-.5*vb+grav,vc,-.5*vc+grav-J*dc]
solzero=solve_ivp(rhsdust,(0,T),[1,1,0,0],rtol=2e-12,atol=2e-13,dense_output=True)
soltrack=solve_ivp(rhsdust,(0,T),[1,1,1,1],rtol=2e-12,atol=2e-13,dense_output=True)
ts=np.linspace(0,T,250); xx=np.exp(ts)
relative=-3+2/np.sqrt(xx)
db=fb*xx-fc*relative; dc=fb*xx+fb*relative
analytic=np.array([db,fb*xx+fc/np.sqrt(xx),dc,fb*xx-fb/np.sqrt(xx)])
dust_error=float(np.max(abs(solzero.sol(ts)-analytic)))
check('two-fluid zero-seed exact solution',dust_error<1e-9)
tot=fb*solzero.sol(ts)[0]+fc*solzero.sol(ts)[2]
check('persistent total-source amplitude deficit',np.max(abs(tot/xx-fb))<1e-11)
check('tracking solution recovers full reference',np.max(abs(soltrack.sol(ts)[0]/xx-1))<1e-10 and np.max(abs(soltrack.sol(ts)[2]/xx-1))<1e-10)
check('relative density solves free decaying-velocity equation',sy.simplify(sy.diff(-3+2*sy.exp(-t/2),t,2)+sy.diff(-3+2*sy.exp(-t/2),t)/2)==0)

# Frozen-coefficient collective roots: pressure J=q_s K^2.
def growing(J):
    disc=np.sqrt((J-1.5)**2+4*Bb*J)
    up=.5*(1.5-J+disc) if J<=1.5 else 2*Bb*J/(disc+J-1.5)
    sg=(-.5+np.sqrt(.25+4*up))/2
    ratio=Bb/(up+J-BC)  # stable equivalent of (up-Bb)/BC
    return up,sg,ratio
Js=np.geomspace(1e-7,1e5,140)
egerrors=[]
for J in Js:
    M=np.array([[0,1,0,0],[Bb,-.5,BC,0],[0,0,0,1],[Bb,0,BC-J,-.5]])
    egerrors.append(abs(np.max(np.linalg.eigvals(M).real)-growing(J)[1]))
check('collective dispersion versus four-dimensional evolution',max(egerrors)<1e-10)
check('cold growing eigenvector tracks baryons',abs(growing(0)[1]-1)<1e-14 and abs(growing(0)[2]-1)<1e-14)
check('high-pressure growth tends to baryon-only rate',abs(growing(1e8)[1]-(-.5+np.sqrt(.25+4*Bb))/2)<1e-8)

# Inverse target source: cannot repair a different operator by IC changes alone.
D=sy.exp(t)
check('inverse missing-source identity',sy.simplify(sy.diff(D,t,2)+sy.diff(D,t)/2-sy.Rational(3,2)*sy.Symbol('f')*D-sy.Rational(3,2)*(1-sy.Symbol('f'))*D)==0)
# Single-channel occupation construction is inverse matching, not derived kinetics.
a=np.geomspace(.1,1,200)
carrier=.2/a; omega=np.sqrt(carrier**2+carrier**-2)
occupation=omega[0]/omega
eps=a**-3*omega*occupation
check('inverse occupation solution keeps comoving trace fixed',np.max(abs(eps*a**3/omega[0]-1))<1e-14)

plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8,4.8))
ax.plot(xx,np.ones_like(xx),label='Initially tracking: total source / reference',lw=2.5)
ax.plot(xx,tot/xx,label='Initially unseeded channel: total / reference',lw=2.5)
ax.plot(xx,db/xx,'--',label='Baryon contrast / reference')
ax.plot(xx,dc/xx,':',label='Channel contrast / reference',lw=2)
ax.set(xlabel='Expansion factor a / initial a',ylabel='Normalized perturbation amplitude',title='Exact matter-era control: forcing retains initial-amplitude memory',ylim=(-.03,1.1))
ax.legend(loc='center right');fig.tight_layout();fig.savefig(OUT/'01_forced_response_memory.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.8))
data=np.array([growing(J)[1:] for J in Js])
ax.semilogx(Js,data[:,0],label='Growing exponent: delta proportional to a^s',lw=2.5)
ax.semilogx(Js,data[:,1],label='Growing-mode channel / baryon contrast',lw=2.5)
ax.set(xlabel='Pressure term J = (sound speed / c)^2 [ck/(aH)]^2',ylabel='Dimensionless mode property',title='Frozen-coefficient response: pressure suppresses channel participation')
ax.legend();fig.tight_layout();fig.savefig(OUT/'02_collective_growth_modes.png',dpi=180);plt.close(fig)

results={'scope':'Analytic and numerical controlled ODE tests; no new IHD-background or observational integration.',
 'checks_passed':len(checks),'checks':checks,'baryon_fraction_of_pressureless_target':fb,
 'clustered_fraction_of_pressureless_target':fc,'zero_seed_total_Weyl_ratio_EdS':fb,
 'prior_WEB005_zero_seed_ratio':.15692,'zero_seed_baryon_growth_EdS':float(db[-1]),
 'zero_seed_channel_growth_EdS':float(dc[-1]),'retarded_green_error':green_error,
 'two_fluid_solution_error':dust_error,'constitutive_ODE_error':constitutive_error,
 'collective_eigenvalue_error':float(max(egerrors)),
 'frozen_example_K300_native_q2over9':dict(zip(['u','growth_exponent','channel_to_baryon'],growing((2/9)*300**2))),
 'frozen_example_K300_q4p82865em7':dict(zip(['u','growth_exponent','channel_to_baryon'],growing(4.828651490940185e-7*300**2)))}
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
