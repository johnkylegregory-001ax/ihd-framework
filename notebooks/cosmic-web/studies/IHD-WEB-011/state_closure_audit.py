"""IHD state-normalization audit. Conditional algebra; no mass-fraction fit.
Dependencies: numpy, scipy, sympy, matplotlib. All test quantities dimensionless.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks=[]
def check(name,test):
    assert bool(test),name
    checks.append(name)

# Native fixed-log-support coordinate u, with independently supplied density
# per du. s=K epsilon/H^2 and nu=(2 K hbar/H) integral n(u)sqrt(cosh(2u))du.
s,nu,H,K,eps,hbar,u=sp.symbols('s nu H K eps hbar u',positive=True)
EA=2*hbar*sp.sqrt(H)*(H**2+K*eps)**sp.Rational(1,4)*sp.sqrt(sp.cosh(2*u))
R=sp.simplify(eps*sp.diff(EA,eps)/EA)
BH=sp.simplify(H*sp.diff(EA,H)/EA)
check('native energy feedback derivative',sp.simplify(R-K*eps/(4*(H**2+K*eps)))==0)
check('native geometric derivative',sp.simplify(BH-(2*H**2+K*eps)/(2*(H**2+K*eps)))==0)
check('native energy from original spectrum',sp.simplify(EA**2-2*hbar*H*(2*hbar*sp.sqrt(H**2+K*eps))*sp.cosh(2*u))==0)

def root(lognu):
    # Solve log(s)-log(nu)-log(1+s)/4=0 without overflow.
    fun=lambda y:y-lognu-.25*np.logaddexp(0,y)
    lo=min(lognu,4*lognu/3)-4
    hi=max(lognu,4*lognu/3)+4
    return np.exp(brentq(fun,lo,hi,xtol=1e-13))
nus=np.geomspace(1e-8,1e8,321)
ss=np.array([root(np.log(v)) for v in nus])
rr=ss/(4*(1+ss));elasticity=1/(1-rr)
check('native fixed-point residual',np.max(np.abs(ss/(nus*(1+ss)**.25)-1))<1e-12)
check('native feedback bound',np.all((rr>0)&(rr<.25)))
check('native normalization elasticity bound',np.all((elasticity>1)&(elasticity<4/3)))
d=1e-4
fd=np.array([(np.log(root(np.log(v)+d))-np.log(root(np.log(v)-d)))/(2*d) for v in nus])
elasticity_error=float(np.max(np.abs(fd-elasticity)))
check('independent normalization derivative',elasticity_error<1e-8)
check('small-state limit',abs(ss[0]/nus[0]-1)<1e-7)
check('large-state limit',abs(ss[-1]/nus[-1]**(4/3)-1)<1e-8)
initial_logs=[-50,0,50]
fixed_point_spread=[]
for lv in [-12.,0.,12.]:
    finals=[]
    for y in initial_logs:
        for _ in range(70):y=lv+.25*np.logaddexp(0,y)
        finals.append(y)
    fixed_point_spread.append(np.ptp(finals))
check('independent fixed-point iteration',max(fixed_point_spread)<1e-12)

# Alternate fixed-q cells: a control, not a physical identification of q.
x=np.array([.4,1.3,4.]);w=np.array([.2,.5,.3])
def qroot(lam):
    f=lambda y:np.sum(lam*w*np.sqrt(x*x+4*(1+y)/(x*x)))
    upper=1.
    while f(upper)>upper:upper*=2
    result=brentq(lambda y:y-f(y),0,upper,xtol=1e-13)
    energies=np.sqrt(x*x+4*(1+result)/(x*x))
    weights=lam*w*energies/result
    feedback=np.sum(weights*2*result/(x**4+4*(1+result)))
    return result,feedback
qscan=[qroot(lam) for lam in np.geomspace(1e-5,1e5,101)]
check('fixed-q feedback bound',all(0<r<.5 for _,r in qscan))
qderiv=[]
for lam in [.001,1,1000]:
    y,r=qroot(lam)
    fder=(np.log(qroot(lam*np.exp(d))[0])-np.log(qroot(lam*np.exp(-d))[0]))/(2*d)
    qderiv.append(abs(fder-1/(1-r)))
check('fixed-q derivative control',max(qderiv)<1e-7)

# Energy-resolved one-way leakage: fixed E, fixed physical density multiplier.
# This tests a possible N=n rho identification, not an established IHD identity.
energies=np.array([1.,1.6,3.,5.]);E=np.diag(energies)
P=np.diag([1.,1.,0.,0.]);Q=np.eye(4)-P
jumps=[]
for src,dst,rate in [(0,2,.7),(1,3,.4)]:
    L=np.zeros((4,4),complex);L[dst,src]=np.sqrt(rate);jumps.append(L)
def dissipator(state):
    return sum((L@state@L.conj().T-.5*(L.conj().T@L@state+state@L.conj().T@L)) for L in jumps)
def adjoint(O):
    return sum((L.conj().T@O@L-.5*(L.conj().T@L@O+O@L.conj().T@L)) for L in jumps)
rateP=adjoint(P);rateE=adjoint(E)
check('one-way support',all(np.allclose(L,Q@L@P) for L in jumps))
check('probability conservation',np.max(np.abs(adjoint(np.eye(4))))<1e-15)
check('accessibility-loss identity',np.allclose(rateP,-sum(L.conj().T@L for L in jumps)))
check('positive resolved-jump energy source',np.min(np.linalg.eigvalsh(rateE))>=-1e-14 and np.trace(rateE)>0)
rho0=np.diag([.6,.4,0,0]).astype(complex)
check('initial energy-injection rate',abs(np.trace(E@dissipator(rho0)).real-1.384)<1e-14)
times=np.linspace(0,8,241)
sol=solve_ivp(lambda t,y:dissipator(y.reshape(4,4)).reshape(-1),[0,8],rho0.reshape(-1),t_eval=times,rtol=1e-11,atol=1e-13)
states=sol.y.T.reshape(-1,4,4)
f=np.array([np.trace(P@r).real for r in states]);eng=np.array([np.trace(E@r).real for r in states])
exactf=.6*np.exp(-.7*times)+.4*np.exp(-.4*times)
exactE=.6*(3-2*np.exp(-.7*times))+.4*(5-3.4*np.exp(-.4*times))
check('leakage solution vs analytic populations',sol.success and np.max(np.abs(f-exactf))<1e-10 and np.max(np.abs(eng-exactE))<1e-10)
check('density positivity and trace',all(np.min(np.linalg.eigvalsh(r))>=-1e-12 and abs(np.trace(r)-1)<1e-12 for r in states))
# General coherent Q L P: average over a maximally mixed P subspace suffices
# to disprove energy conservation for every state, even without secular jumps.
rng=np.random.default_rng(11)
general_sources=[]
for _ in range(100):
    L=Q@(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))@P
    DD=L.conj().T@E@L-.5*(L.conj().T@L@E+E@L.conj().T@L)
    general_sources.append(float(np.trace((P/2)@DD).real))
check('general one-way generator fails universal energy conservation',min(general_sources)>0)

plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8,5))
ax.semilogx(nus,elasticity,color='#176a79',lw=2)
ax.axhline(4/3,color='#aa5336',ls='--',label='Upper limit: 4/3')
ax.axhline(1,color='gray',ls=':',label='Linear sensitivity: 1')
ax.set(xlabel='Supplied state normalization ν (dimensionless)',ylabel='d ln ε / d ln ν',title='Running-scale feedback does not select the state amplitude',ylim=(.97,1.38))
ax.text(.04,.55,'Fixed H; fixed density profile in native u\nOne unique density for each supplied normalization',transform=ax.transAxes)
ax.legend(loc='lower right');ax.grid(alpha=.15);fig.tight_layout()
fig.savefig(OUT/'01_state_normalization_feedback.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,5))
ax.plot(times,f,label='Accessible probability',color='#176a79',lw=2)
ax.plot(times,eng/eng[0],label='Energy / initial energy',color='#aa5336',lw=2)
ax.set(xlabel='Time (arbitrary units)',ylabel='Dimensionless ratio',title='One-way leakage needs an energy source in this realization')
ax.text(.04,.55,'Fixed spectrum; energy-resolved upward jumps\nIllustrative open-system model, not cosmological data',transform=ax.transAxes)
ax.legend(loc='upper left');ax.grid(alpha=.15);fig.tight_layout()
fig.savefig(OUT/'02_leakage_energy_budget.png',dpi=180);plt.close(fig)
results={'checks_passed':len(checks),'checks':checks,'native_normalization_derivative_error':elasticity_error,'fixed_q_derivative_error':max(qderiv),'native_examples':[{'nu':v,'s':root(np.log(v)),'fractional_sensitivity':1/(1-root(np.log(v))/(4*(1+root(np.log(v)))))} for v in [.01,1.,100.]],'leakage_example':{'initial_energy':float(eng[0]),'initial_energy_rate':1.384,'final_energy':float(eng[-1]),'final_accessible_probability':float(f[-1]),'minimum_general_Q_L_P_source_for_mixed_P_state':min(general_sources)},'status':'Source and state audit only. No physical IHD normalization, complete metric stress, finite-k growth or lensing prediction obtained. No cosmological target used as an input.'}
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
