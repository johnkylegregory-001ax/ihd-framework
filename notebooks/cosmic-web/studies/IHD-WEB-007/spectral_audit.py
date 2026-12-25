"""IHD-WEB-007: conditional spectral-channel audit, not an observational fit.
Run: python spectral_audit.py. Requires numpy, scipy, sympy, matplotlib.
Units c=hbar=1. Internal carrier p and external perturbation K are distinct.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sy
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks = []
def check(name, result):
    assert bool(result), name
    checks.append(name)

p, n = sy.symbols('p n', positive=True)
om = sy.sqrt(p**2 + p**-2)
slope = sy.simplify(p*sy.diff(om,p)/om)
w = sy.simplify(slope/3)
qs = sy.factor((p**2*sy.diff(om,p,2)+4*p*sy.diff(om,p))/(3*(3*om+p*sy.diff(om,p))))
check('inverse dispersion compressibility identity', sy.simplify(qs-(2*p**8+3*p**4-1)/(3*(p**4+1)*(2*p**4+1))) == 0)
check('slope logarithmic derivative', sy.simplify(p*sy.diff(slope,p)-2*(1-slope**2)) == 0)
check('minimum zero pressure and nonzero stiffness', w.subs(p,1)==0 and qs.subs(p,1)==sy.Rational(2,9))
energy = n*om.subs(p,p*n**sy.Rational(1,3))
q_from_energy = (n*sy.diff(energy,n,2)/sy.diff(energy,n)).subs(n,1)
check('conserved compression energy derivative', sy.simplify(q_from_energy-qs)==0)
wf, qf = sy.lambdify(p,w,'numpy'),sy.lambdify(p,qs,'numpy')
rootp = ((np.sqrt(17)-3)/4)**.25
check('zero stiffness is not dust pressure', abs(qf(rootp))<1e-15 and wf(rootp)<-.18)
check('infrared and ultraviolet stiffness limits', sy.limit(qs,p,0)==-sy.Rational(1,3) and sy.limit(qs,p,sy.oo)==sy.Rational(1,3))

# Positive energy-weighted two-shell mixtures, chosen to cancel pressure.
rng=np.random.default_rng(7007)
sl = rng.uniform(-.999999,-.000001,5000)
sr = rng.uniform(.000001,.999999,5000)
wl = sr/(sr-sl)
m1=wl*sl+(1-wl)*sr
m2=wl*sl**2+(1-wl)*sr**2
qmix=(2-m2+3*m1)/(3*(3+m1))
check('5000 zero-pressure mixtures satisfy analytic bound', np.max(abs(m1))<1e-15 and np.min(qmix)>=1/9 and np.max(qmix)<=2/9)

# Independent finite differences of energy under isotropic compression.
ps=np.array([.4,.9,2.1]); weights=np.array([.2,.5,.3])
def E(nn):
    pp=ps*nn**(1/3)
    return nn*np.dot(weights,np.sqrt(pp**2+pp**-2))
h=1e-3
ep=(E(1-2*h)-8*E(1-h)+8*E(1+h)-E(1+2*h))/(12*h)
epp=(-E(1+2*h)+16*E(1+h)-30*E(1)+16*E(1-h)-E(1-2*h))/(12*h*h)
ef=np.sqrt(ps**2+ps**-2); sf=(ps**4-1)/(ps**4+1)
em1=np.dot(weights*ef,sf)/np.dot(weights,ef)
em2=np.dot(weights*ef,sf**2)/np.dot(weights,ef)
qpred=(2-em2+3*em1)/(3*(3+em1))
check('mixture energy finite-difference cross-check', abs(epp/ep-qpred)<2e-8)

# Exact finite Fock-space commutators on states below the cutoff.
dim=7
ann=np.diag(np.sqrt(np.arange(1,dim)),1)
a1=np.kron(ann,np.eye(dim)); a2=np.kron(np.eye(dim),ann)
N1=a1.T@a1; N2=a2.T@a2
omega1,omega2=1.1,1.15
H=omega1*N1+omega2*N2
O=a1.T@a2; B=O+O.T
check('density operator difference-frequency evolution', np.max(abs(H@O-O@H-(omega1-omega2)*O))<1e-12)
check('total number conserved', np.max(abs(H@(N1+N2)-(N1+N2)@H))==0)
state=2*dim+1
times=np.linspace(0,60,151)
energies=np.diag(H)
response=[]
for t in times:
    Bt=np.exp(1j*(energies[:,None]-energies[None,:])*t)*B
    response.append((1j*(Bt@B-B@Bt)[state,state]).real)
expected=2*np.sin((omega2-omega1)*times)
density_kernel_error=float(np.max(abs(np.array(response)-expected)))
check('density retarded kernel from matrix commutator', density_kernel_error<1e-11)
check('unoccupied number-density channel has zero response', np.linalg.norm(B[:,0])==0)
Q=(ann+ann.T)/np.sqrt(2*omega1); Bpair=Q@Q
Hp=omega1*(ann.T@ann+.5*np.eye(dim)); energiesp=np.diag(Hp)
pair=[]
for t in times:
    Bt=np.exp(1j*(energiesp[:,None]-energiesp[None,:])*t)*Bpair
    pair.append((1j*(Bt@Bpair-Bpair@Bt)[1,1]).real)
pair_kernel_error=float(np.max(abs(np.array(pair)-3/omega1**2*np.sin(2*omega1*times))))
check('quadratic stiffness response at twice the frequency', pair_kernel_error<1e-11)

# SPR-003 canonical local parent: diagnostic only, NOT exact native IHD.
g=np.sqrt(.75*1.3034)
branches={}
for sign,label in [(-1,'lower'),(1,'upper')]:
    lam=(sy.Rational(5,4)*p**2+4+sign*sy.sqrt(sy.Rational(9,16)*p**4+4*sy.Float(g)**2))/2
    ob=sy.sqrt(lam)
    qb=sy.simplify((p**2*sy.diff(ob,p,2)+4*p*sy.diff(ob,p))/(3*(3*ob+p*sy.diff(ob,p))))
    qbf=sy.lambdify(p,qb,'numpy')
    gap2=2+sign*g
    check(label+' branch positive gap', gap2>0)
    check(label+' branch cold compression expansion', abs(qbf(1e-4)/(1e-8)-(5*.625/(9*gap2)))<1e-7)
    branches[label]={'gap_squared':gap2,'q_function':qbf,'carrier_limit_for_benchmark':brentq(lambda pp:qbf(pp)-4.828651490940185e-7,1e-6,.01)}

# Lapse-derived stress differs from canonical oscillator energy.
u,Hs,e0,r=sy.symbols('u H e0 r',positive=True)
F=u+(e0**2*Hs**2+r*Hs**4)/u
ratio=sy.simplify(1-Hs*sy.diff(F,Hs)/(2*F))
check('metric density to canonical energy ratio', sy.simplify(ratio-(u**2-r*Hs**4)/(u**2+e0**2*Hs**2+r*Hs**4))==0)
ratio_at_min=.7/(2*(.7+4))

plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
xx=np.geomspace(.08,12,900)
fig,ax=plt.subplots(figsize=(8,4.8))
ax.semilogx(xx,wf(xx),label='Mean pressure / energy',lw=2)
ax.semilogx(xx,qf(xx),label='Compression derivative dP/dE',lw=2)
ax.axhline(0,color='gray',lw=.8);ax.axvline(1,color='gray',ls=':',lw=1)
ax.scatter([1],[2/9],color='C1',zorder=3)
ax.annotate('Zero group velocity, but dP/dE = 2/9',xy=(1,2/9),xytext=(.15,.43),arrowprops={'arrowstyle':'->'})
ax.set(xlabel='Carrier wavenumber / spectral-minimum wavenumber',ylabel='Dimensionless response',ylim=(-.4,.52),title='Native inverse spectrum: conditional occupation-fluid test')
ax.legend(loc='lower right');fig.tight_layout();fig.savefig(OUT/'inverse_spectrum_compression.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(8,4.6))
ax.plot(times,np.array(pair)/(3/omega1**2),label='Quadratic mode response: 2 omega',alpha=.7)
ax.plot(times,np.array(response)/2,label='Occupied density response: difference frequency',lw=2.5)
ax.set(xlabel='Time (illustrative inverse-frequency units)',ylabel='Separately normalized retarded response',title='Two spectral channels in a quadratic system')
ax.legend(loc='lower left');fig.tight_layout();fig.savefig(OUT/'spectral_channels.png',dpi=180);plt.close(fig)

fig,ax=plt.subplots(figsize=(8,4.6))
xp=np.geomspace(1e-5,.1,500)
for label,b in branches.items(): ax.loglog(xp,b['q_function'](xp),label=label+' local-parent branch',lw=2)
ax.axhline(4.828651490940185e-7,color='black',ls='--',label='WEB-005 conditional benchmark')
ax.set(xlabel='Carrier wavenumber (SPR-003 illustrative units)',ylabel='Compression derivative dP/dE',title='Gapped parent admits cold occupations; IHD identification remains open')
ax.legend();fig.tight_layout();fig.savefig(OUT/'gapped_occupation_test.png',dpi=180);plt.close(fig)

result={'scope':'Conditional frozen-background spectral audit; no new cosmological fit or lensing run.',
 'checks_passed':len(checks),'checks':checks,'inverse_minimum_q':2/9,
 'inverse_zero_pressure_mixture_q_bounds':[1/9,2/9],
 'zero_stiffness_carrier':rootp,'zero_stiffness_w':float(wf(rootp)),
 'mixture_numerical_range':[float(qmix.min()),float(qmix.max())],
 'finite_difference_compression_error':float(abs(epp/ep-qpred)),
 'density_kernel_max_absolute_error':density_kernel_error,
 'pair_kernel_max_absolute_error':pair_kernel_error,
 'local_parent':{k:{kk:vv for kk,vv in v.items() if kk!='q_function'} for k,v in branches.items()},
 'metric_to_canonical_energy_ratio_at_example_minimum':ratio_at_min,
 'comparison_q_threshold':4.828651490940185e-7,
 'inverse_bound_to_comparison_threshold':(1/9)/4.828651490940185e-7}
(OUT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
