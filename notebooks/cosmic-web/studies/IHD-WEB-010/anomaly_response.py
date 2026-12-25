"""Conserved conformal-anomaly stress: conditional background and state tests.
Run with Python 3, numpy, scipy, sympy and matplotlib. No observational fit.
"""
from pathlib import Path
import json
import numpy as np
import sympy as s
from scipy.integrate import solve_ivp, quad
from scipy.optimize import linprog
from scipy.constants import c, hbar, G, parsec
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks = []
def check(name, condition):
    assert bool(condition), name
    checks.append(name)

t=s.symbols('t', positive=True)
bp, ga=s.symbols('bprime gamma', real=True)
H=s.Function('H')(t)
R=6*(2*H**2+s.diff(H,t))
Euler=24*(H**4+H**2*s.diff(H,t))
boxR=-s.diff(R,t,2)-3*H*s.diff(R,t)
trace=bp*Euler+ga*boxR
rho=-6*bp*H**4+ga*(H*s.diff(R,t)+H**2*R-R**2/12)
check('general conserved local stress',s.simplify(s.diff(rho,t)+4*H*rho+H*trace)==0)
compact=-6*bp*H**4+6*ga*(H*s.diff(H,t,2)+3*H**2*s.diff(H,t)-s.diff(H,t)**2/2)
check('equivalent local formula',s.simplify(rho-compact)==0)
for label,power,w in [('matter',s.Rational(2,3),1),('radiation',s.Rational(1,2),s.Rational(5,3))]:
    rr=s.simplify(rho.subs(H,power/t).doit())
    tt=s.simplify(trace.subs(H,power/t).doit())
    check(label+' effective pressure',s.simplify((tt+rr)/3-w*rr)==0)
h=s.symbols('h', positive=True)
check('de Sitter stress',s.simplify(rho.subs(H,h).doit()+6*bp*h**4)==0)

# Mixed background H^2=u+v+ell, u~a^-3, v~a^-4, ell constant.
u,v,ell=s.symbols('u v ell', nonnegative=True)
hmix=s.sqrt(u+v+ell)
dotH=-s.Rational(3,2)*u-2*v
ddotH=hmix*(s.Rational(9,2)*u+8*v)
mixed=s.expand(-6*bp*hmix**4+6*ga*(hmix*ddotH+3*hmix**2*dotH-dotH**2/2))
expected=-6*bp*(u+v+ell)**2+ga*(-s.Rational(27,4)*u**2-6*u*v+12*ell*v)
check('mixed-background expansion',s.simplify(mixed-expected)==0)
tuned=s.factor(mixed.subs({v:0,ga:-s.Rational(8,9)*bp}))
check('tuned dust plus constant identity',s.simplify(tuned+12*bp*u*ell+6*bp*ell**2)==0)
check('dust cross-term independent of gamma',s.diff(s.expand(mixed).coeff(u,1).coeff(ell,1),ga)==0)

# Independent numerical integration of conservation for a smooth prescribed H.
ht=1+s.sin(3*t/5)/10
rt=s.lambdify(t,rho.subs({bp:-s.Rational(1,100),ga:s.Rational(2,100),H:ht}).doit(),'numpy')
tt=s.lambdify(t,trace.subs({bp:-s.Rational(1,100),ga:s.Rational(2,100),H:ht}).doit(),'numpy')
hf=s.lambdify(t,ht,'numpy')
stateC=0.3
times=np.linspace(0,4,201)
def rhs(time,y):
    hv=hf(time)
    return [hv,-4*hv*y[1]-hv*tt(time)]
ivp=solve_ivp(rhs,[0,4],[0,rt(0)+stateC],t_eval=times,rtol=2e-11,atol=2e-13)
exact=rt(times)+stateC*np.exp(-4*ivp.y[0])
conservation_error=float(np.max(np.abs(ivp.y[1]-exact)))
check('independent conservation IVP',ivp.success and conservation_error<1e-9)

# Paneitz operator on conformally flat spacetime: squared oscillator.
eta,k=s.symbols('eta k', positive=True)
def L(f): return s.diff(f,eta,4)+2*k**2*s.diff(f,eta,2)+k**4*f
basis=[s.cos(k*eta),s.sin(k*eta),eta*s.cos(k*eta),eta*s.sin(k*eta)]
check('four independent mode solutions',all(s.simplify(L(f))==0 for f in basis) and s.simplify(s.wronskian(basis,eta))!=0)
g=(s.sin(k*eta)-k*eta*s.cos(k*eta))/(2*k**3)
check('retarded Green interior equation',s.simplify(L(g))==0)
check('retarded Green jump normalization',all(s.limit(s.diff(g,eta,n),eta,0)==(1 if n==3 else 0) for n in range(4)))
check('zero-k Green limit',s.simplify(s.limit(g,k,0)-eta**3/6)==0)
kv=1.7
force=lambda x: np.exp(-((x-2)/0.45)**2)
def auxrhs(x,y):return [y[1],y[2],y[3],force(x)-2*kv**2*y[2]-kv**4*y[0]]
etas=np.linspace(0,8,241)
aux=solve_ivp(auxrhs,[0,8],[0,0,0,0],t_eval=etas,rtol=3e-11,atol=1e-13)
def green(x):return (np.sin(kv*x)-kv*x*np.cos(kv*x))/(2*kv**3)
conv=np.array([quad(lambda x:green(e-x)*force(x),0,e,epsabs=1e-12,epsrel=1e-11)[0] for e in etas])
green_error=float(np.max(np.abs(conv-aux.y[0])))
check('Green convolution vs fourth-order IVP',aux.success and green_error<1e-9)

# Permissive signed minimax approximation in a prescribed pure matter era.
aa=np.geomspace(.1,1,4001)
X=np.column_stack([aa**-3,aa**-1])
fit=linprog([0,0,1],A_ub=np.vstack([np.column_stack([X,-np.ones(len(aa))]),np.column_stack([-X,-np.ones(len(aa))])]),b_ub=np.r_[np.ones(len(aa)),-np.ones(len(aa))],bounds=[(None,None),(None,None),(0,None)],method='highs')
check('minimax optimization success',fit.success)
fine=np.geomspace(.1,1,100001)
residual=fit.x[0]*fine**-3+fit.x[1]*fine**-1-1
maxerr=float(np.max(np.abs(residual)))
check('minimax dense-grid validation',maxerr<fit.x[2]+1e-6)

# SI energy density, retaining WEB-009's lab-critical-density convention.
H0=67.777941*1000/(1e6*parsec)
Om=.307511457; OI=.692398543; Or=.00009
Ob=.04828194966393781; OC=Om-Ob
Gstar=(25/27)*G
bp1=-1/(360*(4*np.pi)**2)
ecrit=3*H0**2*c**2/(8*np.pi*G)
target=OC*ecrit
local=-6*bp1*hbar*H0**4/c**3
dust=-12*bp1*hbar*H0**4*Om*OI/c**3
constant=-6*bp1*hbar*H0**4*OI**2/c**3
check('frozen background sum',abs(Om+OI+Or-1)<1e-14)
check('SI Planck normalization',np.isclose(local/ecrit,16*np.pi*abs(bp1)*hbar*G*H0**2/c**5,rtol=1e-13,atol=0))
check('mixed term normalization',np.isclose(dust/local,2*Om*OI,rtol=1e-14))

plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8.4,5.2))
ax.semilogx(fine,fit.x[0]*fine**-3+fit.x[1]*fine**-1,label='Best signed combination / target',color='#9a3f93',lw=2)
ax.axhline(1,color='#166a7b',ls='--',label='Matter target')
ax.set(xlabel='Scale factor a (present = 1)',ylabel='Density divided by target density',title='Pure matter background: the dilution rates do not match')
ax.text(.04,.93,f'Minimum worst error: {100*maxerr:.1f}%\nIllustrative interval: 0.1 ≤ a ≤ 1',transform=ax.transAxes,va='top')
ax.legend(loc='lower right');ax.grid(alpha=.15);fig.tight_layout()
fig.savefig(OUT/'01_dilution_test.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8.4,5.2))
ax.plot(etas,aux.y[0],label='Fourth-order integration',color='#166a7b',lw=2)
ax.plot(etas[::8],conv[::8],'o',ms=4,mfc='none',color='#b65329',label='Retarded Green integral')
ax.set(xlabel='Conformal time η (arbitrary units)',ylabel='Auxiliary response (arbitrary units)',title='A growing auxiliary envelope is not a matter-density result')
ax.text(.03,.95,'Prescribed background; test forcing; k = 1.7\nNo coupled metric perturbations in this test',transform=ax.transAxes,va='top')
ax.legend(loc='lower left');ax.grid(alpha=.15);fig.tight_layout()
fig.savefig(OUT/'02_auxiliary_green_test.png',dpi=180);plt.close(fig)

results={'checks_passed':len(checks),'checks':checks,'conservation_IVP_max_absolute_error':conservation_error,'auxiliary_IVP_max_absolute_error':green_error,'minimax':{'A':float(fit.x[0]),'C':float(fit.x[1]),'max_relative_error':maxerr,'interval':[.1,1],'signed_coefficients_allowed':True},'normalization':{'convention':'WEB-009 lab critical density; Gstar conversion shown separately','H0_SI':H0,'Gstar':Gstar,'Omega_C':OC,'bprime_one_real_conformal_scalar':bp1,'target_energy_density_J_m3':target,'target_if_Gstar_critical_density_J_m3':target*G/Gstar,'local_H4_energy_density_J_m3':local,'local_over_target':local/target,'dust_cross_energy_density_J_m3':dust,'dust_cross_over_target':dust/target,'formal_equal_scalar_count_for_dust':target/dust,'constant_over_dust_for_tuned_background':constant/dust},'scope':'Free massless conformal sector; fixed anomaly coefficients; conserved homogeneous isotropic stress on a prescribed flat FLRW background. Mixed dust+constant identity is a conditional tuning, not a self-consistent IHD cosmology.'}
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
