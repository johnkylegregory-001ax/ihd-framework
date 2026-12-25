"""WEB-009: massive scalar vacuum response and conformal spectral control.
Free scalar one-loop baseline, not the full interacting Standard Model or IHD.
Natural units in spectral calculations. SI units explicitly restored in scales.
Sources: Anderson et al. gr-qc/0209075 B37; Mottola PRD114,105010 (2026) 8.9,9.1-9.6.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sy
from scipy.integrate import quad
from scipy.constants import c,hbar,electron_volt,G,parsec
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks=[]
def check(name, condition):
    assert bool(condition),name
    checks.append(name)

# Published scalar spectral densities, m=1 for dimensionless verification.
def rhoS(s,xi=1/6):
    s=np.asarray(s,dtype=float); out=np.zeros_like(s)
    good=s>4
    out[good]=np.sqrt(1-4/s[good])*(1+(1-6*xi)*s[good]/2)**2/(24*np.pi**2)
    return out
def rhoT(s):
    s=np.asarray(s,dtype=float); out=np.zeros_like(s)
    good=s>4
    out[good]=np.sqrt(1-4/s[good])*(s[good]/4-1)**2/(60*np.pi**2)
    return out
ss=np.linspace(-10,4,150)
check('no subthreshold free-scalar stress spectral weight',np.max(abs(rhoS(ss)))==0 and np.max(abs(rhoT(ss)))==0)
ss=np.geomspace(4.000001,1e5,150)
check('positive spin spectra',np.all(rhoT(ss)>0) and all(np.all(rhoS(ss,x)>=0) for x in [0,1/6,1]))
check('conformal scalar spectral factor',np.max(abs(rhoS(ss)*24*np.pi**2-np.sqrt(1-4/ss)))<1e-14)

v=sy.symbols('v',real=True)
C=1/(1440*np.pi**2)
weight=sy.Rational(15,2)*v**2*(1-v**2)
check('unit transformed spectral measure',sy.integrate(weight,(v,0,1))==1)
check('small-momentum coefficient',sy.integrate(weight*(1-v**2)/4,(v,0,1))==sy.Rational(1,7))
def w(v):return 7.5*v*v*(1-v*v)
def R(kappa):
    # F^(S)/C; transformation s=4m^2/(1-v^2) avoids moving threshold.
    if kappa>1:
        edge=min(.1,10/kappa)
        return 1-quad(lambda v:w(v)*4/(4+kappa*(1-v*v)),0,1,points=[1-edge],epsabs=1e-12,epsrel=2e-10,limit=150)[0]
    return quad(lambda v:w(v)*kappa*(1-v*v)/(4+kappa*(1-v*v)),0,1,epsabs=1e-14,epsrel=2e-12)[0]
def direct_R(kappa):
    if kappa>1:
        # Symmetry about 1/2 and x=exp(-t)/2 resolve the endpoint layer.
        def integrand(t):
            x=.5*np.exp(-t)
            return 60*x*x*(1-x)*(1-2*x)**2/(1+kappa*x*(1-x))
        return 1-quad(integrand,0,80,epsabs=1e-13,epsrel=2e-10,limit=150)[0]
    return quad(lambda x:30*kappa*x*x*(1-x)**2*(1-2*x)**2/(1+kappa*x*(1-x)),0,1,epsabs=1e-14,epsrel=2e-12)[0]
kap=np.geomspace(1e-8,1e8,60)
rr=np.array([R(x) for x in kap])
cross_error=max(abs(R(x)-direct_R(x)) for x in kap)
check('independent Feynman-parameter and dispersive quadratures',cross_error<1e-10)
check('positive bounded conformal form factor',np.all(rr>0) and np.all(rr<1))
check('monotonic approach to massless limit',np.all(np.diff(rr)>0))
check('massive low-momentum decoupling',abs(R(1e-8)/1e-8-1/7)<1e-9)
check('large momentum-to-mass ratio limit',abs(R(1e8)-1)<1e-6)
# Projected dispersive kernel K=F/Q^2, not full metric form factor F.
check('projected massive kernel finite at zero momentum',abs(R(1e-9)/1e-9-1/7)<1e-9)
massratios=np.array([1,.1,.01,.001])
weak=np.array([quad(lambda v:w(v)*np.exp(-4*r*r/(1-v*v)),0,1,epsabs=1e-12)[0] for r in massratios])
check('distributional massless limit against smooth test function',np.all(np.diff(weak)>0) and weak[-1]>.9999)

# Independent elementary loop: a once-subtracted quadratic-field response.
def loop_F(z):return -quad(lambda x:np.log1p(-z*x*(1-x)),0,1,epsabs=1e-12)[0]
def loop_disp(z):return quad(lambda v:2*z*v*v/(4-z+z*v*v),0,1,epsabs=1e-12)[0]
check('quadratic-field loop dispersion identity',max(abs(loop_F(z)-loop_disp(z)) for z in [-2,.3,2,3.9])<1e-11)
x=sy.symbols('x')
for j in [1,2,3]:
    check('analytic low-frequency loop coefficient '+str(j),sy.integrate((x*(1-x))**j/j,(x,0,1))==sy.factorial(j)**2/(j*sy.factorial(2*j+1)))

# Explicit physical scales; width is the SM prediction, not an exact measurement.
mh_eV=125e9; width_eV=4.1e6
lambda_h=hbar*c/(mh_eV*electron_volt)
tau_h=hbar/(width_eV*electron_volt)
H0=67.777941*1000/(1e6*parsec)
OmegaC=.2592295073360622
rhoC=OmegaC*3*H0*H0/(8*np.pi*G)
epsC=rhoC*c*c
scales=[]
for L_kpc in [1,10,100,1000]:
    L=L_kpc*1000*parsec
    QeV=hbar*c/(L*electron_volt)
    kappa=(QeV/mh_eV)**2
    scales.append({'L_kpc':L_kpc,'Q_eV_for_inverse_length':QeV,'Q_over_Higgs_mass_squared':kappa,'conformal_F_over_C_leading':kappa/7,'distance_over_Higgs_exchange_range':L/lambda_h})
check('Compton conversion',abs(lambda_h/1.57861584e-18-1)<1e-7)
check('SM Higgs lifetime conversion',1.60e-22<tau_h<1.61e-22)
check('galactic momentum lies in massive expansion regime',all(s['Q_over_Higgs_mass_squared']<1e-74 for s in scales))

plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
om=np.linspace(0,5,700); s=om*om
fig,ax=plt.subplots(figsize=(8,4.8))
ax.plot(om,rhoS(s)*24*np.pi**2,label='Scalar threshold factor: beta',lw=2.3)
tensor_factor=np.divide(rhoT(s)*960*np.pi**2,s*s,out=np.zeros_like(s),where=s>0)
ax.plot(om,tensor_factor,label='Tensor threshold factor: beta to the fifth power',lw=2.3)
ax.axvline(2,color='gray',ls='--');ax.set(xlabel='External angular frequency / scalar mass (hbar = c = 1, spatial k = 0)',ylabel='Threshold factors (normalization removed)',title='Free massive scalar vacuum: two-particle threshold',ylim=(0,1.05))
ax.legend(loc='upper left');fig.tight_layout();fig.savefig(OUT/'01_massive_vacuum_threshold.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,4.8))
ks=np.geomspace(1e-8,1e8,250); rs=np.array([R(k) for k in ks])
ax.loglog(ks,rs,label='Full scalar form factor F / C',lw=2.5)
ax.loglog(ks,rs/ks,label='Projected kernel: m² K / C = F / (C kappa)',lw=2)
ax.axhline(1,color='gray',ls=':',lw=1)
ax.set(xlabel='kappa = Q² / m² (spacelike momentum)',ylabel='Dimensionless response',title='Keeping the momentum prefactor changes the pole interpretation')
ax.legend(loc='lower center');fig.tight_layout();fig.savefig(OUT/'02_massive_and_massless_limits.png',dpi=180);plt.close(fig)

results={'scope':'Free scalar vacuum at one loop; direct Higgs scale and lifetime controls. Not full Standard Model, curved-state evolution, or a fit.',
'checks_passed':len(checks),'checks':checks,'conformal_sum_rule_C':C,'independent_quadrature_max_error':cross_error,
'smooth_test_mass_ratios':massratios.tolist(),'smooth_test_integrals_normalized':weak.tolist(),
'Higgs_mass_energy_eV':mh_eV,'SM_predicted_width_eV':width_eV,'Higgs_reduced_Compton_m':lambda_h,'SM_predicted_lifetime_s':tau_h,
'H0_per_s':H0,'Higgs_lifetime_times_H0':tau_h*H0,'Hubble_frequency_over_Higgs_frequency':hbar*H0/(mh_eV*electron_volt),
'target_mass_density_kg_m3':rhoC,'target_energy_density_J_m3':epsC,
'hypothetical_real_Higgs_replenishment_W_m3':epsC/tau_h,
'scales':scales,
'warning':'Small F/C is a subtracted form-factor ratio, not a predicted missing-mass fraction. The replenishment estimate applies only to an actual population of real Higgs bosons at the target density.'}
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
