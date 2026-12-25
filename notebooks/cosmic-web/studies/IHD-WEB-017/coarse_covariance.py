"""IHD-WEB-017: finite quadratic covariance checks, not a cosmological fit.
Run with Python, numpy, scipy, sympy, matplotlib. Units hbar=1 in controls.
"""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
checks = []
def check(name, ok, error=None):
    checks.append({'name': name, 'passed': bool(ok), 'error': error})
    if not ok:
        raise AssertionError(name)

# Positive, quantum-admissible, correlated covariance; trace normalization.
rng = np.random.default_rng(17)
m = 3
J = np.block([[np.zeros((m,m)),np.eye(m)],[-np.eye(m),np.zeros((m,m))]])
R = rng.normal(size=(2*m,2*m)); R = (R+R.T)/12
S = expm(J@R)
Sigma = S@np.diag([.6,.9,1.4,.6,.9,1.4])@S.T
w = np.array([.7,1.2,2.3]); V = 3.7
X,Z = Sigma[:m,:m],Sigma[m:,m:]
Wp,Wm = np.diag(np.sqrt(w)),np.diag(1/np.sqrt(w))
N = (Wp@X@Wp+Wm@Z@Wm)/(2*V)
G = np.diag(np.r_[w*w,np.ones(m)])
energy = np.trace(G@Sigma)/(2*V)
err = float(abs(energy-np.trace(np.diag(w)@N)))
check('canonical covariance energy trace',err<1e-12,err)
check('variance normalization positive',np.linalg.eigvalsh(N).min()>0)
check('test covariance quantum admissible',np.linalg.eigvalsh(Sigma+1j*J/2).min()>-1e-12)
check('finite volume normalization',np.allclose(2*N,(Wp@X@Wp+Wm@Z@Wm)/V))

# Native diagonal linear response, stationary background, fixed volume.
s,F,X0,df = sp.symbols('s F X0 df',positive=True)
L = sp.Matrix([[0,2,0],[-F,0,1],[0,-2*F,0]])
b = sp.Matrix([0,-X0,0])
v = (s*sp.eye(3)-L).inv()*b
check('single-mode variance susceptibility',sp.simplify(v[0]+2*X0/(s*s+4*F))==0)
check('state energy first-order cancellation',sp.simplify(v[2]+F*v[0])==0)
du = (v[2]+F*v[0]+X0)/2
check('canonical work contact',sp.simplify(du-X0/2)==0)
dnu = du/sp.sqrt(F) - F*X0/(2*F**sp.Rational(3,2))
check('instantaneous action weight has zero first-order production',sp.simplify(dnu)==0)
Luu=L[1:,1:]; Lru=L[:1,1:]; Lur=L[1:,:1]
memory_s = (Lru*(s*sp.eye(2)-Luu).inv()*Lur)[0]
check('exact projected memory transform',sp.simplify(memory_s+2*F*s/(s*s+2*F))==0)
beff = (Lru*(s*sp.eye(2)-Luu).inv()*b[1:,:])[0]
check('projected response equals full response',sp.simplify(beff/(s-memory_s)-v[0])==0)

# Independently verify time-domain eliminated equation, including initial slip.
f0=1.69; Om=np.sqrt(2*f0)
Ln=np.array(L.subs(F,f0)).astype(float)
c0=np.array([.07,-.02,.03])
max_mem=0.
for t in np.linspace(.05,4,18):
    c=expm(Ln*t)@c0
    eta=2*(expm(Ln[1:,1:]*t)@c0[1:])[0]
    conv=quad(lambda u:-2*f0*np.cos(Om*(t-u))*(expm(Ln*u)@c0)[0],0,t,epsabs=1e-11)[0]
    max_mem=max(max_mem,abs((Ln@c)[0]-eta-conv))
check('memory equation with unresolved initial condition',max_mem<1e-10,float(max_mem))

# Finite-spatial-vertex diagnostic: perturb H by h(t) Q1 Q2.
def cross_response(t, w1,w2,nu1,nu2):
    fast=-(nu1+nu2)*np.sin((w1+w2)*t)/(2*w1*w2)
    slow=-(nu2-nu1)*np.sin((w1-w2)*t)/(2*w1*w2)
    return fast+slow,fast,slow

def matrix_response(t,w1,w2,nu1,nu2):
    j=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
    g=np.diag([w1*w1,w2*w2,1,1]); A=j@g
    sig=np.diag([nu1/w1,nu2/w2,nu1*w1,nu2*w2])
    vertex=np.zeros((4,4)); vertex[0,1]=vertex[1,0]=1
    impulse=j@vertex@sig+sig@(j@vertex).T
    prop=expm(A*t)
    return (prop@impulse@prop.T)[0,1]

pair_errors={}
for label,nu1,nu2 in [('vacuum',.5,.5),('flat_weight',1.,1.),('shaped_weight',.8,1.2)]:
    ts=np.linspace(0,85,171)
    err=max(abs(matrix_response(t,1.05,.95,nu1,nu2)-cross_response(t,1.05,.95,nu1,nu2)[0]) for t in ts)
    pair_errors[label]=float(err)
    check(label+' analytic/matrix retarded response',err<2e-12,float(err))
check('equal action weights eliminate difference channel',cross_response(7,1.05,.95,.5,.5)[2]==0)
check('shaped zero-mean covariance has difference channel',abs(cross_response(7,1.05,.95,.8,1.2)[2])>.01)

# The same energy floor does not identify the slow response.
matched_nu2=(2.-1.05*.8)/.95
check('equal-energy covariance states',abs(1.05*.8+.95*matched_nu2-2.)<1e-14)
check('equal-energy states have different slow residues',
      cross_response(7,1.05,.95,1.,1.)[2]==0 and
      abs(cross_response(7,1.05,.95,.8,matched_nu2)[2])>.01)

# Smooth-state degeneracy: no 1/delta-w enhancement with fixed slope.
wa=1.; d=.00001
nu=lambda x:.5+np.exp(-x)
slow_static=-(nu(wa-d/2)-nu(wa+d/2))/(2*(wa+d/2)*(wa-d/2)*d)
limit=-np.exp(-wa)/(2*wa**2)
check('smooth spectral-weight static degeneracy limit',abs(slow_static-limit)<1e-9,float(abs(slow_static-limit)))

# Generic source response = state response + metric contact.
# A one-mode impulse in stiffness: conjugate source X/2, not total energy.
check('generalized stiffness source susceptibility',sp.simplify(v[0]/2+X0/(s*s+4*F))==0)
# A source coupling h^2 Q^2 / 2 adds a contact without changing h=0 dynamics.
h,g2,q2=sp.symbols('h g2 q2')
contact=sp.diff(g2*h*h*q2/2,h,2).subs(h,0)
check('second variation contact is required',sp.simplify(contact-g2*q2)==0)

times=np.linspace(0,90,5000)
full,fast,slow=cross_response(times,1.05,.95,.8,1.2)
rates=np.logspace(-3,1,400)
wp,wm=2.,.1
fast_s=2*wp/(2*1.05*.95*(rates*rates+wp*wp))
slow_s=.4*wm/(2*1.05*.95*(rates*rates+wm*wm))
fig,ax=plt.subplots(2,1,figsize=(8,8.6),constrained_layout=True)
fig.suptitle('Zero mean can carry a slow correlation response',fontsize=16)
ax[0].plot(times,full,color='#a8b1bd',lw=.7,label='Full covariance response')
ax[0].plot(times,slow,color='#176c9c',lw=2,label='Difference-frequency part')
ax[0].axhline(0,color='black',lw=.5)
ax[0].set(xlabel='Time (chosen oscillator units)',ylabel='Impulse response of ⟨Q₁Q₂⟩')
ax[0].legend(loc='upper right',fontsize=9)
ax[0].set_title('ω₁ = 1.05, ω₂ = 0.95; ν₁ = 0.8, ν₂ = 1.2',fontsize=11)
ax[1].loglog(rates,fast_s,label='Sum-frequency contribution',color='#d5752a')
ax[1].loglog(rates,slow_s,label='Difference-frequency contribution',color='#176c9c')
ax[1].loglog(rates,fast_s+slow_s,'--',label='Total',color='#444444')
ax[1].set(xlabel='Positive Laplace rate s',ylabel='Magnitude of response to h(s)')
ax[1].legend(fontsize=9)
ax[1].set_title('Equal ν weights remove the slow contribution entirely',fontsize=11)
for a in ax: a.grid(alpha=.2)
fig.text(.5,-.025,'Synthetic covariance control; no physical IHD spatial vertex or mass fit assumed.',ha='center',fontsize=10)
fig.savefig(ROOT/'01_covariance_channels.png',dpi=180,bbox_inches='tight')
plt.close(fig)
result={'study':'IHD-WEB-017','checks':checks,'passed':sum(x['passed'] for x in checks),'total':len(checks),
        'normalization_energy':float(energy),'pair_response_max_errors':pair_errors,
        'synthetic_pair':{'omega1':1.05,'omega2':.95,'nu1':.8,'nu2':1.2,'slow_static_fraction':.8},
        'equal_energy_control':{'flat_weights':[1.,1.],'shaped_weights':[.8,matched_nu2],'energy_each':2.},
        'status':'Exact finite quadratic identities and synthetic controls; no IHD abundance, relaxation rate, or lensing fit inferred.'}
(ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({'passed':result['passed'],'total':result['total'],'max_pair_error':max(pair_errors.values())}))
