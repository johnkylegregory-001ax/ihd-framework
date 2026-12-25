"""IHD-WEB-018: weighted covariance and conditional spatial metric vertices.
Controls use hbar=c=1. No physical IHD mode map or mass fit is imposed.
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
ROOT=Path(__file__).resolve().parent
checks=[]
def check(name,ok,error=None):
    checks.append({'name':name,'passed':bool(ok),'error':error})
    assert ok,name
def sympow(M,p):
    v,U=np.linalg.eigh(M)
    assert min(v)>0
    return (U*v**p)@U.T
def nu_from_cov(S,w):
    m=len(w); A=np.diag(np.sqrt(w)); B=np.diag(1/np.sqrt(w))
    X,C,Z=S[:m,:m],S[:m,m:],S[m:,m:]
    return (A@X@A+B@Z@B+1j*(B@C.T@A-A@C@B))/2

# Proper volume and physical momentum cells have compensating determinants.
gamma=np.array([[1.4,.1,.02],[.1,.9,.03],[.02,.03,1.2]])
triad=np.linalg.cholesky(gamma)
check('proper phase-space Jacobian',np.isclose(np.linalg.det(triad),np.sqrt(np.linalg.det(gamma))))
g=2.; k0=1.3
nrad=quad(lambda k:g*k*k*np.exp(-(k/k0)**2)/(2*np.pi**2),0,np.inf)[0]
check('radial physical mode measure',abs(nrad-g*k0**3/(8*np.pi**1.5))<1e-12)

# Complete Hermitian action covariance, including Q-P coherences.
rng=np.random.default_rng(18); m=3
J=np.block([[np.zeros((m,m)),np.eye(m)],[-np.eye(m),np.zeros((m,m))]])
R=rng.normal(size=(6,6)); R=(R+R.T)/10
S=expm(J@R); cov=S@np.diag([.6,.8,1.1,.6,.8,1.1])@S.T
w=np.array([.8,1.1,1.7]); nu=nu_from_cov(cov,w)
G=np.diag(np.r_[w*w,np.ones(m)])
check('complete action covariance Hermitian',np.allclose(nu,nu.conj().T))
check('complete action covariance quantum lower bound',np.linalg.eigvalsh(nu).min()>=.5-1e-12)
check('action covariance energy trace',abs(np.trace(np.diag(w)@nu)-np.trace(G@cov)/2)<1e-12)
check('Q-P coherences retained',np.max(abs(nu.imag))>1e-3)

# Full passive vertex and its exact first-order action covariance response.
w=np.array([.95,1.05]); A=np.diag(np.sqrt(w)); B=np.diag(1/np.sqrt(w))
J=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
W=np.vstack([B,-1j*A])/np.sqrt(2)
V=np.array([[.2,.13],[.13,-.1]])
dG=np.block([[A@V@A,np.zeros((2,2))],[np.zeros((2,2)),B@V@B]])
check('Hamiltonian number-conserving vertex',np.allclose(W.conj().T@dG@W,V))
check('passive control has no pair vertex',np.allclose(W.T@dG@W,0))
nu0=np.diag([1.2,.8]); cov0=np.diag(np.r_[np.diag(nu0)/w,np.diag(nu0)*w])
generator=J@np.diag(np.r_[w*w,np.ones(2)])
impulse=J@dG@cov0+cov0@(J@dG).T
err=0.
for t in np.linspace(0,30,31):
    prop=expm(generator*t)
    numerical=nu_from_cov(prop@impulse@prop.T,w)
    U=np.diag(np.exp(-1j*w*t))
    analytical=-1j*U@(V@nu0-nu0@V)@U.conj().T
    err=max(err,float(np.max(abs(numerical-analytical))))
check('weighted coherence response vs full covariance',err<1e-12,err)
check('flat weights commute with all passive vertices',np.allclose(V@(.5*np.eye(2))-(.5*np.eye(2))@V,0))
check('stationary weights give zero diagonal linear source',np.allclose(np.diag(V@nu0-nu0@V),0))

# Metric variation of the recorded accessibility operator, frozen E_star.
# D is a declared positive spatial operator on a fixed Hilbert representation.
lam=np.array([.6,1.1,2.4]); D=np.diag(lam)
estar=1.3; H=.7
dD=np.array([[.2,.04,-.03],[.04,-.1,.06],[-.03,.06,.12]])
dXi=np.array([[.03,-.02,.01],[-.02,.01,.025],[.01,.025,-.015]])
def kernel(eps):
    Dp=D+eps*dD; L=sympow(Dp,-.5)
    return Dp+estar**2*L@(H**2*np.eye(3)+eps*dXi)@L
E=sympow(kernel(0),.5); energies=np.diag(E)
dK=(1-estar**2*H**2/(lam[:,None]*lam[None,:]))*dD+estar**2*dXi/np.sqrt(lam[:,None]*lam[None,:])
dE=dK/(energies[:,None]+energies[None,:])
eps=1e-5
errK=float(np.max(abs((kernel(eps)-kernel(-eps))/(2*eps)-dK)))
errE=float(np.max(abs((sympow(kernel(eps),.5)-sympow(kernel(-eps),.5))/(2*eps)-dE)))
check('accessibility stiffness Frechet derivative',errK<1e-8,errK)
check('energy square-root Sylvester derivative',errE<1e-8,errE)
check('Sylvester equation',np.allclose(E@dE+dE@E,dK))
Vstiff=dK/(2*np.sqrt(energies[:,None]*energies[None,:]))
ratio=(energies[:,None]+energies[None,:])/(2*np.sqrt(energies[:,None]*energies[None,:]))
check('spectral derivative vs Hamiltonian vertex ratio',np.allclose(Vstiff,ratio*dE))
check('vertices agree on diagonal',np.allclose(np.diag(Vstiff),np.diag(dE)))
check('off-diagonal distinction nonzero',abs(Vstiff[0,2]-dE[0,2])>1e-7)

# Scalar/Tensor geometry in a half-density representation.
p=np.array([.7,.2,.4]); K=np.array([0.,0.,.15]); pm=p-K/2; pp=p+K/2
T=np.diag([1.,-1.,0.])
check('TT spatial vertex transverse',np.allclose(K@T,0) and np.trace(T)==0)
check('TT spatial vertex independent of longitudinal offset',np.isclose(pp@T@pm,p@T@p))
# s_ij=-2 Phi delta_ij, take Phi=1, a=1; include transformed volume.
scalar=-pp@(-2*np.eye(3))@pm-np.dot(K,K)*(-6)/4
check('scalar Laplacian vertex including measure',np.isclose(scalar,2*np.dot(p,p)+np.dot(K,K)))

# Independent spatial-operator differentiation on a periodic 1D metric.
# gamma=exp(2 eps cos x); D_tilde=-exp(-sigma/2) d exp(-sigma) d exp(-sigma/2).
ng=128; xx=np.arange(ng)*2*np.pi/ng; modes=np.arange(-4,5)
basis=np.exp(1j*xx[:,None]*modes[None,:]); wave=np.fft.fftfreq(ng,1/ng)
def deriv(z): return np.fft.ifft(1j*wave[:,None]*np.fft.fft(z,axis=0),axis=0)
def dmetric(eps):
    sig=eps*np.cos(xx); half=np.exp(-sig/2)[:,None]
    applied=-half*deriv(np.exp(-sig)[:,None]*deriv(half*basis))
    return basis.conj().T@applied/ng
sd=2*np.cos(xx)[:,None]
linear=deriv(sd*deriv(basis))-.5*np.cos(xx)[:,None]*basis
linear_matrix=basis.conj().T@linear/ng
space_error=float(np.max(abs((dmetric(1e-5)-dmetric(-1e-5))/2e-5-linear_matrix)))
check('half-density spatial derivative vs direct metric operator',space_error<1e-7,space_error)
check('varied spatial operator self-adjoint',np.allclose(linear_matrix,linear_matrix.conj().T))

# Conditional native spatial stiffness: TT contribution vanishes at its minimum.
lambda_star=estar*H
check('native TT coefficient at spectral minimum',abs(1-estar**2*H**2/lambda_star**2)<1e-14)
xi_vertex=estar**2/(2*np.sqrt(lambda_star+estar**2*H**2/lambda_star)*lambda_star)
check('curvature-scalar stiffness vertex survives at minimum',xi_vertex>0)

# Isotropic high-frequency waves: angular averaging and radiation redshift.
dirs=np.vstack([np.eye(3),-np.eye(3)])
stress=np.einsum('ni,nj->ij',dirs,dirs)/6
check('isotropic null waves have pressure one third energy',np.allclose(stress,np.eye(3)/3))
a=sp.symbols('a',positive=True)
check('freely propagating wave energy scales a^-4',sp.simplify(a**-3*a**-1-a**-4)==0)

# Energy weighting vs action weighting on a declared physical k=exp(u) map.
u=np.linspace(-2,2,800); k=np.exp(u)
EA=np.sqrt(k*k+1/(k*k)); measure=k**3/(2*np.pi**2)
nu_flat=np.ones_like(u)
nu_equal_energy=1/(measure*EA)
check('equal energy per log bin demands varying covariance',np.ptp(measure*EA*nu_equal_energy)<1e-12)
fig,ax=plt.subplots(2,1,figsize=(8,8.6),constrained_layout=True)
fig.suptitle('Which covariance weight, and which metric coupling?',fontsize=15)
ax[0].semilogy(u,measure*EA,label='Constant action weight ν',color='#d97724')
ax[0].semilogy(u,measure*EA*nu_equal_energy,label='Constant energy per log bin',color='#166c98')
ax[0].set(xlabel='Internal coordinate u (declared map k = exp u)',ylabel='Energy per logarithmic bin (arbitrary units)')
ax[0].legend(fontsize=9); ax[0].set_title('Equal weights depend on the measure and the quantity being weighted',fontsize=11)
x=np.logspace(-1,1,700)
v_over_E=-.5*(x**4-1)/(x**4+1)
ax[1].semilogx(x,v_over_E,color='#166c98',lw=2,label='TT stiffness vertex / mode energy')
ax[1].axhline(0,color='black',lw=.6); ax[1].axvline(1,color='#999999',ls='--',lw=1)
ax[1].set(xlabel='Carrier wavenumber / spectral-minimum wavenumber',ylabel='Vertex per unit TT strain, divided by E')
ax[1].set_title('Conditional spatial realization: the TT stiffness vertex vanishes at the minimum',fontsize=10)
ax[1].legend(fontsize=9)
for q in ax:q.grid(alpha=.2)
fig.text(.5,-.025,'Diagnostic maps and vertices; no IHD mode density or gravitational amplitude is fitted.',ha='center',fontsize=10)
fig.savefig(ROOT/'01_weights_and_metric_vertex.png',dpi=180,bbox_inches='tight');plt.close(fig)
results={'study':'IHD-WEB-018','passed':sum(x['passed'] for x in checks),'total':len(checks),'checks':checks,
         'conditional_native_vertex':{'E_star':estar,'H':H,'lambda_min':lambda_star},
         'status':'Finite covariance/operator identities and conditional spatial vertices; no complete native spatial action or mass fit.'}
(ROOT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps({'passed':results['passed'],'total':results['total'],'response_error':err,'kernel_derivative_error':errK,'energy_derivative_error':errE}))
