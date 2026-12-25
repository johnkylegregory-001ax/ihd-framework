"""State observability, physical mode measure, and exchanging spatial interface.
Conditional calculations; no fitted cosmological normalization or new IHD action.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks=[]
def check(label,test):
    assert bool(test),label
    checks.append(label)

# Interacting-sector gauge transformation and local energy projection.
a,h,r,Q,alpha,dr,U=sp.symbols('a h r Q alpha dr U', nonzero=True,real=True)
rp=-3*h*r+a*Q
D=dr-rp*U/r
Dt=(dr-rp*alpha)-rp*(U-r*alpha)/r
check('exchanging-sector comoving density invariant',sp.simplify(Dt-D)==0)
naive=sp.expand((dr-rp*alpha)+3*h*(U-r*alpha)-(dr+3*h*U))
check('old separate-conservation combination acquires exchange term',sp.simplify(naive+a*Q*alpha)==0)
dc,dcp,E,dE,cp,psi=sp.symbols('dc dcp E dE cp psi',real=True)
Qclock=-E*cp/a
dQclock=-(cp*dE+E*dcp-E*cp*psi)/a
check('clock energy-transfer lapse cancellation',sp.simplify(a*(dQclock+Qclock*psi)+cp*dE+E*dcp)==0)
# Dust receiving energy parallel to its velocity has no extra acceleration.
v,vp,ps=sp.symbols('v vp ps',real=True)
lhs=rp*v+r*vp+4*h*r*v
rhs=r*ps+a*Q*v
check('parallel dust transfer preserves velocity equation',sp.simplify(lhs-rhs-r*(vp+h*v-ps))==0)
# Summing equal/opposite exchange gives a gauge-invariant total source.
Q1,Q2=sp.symbols('Q1 Q2')
check('total comoving density invariant for conserved sum',sp.simplify((-a*(Q1+Q2)*alpha).subs(Q2,-Q1))==0)

# Independent linear mixed-index covariant divergence in four dimensions.
eta,xx,yy,zz=sp.symbols('eta xx yy zz',real=True);kk=sp.symbols('kk',real=True)
co=[eta,xx,yy,zz];aa=sp.Function('a')(eta);wave=sp.exp(sp.I*kk*xx)
Phi=sp.Function('Phi')(eta);Psi=sp.Function('Psi')(eta)
rho=sp.Function('rho')(eta);press=sp.Function('p')(eta)
dR=sp.Function('dR')(eta);dP=sp.Function('dP')(eta);UU=sp.Function('U')(eta);Pi=sp.Function('Pi')(eta)
g0=aa**2*sp.diag(-1,1,1,1);gi0=g0.inv()
g1=aa**2*wave*sp.diag(-2*Psi,-2*Phi,-2*Phi,-2*Phi);gi1=-gi0*g1*gi0
def metric_derivative(g,l,m,n):return sp.diff(g[l,n],co[m])+sp.diff(g[l,m],co[n])-sp.diff(g[m,n],co[l])
G0={};G1={}
for l in range(4):
    for m in range(4):
        for n in range(4):
            G0[l,m,n]=sum(gi0[l,j]*metric_derivative(g0,j,m,n)/2 for j in range(4))
            G1[l,m,n]=sum((gi0[l,j]*metric_derivative(g1,j,m,n)+gi1[l,j]*metric_derivative(g0,j,m,n))/2 for j in range(4))
T0=sp.diag(-rho,press,press,press)
T1=wave*sp.diag(-dR,dP-Pi,dP+Pi/2,dP+Pi/2)
T1[0,1]=-sp.I*kk*UU*wave;T1[1,0]=sp.I*kk*UU*wave
def divergence(n):
    out=sum(sp.diff(T1[m,n],co[m]) for m in range(4))
    for m in range(4):
        for l in range(4):
            out+=G0[m,m,l]*T1[l,n]-G0[l,m,n]*T1[m,l]+G1[m,m,l]*T0[l,n]-G1[l,m,n]*T0[m,l]
    return sp.simplify(out/wave)
HH=sp.diff(aa,eta)/aa
energy_lhs=sp.diff(dR,eta)+3*HH*(dR+dP)-3*(rho+press)*sp.diff(Phi,eta)+kk**2*UU
momentum_lhs=sp.diff(UU,eta)+4*HH*UU-dP-(rho+press)*Psi+Pi
check('four-dimensional perturbed energy divergence',sp.simplify(divergence(0)+energy_lhs)==0)
check('four-dimensional perturbed momentum divergence',sp.simplify(divergence(1)+sp.I*kk*momentum_lhs)==0)

# Native homogeneous work histories: two independent oscillators with the
# prior F(a,H), now retaining the full initial two-mode covariance.
kappas=np.array([1.5,2.4]);e02=.7;run=4.
J=np.block([[np.zeros((2,2)),np.eye(2)],[-np.eye(2),np.zeros((2,2))]])
times=np.linspace(0,8,161)
def stiffness(t):
    aa=(1+1.5*t)**(2/3);H=1/(1+1.5*t)
    v=(kappas/aa)**2
    return v+(e02*H*H+run*H**4)/v
def matrix(t):return np.diag(np.r_[stiffness(t),np.ones(2)])
def srhs(t,y):return (J@matrix(t)@y.reshape(4,4)).ravel()
sol=solve_ivp(srhs,[0,8],np.eye(4).ravel(),t_eval=times,rtol=2e-12,atol=2e-14)
SS=sol.y.T.reshape(-1,4,4)
check('symplectic propagation',sol.success and max(np.linalg.norm(S@J@S.T-J) for S in SS)<1e-9)
basis=[]
for i in range(4):
    for j in range(i,4):
        B=np.zeros((4,4));B[i,j]=1;B[j,i]=1
        if i!=j:B/=np.sqrt(2)
        basis.append(B)
check('orthonormal covariance basis',np.allclose([[np.trace(B@C) for C in basis] for B in basis],np.eye(10)))
G1=np.diag([2.,0,0,0]);G2=np.diag([0,2.,0,0])
G12=np.zeros((4,4));G12[0,1]=G12[1,0]=1
def design(probes):
    return np.array([[.5*np.trace(G@S@B@S.T) for B in basis] for G in probes for S in SS])
Oh=design([G1,G2]);Of=design([G1,G2,G12])
sh=np.linalg.svd(Oh,compute_uv=False);sf=np.linalg.svd(Of,compute_uv=False)
rankh=int(np.sum(sh>sh[0]*1e-10));rankf=int(np.sum(sf>sf[0]*1e-10))
check('homogeneous state rank is six of ten',rankh==6)
check('one spatial mixing channel supplies remaining four',rankf==10)
omega=np.sqrt(stiffness(0));nu=np.array([.9,1.1])
Sigma0=np.diag(np.r_[nu/omega,nu*omega])
SigmaP=Sigma0.copy();SigmaP[0,1]=SigmaP[1,0]=.04
SigmaM=Sigma0.copy();SigmaM[0,1]=SigmaM[1,0]=-.04
def vec(S):return np.array([np.trace(B@S) for B in basis])
def physical(S):return np.linalg.eigvalsh(S+.5j*J).min()
check('both indistinguishable states are quantum admissible',physical(SigmaP)>0 and physical(SigmaM)>0)
hom_difference=float(np.max(np.abs(Oh@(vec(SigmaP)-vec(SigmaM)))))
mix_difference=float(np.max(np.abs(Of@(vec(SigmaP)-vec(SigmaM)))))
check('same homogeneous work-inferred variances',hom_difference<1e-12)
check('spatial mixing distinguishes the states',mix_difference>.07)
y=Of@vec(SigmaP)
recovered=np.linalg.lstsq(Of,y,rcond=None)[0]
recovered_sigma=sum(c*B for c,B in zip(recovered,basis))
rec_error=float(np.linalg.norm(recovered_sigma-SigmaP))
check('initial covariance reconstructed',rec_error<1e-10 and physical(recovered_sigma)>0)

# Physical continuum count in a separate ordinary scalar control, with
# normal-ordered Gaussian occupation. Physical k, not the internal IHD q.
k0=1.3;mass=.8;gdeg=1
num=quad(lambda k:k*k*np.exp(-(k/k0)**2)/(2*np.pi**2),0,np.inf,epsabs=1e-13)[0]
num_exact=k0**3/(8*np.pi**1.5)
energy=quad(lambda k:k*k*np.sqrt(k*k+mass*mass)*np.exp(-(k/k0)**2)/(2*np.pi**2),0,np.inf,epsabs=1e-13)[0]
check('absolute Gaussian number normalization',abs(num-num_exact)<1e-12)
box_results=[]
for L in [4.,8.,16.]:
    dk=2*np.pi/L;N=int(np.ceil(7*k0/dk));grid=dk*np.arange(-N,N+1)
    kk2=grid[:,None,None]**2+grid[None,:,None]**2+grid[None,None,:]**2
    occ=np.exp(-kk2/k0**2)
    boxn=occ.sum()/L**3;boxe=(np.sqrt(kk2+mass**2)*occ).sum()/L**3
    box_results.append({'L':L,'number_density':float(boxn),'energy_density':float(boxe),'relative_energy_error':float(abs(boxe/energy-1))})
check('box-to-continuum energy convergence',box_results[-1]['relative_energy_error']<box_results[0]['relative_energy_error'] and box_results[-1]['relative_energy_error']<1e-6)

# A different physical map of the same internal trace changes absolute density.
# This is not a coordinate transformation of one already fixed physical model.
def mapped_density(scale):
    return quad(lambda u:scale**3*np.exp(3*u)/(2*np.pi**2)*np.sqrt(2*np.cosh(2*u))*np.exp(-u*u/.32),-1.5,1.5,epsabs=1e-12)[0]
base=mapped_density(1)
map_scales=np.geomspace(.1,10,81)
ratios=np.array([mapped_density(s)/base for s in map_scales])
check('absolute map scale enters cubically',np.max(np.abs(ratios/map_scales**3-1))<1e-12)

# Newtonian-gauge vertices from a local scalar ADM Hamiltonian.
z,ap,ps,ph,P2,grad2,M2phi2=sp.symbols('z ap ps ph P2 grad2 M2phi2',real=True)
N=1+z*ps;sqrth=ap**3*(1-2*z*ph)**sp.Rational(3,2)
hinv=1/(ap**2*(1-2*z*ph))
Hamiltonian=N*(P2/sqrth+sqrth*(hinv*grad2+M2phi2))/2
vertex=sp.simplify(sp.diff(Hamiltonian,z).subs(z,0))
expected=(ap**-3*(ps+3*ph)*P2+ap*(ps-ph)*grad2+ap**3*(ps-3*ph)*M2phi2)/2
check('local scalar ADM lapse and spatial vertices',sp.simplify(vertex-expected)==0)
# Finite-K gradient product in the density vertex.
px,py,pz,kx,ky,kz=sp.symbols('px py pz kx ky kz')
pv=sp.Matrix([px,py,pz]);kv=sp.Matrix([kx,ky,kz])
check('finite-wavevector gradient vertex',sp.expand((pv-kv/2).dot(pv+kv/2)-pv.dot(pv)+kv.dot(kv)/4)==0)

plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8,5))
ax.semilogy(np.arange(1,11),np.maximum(sh/sh[0],1e-17),'o-',label='Two homogeneous channels: rank 6')
ax.semilogy(np.arange(1,11),sf/sf[0],'s-',label='Add a spatial mixing channel: rank 10')
ax.set(xlabel='Singular-value index',ylabel='Relative singular value',title='Spatial correlations complete this two-mode reconstruction',xticks=np.arange(1,11))
ax.legend();ax.grid(alpha=.15);fig.tight_layout();fig.savefig(OUT/'01_state_observability.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8,5))
ax.loglog(map_scales,ratios,lw=2,color='#176a79')
ax.scatter([.5,1,2],[.125,1,8],color='#aa5336',zorder=3)
ax.set(xlabel='Physical map scale / reference scale',ylabel='Energy density / reference density',title='A fixed log-width does not determine modes per physical volume')
ax.text(.04,.80,'Fixed internal energy and state profile\nDifferent physical maps: density scales as length⁻³',transform=ax.transAxes)
ax.grid(alpha=.15);fig.tight_layout();fig.savefig(OUT/'02_mode_density_scale.png',dpi=180);plt.close(fig)
results={'checks_passed':len(checks),'checks':checks,'state_observability':{'homogeneous_rank':rankh,'with_spatial_probe_rank':rankf,'covariance_dimension':10,'full_design_condition_number':float(sf[0]/sf[-1]),'homogeneous_state_difference':hom_difference,'spatial_state_difference':mix_difference,'reconstruction_error':rec_error,'initial_state_min_uncertainty_eigenvalue':float(physical(SigmaP))},'physical_measure_control':{'number_density':num,'energy_density':energy,'k0':k0,'mass':mass,'box_results':box_results,'internal_map_cubic_scaling_verified':True},'scope':'Finite Gaussian state observability, conditional physical mode measure, local scalar metric-vertex control, and exchanging-sector spatial conservation interface. Not a completed causal IHD spatial theory or a cosmological normalization.'}
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
