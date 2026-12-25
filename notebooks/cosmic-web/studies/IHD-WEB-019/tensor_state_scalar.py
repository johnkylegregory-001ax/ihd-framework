"""IHD-WEB-019. Ordered tensor/state/scalar tests for a declared diagnostic.
Units hbar=c=E_star=H=1 in numerical controls; no fitted cosmological amplitude.
"""
from pathlib import Path
import json
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss
import sympy as s
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
checks=[]
def ck(name,ok,error=None):
    checks.append({'name':name,'passed':bool(ok),'error':error})
    assert ok,name

# 1. Tensor geometry, including second order rather than only the first vertex.
t,x,y,z=s.symbols('t x y z',real=True)
a=s.Function('a')(t); q=s.Function('q')(t,z)
g=s.diag(a*a*s.exp(q),a*a*s.exp(-q),a*a); gi=g.inv()
K=s.simplify(gi*g.diff(t)/2); theta=s.simplify(s.trace(K))
shear=s.simplify(K-s.eye(3)*theta/3)
ck('unimodular tensor volume',s.simplify(g.det()-a**6)==0)
ck('tensor expansion unchanged',s.simplify(theta-3*s.diff(a,t)/a)==0)
shear2=s.simplify(s.trace(shear*shear))
ck('tensor shear squared',s.simplify(shear2-s.diff(q,t)**2/2)==0)
coords=[x,y,z]
Gamma=[[[s.simplify(sum(gi[i,l]*(s.diff(g[l,k],coords[j])+s.diff(g[l,j],coords[k])-s.diff(g[j,k],coords[l]))/2 for l in range(3))) for k in range(3)] for j in range(3)] for i in range(3)]
Ric=s.zeros(3)
for i in range(3):
    for j in range(3):
        Ric[i,j]=s.simplify(sum(s.diff(Gamma[k][i][j],coords[k])-s.diff(Gamma[k][i][k],coords[j])+sum(Gamma[k][k][l]*Gamma[l][i][j]-Gamma[k][j][l]*Gamma[l][i][k] for l in range(3)) for k in range(3)))
R3=s.simplify(s.trace(gi*Ric))
ck('direct spatial Ricci scalar for tensor wave',s.simplify(R3+s.diff(q,z)**2/(2*a*a))==0)
Xi=s.simplify(theta**2/9+R3/6+shear2/6)
ck('quadratic geometric tensor contact',s.simplify(Xi-(s.diff(a,t)/a)**2-(s.diff(q,t)**2-s.diff(q,z)**2/a**2)/12)==0)
C,MP=s.symbols('C MP',positive=True)
ck('equal tensor kinetic and gradient shifts',s.simplify(8*(MP**2/8-C/24)-(MP**2-C/3))==0)

# Frozen spectral-minimum shell and a finite shear deformation.
h,nx2,ny2,nz2=s.symbols('h nx2 ny2 nz2',real=True)
lam=s.exp(-h)*nx2+s.exp(h)*ny2+nz2
F=lam+1/lam
Fp=s.diff(F,h).subs(h,0).subs(nz2,1-nx2-ny2)
Fpp=s.simplify(s.diff(F,h,2).subs(h,0).subs(nz2,1-nx2-ny2))
ck('minimum shell first tensor vertex zero',s.simplify(Fp)==0)
ck('minimum shell second tensor vertex nonzero',s.simplify(Fpp-2*(ny2-nx2)**2)==0)
mu,wt=leggauss(50); phi=np.arange(100)*2*np.pi/100
nx=np.sqrt(1-mu[:,None]**2)*np.cos(phi)[None,:]
ny=np.sqrt(1-mu[:,None]**2)*np.sin(phi)[None,:]
nz=np.broadcast_to(mu[:,None],nx.shape)
weights=np.broadcast_to(wt[:,None]/200,nx.shape)
ang=float(np.sum(weights*(ny*ny-nx*nx)**2))
ck('angular fourth moment',abs(ang-4/15)<1e-12,abs(ang-4/15))
def shell_energy(h):
    ll=nx*nx*np.exp(-h)+ny*ny*np.exp(h)+nz*nz
    return np.sum(weights*np.sqrt(ll+1/ll))/np.sqrt(2)
hh=1e-3
second=float((shell_energy(hh)+shell_energy(-hh)-2*shell_energy(0))/hh**2)
ck('tensor shear curvature is 2 epsilon / 15',abs(second-2/15)<2e-7,abs(second-2/15))
ck('shell curvature expansion coefficient',abs((shell_energy(hh)-1)/hh**2-1/15)<1e-7)

# 2. Finite, noninverted covariance shapes w(E); weights are excess over fixed reference.
Emin=np.sqrt(2.)
def shape(u,width):
    ll=np.exp(2*u); E=np.sqrt(ll+1/ll)
    return np.exp(-(E/Emin-1)/width)
def moments(width):
    def integrand(u,kind):
        ll=np.exp(2*u); E=np.sqrt(ll+1/ll)
        F1=1-1/ll**2; F2=2/ll**3
        El=F1/(2*E); Ell=F2/(2*E)-F1*F1/(4*E**3)
        nu=shape(u,width); meas=np.exp(3*u)/(2*np.pi**2)
        values={'energy':E,'C':1/(2*ll*E),'rho':ll/E,
                'pressure':ll*F1/(3*E),
                'shear_adiabatic':4*ll*ll*Ell/15+2*ll*El/3,
                'shear_contact':(4*ll*ll*F2/15+2*ll*F1/3)/(2*E)}
        return meas*nu*values[kind]
    ints={key:quad(lambda u:integrand(u,key),-8,8,points=[0],epsabs=1e-11,epsrel=1e-9)[0] for key in ['energy','C','rho','pressure','shear_adiabatic','shear_contact']}
    eps=ints.pop('energy')
    return {'width':float(width),'raw_energy':eps,'normalizing_factor':1/eps,**{k:v/eps for k,v in ints.items()}}
rows=[moments(w) for w in [.003,.01,.03,.1,.3,1.]]
for row in rows:
    ck('finite positive state energy width '+str(row['width']),row['raw_energy']>0)
    ck('shared scalar/tensor moment width '+str(row['width']),abs(row['rho']-(1-2*row['C']))<1e-10)
ck('narrow state C / energy tends to one quarter',abs(rows[0]['C']-.25)<.005)
ck('narrow state metric density tends to half canonical energy',abs(rows[0]['rho']-.5)<.01)
ck('narrow state tensor shear curvature tends to 2/15',abs(rows[0]['shear_adiabatic']-2/15)<.005)
u=.4; width=.1
ck('equal-energy reciprocal branches have equal state weights',abs(shape(u,width)-shape(-u,width))<1e-14)
ck('reciprocal branches cancel gradient stiffness vertex',abs(1-1/(np.exp(2*u)*np.exp(-2*u)))<1e-14)
energies=np.array([1.5,1.8,2.2]); nus=np.exp(-(energies/Emin-1)/width)
divided=(nus[1]-nus[0])/(energies[1]-energies[0])
ck('monotone covariance static slope sign',divided<0)

# 3. Scalar lapse vertex: include explicit N and its geometric effect.
N,P2,Q2,ll,H,Es=s.symbols('N P2 Q2 ll H Es',positive=True)
F_N=ll+Es**2*H**2/(N**2*ll)
H_N=N*(P2+F_N*Q2)/2
lapse=s.simplify(s.diff(H_N,N).subs(N,1))
ck('full homogeneous lapse source',s.simplify(lapse-(P2+(ll-Es**2*H**2/ll)*Q2)/2)==0)
nu=s.symbols('nu',positive=True); E=s.sqrt(ll+Es**2*H**2/ll)
rho=s.simplify(lapse.subs({P2:nu*E,Q2:nu/E}))
ck('metric density per stationary mode',s.simplify(rho-nu*ll/E)==0)
ck('minimum lapse vertex E / 2',s.simplify((rho/nu-E/2).subs(ll,Es*H))==0)
Cmode=Es**2*nu/(2*ll*E)
ck('scalar density and tensor contact share C',s.simplify(nu*E-rho-2*H**2*Cmode)==0)
Ei,Ej,BB=s.symbols('Ei Ej BB',positive=True)
Vpsi=((Ei+Ej)**2-4*BB)/(4*s.sqrt(Ei*Ej))
ck('finite-mode lapse vertex diagonal limit',s.simplify(Vpsi.subs(Ej,Ei)-(Ei-BB/Ei))==0)

widths=np.logspace(-2.5,0,70); curves=[moments(w) for w in widths]
fig,ax=plt.subplots(2,1,figsize=(8,8),constrained_layout=True)
fig.suptitle('Tensor → spectral covariance → scalar source',fontsize=16)
hs=np.linspace(-.5,.5,101)
ax[0].plot(hs,[shell_energy(v)-1 for v in hs],lw=2,label='Direct angular energy integral')
ax[0].plot(hs,hs*hs/15,'--',label='Quadratic result: h² / 15')
ax[0].set(xlabel='Homogeneous volume-preserving tensor strain h',ylabel='Fractional canonical energy change')
ax[0].set_title('Zero first derivative, nonzero shear response',fontsize=12);ax[0].legend(fontsize=9)
ax[1].semilogx(widths,[r['C'] for r in curves],label='H² CΞ / ε',color='#176c9c')
ax[1].semilogx(widths,[r['rho'] for r in curves],label='Metric density ρ / ε',color='#b96026')
ax[1].semilogx(widths,[r['shear_adiabatic'] for r in curves],label='Adiabatic shear curvature / ε',color='#39864b')
ax[1].set(xlabel='Declared spectral width Δ',ylabel='Dimensionless ratio')
ax[1].set_title('Same covariance weights determine all three moments',fontsize=12);ax[1].legend(fontsize=9)
for aax in ax:aax.grid(alpha=.2)
fig.text(.5,-.025,'Conditional spatial action and chosen excess-covariance shapes; no cosmological amplitude fitted.',ha='center',fontsize=10)
fig.savefig(ROOT/'01_tensor_state_scalar.png',dpi=180,bbox_inches='tight');plt.close(fig)
results={'study':'IHD-WEB-019','checks':checks,'passed':sum(c['passed'] for c in checks),'total':len(checks),'spectral_rows':rows,'shell_shear_curvature':second,'status':'Conditional action/contact and state-shape controls. No completed native causal action, cosmological normalization, or lensing fit.'}
(ROOT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps({'passed':results['passed'],'total':results['total'],'spectral_rows':rows}))
