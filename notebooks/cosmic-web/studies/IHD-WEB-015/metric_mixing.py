"""IHD-WEB-015: spatial Hessian ambiguity and covariant mixing benchmark.

Natural units c=hbar=1. This is not a selected native IHD completion.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.integrate import quad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks=[]
def check(name, condition):
    if not bool(condition):raise AssertionError(name)
    checks.append(name)

# Spatial-only clock operators. Variables are amplitudes of real Fourier modes.
a,K,dY,B,C=sp.symbols('a K dY B C', real=True)
v,n,zeta=sp.symbols('v n zeta',real=True)
L=a*K*K*(-dY*v*v/2+B*v*n+4*C*v*zeta)
H=sp.hessian(L,(v,n,zeta))
expected=a*K*K*sp.Matrix([[-dY,B,4*C],[B,0,0],[4*C,0,0]])
check('spatial gradient and two mixed vertices from one Hessian',H==expected)
check('mixed variations commute',H==H.T)
check('spatial additions vanish for homogeneous modes',H.subs(K,0)==sp.zeros(3))

# Constraint reduction as a Schur complement, with a genuinely nondynamical test variable.
D,Lmix,A,Jv,Jn=sp.symbols('D Lmix A Jv Jn',nonzero=True,real=True)
Lquad=(D*v*v+2*Lmix*v*n+A*n*n)/2-Jv*v-Jn*n
nsol=sp.solve(sp.diff(Lquad,n),n)[0]
Lred=sp.simplify(Lquad.subs(n,nsol))
check('constraint-reduced inverse response',sp.simplify(sp.diff(Lred,v,2)-(D-Lmix**2/A))==0)
check('constraint-reduced source',sp.simplify(-sp.diff(Lred,v).subs(v,0)-(Jv-Lmix*Jn/A))==0)

# Independently build the full static linearized Einstein tensor from h_mu_nu.
Psi,Phi,phi,rho=sp.symbols('Psi Phi phi rho',real=True)
kx,ky,kz=sp.symbols('kx ky kz',real=True)
p=[0,kx,ky,kz];k2=kx*kx+ky*ky+kz*kz
eta=sp.diag(-1,1,1,1)
h=sp.diag(-2*Psi,-2*Phi,-2*Phi,-2*Phi)
htrace=sp.trace(eta*h)
Ric=sp.zeros(4)
for mu in range(4):
    for nu in range(4):
        term=sum(-eta[al,al]*p[al]*p[mu]*h[al,nu]-eta[al,al]*p[al]*p[nu]*h[al,mu] for al in range(4))
        Ric[mu,nu]=sp.simplify((term+k2*h[mu,nu]+p[mu]*p[nu]*htrace)/2)
R=sp.simplify(sp.trace(eta*Ric));Ein=sp.simplify(Ric-eta*R/2)
check('independent Newtonian 00 Einstein tensor',sp.simplify(Ein[0,0]+2*k2*Phi)==0)
check('independent traceless spatial Einstein tensor',sp.simplify(Ein[1,2]-kx*ky*(Psi-Phi))==0)
check('independent scalar curvature',sp.simplify(R-2*k2*(Psi-2*Phi))==0)

# S = integral sqrt(-g) [(F0+f phi) R/2 - Z (grad phi)^2/2 - eps phi^2/2] + Sm.
F0,Z,eps=sp.symbols('F0 Z eps',positive=True)
f=sp.symbols('f',real=True)
Zeff=Z+3*f*f/(2*F0)
phik=f*rho/(2*F0*(Zeff*k2+eps))
PN=-rho/(2*F0*k2)
Phip=PN+f*phik/(2*F0);Psip=PN-f*phik/(2*F0)
sub={Phi:Phip,Psi:Psip,phi:phik}
T=sp.zeros(4);T[0,0]=rho
mix=sp.Matrix(4,4,lambda mu,nu:f*(-p[mu]*p[nu]+eta[mu,nu]*k2)*phi)
res=(F0*Ein-T-mix).subs(sub)
check('all linearized metric components satisfied',all(sp.simplify(e)==0 for e in res))
scalar=(-Z*k2*phi-eps*phi+f*R/2).subs(sub)
check('original scalar equation satisfied',sp.simplify(scalar)==0)
check('linear mixing stress is identically conserved',all(sp.simplify(sum(eta[mu,mu]*p[mu]*mix[mu,nu] for mu in range(4)))==0 for nu in range(4)))
check('Weyl potential cancellation',sp.simplify(Phip+Psip-2*PN)==0)
check('zero coupling recovers metric GR response',sp.simplify(Psip.subs(f,0)-PN)==0 and sp.simplify(Phip.subs(f,0)-PN)==0)

# Einstein-frame kinetic coefficient supplies an independent check on trace elimination.
x=sp.symbols('x',real=True)
F=F0+f*x
ZE=F0*(Z/F+sp.Rational(3,2)*(f/F)**2)
check('Einstein-frame kinetic normalization matches trace reduction',sp.simplify(ZE.subs(x,0)-Zeff)==0)
alpha=f*f/(2*F0*Zeff)
mu=sp.simplify(Psip/PN)
check('motion transfer matches Yukawa form',sp.simplify(mu-(1+alpha*k2/(k2+eps/Zeff)))==0)
check('positive bare kinetic coefficient gives enhancement below one third',sp.simplify(sp.Rational(1,3)-alpha-Z/(3*Zeff))==0)
check('range-amplitude relation',sp.simplify(alpha-(1-Z/Zeff)/3)==0)
Mass=sp.symbols('Mass',positive=True)
integrated_phi=f*Mass/(2*F0*eps)
integrated_mix_density=f*(eps/Zeff*integrated_phi-f*Mass/(2*F0*Zeff))
check('localized linear mixing density integrates to zero',sp.simplify(integrated_mix_density)==0)

# Direct solve of original coupled equations, independent of eliminated formulas.
rng=np.random.default_rng(1515);errors=[]
for _ in range(30):
    Fv,Zv,ev,kv=10**rng.uniform(-1,1,4);fv=rng.uniform(-3,3);rv=rng.uniform(.1,2)
    # Unknown order Phi, Psi, phi. Equations: 00, traceless spatial, scalar.
    matrix=np.array([[-2*Fv*kv*kv,0,fv*kv*kv],[Fv,-Fv,-fv],[-2*fv*kv*kv,fv*kv*kv,-Zv*kv*kv-ev]])
    exact=np.linalg.solve(matrix,[rv,0,0])
    ze=Zv+3*fv*fv/(2*Fv);ph=fv*rv/(2*Fv*(ze*kv*kv+ev));pn=-rv/(2*Fv*kv*kv)
    closed=np.array([pn+fv*ph/(2*Fv),pn-fv*ph/(2*Fv),ph])
    errors.append(float(np.max(np.abs(exact-closed))/max(np.max(np.abs(exact)),1e-15)))
check('30 direct coupled matrix solves',max(errors)<1e-12)

# Point-source force and bending; GM is small enough for the chosen ray impact scales.
rr=np.geomspace(.05,20,200);alpha0=.25;ell=1.;GM=1e-6
potential=lambda r:-GM/r*(1+alpha0*np.exp(-r/ell))
step=1e-4*rr
deriv=(potential(rr-2*step)-8*potential(rr-step)+8*potential(rr+step)-potential(rr+2*step))/(12*step)
force_ratio=deriv/(GM/rr**2)
formula=1+alpha0*(1+rr/ell)*np.exp(-rr/ell)
force_error=float(np.max(np.abs(force_ratio-formula)))
check('point-source force includes derivative of Yukawa factor',force_error<1e-9)
bend_errors=[]
for impact in [.2,1.,5.]:
    angle=quad(lambda zz:2*GM*impact/(impact*impact+zz*zz)**1.5,-np.inf,np.inf,epsabs=1e-15)[0]
    bend_errors.append(float(abs(angle/(4*GM/impact)-1)))
check('point-source weak deflection unchanged at fixed bare coupling',max(bend_errors)<1e-10)

# Independent real-space convolution vs Fourier transform for a Gaussian source, at center.
Fv,Zv,fv,ev,Rg=1.,1.,1.,.4,.7
ze=Zv+3*fv*fv/(2*Fv);ellg=np.sqrt(ze/ev)
real0=fv/(2*Fv*ze)*quad(lambda r:r*np.exp(-r/ellg-r*r/(2*Rg*Rg)),0,np.inf)[0]
fourier0=quad(lambda k:k*k*(2*np.pi)**1.5*Rg**3*np.exp(-k*k*Rg*Rg/2)*fv/(2*Fv*(ze*k*k+ev))/(2*np.pi**2),0,np.inf)[0]
kernel_error=abs(real0/fourier0-1)
check('normalized mixed scalar kernel in real and Fourier space',kernel_error<1e-10)

# A constant zero mismatch cannot solve the same trial action on arbitrary nonzero Rbar.
Rbar=sp.symbols('Rbar',real=True)
background_scalar=f*Rbar/2
check('curved-background scalar tadpole exposed',sp.diff(background_scalar,Rbar)==f/2)

plt.rcParams.update({'font.size':12,'axes.titlesize':14,'figure.dpi':150})
fig,ax=plt.subplots(figsize=(8,5.2),layout='constrained')
q=np.geomspace(.02,50,400)
for av,col in [(.1,'#176b80'),(.25,'#be653f'),(1/3,'#6b5a94')]:
    ax.plot(q,1+av*q*q/(1+q*q),color=col,lw=2.5,label=fr'Motion: $\alpha={av:.3g}$')
ax.axhline(1,color='black',lw=2,ls='--',label=r'Lensing: $\Sigma=1$')
ax.set(xscale='log',xlabel=r'Physical wavenumber $k\ell_{\rm eff}$',ylabel='Response relative to GR at fixed source',ylim=(.975,1.36),title='Curvature-mixing benchmark: motion and lensing differ')
ax.legend(loc='upper left',fontsize=10);ax.grid(alpha=.2)
fig.savefig(OUT/'01_motion_lensing_test.png');plt.close(fig)

fig,ax=plt.subplots(figsize=(8,5.2),layout='constrained')
xx=np.geomspace(.03,20,400);al=.25
ax.plot(xx,1+al*np.exp(-xx),lw=2.5,color='#176b80',label='Potential enhancement')
ax.plot(xx,1+al*(1+xx)*np.exp(-xx),lw=2.5,color='#be653f',label='Radial force enhancement')
ax.axhline(1,color='black',ls='--',lw=2,label='Light deflection enhancement')
ax.set(xscale='log',xlabel=r'Distance $r/\ell_{\rm eff}$',ylabel='Ratio to GR at fixed source',title=r'Point-source control: $\alpha=0.25$',ylim=(.98,1.28))
ax.legend(loc='upper right',fontsize=10);ax.grid(alpha=.2)
fig.savefig(OUT/'02_force_and_deflection.png');plt.close(fig)

result={'checks_passed':len(checks),'checks':checks,'direct_solve_max_relative_error':max(errors),'point_force_max_error':force_error,'deflection_max_relative_error':max(bend_errors),'mixed_kernel_relative_error':kernel_error,
 'example':{'F0':1.,'Z':1.,'f':1.,'epsilon':.4,'Zeff':2.5,'alpha':.2,'range_bare':np.sqrt(1/.4),'range_effective':np.sqrt(2.5/.4)},
 'scope':'Spatial ambiguity proof plus a standard Lorentz-covariant curvature-mixing benchmark about Minkowski. No selection of native IHD coefficients or cosmological fit; fixed-source linear lensing cancellation only.'}
(OUT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
