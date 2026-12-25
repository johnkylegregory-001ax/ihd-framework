"""IHD-WEB-020: one-state retarded response, coordinate check, scalar transfer.
Frozen diagnostic background, hbar=c=E_star=H=1. No cosmological fit.
"""
from pathlib import Path
import json
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import spherical_jn
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
checks=[]
def ck(name,ok,error=None):
    checks.append({'name':name,'passed':bool(ok),'error':error}); assert ok,name
WIDTH=.03
def grid(n):
    u,du=leggauss(n); u=3*u; du=3*du
    p=np.exp(u); lam=p*p; E=np.sqrt(lam+1/lam)
    F1=1-1/lam**2; F2=2/lam**3
    El=F1/(2*E); Ell=F2/(2*E)-F1**2/(4*E**3)
    v=2*p*El; meas=du*p**3/(2*np.pi**2)
    nu=np.exp(-(E/np.sqrt(2)-1)/WIDTH)
    nu/=np.sum(meas*nu*E); deriv=-nu/(np.sqrt(2)*WIDTH)
    D=meas*nu*(4*lam**2*F2/15+2*lam*F1/3)/(2*E)
    A=meas*nu*lam**2*F1**2/(15*E**3)
    gad=meas*nu*(4*lam**2*Ell/15+2*lam*El/3)
    transport=-meas*deriv*p**2*v**2/15
    return dict(p=p,lam=lam,E=E,v=v,meas=meas,nu=nu,deriv=deriv,D=D,A=A,gad=gad,T=transport)
g=grid(720)
ck('energy normalization',abs(np.sum(g['meas']*g['nu']*g['E'])-1)<1e-12)
ck('contact minus pair equals adiabatic shear',abs(np.sum(g['D']-g['A']-g['gad']))<1e-12)
coordinate_error=abs(np.sum(g['gad'])-np.sum(g['T']))
ck('coordinate-pullback state cancels static shear',coordinate_error<1e-10,float(coordinate_error))
ck('state weights noninverted',np.all(g['deriv']<=0))
ck('positive homogeneous shear plateau',np.sum(g['gad'])>0)
ck('finite spatial transport weights positive',np.min(g['T'])>=0)

def B(z):
    z=np.abs(np.asarray(z)); out=np.empty_like(z,dtype=float)
    mask=z<1e-3
    out[mask]=1-z[mask]**2/14+z[mask]**4/504
    out[~mask]=15*spherical_jn(2,z[~mask])/z[~mask]**2
    return out
mu,mw=leggauss(180)
for zz in [0.,.01,1.,5.,20.]:
    direct=np.sum(mw*(1-mu**2)**2*np.cos(zz*mu))*15/16
    ck('tensor angular kernel '+str(zz),abs(float(B(np.array([zz]))[0])-direct)<1e-12)
ck('tensor angular second moment one seventh',abs(np.sum(mw*mu**2*(1-mu**2)**2)/np.sum(mw*(1-mu**2)**2)-1/7)<1e-12)

# Exact homogeneous stiffness step, independently compared with covariance ODE.
w=1.7; X0=.9/w; f1=.35; f2=.27
def rhs(t,c):
    X,Y,Z=c
    return [2*Y,Z-w*w*X-X0*f1,-2*w*w*Y]
times_check=np.linspace(0,9,251)
sol=solve_ivp(rhs,[0,9],[0,0,0],t_eval=times_check,rtol=1e-10,atol=1e-12)
source=f2*X0/2+f1*sol.y[0]/2
formula=f2*X0/2-X0*f1*f1/(4*w*w)*(1-np.cos(2*w*times_check))
err=float(np.max(abs(source-formula)))
ck('contact plus retarded pair response vs covariance ODE',err<1e-10,err)
# At p=1, normalized nu=1/E: g vanishes but F_hh does not.
Emin=np.sqrt(2.); nu_min=1/Emin; Fll_min=2.
shell_contact=nu_min*(4*Fll_min/15)/(2*Emin)
ck('exact minimum shell retains 2/15',abs(shell_contact-2/15)<1e-14)

time=np.linspace(0,120,1001)
G0=np.sum(g['gad'])+np.cos(2*time[:,None]*g['E'])@g['A']
ck('initial homogeneous response equals contact',abs(G0[0]-np.sum(g['D']))<1e-12)
x=np.linspace(0,100,501) # x=k t; streaming formula is leading gradient order.
Gt=B(x[:,None]*g['v'])@g['T']
plateau=float(np.sum(g['gad'])); T0=float(np.sum(g['T']))
vrms=float(np.sqrt(np.sum(g['T']*g['v']**2)/(7*T0)))
ck('zero-wavenumber kinetic limit matches homogeneous plateau',abs(Gt[0]-plateau)<1e-10)
ck('finite-wavenumber late response small',abs(Gt[-1]/Gt[0])<.02)
g2=grid(1050)
G2=B(x[:,None]*g2['v'])@g2['T']
conv=float(np.max(abs(Gt-G2)))
ck('streaming quadrature convergence',conv<1e-7,conv)
ck('geometric covariance coefficient finite',np.sum(g['meas']*g['nu']/(2*g['lam']*g['E']))>0)

# Same-state lapse vertex, local contacts/pairs and slow redistribution.
Vpsi=g['lam']/g['E']; BB=1/g['lam']
Dpsi=float(np.sum(g['meas']*g['nu']*BB/g['E']))
Apsi=g['meas']*g['nu']*BB**2/g['E']**3
Rpsi_fast=Dpsi-np.sum(Apsi)+np.cos(2*time[:,None]*g['E'])@Apsi
Rpsi_slow=(1-spherical_jn(0,np.abs(x[:,None]*g['v'])))@(g['meas']*g['deriv']*Vpsi**2)
scalar_local=float(Dpsi-np.sum(Apsi))
scalar_final=float(scalar_local+np.sum(g['meas']*g['deriv']*Vpsi**2))
ck('scalar local initial contact',abs(Rpsi_fast[0]-Dpsi)<1e-12)
ck('scalar local static derivative identity',abs(scalar_local-np.sum(g['meas']*g['nu']*g['lam']*BB/g['E']**3))<1e-12)
# Independent lapse-driven covariance ODE, including the kinetic perturbation.
lam_test=1.4; b_test=1/lam_test; f_test=lam_test+b_test
e_test=np.sqrt(f_test); x_test=.8/e_test; z_test=.8*e_test
def scalar_rhs(t,c):
    xx,yy,zz=c
    return [2*yy,zz-f_test*xx+z_test-(lam_test-b_test)*x_test,-2*f_test*yy]
scalar_sol=solve_ivp(scalar_rhs,[0,9],[0,0,0],t_eval=times_check,rtol=1e-10,atol=1e-12)
scalar_source=b_test*x_test+.5*(scalar_sol.y[2]+(lam_test-b_test)*scalar_sol.y[0])
scalar_formula=b_test*x_test-.8*b_test**2/e_test**3*(1-np.cos(2*e_test*times_check))
scalar_error=float(np.max(abs(scalar_source-scalar_formula)))
ck('lapse contact plus state response vs independent covariance ODE',scalar_error<1e-9,scalar_error)
ck('scalar slow part zero initially',abs(Rpsi_slow[0])<1e-12)
ck('scalar slow density responds to weight derivative',Rpsi_slow[-1]<0)
rho=float(np.sum(g['meas']*g['nu']*Vpsi))
C=float(np.sum(g['meas']*g['nu']/(2*g['lam']*g['E'])))
ck('shared tensor-scalar covariance moment',abs(rho-(1-2*C))<1e-12)

# Scalar state moment hierarchy; these transport moments omit extra metric contacts.
args=x[:,None]*g['v']
j0=spherical_jn(0,np.abs(args)); j2=spherical_jn(2,np.abs(args))
j1=spherical_jn(1,np.abs(args))*np.sign(args)
drive=g['meas']*g['deriv']*Vpsi
dpa=(1-j0)@(drive*g['p']*g['v']/3)
dpi=j2@(drive*g['p']*g['v']*2/3)
momentum_imag=j1@(drive*g['p'])
ck('scalar pressure transport moment starts zero',abs(dpa[0])<1e-12)
ck('scalar anisotropic moment starts zero',abs(dpi[0])<1e-12)
ck('scalar momentum transport moment starts zero',abs(momentum_imag[0])<1e-12)
ck('scalar anisotropic moment evolves',np.max(abs(dpi))>1e-3)
for zz in [.2,2.,7.]:
    direct=np.sum(mw*(mu*mu-1/3)*(1-np.cos(zz*mu)))/2
    ck('scalar angular quadrupole '+str(zz),abs(direct-2*spherical_jn(2,zz)/3)<1e-12)

fig,ax=plt.subplots(2,1,figsize=(8,8),constrained_layout=True)
fig.suptitle('Shear persists at k = 0; finite-k response phase mixes',fontsize=15)
ax[0].plot(time,G0,label='Contact + evolving covariance',color='#176c9c')
ax[0].axhline(plateau,ls='--',color='#b75f29',label='Nonzero dephased plateau')
ax[0].set(xlabel='Time (frozen oscillator units)',ylabel='Homogeneous step response / ε')
ax[0].legend(fontsize=9)
ax[1].plot(x,Gt/Gt[0],color='#176c9c',lw=2,label='Spatial tensor response')
ax[1].axhline(1,color='#b75f29',ls='--',label='Homogeneous limit')
ax[1].set(xlabel='Wavenumber × time, k t',ylabel='Normalized slow shear response')
ax[1].legend(fontsize=9)
for a in ax:a.grid(alpha=.2)
fig.text(.5,-.025,'One fixed spectrum: Δ = 0.03. Finite-k curve uses a leading-gradient collisionless model.',ha='center',fontsize=10)
fig.savefig(ROOT/'01_retarded_tensor.png',dpi=180,bbox_inches='tight');plt.close(fig)
fig,ax=plt.subplots(2,1,figsize=(8,8),constrained_layout=True)
fig.suptitle('The same covariance drives scalar density and stress moments',fontsize=14)
ax[0].plot(x,scalar_local+Rpsi_slow,color='#176c9c',label='Density response after fast transients')
ax[0].axhline(scalar_final,color='#b75f29',ls='--',label='Static finite-k limit')
ax[0].set(xlabel='k t',ylabel='Lapse-density response / ε');ax[0].legend(fontsize=9)
ax[1].plot(x,dpa,label='Explicit pressure transport moment')
ax[1].plot(x,dpi,label='Scalar anisotropic transport moment')
ax[1].plot(x,momentum_imag,label='Imaginary longitudinal momentum moment')
ax[1].set(xlabel='k t',ylabel='Response in chosen dimensionless units');ax[1].legend(fontsize=8)
for a in ax:a.grid(alpha=.2)
fig.text(.5,-.025,'Partial scalar diagnostic: complete metric contacts, constraints and causal action remain required.',ha='center',fontsize=10)
fig.savefig(ROOT/'02_scalar_response.png',dpi=180,bbox_inches='tight');plt.close(fig)
results={'study':'IHD-WEB-020','order':[2,1,3],'state_width':WIDTH,'checks':checks,'passed':sum(c['passed'] for c in checks),'total':len(checks),
 'tensor':{'contact':float(np.sum(g['D'])),'homogeneous_plateau':plateau,'pair_transient_weight':float(np.sum(g['A'])),'coordinate_identity_error':float(coordinate_error),'parallel_velocity_rms':vrms,'mixing_scale_k_times_t':1/vrms,'finite_k_at_kt100_normalized':float(Gt[-1]/Gt[0]),'quadrature_convergence':conv},
 'scalar':{'rho_over_epsilon':rho,'H2_C_over_epsilon':C,'initial_contact':Dpsi,'homogeneous_dephased_lapse_response':scalar_local,'static_finite_k_lapse_response':scalar_final},
 'status':'Retarded finite-dimensional/leading-gradient diagnostic; not a completed causal spatial IHD theory or a growth/lensing fit.'}
(ROOT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps({k:v for k,v in results.items() if k!='checks'}))
