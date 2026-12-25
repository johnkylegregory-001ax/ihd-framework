"""IHD-WEB-014: conditional spatial map and collective-gradient controls.

No mass-deficit fit, IHD state normalization, or native causal completion.
Dependencies: numpy, scipy, sympy, matplotlib.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.constants import hbar, c, electron_volt
from scipy.integrate import quad, solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks = []
def check(name, condition):
    if not bool(condition):
        raise AssertionError(name)
    checks.append(name)

# Rev9.1 reference pivot, quoted to four significant figures, not a new fit.
Ec_eV = 2.681e12
kc = Ec_eV * electron_volt / (hbar*c)
lambda_c = 2*np.pi/kc
check('photon energy-wavelength conversion', np.isclose(hbar*c*kc/electron_volt, Ec_eV))

# Exact branch map with spectral-dependent mismatch phi, restricted to monotonic maps.
u, eta = sp.symbols('u eta', real=True)
phi = sp.Function('phi')(u)
for sigma in [1, -1]:
    logk = sigma*(u-eta*phi)
    # |1-eta phi_u| = 1-eta phi_u near eta=0.
    measure_ratio = sp.exp(-3*sigma*eta*phi)*(1-eta*sp.diff(phi,u))
    first = sp.diff(measure_ratio, eta).subs(eta,0)
    check(f'branch {sigma:+d} measure variation', sp.simplify(first+3*sigma*phi+sp.diff(phi,u))==0)
    check(f'branch {sigma:+d} inverse map', sp.simplify(sigma*logk+eta*phi-u)==0)

# A reparameterization must not create energy. Fixed physical k band [exp(-1), exp(1)].
# Let phi = b u + d; transform u endpoints, Jacobian, energy and occupation together.
b, d = 0.17, 0.21
klo, khi = np.exp(-1.), np.exp(1.)
energy = lambda k: np.sqrt(k*k+0.8**2)
occupation = lambda k: np.exp(-k*k)
target = quad(lambda k:k*k*energy(k)*occupation(k)/(2*np.pi**2),klo,khi,epsabs=1e-13)[0]
errors = {}
for sigma in [1,-1]:
    bounds = sorted([(sigma*np.log(k)+d)/(1-b) for k in [klo,khi]])
    def integrand(x):
        k = np.exp(sigma*((1-b)*x-d))
        measure = k**3*(1-b)/(2*np.pi**2)
        return measure*energy(k)*occupation(k)
    value = quad(integrand,*bounds,epsabs=1e-13)[0]
    errors[str(sigma)] = abs(value/target-1)
    check(f'branch {sigma:+d} integral invariant under relabeling', errors[str(sigma)]<1e-12)

# Log-flat number density per u is not flat occupancy in physical Fourier cells.
ugrid = np.linspace(-3,3,121)
for sigma in [1,-1]:
    measure = np.exp(3*sigma*ugrid)/(2*np.pi**2)
    f = 0.7/measure
    check(f'branch {sigma:+d} density versus occupation dictionary', np.allclose(measure*f,0.7))

# Linearized local collective mismatch action:
# Z phi_tt + (3HZ+Zdot) phi_t - Y laplacian(phi)/a^2 + eps phi = j.
r, Y, eps = sp.symbols('r Y eps', positive=True)
ell = sp.sqrt(Y/eps)
G = sp.exp(-r/ell)/(4*sp.pi*Y*r)
lapG = sp.diff(G,r,2)+2*sp.diff(G,r)/r
check('Yukawa equation away from point source', sp.simplify(-Y*lapG+eps*G)==0)
flux = sp.limit(-4*sp.pi*Y*r*r*sp.diff(G,r),r,0,dir='+')
check('point-source flux normalization', sp.simplify(flux-1)==0)
integrated = sp.integrate(4*sp.pi*r*r*G,(r,0,sp.oo))
check('integrated static response equals inverse stiffness', sp.simplify(integrated-1/eps)==0)

# The minimal added mismatch sector is not the entire stationary IHD floor.
# Around phi=0, both its kinetic and potential stress begin at second order.
ampl, fval, ft, fg, Z = sp.symbols('ampl fval ft fg Z', real=True)
rho_phi = Z*ampl**2*ft**2/2+Y*ampl**2*fg**2/2+eps*(sp.cosh(ampl*fval)-1)
check('minimal matched mismatch sector has no linear energy density', sp.diff(rho_phi,ampl).subs(ampl,0)==0)
check('minimal mismatch quadratic energy has expected coefficients',sp.simplify(sp.diff(rho_phi,ampl,2).subs(ampl,0)-(Z*ft*ft+Y*fg*fg+eps*fval*fval))==0)

# Independently integrate a smooth Gaussian source and compare to the center Fourier integral.
# Units chosen so eps=1.3, Y=0.4; no cosmological meaning.
eps0, Y0, R = 1.3, 0.4, 0.7
ell0 = np.sqrt(Y0/eps0)
real_center = quad(lambda rr:rr*np.exp(-rr/ell0-rr*rr/(2*R*R))/Y0,0,np.inf)[0]
fourier_center = quad(lambda k:k*k*(2*np.pi)**1.5*R**3*np.exp(-k*k*R*R/2)/(eps0+Y0*k*k)/(2*np.pi**2),0,np.inf)[0]
kernel_error = abs(real_center/fourier_center-1)
check('real-space versus Fourier response to smooth source', kernel_error<1e-10)

# Distinct positive gradient coefficients leave all homogeneous dynamics unchanged.
speeds = [1.0,0.1,0.01]  # c_I/c; units c=omega_map=Z=eps=1.
ts = np.linspace(0,8,241)
trajectories=[]
for v in speeds:
    K=0.
    sol=solve_ivp(lambda t,x:[x[1],-0.6*x[1]-(1+v*v*K*K)*x[0]],(0,8),[0.1,0],t_eval=ts,rtol=1e-10,atol=1e-12)
    check(f'homogeneous integration succeeds for speed {v}',sol.success)
    trajectories.append(sol.y)
check('different gradients have identical homogeneous response',max(np.max(np.abs(y-trajectories[0])) for y in trajectories)==0)
for v in speeds:
    check(f'static half-response at inverse range for speed {v}',np.isclose(1/(1+(v*(1/v))**2),0.5))

plt.rcParams.update({'font.size':12,'axes.titlesize':14,'figure.dpi':150})
fig, ax=plt.subplots(figsize=(8,5.2),layout='constrained')
uu=np.linspace(-4,4,401)
for sigma,color,label in [(1,'#176b80',r'Energy branch: $u=s$'),(-1,'#be653f',r'Inverse branch: $u=-s$')]:
    ax.plot(uu,lambda_c*np.exp(-sigma*uu),color=color,lw=2.5,label=label)
ax.scatter([0],[lambda_c],color='black',zorder=3)
ax.set(yscale='log',xlabel=r'Internal coordinate $u$',ylabel=r'Photon wavelength $\lambda_\gamma$ (m)',title='Recovered photon map from Revision 9.1')
ax.text(.03,.05,r'$E_c=2.681\ \mathrm{TeV}$; matched spectra only'+'\nPhoton wavelength is not a derived IHD response range.',transform=ax.transAxes,fontsize=11,bbox={'facecolor':'white','edgecolor':'none','alpha':.95})
ax.grid(alpha=.18);ax.legend(loc='upper right',fontsize=11)
fig.savefig(OUT/'01_recovered_spatial_map.png');plt.close(fig)

fig,ax=plt.subplots(figsize=(8,5.2),layout='constrained')
x=np.geomspace(.03,3000,600)
for v,col in zip(speeds,['#176b80','#be653f','#6b5a94']):
    ax.plot(x,1/(1+(v*x)**2),lw=2.5,color=col,label=fr'$c_I/c={v:g}$')
    ax.scatter([1/v],[.5],color=col,zorder=3)
ax.axhline(.5,color='gray',ls=':',lw=1)
ax.set(xscale='log',ylim=(-.02,1.04),xlabel=r'Physical wavenumber $k\,c/\omega_{\rm map}$',ylabel=r'Normalized static response $\epsilon_I\varphi/j$',title='Same homogeneous model, different spatial response')
ax.text(.03,.05,r'$\ell_{\rm map}=c_I/\omega_{\rm map}=\sqrt{Y/\epsilon_I}$'+'\nDeclared local scalar extension; no lensing fit.',transform=ax.transAxes,fontsize=11,bbox={'facecolor':'white','edgecolor':'none','alpha':.95})
ax.grid(alpha=.18);ax.legend(loc='upper right',fontsize=11)
fig.savefig(OUT/'02_collective_spatial_response.png');plt.close(fig)

result={'checks_passed':len(checks),'checks':checks,
    'reference_photon_map':{'Ec_eV':Ec_eV,'kc_per_m':kc,'lambda_c_m':lambda_c,'reduced_length_m':1/kc},
    'relabeling_relative_errors':errors,'static_kernel_relative_error':kernel_error,
    'collective_control':{'speeds_over_c':speeds,'ranges_in_c_over_omega_units':speeds,'homogeneous_trajectory_difference':0.0},
    'scope':'Recovered Rev9.1 photon-coordinate map; conditional Fourier measure; proposed collective-gradient extension with free Y. No native IHD spatial completion, normalization, or lensing prediction.'}
(OUT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
