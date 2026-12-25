"""IHD-CAL-021 (model): IHD and flat LCDM CMB spectra from CAMB.

Background: E^2 = matter + radiation + alpha_I F_I(Delta), F_I = 1 - [artanh(Delta)+Delta]/L, Delta^2 = alpha_I/(alpha_I+E^2), L = ln(T_P/T_gamma).
It enters CAMB as a tabulated w_I(a).  Information sector smooth (mu = Sigma = 1, D16-13).  Needs camb, numpy, scipy.
"""
import numpy as np, camb
from scipy.optimize import brentq
HB,C,G,KB,MPC=1.054571817e-34,2.99792458e8,6.67430e-11,1.380649e-23,3.0856775814913673e22
TCMB=2.7255; L_HBAR=np.log(1.416784e32/2.72548); L_OLD=73.9474
U_GAMMA=np.pi**2*(KB*2.72548)**4/(15*(HB*C)**3); RHO100=3*(1e5/MPC)**2*C**2/(8*np.pi*G)
LU=L_HBAR**2*U_GAMMA; CINF=np.pi**2/4; AL0,H00,OM0=0.7058279389,67.777941,0.307680442   # frozen branch, D17.3A-6
g=lambda D:np.arctanh(D)+D
LNA=np.linspace(np.log(1e-5),0,3001)
def base(wb,wc,h,lnAs=3.044,ns=.9649,tau=.0544):
    return camb.set_params(H0=100*h,ombh2=wb,omch2=wc,mnu=.06,num_massive_neutrinos=1,nnu=3.044,TCMB=TCMB,As=np.exp(lnAs)*1e-10,ns=ns,tau=tau,dark_energy_model="ppf")
def omega_de(wb,wc,h): return camb.get_background(base(wb,wc,h),no_thermo=True).get_Omega("de")
def alpha_from(ode,L=L_HBAR): return brentq(lambda a:a*(1-g(np.sqrt(a/(1+a)))/L)-ode,.01,3,xtol=1e-14)
def c_of(wb,wc,h): return alpha_from(omega_de(wb,wc,h))*RHO100*h*h/LU
def wc_from_c(c,wb,h):
    al=c*LU/(RHO100*h*h); ode=al*(1-g(np.sqrt(al/(1+al)))/L_HBAR); return .12+(omega_de(wb,.12,h)-ode)*h*h
def h_from_c(c,wb,wc): return brentq(lambda h:c_of(wb,wc,h)-c,.55,.8,xtol=1e-9)
def w_table(wb,wc,h,L=L_HBAR):
    r=camb.get_background(base(wb,wc,h),no_thermo=True); ode=r.get_Omega("de"); oth=(r.hubble_parameter(np.exp(-LNA)-1)/(100*h))**2-ode; al=alpha_from(ode,L); e2=oth+ode
    for _ in range(80): e2=oth+al*(1-g(np.sqrt(al/(al+e2)))/L)
    lr=np.log(al*(1-g(np.sqrt(al/(al+e2)))/L)); return np.exp(LNA),-1-np.gradient(lr,LNA,edge_order=2)/3
def params(model,wb,wc,h,lnAs=3.044,ns=.9649,tau=.0544,lmax=2600,lens_acc=1,acc=1.,lacc=1.,nonlin=True,L=L_HBAR,kmax=None):
    p=base(wb,wc,h,lnAs,ns,tau)
    if model=="ihd":
        de=camb.dark_energy.DarkEnergyPPF(); de.set_w_a_table(*w_table(wb,wc,h,L)); p.DarkEnergy=de
    p.set_for_lmax(lmax,lens_potential_accuracy=lens_acc)
    p.NonLinear=camb.model.NonLinear_lens if nonlin and lens_acc>0 else camb.model.NonLinear_none
    p.set_accuracy(AccuracyBoost=acc,lAccuracyBoost=lacc); return p
