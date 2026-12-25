"""Local two-field diagnostic, not a derived IHD completion.

K(k)=[[k^2+mq2,g],[g,v^2 k^2+mx2]], with canonical positive kinetics.
All numerical parameters use scaled units and constant prescribed background.
"""
from dataclasses import dataclass
import numpy as np


@dataclass
class LocalParent:
    mq2: float=2.0
    mx2: float=2.0
    v: float=0.5
    W: float=0.7*0.7**2+4*0.7**4

    def __post_init__(self):
        if not 0 < self.v < 1: raise ValueError('Require 0<v<1 for this example')
        self.d=1-self.v**2
        self.g=np.sqrt(self.d*self.W)
        if self.mq2<=0 or self.mx2<=0 or self.mq2*self.mx2<=self.g**2:
            raise ValueError('Strictly positive mass matrix required')

    def matrices(self,k):
        k=np.asarray(k);a=k*k+self.mq2;b=self.v**2*k*k+self.mx2
        K=np.zeros(k.shape+(2,2));K[...,0,0]=a;K[...,1,1]=b
        K[...,0,1]=K[...,1,0]=self.g
        return K

    def branches(self,k):
        k=np.asarray(k);a=k*k+self.mq2;b=self.v**2*k*k+self.mx2
        delta=a-b;split=np.sqrt(delta*delta+4*self.g*self.g)
        plus=(a+b+split)/2;minus=(a+b-split)/2
        zp=(1+delta/split)/2;zm=(1-delta/split)/2
        return plus,minus,zp,zm

    def upper_correction(self,k):
        delta=self.d*np.asarray(k)**2+self.mq2-self.mx2
        return 2*self.g**2/(np.sqrt(delta**2+4*self.g**2)+delta)

    def susceptibility(self,k,omega):
        lp,lm,zp,zm=self.branches(k)
        z=np.asarray(omega)**2
        return zp/(lp-z)+zm/(lm-z)

    def covariance(self,k,occupations=(0.,0.),hbar=1.):
        values,R=np.linalg.eigh(self.matrices(k))
        # numpy eigh order: lower then upper.
        n=np.asarray(occupations)
        x=(R*(hbar*(n+.5)/np.sqrt(values)))@np.swapaxes(R,-1,-2)
        p=(R*(hbar*(n+.5)*np.sqrt(values)))@np.swapaxes(R,-1,-2)
        return x,p


def propagation(model,n=4096,length=32.,radius=1.,t=.8):
    dx=length/n;x=np.arange(n)*dx-length/2
    k=2*np.pi*np.fft.fftfreq(n,d=dx)
    f=np.zeros(n);inside=np.abs(x)<radius
    f[inside]=np.exp(1-1/(1-(x[inside]/radius)**2))
    fk=np.fft.fft(f);lp,lm,zp,zm=model.branches(k)
    wp,wm=np.sqrt(lp),np.sqrt(lm)
    cp,cm=np.cos(wp*t),np.cos(wm*t)
    sp,sm=np.sin(wp*t),np.sin(wm*t)
    project=model.g/(lp-lm)
    qpk=zp*cp*fk;qmk=zm*cm*fk;qk=qpk+qmk
    xk=project*(cp-cm)*fk
    pqk=-(zp*wp*sp+zm*wm*sm)*fk
    pxk=project*(-wp*sp+wm*sm)*fk
    inv=lambda y:np.fft.ifft(y).real
    q,chi,pq,px=map(inv,[qk,xk,pqk,pxk])
    qx,cx=inv(1j*k*qk),inv(1j*k*xk)
    energy=.5*(pq*pq+px*px+qx*qx+model.v**2*cx*cx
        +model.mq2*q*q+model.mx2*chi*chi+2*model.g*q*chi)
    flux=-pq*qx-model.v**2*px*cx
    dq0=inv(1j*k*fk)
    e0=np.sum(.5*(dq0*dq0+model.mq2*f*f))*dx
    # Exclude a buffer from the cone edge and the periodic boundary.
    outside=(np.abs(x)>radius+t+.15)&(np.abs(x)<length/2-1.)
    qp,qm=inv(qpk),inv(qmk)
    bare=inv(cp*fk)
    stats={'n':n,'length':length,'initial_support_radius':radius,'time':t,
        'full_Q_max_outside':float(np.max(abs(q[outside]))),
        'full_X_max_outside':float(np.max(abs(chi[outside]))),
        'upper_component_max_outside':float(np.max(abs(qp[outside]))),
        'lower_component_max_outside':float(np.max(abs(qm[outside]))),
        'bare_upper_scalar_max_outside':float(np.max(abs(bare[outside]))),
        'energy_relative_drift':float((np.sum(energy)*dx)/e0-1),
        'flux_bound_max_violation':float(np.max(abs(flux)-energy)),
        'initial_energy':float(e0)}
    return stats,{'x':x,'initial':f,'Q':q,'X':chi,'Q_plus':qp,'Q_minus':qm,
                  'bare_upper':bare,'energy':energy,'flux':flux,'outside':outside}
