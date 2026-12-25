"""EXT-MEM-03: conserved homogeneous stress in a declared lapse completion.

S=1/2 sum int dt N[(dQ/Ndt)^2-F(a,H)Q^2], H=dot(a)/(Na).
The finite-cell, fixed-canonical-mode completion is a conditional model choice.
It is not a full covariant IHD action or a finite-k Weyl response. All time,
frequency, hbar and coordinate-volume units must be consistent and explicit.
"""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp, quad_vec


def _finite(*values):
    if not all(np.all(np.isfinite(v)) for v in values):
        raise ValueError('All values must be finite.')


@dataclass(frozen=True)
class AccessibilityDispersion:
    kappa: float
    bare_frequency_squared: float
    running_coefficient: float

    def __post_init__(self):
        _finite(self.kappa,self.bare_frequency_squared,self.running_coefficient)
        if self.kappa<=0 or self.bare_frequency_squared<0 or self.running_coefficient<0:
            raise ValueError('Require kappa>0 and nonnegative stiffness parameters.')

    def coefficients(self,a,H,Hdot):
        """F, A=a*F_a, B=F_H, C=F-H*F_H, D=-a*F_a+d(F_H)/dproper_time."""
        _finite(a,H,Hdot)
        if a<=0:raise ValueError('Scale factor must be positive.')
        u=(self.kappa/a)**2
        e=self.bare_frequency_squared; r=self.running_coefficient
        W=e*H**2+r*H**4
        W1=2*e*H+4*r*H**3
        W2=2*e+12*r*H**2
        W3=24*r*H
        return dict(F=u+W/u,A=-2*u+2*W/u,B=W1/u,
                    C=u+(W-H*W1)/u,
                    D=2*u+(-2*W+2*H*W1+W2*Hdot)/u,
                    u=u,W=W,W1=W1,W2=W2,W3=W3)

    def variations(self,a,H,Hdot,zeta,delta_H,delta_Hdot):
        c=self.coefficients(a,H,Hdot)
        _finite(zeta,delta_H,delta_Hdot)
        u,W,W1,W2,W3=(c[k] for k in ('u','W','W1','W2','W3'))
        return dict(F=c['A']*zeta+c['B']*delta_H,
                    B=2*c['B']*zeta+W2/u*delta_H,
                    C=(-2*u+2*(W-H*W1)/u)*zeta-H*W2/u*delta_H,
                    D=(-4*u+2*(-2*W+2*H*W1+W2*Hdot)/u)*zeta
                    +(2*H*W2+W3*Hdot)/u*delta_H+W2/u*delta_Hdot)


def covariance_generator(F):
    _finite(F)
    if F<=0:raise ValueError('This model requires positive oscillator stiffness.')
    return np.array([[0.,2.,0.],[-F,0.,1.],[0.,-2*F,0.]])


_MF=np.array([[0.,0.,0.],[-1.,0.,0.],[0.,-2.,0.]])


def geometry_variation(H,Hdot,probe):
    """probe=(zeta,zeta_dot,zeta_ddot,nu,nu_dot), N=1+epsilon*nu."""
    z,zd,zdd,n,nd=map(float,probe);_finite(H,Hdot,z,zd,zdd,n,nd)
    return zd-H*n,zdd-2*Hdot*n-H*nd


def finite_geometry(background,probe,amplitude):
    a,H,Hdot=map(float,background)
    z,zd,zdd,n,nd=map(float,probe)
    _finite(a,H,Hdot,z,zd,zdd,n,nd,amplitude)
    N=1+amplitude*n
    if N<=0:raise ValueError('Finite lapse must remain positive.')
    return (a*np.exp(amplitude*z),(H+amplitude*zd)/N,
            (Hdot+amplitude*zdd)/N**2-(H+amplitude*zd)*amplitude*nd/N**3,N)


def mode_stress(dispersion,geometry,moments,coordinate_volume):
    """Density and isotropic spatial-trace pressure from metric variation."""
    a,H,Hdot=geometry; X,Y,Z=map(float,moments)
    _finite(X,Y,Z,coordinate_volume)
    if coordinate_volume<=0:raise ValueError('Coordinate volume must be positive.')
    c=dispersion.coefficients(a,H,Hdot); V=coordinate_volume*a**3
    return np.array([(Z+c['C']*X)/(2*V),(c['D']*X+2*c['B']*Y)/(6*V)])


def mode_stress_variation(dispersion,geometry,moments,delta_moments,probe,coordinate_volume):
    a,H,Hdot=geometry;X,Y,Z=map(float,moments);dX,dY,dZ=map(float,delta_moments)
    _finite(dX,dY,dZ)
    z,zd,zdd,n,nd=probe
    dH,dHd=geometry_variation(H,Hdot,probe)
    c=dispersion.coefficients(a,H,Hdot);dc=dispersion.variations(a,H,Hdot,z,dH,dHd)
    base=mode_stress(dispersion,geometry,moments,coordinate_volume)
    V=coordinate_volume*a**3
    state=np.array([(dZ+c['C']*dX)/(2*V),(c['D']*dX+2*c['B']*dY)/(6*V)])
    contact=np.array([dc['C']*X/(2*V),(dc['D']*X+2*dc['B']*Y)/(6*V)])-3*z*base
    return dict(total=state+contact,state=state,contact=contact)


class HomogeneousStressResponse:
    """Causal linear response of finite independent modes to both metric sources.

background(t) returns (a,H,dH/dproper_time) with baseline lapse 1.
probe(t) returns (zeta,zeta_dot,zeta_ddot,nu,nu_dot) per unit perturbation.
Moments and their first variations use the same fixed initial canonical state.
The initial quantum covariance is unsqueezed, with explicitly supplied n_q.
Background/probe derivatives are supplied, not estimated from noisy samples.
"""
    def __init__(self,dispersions,occupations,background,probe,*,start,end,hbar,
                 coordinate_volume,rtol=2e-11,atol=2e-13):
        self.dispersions=tuple(dispersions);self.occupations=np.array(occupations,dtype=float)
        _finite(start,end,hbar,coordinate_volume,rtol,atol,self.occupations)
        if (not self.dispersions or len(self.dispersions)!=len(self.occupations)
                or end<=start or hbar<=0 or coordinate_volume<=0
                or np.any(self.occupations<0) or rtol<=0 or atol<=0):
            raise ValueError('Invalid modes, state, interval, units or tolerance.')
        self.background,self.probe=background,probe
        self.start,self.end=start,end;self.hbar=hbar;self.volume=coordinate_volume
        initial=[];self.scales=[]
        geom=self._background(start)
        for d,n in zip(self.dispersions,self.occupations):
            F=d.coefficients(*geom)['F']
            self.scales.append(hbar*(2*n+1)/(2*np.sqrt(F)))
            initial.append(np.r_[1.,0.,F,np.zeros(3),np.eye(3).ravel()])
        self.scales=np.array(self.scales)
        self.initial=np.array(initial)
        def rhs(t,y):
            a,H,Hd=self._background(t);probe=self._probe(t)
            z,zd,zdd,nu,nd=probe;dH,dHd=geometry_variation(H,Hd,probe)
            out=[]
            for d,row in zip(self.dispersions,y.reshape(-1,15)):
                v,dv,U=row[:3],row[3:6],row[6:].reshape(3,3)
                c=d.coefficients(a,H,Hd);L=covariance_generator(c['F'])
                delta_F=c['A']*z+c['B']*dH
                out.append(np.r_[L@v,L@dv+nu*(L@v)+delta_F*(_MF@v),(L@U).ravel()])
            return np.array(out).ravel()
        self.solution=solve_ivp(rhs,(start,end),self.initial.ravel(),method='DOP853',
            rtol=rtol,atol=atol,dense_output=True,max_step=(end-start)/40)
        if not self.solution.success:raise RuntimeError(self.solution.message)

    def _time(self,t):
        _finite(t)
        if t<self.start or t>self.end:raise ValueError('No extrapolation beyond the history.')

    def _background(self,t):
        self._time(t);a,H,Hd=map(float,self.background(t));_finite(a,H,Hd)
        if a<=0:raise ValueError('Scale factor must be positive.')
        return a,H,Hd

    def _probe(self,t):
        self._time(t);p=tuple(map(float,self.probe(t)))
        if len(p)!=5:raise ValueError('Supply five metric probe values.')
        _finite(p);return p

    def raw(self,t):
        self._time(t);return self.solution.sol(t).reshape(-1,15)

    def moments(self,t):
        r=self.raw(t)
        return r[:,:3]*self.scales[:,None],r[:,3:6]*self.scales[:,None]

    def stress(self,t):
        geom=self._background(t);vs,_=self.moments(t)
        return sum((mode_stress(d,geom,v,self.volume) for d,v in zip(self.dispersions,vs)),np.zeros(2))

    def response(self,t):
        geom=self._background(t);probe=self._probe(t);vs,dvs=self.moments(t)
        pieces=[mode_stress_variation(d,geom,v,dv,probe,self.volume)
                for d,v,dv in zip(self.dispersions,vs,dvs)]
        return {key:sum((p[key] for p in pieces),np.zeros(2)) for key in ('total','state','contact')}

    def _kernel_per_hbar(self,t,earlier,source_basis='derivative'):
        self._time(t);self._time(earlier)
        if source_basis not in ('derivative','metric'):raise ValueError('Unknown source basis.')
        columns=3 if source_basis=='derivative' else 2
        if t<=earlier:return np.zeros((2,columns))
        a,H,Hd=self._background(t);ai,Hi,Hdi=self._background(earlier)
        at=self.raw(t);past=self.raw(earlier);result=np.zeros((2,columns))
        V=self.volume*a**3
        for d,scale,rt,ri in zip(self.dispersions,self.scales/self.hbar,at,past):
            v=ri[:3];ct=d.coefficients(a,H,Hd);ci=d.coefficients(ai,Hi,Hdi)
            L=covariance_generator(ci['F']);m=_MF@v
            lapse=L@v-Hi*ci['B']*m
            if source_basis=='derivative':
                forcing=np.column_stack((lapse,ci['A']*m,ci['B']*m))
            else:
                # Integrate the zeta_dot source by parts; endpoint terms are
                # retained separately in metric_memory_response.
                spatial=-ci['D']*m+ci['B']*((L@_MF-_MF@L)@v)
                forcing=np.column_stack((lapse,spatial))
            propagated=rt[6:].reshape(3,3)@np.linalg.solve(ri[6:].reshape(3,3),forcing)
            projection=np.array([[ct['C']/(2*V),0.,1/(2*V)],
                                 [ct['D']/(6*V),ct['B']/(3*V),0.]])
            result+=scale*projection@propagated
        return result

    def memory_kernel(self,t,earlier):
        """2x3 kernel: outputs (rho,p), inputs (nu,zeta,zeta_dot); excludes contact."""
        return self.hbar*self._kernel_per_hbar(t,earlier)

    def memory_response(self,t):
        """Independent Volterra quadrature of the propagated state kernel."""
        self._time(t)
        def integrand(u):
            z,zd,zdd,n,nd=self._probe(u)
            return self._kernel_per_hbar(t,u)@np.array([n,z,zd])
        value,error=quad_vec(integrand,self.start,t,epsabs=2e-11,epsrel=2e-10)
        return dict(state=self.hbar*value,quadrature_error=self.hbar*error)

    def metric_memory_kernel(self,t,earlier):
        """2x2 retarded kernel for (nu,zeta), after integration by parts.

        Excludes both the explicit metric contacts and the integration-by-parts
        boundary terms. The value at equal times uses the zero Theta convention.
        """
        return self.hbar*self._kernel_per_hbar(t,earlier,'metric')

    def metric_memory_response(self,t):
        """True metric-source kernel plus both integration-by-parts endpoints."""
        self._time(t)
        if t==self.start:
            return dict(retarded=np.zeros(2),boundary=np.zeros(2),state=np.zeros(2),quadrature_error=0.)
        def integrand(u):
            z,zd,zdd,n,nd=self._probe(u)
            return self._kernel_per_hbar(t,u,'metric')@np.array([n,z])
        value,error=quad_vec(integrand,self.start,t,epsabs=2e-11,epsrel=2e-10)
        a,H,Hd=self._background(t);V=self.volume*a**3
        vs,_=self.moments(t);endpoint=np.zeros(2)
        for d,(X,Y,Z) in zip(self.dispersions,vs):
            B=d.coefficients(a,H,Hd)['B']
            endpoint+=np.array([-B*Y/V,-B*B*X/(3*V)])
        boundary=(endpoint*self._probe(t)[0]
                  -self.memory_kernel(t,self.start)[:,2]*self._probe(self.start)[0])
        retarded=self.hbar*value
        return dict(retarded=retarded,boundary=boundary,state=retarded+boundary,
                    quadrature_error=self.hbar*error)

    def finite_stress(self,amplitude,t):
        """Independent exact-source covariance evolution, with fixed initial state."""
        self._time(t);_finite(amplitude)
        def rhs(u,y):
            a,H,Hd,N=finite_geometry(self._background(u),self._probe(u),amplitude)
            return np.array([N*covariance_generator(d.coefficients(a,H,Hd)['F'])@v
                for d,v in zip(self.dispersions,y.reshape(-1,3))]).ravel()
        if t==self.start:vs=self.initial[:,:3]
        else:
            sol=solve_ivp(rhs,(self.start,t),self.initial[:,:3].ravel(),method='DOP853',
                rtol=2e-12,atol=2e-14,max_step=(self.end-self.start)/40)
            if not sol.success:raise RuntimeError(sol.message)
            vs=sol.y[:,-1].reshape(-1,3)
        geom=finite_geometry(self._background(t),self._probe(t),amplitude)[:3]
        return sum((mode_stress(d,geom,v*scale,self.volume)
                    for d,v,scale in zip(self.dispersions,vs,self.scales)),np.zeros(2))

    def conservation_residual(self,t,step=1e-4):
        """Independent five-point derivative; requires t+-2*step inside history."""
        _finite(step)
        if step<=0:raise ValueError('Step must be positive.')
        def derivative(f):
            return (f(t-2*step)-8*f(t-step)+8*f(t+step)-f(t+2*step))/(12*step)
        rho,p=self.stress(t);dr,dp=self.response(t)['total']
        a,H,Hd=self._background(t);z,zd,zdd,nu,nd=self._probe(t)
        baseline=derivative(lambda u:self.stress(u)[0])+3*H*(rho+p)
        linear=derivative(lambda u:self.response(u)['total'][0])+3*H*(dr+dp)+3*zd*(rho+p)
        state=self.response(t)['state']
        state_only=derivative(lambda u:self.response(u)['state'][0])+3*H*sum(state)+3*zd*(rho+p)
        return dict(background=float(baseline),linear=float(linear),
                    omitted_contact=float(state_only))
