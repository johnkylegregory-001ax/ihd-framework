"""Geometric work first, Gaussian state second: finite conditional IHD test.
All numerical values use hbar=c=1, Vc=1; no physical density normalization.
"""
from pathlib import Path
import json
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent if '__file__' in globals() else Path.cwd()
checks=[]
def check(label,test):
    assert bool(test),label
    checks.append(label)

# Covariant clock-source identity, independently checked in 1+1 Minkowski.
t,x=sp.symbols('t x',real=True)
phi=sp.Function('phi')(t,x);M=sp.Function('M2')(t,x)
coords=[t,x];g=sp.diag(-1,1)
dphi=sp.Matrix([-sp.diff(phi,t),sp.diff(phi,x)])
kin=-sp.diff(phi,t)**2+sp.diff(phi,x)**2
T=dphi*dphi.T-g*(kin+M*phi**2)/2
for nu in range(2):
    div=sum(sp.diff(T[mu,nu],coords[mu]) for mu in range(2))
    src=-phi**2*g[nu,nu]*sp.diff(M,coords[nu])/2
    onshell=(div-src).subs(sp.diff(phi,t,2),sp.diff(phi,x,2)-M*phi)
    check('clock Ward identity '+str(nu),sp.simplify(onshell)==0)

# State equation and inverse reconstruction consistency.
F=sp.Function('F')(t);X=sp.Function('X')(t)
Y=sp.diff(X,t)/2;Z=sp.diff(X,t,2)/2+F*X
third=sp.diff(X,t,3)+4*F*sp.diff(X,t)+2*sp.diff(F,t)*X
check('inverse-work covariance condition',sp.simplify(sp.diff(Z,t)+2*F*Y-third/2)==0)
det=X*Z-Y**2
check('covariance determinant invariant',sp.simplify(sp.diff(det,t)-X*third/2)==0)
wi,wf=sp.symbols('wi wf',positive=True)
nquench=(wf/wi+wi/wf-2)/4
check('instantaneous quench occupation',sp.simplify((wi/2+wf**2/(2*wi))/(2*wf)-sp.Rational(1,2)-nquench)==0)
check('instantaneous quench work',sp.simplify((wi/2+wf**2/(2*wi))/2-wi/2-(wf**2-wi**2)/(4*wi))==0)

kappas=np.array([1.5,2.4,4.1]);e02=.7;r=4.;Vc=1.
times=np.linspace(0,6,2401)
def background(t):
    a=(1+1.5*t)**(2/3);H=1/(1+1.5*t);Hd=-1.5*H*H
    return a,H,Hd
def coeff(t,k):
    a,H,Hd=background(t);v=(k/a)**2
    FF=v+(e02*H*H+r*H**4)/v
    aFa=-2*v+2*(e02*H*H+r*H**4)/v
    FH=(2*e02*H+4*r*H**3)/v
    FHH=(2*e02+12*r*H**2)/v
    dFH=2*H*FH+FHH*Hd
    dF=H*aFa+FH*Hd
    return a,H,Hd,FF,aFa,FH,dFH,dF
def outputs(t,k,state):
    a,H,Hd,F,aFa,FH,dFH,dF=coeff(t,k)
    X,Y,Z=state[:3];V=Vc*a**3
    U=(Z+F*X)/2
    J=FH*X/(2*V)
    Jdot=(dFH*X+2*FH*Y)/(2*V)-3*H*J
    p0=-aFa*X/(6*V)
    rho=U/V-H*J
    pressure=p0+Jdot/3+H*J
    return U,J,p0,rho,pressure,Jdot

mode_data=[];max_work_error=0.;max_stress_error=0.;max_cov_error=0.;max_nm_error=0.;max_inverse_error=0.
for k in kappas:
    F0=coeff(0,k)[3];w0=np.sqrt(F0)
    y0=[1/(2*w0),0,w0/2,0,0]
    def rhs(tt,y):
        a,H,Hd,F,aFa,FH,dFH,dF=coeff(tt,k)
        X,Y,Z=y[:3]
        pressure=outputs(tt,k,y)[4]
        return [2*Y,Z-F*X,-2*F*Y,.5*dF*X,-3*H*(Vc*a**3)*pressure]
    sol=solve_ivp(rhs,[0,6],y0,t_eval=times,rtol=2e-11,atol=2e-13,dense_output=True)
    check('covariance integration k='+str(k),sol.success)
    cv=sol.y[:3];XX,YY,ZZ=cv
    cc=np.array([coeff(tt,k) for tt in times]).T
    a,H,Hd,FF,aFa,FH,dFH,dF=cc;V=Vc*a**3;omega=np.sqrt(FF)
    U=(ZZ+FF*XX)/2
    J=FH*XX/(2*V);Jdot=(dFH*XX+2*FH*YY)/(2*V)-3*H*J
    p0=-aFa*XX/(6*V);rho=U/V-H*J;pressure=p0+Jdot/3+H*J
    power=.5*dF*XX;QH=J*Hd
    occupations=U/omega-.5
    mm=(omega*XX-ZZ/omega)/2+1j*YY
    edot=.5*dF*XX/V-3*H*U/V
    rhodot=edot-Hd*J-H*Jdot
    check('canonical exchange identity k='+str(k),np.max(np.abs(edot+3*H*(U/V+p0)-QH))<1e-12)
    check('full stress conservation k='+str(k),np.max(np.abs(rhodot+3*H*(rho+pressure)))<1e-12)
    check('curvature-work sign k='+str(k),np.all(QH<0))
    max_work_error=max(max_work_error,float(np.max(np.abs(U-U[0]-sol.y[3]))))
    max_stress_error=max(max_stress_error,float(np.max(np.abs(V*rho-V[0]*rho[0]-sol.y[4]))))
    check('quantum covariance invariant k='+str(k),np.max(np.abs(XX*ZZ-YY*YY-.25))<1e-9)
    check('nonnegative instantaneous occupation k='+str(k),np.min(occupations)>-1e-10)
    # Independent complex mode-function evolution.
    def mode_rhs(tt,y):return [y[1],-coeff(tt,k)[3]*y[0]]
    fs=solve_ivp(mode_rhs,[0,6],[complex(1/np.sqrt(2*w0)),complex(-1j*np.sqrt(w0/2))],t_eval=times,rtol=2e-11,atol=2e-13)
    f,fd=fs.y
    cv2=np.array([abs(f)**2,np.real(np.conj(f)*fd),abs(fd)**2])
    max_cov_error=max(max_cov_error,float(np.max(np.abs(cv-cv2))))
    check('mode Wronskian k='+str(k),np.max(np.abs(f*np.conj(fd)-np.conj(f)*fd-1j))<1e-9)
    # Independent evolution in instantaneous occupation and coherence variables.
    def nm_rhs(tt,y):
        F=coeff(tt,k)[3];dF=coeff(tt,k)[7];w=np.sqrt(F);rate=dF/(2*F)
        n,mre,mim=y
        return [rate*mre,2*w*mim+rate*(2*n+1)/2,-2*w*mre]
    nm=solve_ivp(nm_rhs,[0,6],[0,0,0],t_eval=times,rtol=2e-11,atol=2e-13)
    max_nm_error=max(max_nm_error,float(np.max(np.abs(nm.y-np.array([occupations,mm.real,mm.imag])))))
    # Reverse inference from mode-resolved canonical power; derivative checks
    # use an independent spline and exclude boundary derivative artifacts.
    check('work inverse nonsingular in this example k='+str(k),np.all(np.abs(dF)>1e-8))
    inverseX=2*power/dF
    spline=CubicSpline(times,inverseX)
    inverseY=spline(times,1)/2;inverseZ=spline(times,2)/2+FF*inverseX
    sl=slice(10,-10)
    err=max(float(np.max(np.abs(inverseY[sl]-YY[sl]))),float(np.max(np.abs(inverseZ[sl]-ZZ[sl]))))
    max_inverse_error=max(max_inverse_error,err)
    mode_data.append({'k':float(k),'a':a,'H':H,'U':U,'rho':rho,'p':pressure,'QH':QH,'work':sol.y[3],'n':occupations,'m':mm,'X':XX,'Y':YY,'Z':ZZ,'omega':omega})

check('integrated oscillator work balance',max_work_error<1e-8)
check('integrated metric pressure work balance',max_stress_error<1e-8)
check('independent mode functions vs covariances',max_cov_error<1e-8)
check('independent occupation-coherence evolution',max_nm_error<1e-8)
check('work-to-state numerical reconstruction',max_inverse_error<2e-4)
# Static geometry has zero work and leaves its initial vacuum unchanged.
w=2.3
static=solve_ivp(lambda t,y:[2*y[1],y[2]-w*w*y[0],-2*w*w*y[1]],[0,6],[1/(2*w),0,w/2],rtol=1e-11,atol=1e-13)
check('static geometry control',np.max(np.abs(static.y-np.array([1/(2*w),0,w/2])[:,None]))<1e-11)

plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False})
fig,ax=plt.subplots(figsize=(8.2,5.2))
for d in mode_data:
    ax.plot(times,d['U']/d['U'][0],lw=2,label=f"κ = {d['k']:g}")
ax.set(xlabel='Time (scaled units)',ylabel='Oscillator energy / initial energy',title='Geometric driving lowers oscillator energy in this example')
ax.text(.30,.62,'Prescribed expansion; initial mode vacua\nMetric stress includes curvature terms',transform=ax.transAxes)
ax.legend();ax.grid(alpha=.15);fig.tight_layout();fig.savefig(OUT/'01_geometric_work.png',dpi=180);plt.close(fig)
fig,ax=plt.subplots(figsize=(8.2,5.2))
for d in mode_data:
    ax.plot(times,d['n'],lw=2,label=f"κ = {d['k']:g}")
ax.set(xlabel='Time (scaled units)',ylabel='Instantaneous occupation n',title='Squeezing creates occupation relative to a changing basis',ylim=(-.003,.10))
ax.text(.04,.88,'Pure-state evolution; prescribed expansion\nInstantaneous occupation is basis dependent',transform=ax.transAxes)
ax.legend(loc='upper right');ax.grid(alpha=.15);fig.tight_layout();fig.savefig(OUT/'02_information_state.png',dpi=180);plt.close(fig)

results={'checks_passed':len(checks),'checks':checks,'max_absolute_errors':{'oscillator_work_balance':max_work_error,'metric_pressure_work_balance':max_stress_error,'mode_covariance_comparison':max_cov_error,'occupation_coherence_comparison':max_nm_error,'inverse_work_spline_reconstruction':max_inverse_error},'mode_examples':[{'kappa':d['k'],'initial_energy':float(d['U'][0]),'final_energy':float(d['U'][-1]),'total_work':float(d['work'][-1]),'final_instantaneous_occupation':float(d['n'][-1]),'maximum_instantaneous_occupation':float(np.max(d['n'])),'initial_metric_density':float(d['rho'][0]),'final_metric_density':float(d['rho'][-1])} for d in mode_data],'parameters':{'hbar':1,'c':1,'Vc':1,'e0_squared':e02,'r':r,'initial_a':1,'initial_H':1,'t_final':6,'background':'a=(1+1.5t)^(2/3); H=(1+1.5t)^-1; prescribed, not coupled Friedmann solution','initial_state':'independent zero-mean instantaneous oscillator vacua'},'scope':'Exact homogeneous exchange split and Gaussian evolution under the declared IHD lapse completion. Covariant clock Ward identity supplied separately; no unique native spatial exchange or physical NETP normalization established.'}
(OUT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
