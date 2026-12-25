"""WEB-034: inherited finite Ohmic band, bound modes, and metric vertices.

hbar=1, unit canonical inertia. No cosmological parameters are fitted.
The hard band is Revision 16.1's frozen linear-bath model.
"""
from pathlib import Path
import csv
import json
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
import sympy as sp

HERE=Path(__file__).resolve().parent


def gamma_laplace(s,gamma,w1,w2):
    """Stable on the positive real axis, including very wide bands."""
    return 2*gamma/np.pi*np.arctan(s*(w2-w1)/(s*s+w1*w2))


def delta_z(gamma,w1,w2):
    return 2*gamma/np.pi*(1/w1-1/w2)


def log_abs_one_minus(x):
    return np.log1p(-x) if x<1 else np.log(x-1)


def inverse_response_real(w,omega,gamma,w1,w2):
    if w==w1 or w==w2:
        raise ValueError("Ideal hard-edge logarithmic singularity")
    logratio=(log_abs_one_minus(w/w2)-np.log1p(w/w2)
              -log_abs_one_minus(w/w1)+np.log1p(w/w1))
    return omega*omega-w*w-gamma*w/np.pi*logratio


def bath_spectral_density(w,gamma,w1,w2):
    return gamma*w if w1<w<w2 else 0.


def pole_weight(w,gamma,w1,w2):
    def primitive(x):
        lr=log_abs_one_minus(w/x)-np.log1p(w/x)
        return -x/(2*(x*x-w*w))+lr/(4*w)
    integral=primitive(w2)-primitive(w1)
    return float(1/(1+2*gamma/np.pi*integral))


def spectral_control(omega,gamma,w1,w2):
    assert 0<omega<w1<w2
    f=lambda w:inverse_response_real(w,omega,gamma,w1,w2)
    low=brentq(f,0,omega,xtol=1e-14)
    # Controls are chosen so the hard-upper-edge pole is numerically resolved.
    upper=brentq(f,w2*(1+1e-12),10*w2,xtol=1e-14)
    zlow,zupper=pole_weight(low,gamma,w1,w2),pole_weight(upper,gamma,w1,w2)
    def continuum(w):
        J=gamma*w
        return 2/np.pi*w*J/(f(w)**2+J*J)
    wc,error=quad(continuum,w1,w2,epsabs=1e-11,epsrel=1e-11,limit=300)
    residual=abs(zlow+wc+zupper-1)
    assert residual<3e-10
    # Check the sign/branch by continuing the original Laplace kernel.
    continuation=[]
    for ratio in (.4,.8,1.4):
        w=ratio*w2
        if abs(w-w1)<.1*w1:
            w=.5*w1
        target=complex(f(w),-bath_spectral_density(w,gamma,w1,w2))
        errors=[]
        for eta in (1e-7,1e-8):
            s=eta-1j*w
            gh=2*gamma/np.pi*(np.arctan(w2/s)-np.arctan(w1/s))
            errors.append(abs(s*s+omega*omega+s*gh-target))
        assert errors[1]<4e-6 and errors[1]<.12*errors[0]
        continuation.append({'frequency':w,'eta_1e_7_error':errors[0],'eta_1e_8_error':errors[1]})
    return {'omega':omega,'gamma_B':gamma,'omega_1':w1,'omega_2':w2,
            'low_pole':low,'upper_pole':upper,'low_pole_weight':zlow,
            'continuum_weight':float(wc),'upper_pole_weight':zupper,
            'sum_rule_residual':residual,'continuum_quad_error_estimate':error,
            'continuum_only_missing_weight':zlow+zupper,
            'analytic_continuation_controls':continuation}


def log_integral(omega,gamma,w1,L,lapse=1.,derivative_gamma=False):
    """Ground shift or its gamma derivative, integrated in log coordinate frequency.

    Coordinate frequency = lapse * proper frequency. The upper 1/nu tail
    is supplied analytically. The band is finite; no IHD continuum closure
    is inferred from convergence of this one specified frequency integral.
    """
    w2=w1*np.exp(L)
    lo=np.log(min(omega,w1)*lapse)-25
    hi=np.log(max(omega,w2)*lapse)+25
    knots=sorted(set([lo,np.log(omega*lapse),np.log(w1*lapse),np.log(w2*lapse),hi]))
    def f(x):
        coordinate=np.exp(x);s=coordinate/lapse
        gh=gamma_laplace(s,gamma,w1,w2)
        if derivative_gamma:
            term=s*gamma_laplace(s,1.,w1,w2)/(s*s+omega*omega+s*gh)
        else:
            term=np.log1p(s*gh/(s*s+omega*omega))
        return coordinate*term/(2*np.pi)
    values=[quad(f,a,b,epsabs=2e-11,epsrel=1e-12) for a,b in zip(knots[:-1],knots[1:])]
    prefactor=1. if derivative_gamma else gamma
    tail=lapse*lapse*prefactor*(w2-w1)/(np.pi*np.pi*np.exp(hi))
    return float(sum(v[0] for v in values)+tail),float(sum(v[1] for v in values))


def derivative(f,x,h=1e-4):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)


def second_derivative(f,x,h=1e-3):
    return (-f(x+2*h)+16*f(x+h)-30*f(x)+16*f(x-h)-f(x-2*h))/(12*h*h)


def symbolic_and_vertex_checks():
    s,O,g,w1,w2=sp.symbols('s O g w1 w2',positive=True)
    gh=2*g/sp.pi*(sp.atan(s/w1)-sp.atan(s/w2))
    dz=2*g/sp.pi*(1/w1-1/w2)
    D=s*s+O*O+s*gh
    t=sp.symbols('t',real=True)
    a=sp.Function('a')(t);y=sp.Function('y')(t)
    Q=y/a**sp.Rational(3,2)
    transformed=(sp.diff(Q,t,2)+3*sp.diff(a,t)/a*sp.diff(Q,t)+O*O*Q)*a**sp.Rational(3,2)
    expected=sp.diff(y,t,2)+(O*O-sp.Rational(3,2)*sp.diff(a,t,2)/a
                              -sp.Rational(3,4)*(sp.diff(a,t)/a)**2)*y
    tests={
        'zero_low_frequency_friction':sp.limit(gh,s,0),
        'inertial_coefficient':sp.limit(gh/s,s,0)-dz,
        'quartic_inverse_kernel':sp.limit((D-O*O-(1+dz)*s*s)/s**4,s,0)
                                  +2*g/(3*sp.pi)*(1/w1**3-1/w2**3),
        'lower_edge_derivative':sp.diff(gh,w1)+2*g/sp.pi*s/(s*s+w1*w1),
        'upper_edge_derivative':sp.diff(gh,w2)-2*g/sp.pi*s/(s*s+w2*w2),
        'band_strength_derivative':sp.diff(gh,g)-gh/g,
        'geometric_damping_rescaling':transformed-expected,
    }
    residuals={}
    for key,expr in tests.items():
        ans=sp.simplify(expr)
        assert ans==0,(key,ans)
        residuals[key]=str(ans)
    variables=[s,O,g,w1,w2]
    grad=sp.lambdify(variables,sp.Matrix([sp.diff(D,x) for x in variables]),'numpy')
    hess=sp.lambdify(variables,sp.hessian(D,variables),'numpy')
    rng=np.random.default_rng(34013)
    rows=[]
    for i in range(24):
        x=np.array([rng.uniform(.2,5),rng.uniform(.6,2),rng.uniform(.4,4),
                    rng.uniform(3,6),rng.uniform(10,25)])
        slopes=rng.uniform(-.6,.6,5)
        curves=rng.uniform(-.3,.3,5)
        # x[0] is proper s=s_coordinate/n; inverse lapse changes the sign.
        v=slopes.copy();v[0]=-slopes[0]
        accel=curves.copy();accel[0]=-curves[0]
        dx=x*v;ddx=x*(v*v+accel)
        G=np.asarray(grad(*x),dtype=float).ravel()
        H=np.asarray(hess(*x),dtype=float)
        d0=x[0]**2+x[1]**2+x[0]*gamma_laplace(x[0],x[2],x[3],x[4])
        d1=G@dx;d2=dx@H@dx+G@ddx
        first=d1/d0;second=d2/d0-(d1/d0)**2
        def f(lam):
            z=x*np.exp(v*lam+.5*accel*lam*lam)
            return np.log(z[0]**2+z[1]**2+z[0]*gamma_laplace(z[0],z[2],z[3],z[4]))
        e1=abs(first-derivative(f,0));e2=abs(second-second_derivative(f,0))
        assert e1<1e-8 and e2<2e-7,(e1,e2)
        rows.append({'control':i,'logdet_first_variation_error':float(e1),
                     'logdet_second_variation_error':float(e2)})
    return residuals,rows


def geometric_control():
    H=.2;omega=1.;r=1.5*H;w=np.sqrt(omega*omega-r*r)
    sigma0=np.diag([1/(2*omega),omega/2]);J=np.array([[0,1.],[-1.,0]])
    rows=[]
    for t in np.linspace(0,10,101):
        co,si=np.cos(w*t),np.sin(w*t)
        T=np.array([[np.exp(-r*t)*(co+r/w*si),np.exp(-r*t)*si/w],
                    [-np.exp(r*t)*omega*omega*si/w,np.exp(r*t)*(co-r/w*si)]])
        sigma=T@sigma0@T.T
        nu=float(np.sqrt(np.linalg.det(sigma)))
        err=float(np.max(np.abs(T@J@T.T-J)))
        assert abs(nu-.5)<1e-10 and err<1e-10
        rows.append({'t':float(t),'coordinate_response':float(T[0,0]),
                     'symplectic_eigenvalue':nu,'symplectic_residual':err})
    return {'H':H,'omega':omega,'bath_coupling':0.,'points':len(rows),
            'max_symplectic_residual':max(x['symplectic_residual'] for x in rows),
            'max_purity_weight_error':max(abs(x['symplectic_eigenvalue']-.5) for x in rows),
            'rows':rows}


def make_figures(spectra):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    s=spectra[1]
    values=[s['low_pole_weight'],s['continuum_weight'],s['upper_pole_weight']]
    fig,ax=plt.subplots(figsize=(7.6,4.8),constrained_layout=True)
    bars=ax.bar(['Below-band pole','Bath continuum','Upper-edge pole'],values,
                color=['#c45532','#176b87','#628b62'],width=.62)
    for bar,value in zip(bars,values):
        ax.text(bar.get_x()+bar.get_width()/2,value+.018,f'{100*value:.3f}%',ha='center')
    ax.set(ylim=(0,.62),ylabel='Canonical spectral weight (sum = 1)',
           title='Continuum-only normalization misses the bound modes')
    ax.text(.5,.92,'Scaled control: Ω = 1, γ_B = 4, ω₁ = 2, ω₂ = 8',
            ha='center',transform=ax.transAxes,fontsize=10)
    fig.savefig(HERE/'01_bound_mode_spectral_weight.png',dpi=170,
                metadata={'Software':'IHD-WEB-034 / Matplotlib'})
    plt.close(fig)
    widths=np.linspace(1,73,65)
    shifts=[log_integral(1.,3.,1e4,L)[0] for L in widths]
    inertias=[6/np.pi/1e4*(-np.expm1(-L)) for L in widths]
    fig,axes=plt.subplots(2,1,figsize=(7.6,6.6),sharex=True,constrained_layout=True)
    axes[0].plot(widths,shifts,color='#176b87',lw=2.3)
    axes[0].set(ylabel='Ground energy shift ΔE₀ / ℏΩ',title='Different spectral moments control shift and inertia')
    axes[1].plot(widths,np.array(inertias)*1e4,color='#c45532',lw=2.3)
    axes[1].set(xlabel='Band width L = ln(ω₂ / ω₁)',ylabel='Added inertia δZ_B × 10⁴')
    axes[0].text(.03,.89,'Ω = 1, γ_B = 3, ω₁ = 10⁴\nDissipative rate at Ω: zero throughout',
                 transform=axes[0].transAxes,fontsize=10)
    fig.savefig(HERE/'02_shift_and_inertia.png',dpi=170,
                metadata={'Software':'IHD-WEB-034 / Matplotlib'})
    plt.close(fig)


def main():
    symbolic,vertices=symbolic_and_vertex_checks()
    spectra=[spectral_control(*p) for p in [(1.,2.,2.,8.),(1.,4.,2.,8.),
                                           (1.,8.,2.,8.),(1.5,6.,3.,6.)]]
    inherited=[]
    for L,printed in [(5.,.499893),(20.,.499889),(72.83,.499889)]:
        shift,err=log_integral(1.,3.,1e4,L)
        w2=1e4*np.exp(L)
        dz=delta_z(3.,1e4,w2)
        low=brentq(lambda w:inverse_response_real(w,1.,3.,1e4,w2),0,1.,xtol=1e-14)
        low_approx=1/np.sqrt(1+dz)
        residual=.5+shift-3*L/(2*np.pi)
        assert abs(residual-printed)<5e-7
        assert abs(low-low_approx)<2e-11
        inherited.append({'L':L,'shift':shift,'total_minus_leading_band_shift':residual,
                          'printed_revision_16_1_control':printed,'quadrature_error_estimate':err,
                          'delta_Z_B':dz,'low_pole':low,'low_pole_approximation':low_approx,
                          'low_pole_weight':pole_weight(low,3.,1e4,w2),'floor_dissipative_rate':0.})
    base=log_integral(1.,3.,1e4,20.)[0]
    lapses=[]
    for n in (.7,.9,1.,1.2,1.4):
        coordinate=log_integral(1.,3.,1e4,20.,lapse=n)[0]
        error=abs(coordinate-n*base)
        assert error<2e-10
        lapses.append({'lapse':n,'coordinate_energy_shift':coordinate,'proper_time_scaling_error':error})
    dE=log_integral(1.,3.,1e4,20.,derivative_gamma=True)[0]
    fd_gamma=derivative(lambda g:log_integral(1.,g,1e4,20.)[0],3.,h=1e-3)
    assert abs(dE-fd_gamma)<2e-8
    curvature=[]
    for b in (-.5,0.,.5):
        f=lambda X:log_integral(1.,3*(1+.5*b*(X-1)**2),1e4,20.)[0]
        actual=second_derivative(f,1.,h=.02)
        expected=3*b*dE
        assert abs(actual-expected)<2e-7
        curvature.append({'b_X':b,'energy_second_X_derivative':actual,
                          'predicted_energy_second_X_derivative':expected,
                          'local_C2_shift_per_mode_density':-expected})
    geometry=geometric_control()
    results={'study':'IHD-WEB-034','date_pacific':'2026-12-13',
             'scope':'Frozen linear finite-band kernel and conditional metric vertices; no cosmological fit',
             'conventions':{'hbar':1,'canonical_inertia':1,'laplace':'Re(s)>0',
                            'retarded':'s=0+ - i omega','spectral_density':'J_B=gamma_B*omega inside the hard band'},
             'symbolic_residuals':symbolic,'spectral_controls':spectra,
             'inherited_band_controls':inherited,'lapse_controls':lapses,
             'kernel_vertex_controls':vertices,'energy_gamma_derivative':dE,
             'energy_gamma_derivative_error':abs(dE-fd_gamma),
             'metric_curvature_counterexamples':curvature,'closed_expansion_control':geometry,
             'max_errors':{'spectral_sum_rule':max(s['sum_rule_residual'] for s in spectra),
                           'kernel_first_variation':max(v['logdet_first_variation_error'] for v in vertices),
                           'kernel_second_variation':max(v['logdet_second_variation_error'] for v in vertices),
                           'lapse_scaling':max(l['proper_time_scaling_error'] for l in lapses),
                           'metric_curvature_counterexample':max(abs(c['energy_second_X_derivative']-c['predicted_energy_second_X_derivative']) for c in curvature)},
             'status':{'band_strength_vs_floor_damping':'Separated: positive band strength gives zero on-shell damping below the hard gap',
                       'canonical_spectral_sum_rule':'Verified only after isolated poles and continuum are included',
                       'bound_mode_occupation':'OPEN; not selected by relaxation into the gapped bath',
                       'physical_metric_vertices_and_mode_density':'OPEN',
                       'compression_C2':'OPEN; identical background spectra admit different second metric variations',
                       'continuum_PSD8':'OPEN; the finite-band control is not a complete IHD continuum normalization'}}
    make_figures(spectra)
    (HERE/'results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    with (HERE/'spectral_weights.csv').open('w',newline='') as f:
        keys=[k for k in spectra[0] if k!='analytic_continuation_controls']
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        writer.writerows({k:s[k] for k in keys} for s in spectra)
    env={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
         'sympy':sp.__version__,'matplotlib':matplotlib.__version__,'execution':'local CPython'}
    (HERE/'environment.json').write_text(json.dumps(env,indent=2)+'\n')
    print(json.dumps({'symbolic_checks':len(symbolic),'inherited_controls':inherited,
                      'representative_spectral_control':{k:v for k,v in spectra[1].items() if k!='analytic_continuation_controls'},
                      'metric_curvature_counterexamples':curvature,'max_errors':results['max_errors'],
                      'geometry_purity_error':geometry['max_purity_weight_error']},indent=2))
    return results


if __name__=='__main__':
    main()
