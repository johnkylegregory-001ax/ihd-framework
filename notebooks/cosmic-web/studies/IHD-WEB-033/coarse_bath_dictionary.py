"""WEB-033: state, bath-subtracted thermodynamics, and source normalization.

Exact finite Gaussian controls in hbar=k_B=1, with unit oscillator masses.
This does not specify an IHD physical mode density or a cosmological bath.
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
from scipy.special import zeta
import sympy as sp

HERE = Path(__file__).resolve().parent
OMEGA, BATH, COUPLING = 1.0, np.array([2.0]), np.array([3.0])


def stiffness(omega, bath, coupling):
    bath, coupling = np.asarray(bath), np.asarray(coupling)
    D = np.diag(np.r_[omega**2 + np.sum(coupling**2 / bath**2), bath**2])
    D[0, 1:] = D[1:, 0] = -coupling
    return D


def mode_thermodynamics(frequencies, beta):
    w = np.asarray(frequencies)
    if np.isinf(beta):
        return w / 2, w / 2, np.zeros_like(w), np.full_like(w, .5)
    x = beta * w
    denom = -np.expm1(-x)
    occupation = np.exp(-x) / denom
    F = w / 2 + np.log(denom) / beta
    U = w * (occupation + .5)
    S = x * occupation - np.log(denom)
    return F, U, S, occupation + .5


def gaussian_entropy(nu):
    n = max(float(nu) - .5, 0.)
    return float(np.log1p(n) + (n * np.log1p(1 / n) if n else 0.))


def state(omega=OMEGA, bath=BATH, coupling=COUPLING, beta=np.inf):
    bath, coupling = np.asarray(bath), np.asarray(coupling)
    D = stiffness(omega, bath, coupling)
    ev, O = np.linalg.eigh(D)
    assert ev.min() > 0
    w = np.sqrt(ev)
    F, U, S, nu = mode_thermodynamics(w, beta)
    Fb, Ub, Sb, _ = mode_thermodynamics(bath, beta)
    QQ = (O * (nu / w)) @ O.T
    PP = (O * (nu * w)) @ O.T
    q, p = float(QQ[0, 0]), float(PP[0, 0])
    reduced_nu = float(np.sqrt(q * p))
    U_bare=.5*(p+omega**2*q)
    U_interaction=float(-np.dot(coupling,QQ[0,1:])+.5*np.sum(coupling**2/bath**2)*q)
    U_bath_coupled=float(.5*np.sum(np.diag(PP)[1:]+bath**2*np.diag(QQ)[1:]))
    U_bath_shift=U_bath_coupled-float(Ub.sum())
    N=.5*(omega*q+p/omega)
    M=.5*(omega*q-p/omega)
    assert abs(U_bare+U_interaction+U_bath_shift-(U.sum()-Ub.sum()))<2e-10
    assert abs(N*N-M*M-reduced_nu**2)<2e-10
    return {"D": D, "frequencies": w, "QQ": QQ, "PP": PP,
            "q_variance": q, "p_variance": p, "nu_reduced": reduced_nu,
            "F_ex": float(F.sum() - Fb.sum()), "U_ex": float(U.sum() - Ub.sum()),
            "S_ex": float(S.sum() - Sb.sum()), "S_vN": gaussian_entropy(reduced_nu),
            "U_bare": U_bare,"U_interaction":U_interaction,"U_bath_shift":U_bath_shift,
            "normal_weight_N":N,"pair_weight_M":M}


def mean_force_coefficients(beta, omega=OMEGA, bath=BATH, coupling=COUPLING):
    """H_mf = (A Q^2 + B P^2)/2 + C, normalized by Z_tot/Z_B."""
    s = state(omega, bath, coupling, beta)
    if np.all(np.asarray(coupling) == 0):
        A, B, C, gap = omega**2, 1., 0., omega
    else:
        alpha = float(np.log1p(1 / (s["nu_reduced"] - .5)))
        gap = alpha / beta
        ratio = np.sqrt(s["p_variance"] / s["q_variance"])
        A, B = gap * ratio, gap / ratio
        log_two_sinh = alpha / 2 + np.log(-np.expm1(-alpha))
        C = s["F_ex"] - log_two_sinh / beta
    return np.array([A, B, C]), gap


def derivative(f, x, step=None):
    h = 1e-4 * max(1., abs(x)) if step is None else step
    return (f(x - 2*h) - 8*f(x - h) + 8*f(x + h) - f(x + 2*h)) / (12*h)


def euclidean_kernel(v, omega, bath, coupling):
    return v*v + omega*omega + np.sum(coupling**2 / bath**2 * v*v / (v*v + bath**2))


def ground_shift_integral(omega, bath, coupling):
    def integrand(v):
        addition = np.sum(coupling**2 / bath**2 * v*v / (v*v + bath**2))
        return np.log1p(addition / (v*v + omega*omega))
    value, error = quad(integrand, 0, np.inf, epsabs=2e-11, epsrel=2e-11)
    return value / (2*np.pi), error / (2*np.pi)


def matsubara_shift(beta, cutoff, omega=OMEGA, bath=BATH, coupling=COUPLING):
    n = np.arange(1, cutoff + 1)
    v = 2 * np.pi * n / beta
    addition = np.sum(coupling[:, None]**2 / bath[:, None]**2 * v[None, :]**2 /
                      (v[None, :]**2 + bath[:, None]**2), axis=0)
    terms = np.log1p(addition / (v*v + omega*omega))
    # Analytic n^-2 and n^-4 tails of this finite-bath determinant sum.
    B = np.sum(coupling**2 / bath**2)
    C = np.sum(coupling**2) + omega**2 * B + B*B/2
    tail = B * (beta / (2*np.pi))**2 * zeta(2, cutoff+1)
    tail -= C * (beta / (2*np.pi))**4 * zeta(4, cutoff+1)
    return float((terms.sum() + tail) / beta)


def symbolic_checks():
    v, O, w, g = sp.symbols("v O w g", positive=True)
    D = sp.Matrix([[O**2 + g**2/w**2, -g], [-g, w**2]])
    K = v**2*sp.eye(2) + D
    schur = v**2 + O**2 + g**2*v**2/(w**2*(v**2+w**2))
    t = sp.symbols("t", real=True)
    a = sp.Function("a")(t)
    n = sp.symbols("n", positive=True)
    A, eps = sp.symbols("A eps", real=True)
    H = sp.diff(a, t)/(n*a)
    L_linear = -n*a**3*A*H
    EL_linear = sp.diff(L_linear, a)-sp.diff(sp.diff(L_linear, sp.diff(a,t)),t)
    L_constant = -n*a**3*eps
    tests = {
        "Schur_determinant": K.det()-(v*v+w*w)*schur,
        "counterterm_preserves_static_kernel": schur.subs(v, 0)-O*O,
        "positive_stiffness_determinant": D.det()-O*O*w*w,
        "two_mode_frequency_sum_squared": sp.trace(D)+2*O*w-((O+w)**2+g*g/w**2),
        "linear_expansion_action_is_boundary": L_linear+A*sp.diff(a**3,t)/3,
        "linear_expansion_lapse_source": sp.diff(L_linear,n),
        "linear_expansion_scale_source": EL_linear,
        "constant_volume_energy": -sp.diff(L_constant,n)/a**3-eps,
        "constant_volume_pressure": sp.diff(L_constant,a)/(3*n*a*a)+eps,
    }
    out={}
    for key, expr in tests.items():
        ans=sp.simplify(expr)
        assert ans == 0, (key,ans)
        out[key]=str(ans)
    return out


def finite_temperature_checks():
    rows=[]
    for g in (0., .6, 1.5, 3., 5.):
        coupling=np.array([g])
        for beta in (.4, 1., 3., 10., 20.):
            s=state(coupling=coupling,beta=beta)
            coeff,gap=mean_force_coefficients(beta,coupling=coupling)
            dcoeff=derivative(lambda b: mean_force_coefficients(b,coupling=coupling)[0], beta)
            mean_h=.5*(coeff[0]*s['q_variance']+coeff[1]*s['p_variance'])+coeff[2]
            mean_dh=.5*(dcoeff[0]*s['q_variance']+dcoeff[1]*s['p_variance'])+dcoeff[2]
            d_beta_F=derivative(lambda b: b*state(coupling=coupling,beta=b)['F_ex'], beta)
            errors={
                'energy_from_partition_derivative':abs(d_beta_F-s['U_ex']),
                'mean_force_energy_identity':abs(mean_h+beta*mean_dh-s['U_ex']),
                'mean_force_entropy_identity':abs(s['S_vN']+beta*beta*mean_dh-s['S_ex']),
                'normalized_state_entropy_identity':abs(beta*(mean_h-s['F_ex'])-s['S_vN']),
            }
            assert max(errors.values()) < 3e-8, (g,beta,errors)
            # WEB-032 still holds for the reduced state's bare oscillator Hamiltonian.
            bound_slack=2*np.arcsinh(.5)*s['U_bare']/OMEGA-s['S_vN']
            assert bound_slack > -1e-10
            rows.append({'coupling':g,'beta':beta,'F_ex':s['F_ex'],'U_ex':s['U_ex'],
                         'U_bare':s['U_bare'],'S_ex':s['S_ex'],'S_vN':s['S_vN'],
                         'mean_H_mf':mean_h,'mean_dH_mf_dbeta':mean_dh,
                         'identity_offset':float(coeff[2]),'mean_force_level_gap':gap,
                         'WEB032_bare_bound_slack':float(bound_slack),'errors':errors})
    return rows


def bath_controls():
    rng=np.random.default_rng(33013)
    rows=[]
    for i in range(24):
        nb=1+i%3
        omega=float(rng.uniform(.7,1.8))
        bath=rng.uniform(1.,4.,nb)
        coupling=rng.uniform(.1,2.8,nb)
        s=state(omega,bath,coupling)
        shift,quaderr=ground_shift_integral(omega,bath,coupling)
        err=abs(shift-(s['U_ex']-omega/2))
        schurerr=0.
        for v in (0.,.1,.7,2.,10.):
            sign,logdet=np.linalg.slogdet(v*v*np.eye(nb+1)+s['D'])
            assert sign > 0
            rhs=np.log(euclidean_kernel(v,omega,bath,coupling))+np.log(v*v+bath*bath).sum()
            schurerr=max(schurerr,abs(logdet-rhs))
        assert err<2e-10 and schurerr<1e-10
        rows.append({'bath_modes':nb,'omega':omega,'bath':bath.tolist(),'couplings':coupling.tolist(),
                     'shift':shift,'normal_mode_shift':s['U_ex']-omega/2,
                     'integral_error':err,'quad_error_estimate':quaderr,'Schur_logdet_error':schurerr})
    return rows


def source_controls():
    rows=[]
    for beta in (1.,3.,np.inf):
        for g in (.6,1.5,3.,5.):
            s=state(coupling=np.array([g]),beta=beta)
            D1=np.array([[2*g/BATH[0]**2,-1.],[-1.,0.]])
            D2=np.array([[2/BATH[0]**2,0.],[0.,0.]])
            vertex=.5*np.trace(D1@s['QQ'])
            fd=derivative(lambda c: state(coupling=np.array([c]),beta=beta)['F_ex'],g)
            dQQ=derivative(lambda c: state(coupling=np.array([c]),beta=beta)['QQ'],g)
            hessian=.5*np.trace(D2@s['QQ']+D1@dQQ)
            dfvertex=derivative(lambda c: .5*np.trace(
                np.array([[2*c/BATH[0]**2,-1.],[-1.,0.]])@
                state(coupling=np.array([c]),beta=beta)['QQ']),g)
            h=2e-3
            f=lambda c:state(coupling=np.array([c]),beta=beta)['F_ex']
            fd2=(-f(g+2*h)+16*f(g+h)-30*f(g)+16*f(g-h)-f(g-2*h))/(12*h*h)
            errors={'first_variation':abs(vertex-fd),'contact_plus_state_variation':abs(hessian-dfvertex),
                    'second_free_energy_difference':abs(hessian-fd2)}
            assert max(errors.values())<2e-7,errors
            rows.append({'beta':None if np.isinf(beta) else beta,'ground_state':bool(np.isinf(beta)),
                         'coupling':g,'full_vertex':float(vertex),
                         'coupling_only_vertex':float(-s['QQ'][0,1]),
                         'counterterm_vertex':float(g*s['q_variance']/BATH[0]**2),
                         'full_hessian':float(hessian),'errors':errors})
    return rows


def make_figures():
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    gs=np.linspace(0,5,181)
    samples=[state(coupling=np.array([g])) for g in gs]
    fig,ax=plt.subplots(figsize=(7.4,4.7),constrained_layout=True)
    ax.plot(gs,[s['U_ex'] for s in samples],color='#176b87',lw=2.5,label='Coupled system minus free bath')
    ax.plot(gs,[s['U_bare'] for s in samples],color='#c45532',lw=2.5,label='Bare retained oscillator')
    ax.axhline(.5,color='#85929b',ls='--',label='Uncoupled oscillator: ½')
    ax.set(xlabel='Coupling g  (scaled units)',ylabel='Ground-state energy  (scaled units)',
           title='One action, two distinct energy quantities')
    ax.legend(loc='upper left',frameon=False)
    fig.savefig(HERE/'01_energy_dictionary.png',dpi=170,metadata={'Software':'IHD-WEB-033 / Matplotlib'})
    plt.close(fig)
    temps=np.r_[0.,np.geomspace(.005,3,180)]
    samples=[state(beta=(np.inf if T==0 else 1/T)) for T in temps]
    fig,ax=plt.subplots(figsize=(7.4,4.7),constrained_layout=True)
    ax.plot(temps,[s['S_vN'] for s in samples],color='#c45532',lw=2.5,label='Retained-state entropy')
    ax.plot(temps,[s['S_ex'] for s in samples],color='#176b87',lw=2.5,label='Thermodynamic entropy: total − bath')
    ax.scatter([0],[samples[0]['S_vN']],color='#c45532',zorder=4)
    ax.annotate(f"Entanglement remains:\n{samples[0]['S_vN']:.6f} nats",(0,samples[0]['S_vN']),
                xytext=(.55,.23),arrowprops={'arrowstyle':'-','color':'#53616d'})
    ax.set(xlabel='Temperature  (scaled units)',ylabel='Entropy  (nats)',xlim=(-.05,3),
           title='A mixed reduced state can have zero excess thermal entropy')
    ax.legend(loc='upper left',frameon=False)
    fig.savefig(HERE/'02_entropy_dictionary.png',dpi=170,metadata={'Software':'IHD-WEB-033 / Matplotlib'})
    plt.close(fig)


def main():
    symbolic=symbolic_checks()
    finite=finite_temperature_checks()
    baths=bath_controls()
    vertices=source_controls()
    ground=state()
    shift,quaderr=ground_shift_integral(OMEGA,BATH,COUPLING)
    mats=[]
    for beta in (.4,1.,3.):
        fbare=mode_thermodynamics(np.array([OMEGA]),beta)[0][0]
        exact=state(beta=beta)['F_ex']-fbare
        for cutoff in (128,256):
            value=matsubara_shift(beta,cutoff)
            err=abs(value-exact)
            assert err<1e-9,(beta,cutoff,err)
            mats.append({'beta':beta,'cutoff':cutoff,'shift':value,'exact_shift':float(exact),'error':err})
    special=next(r for r in vertices if r['ground_state'] and r['coupling']==3.)
    summary={key:ground[key] for key in ('U_ex','U_bare','U_interaction','U_bath_shift',
                                       'S_ex','S_vN','nu_reduced','normal_weight_N','pair_weight_M',
                                       'q_variance','p_variance')}
    summary.update({'frequencies':ground['frequencies'].tolist(),'coupling_shift':shift,
                    'shift_integral_error_estimate':quaderr,'source_vertex_control':special})
    results={'study':'IHD-WEB-033','date_pacific':'2026-12-13',
             'scope':'Finite equilibrium Gaussian bath control and conditional covariant source audit; no cosmological fit',
             'units':'hbar=k_B=1, unit masses; all numerical frequencies and couplings are scaled controls',
             'reference':{'omega':OMEGA,'bath':BATH.tolist(),'coupling':COUPLING.tolist(),
                          'partition':'Z_ex=Z_total/Z_free_bath at the same beta and external geometry'},
             'symbolic_residuals':symbolic,'ground_control':summary,
             'finite_temperature_controls':finite,'finite_bath_controls':baths,
             'matsubara_controls':mats,'source_variation_controls':vertices,
             'max_errors':{
                 'mean_force_energy':max(r['errors']['mean_force_energy_identity'] for r in finite),
                 'mean_force_entropy':max(r['errors']['mean_force_entropy_identity'] for r in finite),
                 'ground_shift_integral':max(r['integral_error'] for r in baths),
                 'Schur_logdet':max(r['Schur_logdet_error'] for r in baths),
                 'finite_temperature_determinant':max(r['error'] for r in mats),
                 'first_source_variation':max(r['errors']['first_variation'] for r in vertices),
                 'second_source_variation':max(r['errors']['second_free_energy_difference'] for r in vertices)},
             'status':{
                 'coarse_state_vs_thermodynamics':'Dictionary derived for a declared equilibrium total/bath action',
                 'IHD_bath_normalization_and_friction':'OPEN',
                 'IHD_physical_mode_measure':'OPEN',
                 'horizon_entropy_equals_reduced_entropy':'NOT ESTABLISHED',
                 'metric_dependence_of_physical_bath':'OPEN',
                 'compression_C2':'OPEN; constant or linear-expansion terms do not supply it',
                 'continuum_PSD8':'OPEN; finite controls do not regularize the IHD continuum'}}
    make_figures()
    (HERE/'results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    with (HERE/'thermodynamic_controls.csv').open('w',newline='') as f:
        keys=[k for k in finite[0] if k!='errors']
        writer=csv.DictWriter(f,fieldnames=keys);writer.writeheader()
        writer.writerows({k:r[k] for k in keys} for r in finite)
    env={'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,
         'sympy':sp.__version__,'matplotlib':matplotlib.__version__,'execution':'local CPython'}
    (HERE/'environment.json').write_text(json.dumps(env,indent=2)+'\n')
    print(json.dumps({'symbolic_checks':len(symbolic),'ground_control':summary,
                      'finite_temperature_cases':len(finite),'finite_bath_cases':len(baths),
                      'source_variation_cases':len(vertices),'max_errors':results['max_errors']},indent=2))
    return results


if __name__=='__main__':
    main()
