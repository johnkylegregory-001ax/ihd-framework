"""IHD-WEB-027: a coarse clock action matching the retained background.

All densities are divided by epsilon_I and H by H0 in numerical controls.
The independent compression coefficient C2 is not inferred from cosmology.
No shear, cluster normalization, matter replacement or observational fit.
"""
from pathlib import Path
import sys, json, csv
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT/'ancestor'))
from ihd_observation_extensions import IHDBackground
BG = IHDBackground(.307546469, 'active_theory', Llog=73.947406464)


def background(N):
    if N > 0:
        raise ValueError('Inherited adapter is validated for z >= 0 only.')
    z = np.expm1(-N)
    H, Hz = BG.E_and_derivative(z)
    eh = (1+z)*Hz/H
    delta = np.sqrt(BG.alpha/(BG.alpha+H*H))
    delta_p = delta*(1-delta*delta)*eh
    A = delta*(2-delta*delta)/BG.Llog
    Ap = (2-3*delta*delta)*delta_p/BG.Llog
    matter = BG.omega_m*np.exp(-3*N)
    radiation = BG.omega_r*np.exp(-4*N)
    numerator = 3*matter+4*radiation
    denominator = 2*H*H-BG.alpha*A
    num_p = -9*matter-16*radiation
    den_p = -4*eh*H*H-BG.alpha*Ap
    eh_p = (num_p*denominator-numerator*den_p)/denominator**2
    F = BG.F(delta)
    Fp = -A*eh
    Fpp = -Ap*eh-A*eh_p
    K = -Fp/6
    V = F+Fp/6
    rho, p = K+V, K-V
    return dict(N=float(N), a=float(np.exp(N)), z=float(z), H=float(H),
        epsilon_H=float(eh), F_I=float(F), F_I_prime=float(Fp),
        F_I_second=float(Fpp), K_over_epsilon=float(K),
        V_over_epsilon=float(V), rho_over_epsilon=float(rho),
        p_over_epsilon=float(p), w=float(p/rho),
        K_prime_over_epsilon=float(-Fpp/6),
        V_prime_over_epsilon=float(Fp+Fpp/6),
        enthalpy_over_epsilon=float(2*K),
        adiabatic_background_slope=float(-1-Fpp/(3*Fp)))


def symbolic_checks():
    X, K, V, C = sp.symbols('X K V C2', real=True)
    P = -V+K*X+C*(X-1)**2/2
    PX = sp.diff(P, X)
    rho = 2*X*PX-P
    a, lapse, td = sp.symbols('a lapse tau_dot', positive=True)
    L = lapse*a**3*P.subs(X, td**2/lapse**2)
    checks = {
        'lapse_variation_density': -sp.diff(L,lapse)/a**3-rho.subs(X,td**2/lapse**2),
        'scale_variation_pressure': sp.diff(L,a)/(3*lapse*a*a)-P.subs(X,td**2/lapse**2),
        'background_density': rho.subs(X,1)-(V+K),
        'background_pressure': P.subs(X,1)-(K-V),
        'C2_absent_from_background_density': sp.diff(rho.subs(X,1),C),
        'C2_absent_from_background_pressure': sp.diff(P.subs(X,1),C),
        'density_X_slope': sp.diff(rho,X).subs(X,1)-(K+2*C),
        'pressure_X_slope': PX.subs(X,1)-K,
    }
    eps, F, Fp, Fpp = sp.symbols('epsilon F Fprime Fsecond', real=True)
    Kb, Vb = -eps*Fp/6, eps*(F+Fp/6)
    checks['target_density'] = (V+K).subs({K:Kb,V:Vb})-eps*F
    checks['target_pressure'] = (K-V).subs({K:Kb,V:Vb})+eps*(F+Fp/3)
    checks['continuity'] = eps*Fp+6*Kb
    # Full scalar background equation: P_tau - 2 (dot P_X + 3 H P_X).
    H = sp.symbols('H', positive=True)
    Kdot, Vdot = -eps*H*Fpp/6, eps*H*(Fp+Fpp/6)
    checks['clock_background_equation'] = (Kdot-Vdot)-2*(Kdot+3*H*Kb)
    e, pd, grad2 = sp.symbols('small pi_dot gradient_squared', real=True)
    Xpi = 1+2*e*pd+e*e*(pd*pd-grad2/a**2)
    L2 = sp.expand(P.subs(X,Xpi)).coeff(e,2)
    checks['principal_quadratic_action'] = L2-((K+2*C)*pd*pd-K*grad2/a**2)
    # An energy offset cancels in a normalized Gibbs operator's eigenweights.
    beta, shift, E, Z = sp.symbols('beta shift E partition', positive=True)
    checks['normalized_state_offset'] = sp.exp(-beta*(E+shift))/(sp.exp(-beta*shift)*Z)-sp.exp(-beta*E)/Z
    out = {key: bool(sp.simplify(value)==0) for key,value in checks.items()}
    assert all(out.values()), out
    return out


def tensor(gi, gradient, K, V, C):
    g = np.linalg.inv(gi)
    X = -gradient@gi@gradient
    P = -V+K*X+C*(X-1)**2/2
    PX = K+C*(X-1)
    T = 2*PX*np.outer(gradient,gradient)+P*g
    return T, float(P), float(X)


def metric_variation_check():
    """Compare the tensor to finite variations of the full determinant action."""
    rng = np.random.default_rng(27)
    gi = np.diag([-1.12,.91,1.08,.95])
    grad = np.array([1.03,.03,-.02,.01])
    K,V,C = .17,.83,.42
    T,_,_ = tensor(gi,grad,K,V,C)
    measure = np.sqrt(-np.linalg.det(np.linalg.inv(gi)))
    def action(ginv):
        _,P,_ = tensor(ginv,grad,K,V,C)
        return np.sqrt(-np.linalg.det(np.linalg.inv(ginv)))*P
    errors=[]
    for _ in range(12):
        D=rng.normal(size=(4,4));D=(D+D.T)/2;D/=np.linalg.norm(D)
        h=2e-5
        finite=(action(gi+h*D)-action(gi-h*D))/(2*h)
        exact=-measure*np.sum(T*D)/2
        errors.append(abs(finite-exact))
    assert max(errors)<2e-9, max(errors)
    return dict(max_metric_variation_error=max(errors), directions=len(errors))


def linear_stress_check():
    """Differentiate the exact mixed tensor under simultaneous clock/metric changes."""
    K,V,C=.17,.83,.42
    Kdot,Vdot,Cdot=.013,-.021,.007
    pi,pidot,Psi,Phi=.09,-.06,.025,-.018
    gradient=np.array([.08,-.04,.025]);a=.73
    def mixed(e):
        gi=np.diag([-1/(1+2*e*Psi)]+[1/(a*a*(1-2*e*Phi))]*3)
        v=np.r_[1+e*pidot,e*gradient]
        T,_,_=tensor(gi,v,K+Kdot*e*pi,V+Vdot*e*pi,C+Cdot*e*pi)
        return gi@T
    h=1e-5
    derivative=(mixed(h)-mixed(-h))/(2*h)
    dX=2*(pidot-Psi)
    drho=(Kdot+Vdot)*pi+(K+2*C)*dX
    dp=(Kdot-Vdot)*pi+K*dX
    errors=dict(density=abs(-derivative[0,0]-drho),
                pressure=float(np.max(abs(np.diag(derivative)[1:]-dp))),
                momentum=float(np.max(abs(derivative[0,1:]+2*K*gradient))),
                anisotropic_stress=float(np.max(abs(derivative[1:,1:]-dp*np.eye(3)))))
    assert max(errors.values())<2e-9, errors
    return errors


def background_checks(rows):
    err1=err2=0.
    h=3e-4
    for N in [-1.1,-.7,-.3,-.02]:
        d=background(N)
        fs=[background(N+i*h)['F_I'] for i in [-2,-1,0,1,2]]
        first=(fs[0]-8*fs[1]+8*fs[3]-fs[4])/(12*h)
        second=(-fs[0]+16*fs[1]-30*fs[2]+16*fs[3]-fs[4])/(12*h*h)
        err1=max(err1,abs(first-d['F_I_prime']))
        err2=max(err2,abs(second-d['F_I_second']))
    conservation=max(abs(r['F_I_prime']+3*(r['rho_over_epsilon']+r['p_over_epsilon'])) for r in rows)
    friedmann=max(abs(r['H']**2-BG.omega_m/r['a']**3-BG.omega_r/r['a']**4-BG.alpha*r['rho_over_epsilon']) for r in rows)
    assert err1<2e-10 and err2<5e-8
    assert conservation<1e-14 and friedmann<1e-10
    assert min(r['K_over_epsilon'] for r in rows)>0
    return dict(F_prime_finite_difference_error=err1,F_second_finite_difference_error=err2,
                conservation_residual=conservation,retained_Friedmann_residual=friedmann,
                minimum_K_over_epsilon=min(r['K_over_epsilon'] for r in rows),
                maximum_K_over_epsilon=max(r['K_over_epsilon'] for r in rows))


def response_family(today):
    K=today['K_over_epsilon'];rows=[]
    for ratio in [0.,.5,4.5,49.5]:
        C=ratio*K; A=K+2*C
        rows.append(dict(C2_over_K=ratio,C2_over_epsilon=C,
            kinetic_A_over_epsilon=A,sound_speed_squared=K/A,
            rho_over_epsilon=today['rho_over_epsilon'],p_over_epsilon=today['p_over_epsilon']))
    # Stable positive-energy backgrounds do not imply stable arbitrary C2.
    rejected={'C2_over_K_minus_0p6_is_ghost': bool(K-1.2*K<0),
              'C2_over_K_minus_0p5_is_degenerate': bool(K-K==0)}
    assert all(rejected.values())
    return rows,rejected


def write_csv(filename,rows):
    with (ROOT/filename).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)


def make_plots(rows):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    a=np.array([r['a'] for r in rows])
    fig,axs=plt.subplots(2,1,figsize=(7,7),sharex=True)
    axs[0].plot(a,[r['V_over_epsilon'] for r in rows],label='Vacuum coefficient V / εI',lw=2,color='#106c83')
    axs[0].plot(a,[r['rho_over_epsilon'] for r in rows],label='Total background density ρI / εI',lw=2,ls='--',color='#a45b36')
    axs[0].set(ylabel='Normalized energy density',title='One coarse action reproduces the running IHD background')
    axs[0].legend(frameon=False,fontsize=9);axs[0].grid(alpha=.15)
    axs[1].plot(a,[r['K_over_epsilon'] for r in rows],color='#5f598c',lw=2)
    axs[1].set(xlabel='Scale factor a (z = 3 → 0)',ylabel='Clock coefficient K / εI')
    axs[1].grid(alpha=.15)
    fig.text(.13,.015,'Background reconstruction • No new cosmological calibration',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(ROOT/'01_coarse_background_action.png',dpi=170);plt.close(fig)
    ratio=np.linspace(0,50,501)
    fig,ax=plt.subplots(figsize=(7,5))
    ax.plot(ratio,1/(1+2*ratio),color='#106c83',lw=2)
    ax.scatter([0,.5,4.5,49.5],[1,.5,.1,.01],color='#a45b36',zorder=3)
    ax.set(xlabel='Independent response coefficient C₂ / K',ylabel='Rest-frame sound speed squared cₛ² / c²',
           yscale='log',title='Identical background; different compression responses')
    ax.grid(alpha=.15,which='both')
    fig.text(.13,.025,'Declared effective-action family • These points are not fitted IHD parameters',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'02_background_response_freedom.png',dpi=170);plt.close(fig)


def run():
    symbolic=symbolic_checks()
    grid=np.linspace(-np.log(4),0,201)
    rows=[background(N) for N in grid]
    clock=solve_ivp(lambda N,y: [1/background(N)['H']],(grid[0],grid[-1]),[0.],
                    t_eval=grid,rtol=2e-11,atol=2e-12,method='DOP853')
    assert clock.success and np.all(np.diff(clock.y[0])>0)
    for row,t in zip(rows,clock.y[0]):
        row['clock_H0_tau_since_z3']=float(t)
    bgcheck=background_checks(rows)
    variation=metric_variation_check()
    linear=linear_stress_check()
    family,rejected=response_family(rows[-1])
    write_csv('background_action.csv',rows);write_csv('response_family.csv',family)
    make_plots(rows)
    result=dict(study='IHD-WEB-027',
        interpretation='A local single-clock coarse effective action reconstructed from the retained IHD background; response coefficient C2 remains independent.',
        conventions=dict(signature='-+++',X='-g^mu_nu d_mu(tau) d_nu(tau); no factor 1/2',
                         clock_background='tau=t',densities='in units of epsilon_I',H='in units of H0'),
        inherited_background=dict(namespace=BG.calibration_namespace,omega_m=BG.omega_m,
                                 omega_r=BG.omega_r,alpha=BG.alpha,Llog=BG.Llog),
        symbolic_checks=symbolic,background_checks=bgcheck,
        independent_metric_variation=variation,independent_linear_stress=linear,
        today=rows[-1],response_family=family,unstable_controls=rejected,
        conclusion='The action gives the required background density, negative pressure and a conserved coarse clock equation. The principal scalar response and linear metric stress are derived. Background data do not fix C2, a full covariance-to-EFT match, or a cluster/lensing amplitude.')
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    return result


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
