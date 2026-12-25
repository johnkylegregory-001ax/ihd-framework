"""WEB026: a maximum-entropy initial state and its dynamical Gaussian continuation.

The entropy principle is an added inference postulate, not a derived IHD bath.
Finite canonical modes, unsubtracted energy, hbar=c=H0=Vc=1 in diagnostics.
No physical spatial density of native internal labels or cosmic abundance is fitted.
"""
from pathlib import Path
import sys,json,csv
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad_vec
from scipy.optimize import brentq
from scipy.special import xlogy
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'ancestor'))
import covariance_transport as prior
BG=prior.BG

def action_weights(beta,energies):
    if beta<=0:raise ValueError('Positive beta required for unbounded oscillators.')
    return .5/np.tanh(beta*np.asarray(energies)/2)

def energy_from_beta(beta,energies):
    return float(np.dot(energies,action_weights(beta,energies)))

def beta_from_energy(energies,energy):
    energies=np.asarray(energies);minimum=energies.sum()/2
    if energy<minimum:raise ValueError('Energy below the retained quantum minimum.')
    if energy==minimum:return np.inf
    lo=1e-10/max(energies);hi=1/min(energies)
    while energy_from_beta(hi,energies)>energy:hi*=2
    return brentq(lambda b:energy_from_beta(b,energies)-energy,lo,hi,xtol=2e-14)

def gibbs_covariance(F,beta):
    vals,O=np.linalg.eigh(F)
    if np.min(vals)<=0:raise ValueError('Positive stiffness is required.')
    omega=np.sqrt(vals);nu=action_weights(beta,omega)
    X=(O*(nu/omega))@O.T;Z=(O*(nu*omega))@O.T
    return np.block([[X,np.zeros_like(X)],[np.zeros_like(X),Z]]),omega,nu

def Jmat(n):return np.block([[np.zeros((n,n)),np.eye(n)],[-np.eye(n),np.zeros((n,n))]])

def symplectic_weights(Sigma):
    eig=np.linalg.eigvals(1j*Jmat(len(Sigma)//2)@Sigma)
    assert max(abs(eig.imag))<1e-8
    return np.sort(eig.real[eig.real>0])

def entropy(weights):
    n=np.maximum(np.asarray(weights)-.5,0.)
    return float(np.sum(xlogy(n+1,n+1)-xlogy(n,n)))

def symbolic_checks():
    nu,w,r,theta,hbar=sp.symbols('nu w r theta hbar',positive=True,real=True)
    X=hbar*nu/w*(sp.cosh(2*r)-sp.cos(theta)*sp.sinh(2*r))
    Z=hbar*nu*w*(sp.cosh(2*r)+sp.cos(theta)*sp.sinh(2*r))
    Y=-hbar*nu*sp.sin(theta)*sp.sinh(2*r)
    checks={'squeezed_uncertainty':sp.trigsimp(X*Z-Y**2-hbar**2*nu**2),
            'squeezed_action':(w*X+Z/w)/(2*hbar)-nu*sp.cosh(2*r)}
    U,B,eps,H,W,W1,W2,eh,df=sp.symbols('U B eps H W W1 W2 eh df',real=True)
    pressure=(2*U+(-2*W+2*H*W1-eh*H*H*W2)*B)/3
    expected=eps*(1+2*df*(1-2*W/(H*W1))-eh*df*H*W2/W1)/3
    checks['unsqueezed_source_gate']=(pressure-expected).subs(U,eps/2-W*B).subs(B,eps*df/(H*W1))
    q,p,ur,br,cr=sp.symbols('q p ur br cr',real=True)
    prescribed=(3*p-2*ur+(2*W-2*H*W1+eh*H*H*W2)*br)/(2*W1)
    checks['required_phase_covariance']=(2*ur+(-2*W+2*H*W1-eh*H*H*W2)*br+2*W1*prescribed)/3-p
    beta,E=sp.symbols('beta E',positive=True)
    checks['thermal_weight_derivative']=sp.diff(sp.coth(beta*E/2)/2,E)+beta/(4*sp.sinh(beta*E/2)**2)
    out={k:bool(sp.simplify(v)==0) for k,v in checks.items()}
    assert all(out.values()),out
    return out

def fock_and_entropy_check(beta,energies):
    rows=[];n=np.arange(160)
    for E in energies:
        ratio=np.exp(-beta*E);p=(1-ratio)*ratio**n
        weight=float(np.dot(p,n+.5));analytic=float(action_weights(beta,[E])[0])
        rows.append(dict(energy=float(E),probability_sum=float(p.sum()),
            fock_action=weight,analytic_action=analytic,error=abs(weight-analytic)))
    E=energies[0];ratio=np.exp(-beta*E);p=(1-ratio)*ratio**n
    p=p/p.sum();q=p.copy();delta=.1*min(p[0],p[1]/2,p[2])
    q[:3]+=delta*np.array([1.,-2.,1.])
    eerr=abs(np.dot(q-p,E*(n+.5)))
    S0=-np.sum(xlogy(p,p));S1=-np.sum(xlogy(q,q));D=np.sum(xlogy(q,q/p))
    assert max(r['error'] for r in rows)<1e-12
    assert eerr<1e-13 and D>0 and abs(S0-S1-D)<1e-12
    return dict(rows=rows,same_energy_non_Gaussian_control=dict(energy_error=eerr,
       entropy_loss=S0-S1,relative_entropy=D,identity_error=abs(S0-S1-D)))

def evolve_state(q,beta,with_probe=False):
    n=len(q);J=Jmat(n);start=prior.NI
    def geom(N):
        d=prior.dispersion(N,q)
        F=prior.matrix_coefficients(N,q)['Fmatrix'] if with_probe else np.diag(d['F'])
        return d,F
    d0,F0=geom(start);Sigma0,omega0,nu0=gibbs_covariance(F0,beta)
    mode_mu=action_weights(beta,d0['omega']) if not with_probe else None
    def rhs(N,y):
        d,F=geom(N)
        A=np.block([[np.zeros((n,n)),np.eye(n)],[-F,np.zeros((n,n))]])/d['H']
        return (A@y.reshape(2*n,2*n)).ravel()
    sol=solve_ivp(rhs,(start,0),np.eye(2*n).ravel(),method='DOP853',rtol=2e-11,atol=2e-12,
                  max_step=.02,dense_output=True)
    assert sol.success
    def cov_rhs(N,y):
        d,F=geom(N);S=y.reshape(2*n,2*n)
        A=np.block([[np.zeros((n,n)),np.eye(n)],[-F,np.zeros((n,n))]])/d['H']
        return (A@S+S@A.T).ravel()
    direct=solve_ivp(cov_rhs,(start,0),Sigma0.ravel(),method='DOP853',rtol=2e-11,atol=2e-12,
                     max_step=.02,dense_output=True)
    assert direct.success
    rows=[];errors={'independent_covariance':0.,'symplectic':0.,'entropy_conservation':0.,
                   'squeezed_reconstruction':0.,'reduced_covariance_blocks':0.}
    minimum=np.inf;minimum_reduced=np.inf;cross_effect=0.
    keep=np.array([1,n+1]);omit=np.array([0,2,n,n+2]);initial_entropy=entropy(nu0)
    for N in np.linspace(start,0,161):
        d,F=geom(N);S=sol.sol(N).reshape(2*n,2*n);Sigma=S@Sigma0@S.T
        nn,mm=prior.to_complex(Sigma,d['omega']);nu=np.diag(nn).real;mp=np.diag(mm)
        actual_entropy=entropy(symplectic_weights(Sigma))
        errors['independent_covariance']=max(errors['independent_covariance'],float(np.max(abs(Sigma-direct.sol(N).reshape(2*n,2*n)))))
        errors['symplectic']=max(errors['symplectic'],float(np.max(abs(S@J@S.T-J))))
        errors['entropy_conservation']=max(errors['entropy_conservation'],abs(actual_entropy-initial_entropy))
        minimum=min(minimum,float(np.linalg.eigvalsh(Sigma+.5j*J)[0]))
        X=Sigma[:n,:n];C=Sigma[:n,n:];Z=Sigma[n:,n:];V=d['a']**3
        energy=float(np.trace(Z+F@X)/2)
        rho=float(np.trace(Z+(np.diag(d['F']-d['H']*d['FH']))@X)/(2*V)) if not with_probe else np.nan
        FHprime=(2*d['W1']+d['W2']*d['Hp'])/d['u']
        pressure=float((-np.dot(d['aFa'],np.diag(X))+d['H']*np.dot(FHprime,np.diag(X))+2*np.dot(d['FH'],np.diag(C)))/(6*V)) if not with_probe else np.nan
        # Keep the middle canonical mode; include initial cross covariance explicitly.
        SR=S[np.ix_(keep,keep)];SU=S[np.ix_(keep,omit)]
        RR=Sigma0[np.ix_(keep,keep)];UU=Sigma0[np.ix_(omit,omit)];RU=Sigma0[np.ix_(keep,omit)]
        reduced=SR@RR@SR.T+SU@UU@SU.T+SR@RU@SU.T+SU@RU.T@SR.T
        errors['reduced_covariance_blocks']=max(errors['reduced_covariance_blocks'],float(np.max(abs(reduced-Sigma[np.ix_(keep,keep)]))))
        cross_effect=max(cross_effect,float(np.max(abs(SR@RU@SU.T+SU@RU.T@SR.T))))
        minimum_reduced=min(minimum_reduced,float(np.linalg.eigvalsh(reduced+.5j*Jmat(1))[0]))
        row=dict(N=N,a=d['a'],z=d['z'],full_entropy_over_kB=actual_entropy,
          central_reduced_entropy_over_kB=entropy(symplectic_weights(reduced)),canonical_energy=energy)
        if not with_probe:
            r=.5*np.arcsinh(abs(mp)/mode_mu)
            theta=np.where(abs(mp)>1e-14,np.angle(-mp),0.)
            Xrec=mode_mu/d['omega']*(np.cosh(2*r)-np.cos(theta)*np.sinh(2*r))
            Zrec=mode_mu*d['omega']*(np.cosh(2*r)+np.cos(theta)*np.sinh(2*r))
            Yrec=-mode_mu*np.sin(theta)*np.sinh(2*r)
            err=max(np.max(abs(Xrec-np.diag(X))),np.max(abs(Zrec-np.diag(Z))),np.max(abs(Yrec-np.diag(C))))
            errors['squeezed_reconstruction']=max(errors['squeezed_reconstruction'],float(err))
            gate=(abs(np.log(q)-d['s'])<=d['b']).astype(float)
            row.update(rho_over_canonical_density=rho/(energy/V),pressure_over_canonical_density=pressure/(energy/V),
                central_action=nu[1],central_pair_abs=abs(mp[1]),central_symplectic_weight=mode_mu[1],
                central_squeeze_r=r[1],central_phase_theta=theta[1],accessible_energy_share=float(np.dot(gate*d['omega'],nu)/energy))
        rows.append(row)
    assert max(errors.values())<5e-8,errors
    assert minimum>0 and minimum_reduced>0
    write_csv('state_probe_history.csv' if with_probe else 'state_native_history.csv',rows)
    return dict(initial_beta=beta,initial_eigenfrequencies=omega0.tolist(),initial_symplectic_weights=nu0.tolist(),
         initial_energy=float(np.trace(F0@Sigma0[:n,:n]+Sigma0[n:,n:])/2),
         errors=errors,min_full_uncertainty_eigenvalue=minimum,min_reduced_uncertainty_eigenvalue=minimum_reduced,
         max_initial_correlation_contribution=cross_effect,initial=rows[0],final=rows[-1]),rows

def gaussian_channel_check(q):
    # A separate product-preparation control is needed for a channel on arbitrary
    # retained inputs. The correlated Gibbs preparation above is not such a map.
    d=prior.matrix_coefficients(-.65,q);F=d['Fmatrix'];n=len(q)
    from scipy.linalg import expm
    J=Jmat(n);A=np.block([[np.zeros((n,n)),np.eye(n)],[-F,np.zeros((n,n))]])
    S=expm(.4*A);keep=[1,n+1];omit=[0,2,n,n+2]
    X=S[np.ix_(keep,keep)];Y=S[np.ix_(keep,omit)]
    wu=d['omega'][[0,2]];nu=action_weights(.15,wu)
    SigmaU=np.diag(np.r_[nu/wu,nu*wu]);noise=Y@SigmaU@Y.T
    cp=noise+.5j*(Jmat(1)-X@Jmat(1)@X.T)
    independent=Y@(SigmaU+.5j*Jmat(2))@Y.T
    err=float(np.max(abs(cp-independent)));minimum=float(np.linalg.eigvalsh(cp)[0])
    assert err<1e-12 and minimum>=-1e-12
    return dict(cp_identity_error=err,min_cp_eigenvalue=minimum,
      status='Product-preparation channel identity; not asserted for arbitrary inputs correlated with their environment.')

def retarded_state_response(q,beta):
    """Hold initial preparation fixed and compare tangent, Volterra and finite response."""
    n=len(q);dim=2*n;start=prior.NI;zero=np.zeros((n,n));ident=np.eye(n)
    F0=np.diag(prior.dispersion(start,q)['F']);Sigma0,_,_=gibbs_covariance(F0,beta)
    def generators(N):
        d=prior.matrix_coefficients(N,q);F=np.diag(d['F'])
        A=np.block([[zero,ident],[-F,zero]])/d['H']
        dA=np.block([[zero,zero],[-(d['Fmatrix']-F),zero]])/d['H']
        return A,dA
    def rhs(N,y):
        S,dSigma=y.reshape(2,dim,dim);A,dA=generators(N);Sigma=S@Sigma0@S.T
        return np.array([A@S,A@dSigma+dSigma@A.T+dA@Sigma+Sigma@dA.T]).ravel()
    sol=solve_ivp(rhs,(start,0),np.array([np.eye(dim),np.zeros((dim,dim))]).ravel(),
                  method='DOP853',rtol=2e-11,atol=2e-12,max_step=.02,dense_output=True)
    assert sol.success
    Sfinal,tangent=sol.y[:,-1].reshape(2,dim,dim)
    def integrand(N):
        S,_=sol.sol(N).reshape(2,dim,dim);_,dA=generators(N);Sigma=S@Sigma0@S.T
        ret=Sfinal@np.linalg.inv(S)
        return ret@(dA@Sigma+Sigma@dA.T)@ret.T
    integral,qerr=quad_vec(integrand,start,0,epsabs=1e-12,epsrel=2e-10)
    step=1e-3;finite=[]
    for sign in [-1,1]:
        def frhs(N,y):
            A,dA=generators(N);return ((A+sign*step*dA)@y.reshape(dim,dim)).ravel()
        fsol=solve_ivp(frhs,(start,0),np.eye(dim).ravel(),method='DOP853',
                       rtol=2e-12,atol=2e-13,max_step=.02)
        assert fsol.success
        S=fsol.y[:,-1].reshape(dim,dim);finite.append(S@Sigma0@S.T)
    fd=(finite[1]-finite[0])/(2*step)
    integral_error=float(np.max(abs(integral-tangent)));fd_error=float(np.max(abs(fd-tangent)))
    assert integral_error<1e-10 and fd_error<1e-8
    return dict(volterra_vs_tangent_error=integral_error,finite_response_vs_tangent_error=fd_error,
       quadrature_error_estimate=float(qerr),max_response=float(np.max(abs(tangent))),
       status='Initial state held fixed; inherited expansion stiffness probe only, not a completed finite-k metric action.')

def response_and_source(beta,q):
    records=[]
    for z in np.linspace(3,0,121):
        d=prior.background(-np.log1p(z));H=d['H'];eh=d['epsilon_H'];delta=d['Delta']
        FI=BG.F(delta);df=1-FI;FIp=-delta*(2-delta*delta)*eh/BG.Llog
        W=4*BG.alpha*H**2+4*H**4;W1=8*BG.alpha*H+16*H**3;W2=8*BG.alpha+48*H**2
        chi=2*W/(H*W1);zeta=H*W2/W1
        wunsq=(1+2*df*(1-chi)-eh*df*zeta)/(3*FI)
        wtarget=-1-FIp/(3*FI)
        lower=3+df*(eh-chi)
        records.append(dict(z=z,a=d['a'],F_I=FI,w_unsqueezed_if_density_matched=wunsq,
                            w_I_target=wtarget,required_power_lower_over_H_epsilon=lower))
    # Exact smooth thermal derivative which fixes WEB017's slow-channel residue.
    omega=float(prior.dispersion(prior.NI,q)['omega'][1]);nu=action_weights(beta,[omega])[0]
    slope=-beta/(4*np.sinh(beta*omega/2)**2);static=slope/(2*omega**2)
    dw=omega*1e-4
    finite=(action_weights(beta,[omega+dw])[0]-action_weights(beta,[omega-dw])[0])/(2*dw)/(2*omega**2)
    err=abs(static-finite);assert err<1e-9
    gamma=29/(50*np.log(24));survival=np.exp(-gamma*np.log(4))
    vacuum=np.eye(2)/2
    bad=float(np.linalg.eigvalsh(survival*vacuum+.5j*Jmat(1))[0])
    assert bad<0
    write_csv('passive_source_gate.csv',records)
    return dict(today=records[-1],thermal_slow_channel=dict(omega=omega,beta=beta,action=nu,
       slope=slope,static_kernel=static,finite_difference_error=err,zero_temperature_limit=0.),
       decoherence_scaling_counterexample=dict(archived_survival=survival,
           scaled_vacuum_uncertainty_min_eigenvalue=bad,
           conclusion='Multiplying all covariance by the survival fraction is not a valid universal quantum decoherence map.')),records

def write_csv(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def plots(rows,gates):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(7,5));a=[r['a'] for r in rows]
    ax.plot(a,[r['central_action'] for r in rows],label='Instantaneous action weight ν',color='#087e8b',lw=2)
    ax.plot(a,[r['central_pair_abs'] for r in rows],label='Pair covariance |M|',color='#b1548c',lw=2)
    ax.plot(a,[r['central_symplectic_weight'] for r in rows],label='Invariant state weight μ',color='#404040',ls='--')
    ax.set(xlabel='Scale factor a (z = 3 → 0)',ylabel='Dimensionless covariance weight',
           title='Expansion turns the initial state into a squeezed state')
    ax.legend(frameon=False,fontsize=10);ax.grid(alpha=.15)
    fig.text(.13,.025,'Finite native-mode diagnostic • Initial energy = twice the retained vacuum minimum',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'01_dynamical_state.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,5));a=[r['a'] for r in gates]
    ax.plot(a,[r['w_unsqueezed_if_density_matched'] for r in gates],label='Unsqueezed state: conditional density match',color='#bd7130',lw=2)
    ax.plot(a,[r['w_I_target'] for r in gates],label='Retained IHD background target',color='#087e8b',lw=2)
    ax.axhline(0,color='#999999',lw=.7);ax.set(xlabel='Scale factor a',ylabel='Pressure / gravitational energy density',
           title='An instantaneous thermal state fails the source-pressure test')
    ax.legend(frameon=False,fontsize=9,loc='center');ax.grid(alpha=.15)
    fig.text(.13,.025,'Inherited MEM stress • Conditional test independent of temperature and normalization',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'02_passive_state_source_test.png',dpi=180);plt.close(fig)

def run():
    symbolic=symbolic_checks()
    q=np.exp(prior.background(prior.NI)['s'])*np.array([.65,1.,1.5])
    energies=prior.dispersion(prior.NI,q)['omega'];vacuum=energies.sum()/2
    target=2*vacuum;beta=beta_from_energy(energies,target)
    normalization_error=abs(energy_from_beta(beta,energies)-target)
    assert normalization_error<1e-10
    rejected=False
    try:beta_from_energy(energies,.99*vacuum)
    except ValueError:rejected=True
    assert rejected
    fock=fock_and_entropy_check(beta,energies)
    native,rows=evolve_state(q,beta)
    F0=prior.matrix_coefficients(prior.NI,q)['Fmatrix']
    probe_energies=np.sqrt(np.linalg.eigvalsh(F0));probe_beta=beta_from_energy(probe_energies,target)
    coupled,_=evolve_state(q,probe_beta,True)
    cp=gaussian_channel_check(q);response=retarded_state_response(q,beta)
    source,gates=response_and_source(beta,q);plots(rows,gates)
    out=dict(study='IHD-WEB-026',symbolic_checks=symbolic,
      state_postulate='Maximum von Neumann entropy at one specified initial energy; subsequently evolve, do not reset to Gibbs.',
      diagnostic_normalization=dict(q=q.tolist(),volume_coordinate=1.,initial_z=3.,
           vacuum_energy=vacuum,chosen_energy=target,energy_over_vacuum=2.,beta=beta,
           energy_constraint_error=normalization_error,below_vacuum_rejected=rejected),
      fock_checks=fock,native_evolution=native,coupled_probe_evolution=coupled,
      reduced_channel_check=cp,retarded_metric_state_response=response,source_test=source,
      conclusion='A normalized admissible dynamical Gaussian candidate is constructed. Its initial spectral weights are fixed by energy once the physical mode content and measure are specified. Entropy maximization is an added state-selection postulate, and the conditional canonical source still fails to supply a stationary IHD floor without the missing exchange/completed stress.')
    (ROOT/'results.json').write_text(json.dumps(out,indent=2)+'\n')
    return out

if __name__=='__main__':
    r=run();print(json.dumps(r,indent=2))
