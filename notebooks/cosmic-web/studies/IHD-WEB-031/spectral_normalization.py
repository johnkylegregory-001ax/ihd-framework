"""WEB-031: exact spectral normalization and stationary covariance.

Checks WEB-018's action covariance, WEB-026's matrix state and WEB-028's
conserved energy noise against finite Lehmann sums and canonical invariance.
Run: python analysis/web/studies/IHD-WEB-031/spectral_normalization.py
All oscillator controls use hbar=omega=1; none is an abundance fit.
"""
from pathlib import Path
import csv
import json
import platform
import numpy as np
import scipy
from scipy.linalg import expm
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
SEED = 31


def symplectic_form(m):
    zero = np.zeros((m, m))
    return np.block([[zero, np.eye(m)], [-np.eye(m), zero]])


def symbolic_checks():
    r = sp.symbols('r', positive=True)
    n = r/(1-r)
    nu = n+sp.Rational(1, 2)
    c0 = n*(n+1)
    regular = ((n+1)**2+n**2)/2
    checks = {
        'static_weight': sp.simplify(c0-nu**2+sp.Rational(1, 4)) == 0,
        'pair_weight': sp.simplify(regular-nu**2-sp.Rational(1, 4)) == 0,
        'full_variance': sp.simplify(c0+regular-2*nu**2) == 0,
        'regular_FDT': sp.simplify(regular-nu*(1+r**2)/(1-r**2)) == 0,
        'missed_fraction': sp.simplify(c0/(2*nu**2)-2*r/(1+r)**2) == 0,
    }
    assert all(checks.values()), checks
    return checks


def lehmann_control(beta, dimension=100):
    """Direct Fock matrices, with exact discrete lines rather than broadened peaks."""
    a = np.diag(np.sqrt(np.arange(1, dimension)), 1)
    number = np.diag(np.arange(dimension, dtype=float))
    hamiltonian = number+np.eye(dimension)/2
    x = (a+a.T)/np.sqrt(2)
    x2 = x@x
    energies = np.diag(hamiltonian)
    weights = np.exp(-beta*np.arange(dimension))
    weights /= weights.sum()
    mean = np.dot(weights, np.diag(x2))
    observable = x2-mean*np.eye(dimension)
    transitions = energies[None, :]-energies[:, None]
    amplitudes = np.abs(observable)**2
    ordered = weights[:, None]*amplitudes
    symmetric = (weights[:, None]+weights[None, :])*amplitudes/2
    absorptive = np.pi*(weights[:, None]-weights[None, :])*amplitudes
    nonzero = np.abs(transitions)>1e-12
    positive = transitions>1e-12
    c0 = float(symmetric[~nonzero].sum())
    total = float(np.dot(weights, np.diag(observable@observable)))
    regular = float(symmetric[nonzero].sum())
    fd_reconstruction = float(np.sum(np.cosh(beta*transitions[nonzero]/2)/np.sinh(beta*transitions[nonzero]/2)*absorptive[nonzero]/(2*np.pi)))
    chi_r = float(np.sum((weights[:, None]-weights[None, :])[nonzero]*amplitudes[nonzero]/transitions[nonzero]))
    chi_t = chi_r+beta*c0
    double_commutator = observable@(hamiltonian@observable-observable@hamiltonian)-(hamiltonian@observable-observable@hamiltonian)@observable
    double_value = float(np.dot(weights, np.diag(double_commutator)))
    fsum = float(2/np.pi*np.sum(transitions[positive]*absorptive[positive]))
    step = 2e-5
    def equilibrium_mean(force):
        vals, vecs = np.linalg.eigh(hamiltonian-force*x2)
        probs = np.exp(-beta*(vals-vals.min()));probs /= probs.sum()
        return np.dot(probs, np.diag(vecs.T@x2@vecs))
    derivative = float((equilibrium_mean(step)-equilibrium_mean(-step))/(2*step))
    nu = .5/np.tanh(beta/2)
    errors = {
        'zeroth_moment_vs_direct_variance': abs(c0+regular-total),
        'static_weight': abs(c0-(nu*nu-.25)),
        'regular_weight': abs(regular-(nu*nu+.25)),
        'FDT_on_nonzero_lines': abs(fd_reconstruction-regular),
        'retarded_static': abs(chi_r-nu),
        'isothermal_finite_difference': abs(derivative-chi_t),
        'double_commutator_sum_rule': abs(double_value-fsum),
        'analytic_sum_rule': abs(fsum-4*nu),
    }
    assert max(v for k,v in errors.items() if k!='isothermal_finite_difference')<2e-10, errors
    assert errors['isothermal_finite_difference']<2e-7, errors
    lines = []
    for freq in [-2., 0., 2.]:
        at = np.abs(transitions-freq)<1e-12
        lines.append({'omega_over_mode_frequency':freq,'symmetrized_integrated_weight':float(symmetric[at].sum()),'ordered_integrated_weight':float(ordered[at].sum()),'chi_imag_delta_coefficient':float(absorptive[at].sum())})
    return {'beta_hbar_omega':beta,'dimension':dimension,'nu':float(nu),'total_variance':total,'stationary_weight':c0,'regular_weight':regular,'missed_fraction_if_static_omitted':c0/total,'chi_R_zero':chi_r,'chi_isothermal':chi_t,'errors':errors,'lines':lines}


def matrix_checks(trials=40):
    rng = np.random.default_rng(SEED)
    omega = np.array([.8,1.4,2.1])
    mu = np.array([.7,1.1,.85])
    j = symplectic_form(3)
    g = np.diag(np.r_[omega**2, np.ones(3)])
    c = np.concatenate([np.diag(np.sqrt(omega)),1j*np.diag(1/np.sqrt(omega))],axis=1)/np.sqrt(2)
    initial = np.diag(np.r_[mu/omega,mu*omega])
    errors = {k:0. for k in ['N_block_identity','energy_trace','canonical_invariance','quantum_Wick_variance','symplectic_defect']}
    min_uncertainty = float('inf')
    max_pair = 0.
    for _ in range(trials):
        generator = rng.normal(size=(6,6));generator=(generator+generator.T)/2
        transport = expm(.15*j@generator)
        sigma = transport@initial@transport.T
        normal = c@sigma@c.conj().T
        pair = c@sigma@c.T
        xx, cross, pp = sigma[:3,:3],sigma[:3,3:],sigma[3:,3:]
        root, inv = np.diag(np.sqrt(omega)),np.diag(1/np.sqrt(omega))
        blocks = (root@xx@root+inv@pp@inv+1j*(inv@cross.T@root-root@cross@inv))/2
        errors['N_block_identity']=max(errors['N_block_identity'],float(np.max(abs(normal-blocks))))
        errors['energy_trace']=max(errors['energy_trace'],abs(float(np.real(np.trace(np.diag(omega)@normal)))-float(np.trace(g@sigma)/2)))
        scales=np.exp(rng.normal(size=3))
        transform=np.diag(np.r_[scales,1/scales])
        changed_c=c@np.linalg.inv(transform)
        invariant=changed_c@(transform@sigma@transform.T)@changed_c.conj().T
        errors['canonical_invariance']=max(errors['canonical_invariance'],float(np.max(abs(invariant-normal))))
        vertex=rng.normal(size=(6,6));vertex=(vertex+vertex.T)/2
        ordered=sigma+.5j*j
        wick=float(np.real(np.trace(vertex@ordered@vertex@ordered.T)/2))
        explicit=float(np.trace(vertex@sigma@vertex@sigma)/2+np.trace(vertex@j@vertex@j)/8)
        errors['quantum_Wick_variance']=max(errors['quantum_Wick_variance'],abs(wick-explicit))
        errors['symplectic_defect']=max(errors['symplectic_defect'],float(np.max(abs(transport@j@transport.T-j))))
        min_uncertainty=min(min_uncertainty,float(np.linalg.eigvalsh(sigma+.5j*j).min()))
        max_pair=max(max_pair,float(np.max(abs(pair))))
    assert max(errors.values())<2e-11,errors
    assert min_uncertainty>0
    return {'trials':trials,'seed':SEED,'maximum_errors':errors,'minimum_uncertainty_eigenvalue':min_uncertainty,'largest_pair_entry':max_pair,'stationary_FDT_assumed':False}


def inherited_reference():
    record=json.loads((HERE/'inputs/WEB028_results.json').read_text())
    ref=record['reference'];omega=np.array(ref['omega']);mu=np.array(ref['mu'])
    sigma=np.diag(np.r_[mu/omega,mu*omega]);g=np.diag(np.r_[omega**2,np.ones(3)])
    j=symplectic_form(3);w=sigma+.5j*j
    c0=float(np.sum(omega**2*(mu**2-.25)))
    times=np.linspace(0,4,21)
    correlations=[np.trace(g@(expm(j@g*t)@w)@g@(expm(j@g*t)@w).T)/2 for t in times]
    error=float(max(abs(v-c0) for v in correlations))
    beta=np.log((mu+.5)/(mu-.5))/omega
    n_density=float(mu.sum()/ref['volume'])
    trace_energy=float(np.dot(omega,mu)/ref['volume'])
    assert error<2e-10,error
    assert abs(c0-record['conserved_energy_noise'])<2e-12
    assert abs(trace_energy-ref['energy']/ref['volume'])<2e-12
    return {'units':'hbar=H0=Vc=a=1; inherited historical reference, no band migration',
        'normal_covariance_trace_per_volume':n_density,'canonical_energy_density':trace_energy,
        'conserved_energy_variance':c0,'energy_channel_retarded_response':0.,
        'covariance_time_domain_max_error':error,
        'beta_effective_per_mode':beta.tolist(),'relative_beta_range':float((beta.max()-beta.min())/beta.mean()),
        'common_temperature_KMS_for_this_Hamiltonian':False,
        'scope':'Same stationary WEB-028 state. Its nonzero static noise was already reported there; this study normalizes and classifies it explicitly. It remains a failed background-source candidate.'}


def ultraviolet_checks():
    """Exact asymptotic audit; no quadrature over a misleading huge interval."""
    w,gamma=sp.symbols('omega gamma',positive=True)
    tail=w*gamma/(w*w+gamma*gamma)
    coefficient=sp.limit(w*tail,w,sp.oo)
    assert sp.simplify(coefficient-gamma)==0
    return {'lorentzian_absorptive_tail':'chi0*gamma/omega',
        'symmetrized_variance_log_coefficient':'hbar*chi0*gamma/pi',
        'finite_frequency_control_is_continuum_UV_completion':False,
        'PSD8':'OPEN; a stationary delta contribution does not repair the high-frequency tail or the spatial integral'}


def plot_results(control):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,1,figsize=(7.2,8.3),layout='constrained')
    lines=control['lines'];freq=np.array([x['omega_over_mode_frequency'] for x in lines]);weights=np.array([x['symmetrized_integrated_weight'] for x in lines])
    colors=['#2171b5','#d95f0e','#2171b5']
    axes[0].vlines(freq,0,weights,colors=colors,linewidth=3)
    axes[0].scatter(freq,weights,c=colors,s=70,zorder=4)
    axes[0].set(xticks=[-2,0,2],ylim=(0,1.15),xlabel=r'Frequency $\Omega/\omega_0$',ylabel='Integrated line weight',title=r'$A=x^2-\langle x^2\rangle$,  $\beta\hbar\omega_0=1$')
    for x,y in zip(freq,weights):axes[0].annotate(f'{y:.6f}',(x,y),xytext=(0,10),textcoords='offset points',ha='center')
    axes[0].text(.03,.90,'Orange: stationary contribution\nBlue: response-reconstructed lines',transform=axes[0].transAxes,va='top',fontsize=10)
    b=np.geomspace(.03,15,350);fraction=.5/np.cosh(b/2)**2
    axes[1].semilogx(b,100*fraction,color='#d95f0e',lw=2.5)
    axes[1].scatter([1],[100*control['missed_fraction_if_static_omitted']],color='#222222',s=45,zorder=4)
    axes[1].annotate(f"{100*control['missed_fraction_if_static_omitted']:.4f}% at 1",(1,100*control['missed_fraction_if_static_omitted']),xytext=(20,8),textcoords='offset points')
    axes[1].set(xlabel=r'$\beta\hbar\omega_0$',ylabel='Variance omitted (%)',ylim=(0,53),title='Missing the zero-frequency line changes the normalization')
    fig.suptitle('WEB-031 · Exact oscillator control',fontsize=16)
    fig.savefig(HERE/'01_static_spectral_weight.png',dpi=170)
    plt.close(fig)


def main():
    controls=[lehmann_control(b) for b in [.5,1.,2.,4.]]
    smaller=[lehmann_control(b,dimension=80) for b in [.5,1.,2.,4.]]
    truncation_error=max(abs(a[key]-b[key]) for a,b in zip(controls,smaller)
        for key in ['total_variance','stationary_weight','regular_weight','chi_R_zero'])
    assert truncation_error<2e-10,truncation_error
    result={'study':'IHD-WEB-031','scope':'Exact conditional spectral normalization; physical IHD amplitude not selected',
        'symbolic_checks':symbolic_checks(),'lehmann_controls':controls,
        'fock_truncation_convergence':{'dimensions':[80,100],'maximum_absolute_change':truncation_error},
        'matrix_covariance_checks':matrix_checks(),'inherited_WEB028_reference':inherited_reference(),
        'ultraviolet_audit':ultraviolet_checks(),'cosmological_parameters_fitted':False}
    (HERE/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    with (HERE/'spectral_line_weights.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['beta_hbar_omega',*controls[0]['lines'][0].keys()]);writer.writeheader()
        for row in controls:
            for line in row['lines']:writer.writerow({'beta_hbar_omega':row['beta_hbar_omega'],**line})
    (HERE/'environment.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'sympy':sp.__version__,'matplotlib':matplotlib.__version__},indent=2)+'\n')
    plot_results(controls[1])
    print(json.dumps({'symbolic_checks_passed':sum(result['symbolic_checks'].values()),'Lehmann_controls':len(controls),'matrix_trials':result['matrix_covariance_checks']['trials'],'beta1_control':{k:controls[1][k] for k in ['total_variance','stationary_weight','regular_weight','missed_fraction_if_static_omitted']},'inherited':result['inherited_WEB028_reference']},indent=2))
    return result


if __name__=='__main__':
    main()
