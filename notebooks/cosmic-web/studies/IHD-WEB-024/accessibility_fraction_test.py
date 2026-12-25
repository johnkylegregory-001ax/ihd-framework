"""WEB024: test whether the native accessibility partition determines abundance.

Uses the recovered NETP and active background unchanged. The constructed positive
spectra are non-identifiability controls, not a physical PSD selection or fit.
All spectral shares are normalized to a common unit NETP solely for comparison.
"""
from pathlib import Path
import sys, json, csv
import numpy as np
import sympy as sp
from scipy.integrate import quad
from scipy.special import erf
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'vendor'))
from ihd_observation_extensions import IHDBackground
from ihd_core_integrals import netp_moments, fixed_history_f1

BG=IHDBackground(.307546469,'active_theory',Llog=73.947406464)
L=BG.Llog
PROFILE_NAMES=['uniform_variance','uniform_energy','gaussian_energy_sigma_1',
               'gaussian_energy_sigma_0p25']

def background(z):
    h,hz=BG.E_and_derivative(z); a=1/(1+z); eh=(1+z)*hz/h
    delta=np.sqrt(BG.alpha/(BG.alpha+h*h)); F=BG.F(delta)
    width=np.arctanh(delta); edge=width/2
    fp=delta*eh/L; Fp=-delta*(2-delta*delta)*eh/L
    estar=2*np.sqrt(BG.alpha+h*h); amin=2*h/estar
    complement=1-F
    return dict(z=float(z),a=a,N=float(np.log(a)),H_over_H0=h,epsilon_H=eh,
      Delta=delta,f_geometric=width/L,f_geometric_prime=fp,band_edge=edge,F_I=F,F_I_prime=Fp,
      E_star_running=estar,A_min_running=amin,A_cut_for_retained_band=amin*np.cosh(width),
      old_bare_A_cut=1/delta,
      Omega_I_calibrated=BG.alpha*F/h**2,Omega_m_calibrated=BG.omega_m/a**3/h**2,
      Omega_r_calibrated=BG.omega_r/a**4/h**2,
      naive_complement_Omega=BG.alpha*complement/h**2,
      w_I=-1-Fp/(3*F),w_complement_if_conserved=-1+Fp/(3*complement),
      complement_dust_Q_over_H_epsilon=-Fp+3*complement)

def energy_shape(u):return np.sqrt(np.cosh(2*np.asarray(u)))

def raw_profile(name,u):
    if name=='uniform_variance':return energy_shape(u)
    if name=='uniform_energy':return np.ones_like(np.asarray(u),dtype=float)
    sigma=1. if name=='gaussian_energy_sigma_1' else .25
    return np.exp(-np.asarray(u)**2/(2*sigma*sigma))

def integrate_even(func,edge):
    # Split the wide support explicitly so narrow central profiles are resolved.
    boundaries=sorted(set([0.,edge]+[x for x in [.25,1.,3.,12.] if 0<x<edge]))
    return 2*sum(quad(func,a,b,epsabs=2e-13,epsrel=2e-13)[0]
                 for a,b in zip(boundaries[:-1],boundaries[1:]))

NORMS={name:integrate_even(lambda u:float(raw_profile(name,u)),L/2) for name in PROFILE_NAMES}
VAR_NORMS={name:integrate_even(lambda u:float(raw_profile(name,u)/energy_shape(u)),L/2)
           for name in PROFILE_NAMES}

def profile_energy_density(name,u):return raw_profile(name,u)/NORMS[name]

def shares(name,row):
    edge=row['band_edge']
    re=integrate_even(lambda u:float(raw_profile(name,u)),edge)/NORMS[name]
    fn=integrate_even(lambda u:float(raw_profile(name,u)/energy_shape(u)),edge)/VAR_NORMS[name]
    # Under E_A(u,N)n(u,N)=epsilon_ref P(u), J_E=0 on fixed u support.
    derivative=row['Delta']*row['epsilon_H']*float(profile_energy_density(name,edge))
    return dict(profile=name,energy_share=re,variance_share=fn,energy_share_prime=derivative)

def symbolic_checks():
    f,ea,eb=sp.symbols('f ea eb',positive=True)
    mean=f*ea+(1-f)*eb
    energy_share=f*ea/mean
    cov=f*ea-f*mean
    checks={'weighted_covariance_bridge':energy_share-f-cov/mean}
    r,h,alpha=sp.symbols('r H alpha',positive=True)
    delta2=alpha/(alpha+h*h)
    amin=h/sp.sqrt(alpha+h*h)
    checks['running_threshold_squared']=amin**2/(1-delta2)-1
    R,wB,wC,Q=sp.symbols('R wB wC Q',real=True)
    # Q denotes transfer into B divided by H times total density.
    rhoBprime=Q-3*(1+wB)*R
    rhotprime=-3*((1+wB)*R+(1+wC)*(1-R))
    checks['two_component_fraction_evolution']=rhoBprime-R*rhotprime-(Q+3*(wC-wB)*R*(1-R))
    F,Fp=sp.symbols('F Fprime',real=True)
    pB=-F-Fp/3; pC=-(1-F)+Fp/3
    checks['constant_floor_complement_stress']=pB+pC+1
    ans={k:bool(sp.simplify(v)==0) for k,v in checks.items()}
    assert all(ans.values()),ans
    return ans

def independent_netp_check():
    """Independent Gaussian quadrature passed through the recovered matrix NETP.
    The bin measure is included once in N, not applied a second time.
    """
    row=background(0); b=row['band_edge']
    boundaries=sorted(set([-L/2,-12.,-3.,-1.,-b,0.,b,1.,3.,12.,L/2]))
    x,w=leggauss(24); nodes=[]; weights=[]
    for lo,hi in zip(boundaries[:-1],boundaries[1:]):
        nodes.extend((lo+hi)/2+(hi-lo)*x/2);weights.extend((hi-lo)*w/2)
    u=np.array(nodes); weights=np.array(weights)
    Avals=row['A_min_running']*np.cosh(2*u)
    A=np.diag(Avals); E=row['E_star_running']*np.sqrt(Avals)
    mask=(Avals<=row['A_cut_for_retained_band']).astype(float)
    assert np.array_equal(mask,(abs(u)<=b).astype(float))
    output=[]
    for name in PROFILE_NAMES:
        pop=weights*profile_energy_density(name,u)/E
        N=np.diag(pop)
        total=netp_moments(A,N,energy_scale=row['E_star_running'],hbar=1.)
        selected=netp_moments(A,np.diag(pop*mask),energy_scale=row['E_star_running'],hbar=1.)
        rE=selected['epsilon']/total['epsilon']; fN=float(pop@mask/pop.sum())
        meanE=float(E@pop/pop.sum()); meanEP=float((E*mask)@pop/pop.sum())
        covariance=meanEP-meanE*fN
        exact=shares(name,row)
        fraction_error=abs(rE-exact['energy_share'])
        variance_error=abs(fN-exact['variance_share'])
        identity_error=abs((rE-fN)-covariance/meanE)
        fgeom=row['f_geometric']
        variance_contrast=fN/(1-fN)*(1-fgeom)/fgeom
        contrast_lower_bound=rE/(1-rE)*(1-fgeom)/fgeom
        assert abs(total['epsilon']-1)<2e-11,(name,total['epsilon'])
        assert fraction_error<2e-11 and variance_error<2e-11
        assert identity_error<2e-13
        assert rE<=fN+1e-13
        assert variance_contrast>=contrast_lower_bound-1e-12
        output.append(dict(profile=name,NETP_total=total['epsilon'],energy_share=rE,variance_share=fN,
          mean_variance_density_contrast=variance_contrast,
          covariance_over_mean_energy=covariance/meanE,fraction_quadrature_error=fraction_error,
          variance_quadrature_error=variance_error,covariance_identity_error=identity_error))
    return output

def fixed_moments_counterexample():
    """Same A, projection, total power, accessibility power share and energy;
    different accessible energy. These controls establish non-uniqueness only.
    """
    row=background(0); b=row['band_edge']
    u=np.array([0.,.8*b,.8,1.5])
    Avals=row['A_min_running']*np.cosh(2*u)
    E=row['E_star_running']*np.sqrt(Avals); P=np.array([1.,1.,0.,0.])
    mix=-(E[0]-E[1])/(E[2]-E[3]); direction=np.array([1.,-1.,mix,-mix])
    controls=[]
    for f in [row['f_geometric'],2/3]:
        base=np.array([f/2,f/2,(1-f)/2,(1-f)/2])
        amplitude=.4*np.min(base/abs(direction))
        mean=E@base
        entries=[]
        for sign in [-1,1]:
            populations=(base+sign*amplitude*direction)/mean
            assert np.min(populations)>0
            total=netp_moments(np.diag(Avals),np.diag(populations),
                               energy_scale=row['E_star_running'],hbar=1.)
            entries.append(dict(sign=sign,populations=populations.tolist(),NETP=total['epsilon'],
              total_power=float(populations.sum()),variance_accessible=float(P@populations/populations.sum()),
              energy_accessible=float((P*E)@populations/total['epsilon'])))
        assert abs(entries[0]['NETP']-entries[1]['NETP'])<2e-14
        assert abs(entries[0]['total_power']-entries[1]['total_power'])<2e-14
        assert abs(entries[0]['variance_accessible']-entries[1]['variance_accessible'])<2e-14
        separation=abs(entries[0]['energy_accessible']-entries[1]['energy_accessible'])
        assert separation>1e-6
        controls.append(dict(fixed_variance_share=f,energy_share_separation=separation,states=entries))
    return dict(u=u.tolist(),mode_energies=E.tolist(),controls=controls)

def moving_gate_check():
    records=[]
    for N in [-1.2,-.7,-.2]:
        row=background(np.exp(-N)-1)
        for name in PROFILE_NAMES:
            h=2e-4
            def fraction(nn):return shares(name,background(np.exp(-nn)-1))['energy_share']
            numeric=(-fraction(N+2*h)+8*fraction(N+h)-8*fraction(N-h)+fraction(N-2*h))/(12*h)
            exact=shares(name,row)['energy_share_prime']
            relative=abs(numeric-exact)/max(abs(exact),1e-25)
            assert relative<2e-8,(name,N,relative)
            records.append(dict(profile=name,N=N,boundary_flux_derivative=exact,
                                independent_finite_derivative=numeric,relative_error=relative))
    return records

def stationarity_check():
    # A sufficient internal-energy conservation law, not a selected state dynamics.
    u=np.array([-L/2,-2.,-.2,0.,.2,2.,L/2])
    rows=[]
    for name in PROFILE_NAMES:
        density=profile_energy_density(name,u)
        for z in [0.,1.,3.]:
            row=background(z)
            E=row['E_star_running']*np.sqrt(row['A_min_running'])*energy_shape(u)
            n=density/E
            err=float(np.max(abs(E*n-density))/max(np.max(density),1e-30))
            assert err<1e-14
            rows.append(dict(profile=name,z=z,max_relative_energy_profile_change=err))
    return rows

def calibration_ancestry():
    rows=[]
    for om in [.2,.307546469,.4]:
        model=IHDBackground(om,'validation_only',Llog=L)
        delta=np.sqrt(model.alpha/(1+model.alpha))
        oi=model.alpha*model.F(delta)
        residual=oi-(1-om-model.omega_r)
        assert abs(residual)<1e-12
        rows.append(dict(input_Omega_m=om,solved_alpha=model.alpha,returned_Omega_I=oi,
          closure_identity_residual=residual))
    return rows

def write_csv(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        out=csv.DictWriter(f,fieldnames=list(rows[0]));out.writeheader();out.writerows(rows)

def plots(rows,profile_rows):
    plt.rcParams.update({'font.size':12,'axes.spines.top':False,'axes.spines.right':False,
                        'axes.titleweight':'bold','savefig.facecolor':'white'})
    z=np.array([r['z'] for r in rows])
    labels={'uniform_variance':'Uniform variance: energy share ≈ 0',
            'uniform_energy':'Uniform energy: share = geometric count',
            'gaussian_energy_sigma_1':'Central energy profile, width 1',
            'gaussian_energy_sigma_0p25':'Central energy profile, width 0.25'}
    colors=['#777777','#a44226','#167b8c','#774b9a']
    fig,ax=plt.subplots(figsize=(7.5,5.8))
    for name,color in zip(PROFILE_NAMES,colors):
        subset=[r for r in profile_rows if r['profile']==name]
        ax.plot(z,[r['energy_share'] for r in subset],color=color,lw=2.6,label=labels[name])
    for fraction in [1/3,2/3]:ax.axhline(fraction,color='#888888',ls=':',lw=1.)
    ax.text(2.95,2/3+.018,'2/3',color='#666666',fontsize=11)
    ax.text(2.95,1/3+.018,'1/3',color='#666666',fontsize=11)
    ax.set(xlim=(3,0),ylim=(-.03,1.03),xlabel='Redshift z  (evolution →)',
      ylabel='Accessible share of the same total NETP energy',title='Same energy floor, different partitions')
    ax.legend(loc='upper left',fontsize=10,frameon=False)
    fig.text(.14,.015,'Positive covariance controls • fixed total energy\nProfiles are not fitted or selected by IHD dynamics',
            fontsize=10,color='#555555')
    ax.grid(alpha=.13)
    fig.tight_layout(rect=(0,.09,1,1))
    fig.savefig(ROOT/'01_energy_partition_nonuniqueness.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.5,5.8))
    for key,label,color in [('Omega_I_calibrated','Adopted IHD background','#167b8c'),
                            ('Omega_m_calibrated','Matter term supplied to calibration','#a44226'),
                            ('naive_complement_Omega','Floor complement: α(1 − F) / E²','#774b9a')]:
        ax.plot(z,[r[key] for r in rows],label=label,color=color,lw=2.6)
    ax.set(xlim=(3,0),ylim=(-.025,1.03),xlabel='Redshift z  (evolution →)',ylabel='Fraction of critical energy density',
      title='The floor complement does not recover matter')
    ax.legend(loc='center left',frameon=False,fontsize=10)
    fig.text(.14,.015,'Calibration check, not an independent abundance prediction\nComplement has w ≈ −1.11 today if separately conserved',
      fontsize=10,color='#555555')
    ax.grid(alpha=.13)
    fig.tight_layout(rect=(0,.09,1,1))
    fig.savefig(ROOT/'02_complement_and_cosmic_fractions.png',dpi=180);plt.close(fig)

def run():
    preflight=[]
    for z,published in [(0,.35290),(1,.11171),(3,.01729)]:
        h=background(z)['H_over_H0']; xi=BG.alpha/(2*h*h); error=abs(xi-published)
        assert error<5.1e-6,(z,error)
        preflight.append(dict(z=z,computed_xi=xi,published_rounded_xi=published,error=error))
    symbolic=symbolic_checks(); netp=independent_netp_check(); counter=fixed_moments_counterexample()
    moving=moving_gate_check(); stationarity=stationarity_check(); ancestry=calibration_ancestry()
    rows=[background(z) for z in np.linspace(3,0,181)]
    profile_rows=[dict(z=row['z'],f_geometric=row['f_geometric'],**shares(name,row))
                  for name in PROFILE_NAMES for row in rows]
    for row in rows:
        assert abs(row['A_cut_for_retained_band']-1)<2e-14
        assert abs(row['Omega_I_calibrated']+row['Omega_m_calibrated']+row['Omega_r_calibrated']-1)<2e-13
    gamma=29/(50*np.log(24))
    partition=fixed_history_f1(np.array([r['N'] for r in rows]),
             np.array([r['f_geometric'] for r in rows]),np.full(len(rows),gamma))
    partition_error=float(np.max(abs(partition['F_C']+partition['f1']+partition['g']-1)))
    assert partition_error<1e-14
    today=rows[-1]
    naive_tests=dict(today_Omega_m_input=today['Omega_m_calibrated'],
      today_floor_complement=today['naive_complement_Omega'],
      matter_over_complement=today['Omega_m_calibrated']/today['naive_complement_Omega'],
      conditional_dark_matter_reference=.120/.674**2,
      dm_reference_over_complement=(.120/.674**2)/today['naive_complement_Omega'],
      exact_two_thirds_constant_fraction_required_Q_over_Hrho=-2/3)
    contrast_bounds=[dict(target_energy_share=R,
       minimum_mean_variance_density_contrast=R/(1-R)*(1-today['f_geometric'])/today['f_geometric'])
       for R in [1/3,2/3]]
    decoherence=dict(gamma_benchmark=gamma,initial_z=3.,final_z=0.,
      coherent_survival=float(partition['C_gamma'][-1]),
      geometric_coherent_share=float(partition['F_C'][-1]),
      geometric_decohered_share=float(partition['f1'][-1]),
      inaccessible_share=float(partition['g'][-1]),partition_error=partition_error,
      status='Conditional clock/partition check only; gamma and energy conversion are not derived.')
    results=dict(study='IHD-WEB-024',date='2026-12-11',background_preflight=preflight,
      symbolic_checks=symbolic,today=today,NETP_profiles=netp,
      fixed_moments_counterexample=counter,moving_gate_checks=moving,
      internal_stationarity_checks=stationarity,calibration_ancestry_controls=ancestry,
      naive_complement_tests=naive_tests,decoherence_partition=decoherence,
      necessary_variance_contrast_bounds=contrast_bounds,
      verdict='The recovered count, NETP total and stationarity do not select a 2/3:1/3 energy or gravitational split.')
    write_csv('background_fraction_checks.csv',rows)
    write_csv('spectral_partition_controls.csv',profile_rows)
    write_csv('moving_gate_checks.csv',moving)
    plots(rows,profile_rows)
    (ROOT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps({'today':today,'NETP_profiles':netp,'fixed_moment_controls':counter,
        'naive_complement_tests':naive_tests,'decoherence_partition':decoherence,
        'max_moving_gate_relative_error':max(r['relative_error'] for r in moving)},indent=2))
    return results

if __name__=='__main__':run()
