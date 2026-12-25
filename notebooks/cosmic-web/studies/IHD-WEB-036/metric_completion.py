"""WEB-036: conditional metric completion, full Gaussian source and contacts.

One declared branch uses a fixed proper-volume multiplicity and the local
zero-temperature density P=-U(tau,X). This is a matching assumption, not a
derivation of the IHD measure. Retarded controls retain the finite bath and
reference terms. hbar=c=1 in computations; no cosmological fit.
"""
from pathlib import Path
import csv
import importlib.util
import json
import platform

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import scipy
import sympy as sp

HERE=Path(__file__).resolve().parent


def load_module(name,path):
    spec=importlib.util.spec_from_file_location(name,path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


bath=load_module('web033',HERE.parent/'IHD-WEB-033/coarse_bath_dictionary.py')
band=load_module('web034',HERE.parent/'IHD-WEB-034/gapped_bath_metric.py')


def first(f,x,h=2e-4):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)


def second(f,x,h=2e-3):
    return (-f(x+2*h)+16*f(x+h)-30*f(x)+16*f(x-h)-f(x-2*h))/(12*h*h)


def parameter_matrices(O,w,g,alpha,beta):
    """Parameters p(X)=p0 exp(alpha*dX + beta*dX^2/2).

    alpha and beta contain entries for Omega, bath frequencies, couplings.
    Counterterm derivatives are included in the same stiffness matrix.
    """
    w=np.asarray(w);g=np.asarray(g);m=len(w)
    aO,aw,ag=alpha[0],alpha[1:1+m],alpha[1+m:]
    bO,bw,bg=beta[0],beta[1:1+m],beta[1+m:]
    K=bath.stiffness(O,w,g)
    K1=np.zeros_like(K);K2=np.zeros_like(K)
    counter=g*g/(w*w)
    K1[0,0]=2*aO*O*O+np.sum(2*(ag-aw)*counter)
    K2[0,0]=(4*aO*aO+2*bO)*O*O+np.sum((4*(ag-aw)**2+2*(bg-bw))*counter)
    K1[0,1:]=K1[1:,0]=-g*ag
    K2[0,1:]=K2[1:,0]=-g*(ag*ag+bg)
    for j in range(m):
        K1[j+1,j+1]=2*aw[j]*w[j]**2
        K2[j+1,j+1]=(4*aw[j]**2+2*bw[j])*w[j]**2
    B=np.diag(w*w);B1=np.diag(2*aw*w*w);B2=np.diag((4*aw*aw+2*bw)*w*w)
    S=np.array([[O*O]]);S1=np.array([[2*aO*O*O]]);S2=np.array([[(4*aO*aO+2*bO)*O*O]])
    return [(1.,K,K1,K2),(-1.,B,B1,B2),(-1.,S,S1,S2)]


def gaussian_source(K,K1,K2,z=0.):
    eigen,O=np.linalg.eigh(K)
    assert eigen.min()>0
    w=np.sqrt(eigen)
    QQ=(O*(.5/w))@O.T;PP=(O*(.5*w))@O.T
    V=O.T@K1@O
    pair=w[:,None]+w[None,:]
    susceptibility=.25*np.sum(V*V*pair/(w[:,None]*w[None,:]*(pair*pair-z*z)))
    contact=.5*np.trace(K2@QQ)
    gradient=.5*np.trace(K1@QQ)
    return {'energy':.5*w.sum(),'gradient':float(gradient),'contact':float(contact),
            'chi':susceptibility,'hessian':contact-susceptibility,
            'frequencies':w,'QQ':QQ,'PP':PP,'normal_vertex':V}


def shift_source(parts,z=0.):
    entries=[(sign,gaussian_source(K,K1,K2,z)) for sign,K,K1,K2 in parts]
    return {key:sum(sign*value[key] for sign,value in entries)
            for key in ('energy','gradient','contact','chi','hessian')}


def energy_at(X,O,w,g,alpha,beta):
    d=X-1.;values=np.r_[O,w,g]*np.exp(alpha*d+.5*beta*d*d)
    m=len(w);Ox=values[0];wx=values[1:1+m];gx=values[1+m:]
    modes=np.sqrt(np.linalg.eigvalsh(bath.stiffness(Ox,wx,gx)))
    return float(.5*(modes.sum()-wx.sum()-Ox))


def symbolic_checks():
    n,V,X=sp.symbols('n V X',positive=True)
    U=sp.Function('U')(X)
    L=-n*V*U.subs(X,n**-2)
    U0=U.subs(X,1);U1=sp.diff(U,X).subs(X,1);U2=sp.diff(U,X,2).subs(X,1)
    dt,grad,eps=sp.symbols('dt grad eps',real=True)
    u0,u1,u2=sp.symbols('u0 u1 u2',real=True)
    delta=(1+eps*dt)**2-eps**2*grad**2-1
    P=-(u0+u1*delta+u2*delta*delta/2)
    quad=sp.expand(P).coeff(eps,2)
    a,b,E,Ncount=sp.symbols('a b E Ncount',real=True)
    s=1+a*(X-1)+b*(X-1)**2/2
    t=sp.symbols('t',real=True);H=sp.symbols('H',real=True)
    u=sp.Function('u')(t);ux=sp.Function('ux')(t)
    rho=u-2*ux;p=-u
    eom=-sp.diff(u,t)+2*sp.diff(ux,t)+6*H*ux
    roots=sp.sqrt(X)
    tests={
        'lapse_density':(-sp.diff(L,n)/V).subs(n,1)-(U0-2*U1),
        'volume_pressure':(sp.diff(L,V)/n).subs(n,1)+U0,
        'lapse_hessian':(sp.diff(L,n,2)/V).subs(n,1)+2*U1+4*U2,
        'spatial_clock_quadratic':quad-(-(u1+2*u2)*dt**2+u1*grad**2),
        'clock_conservation_identity':eom+sp.diff(rho,t)+3*H*(rho+p),
        'common_scale_density':(E*s-2*X*sp.diff(E*s,X)).subs(X,1)-E*(1-2*a),
        'common_scale_compression':-sp.diff(E*s,X,2).subs(X,1)+b*E,
        'square_root_density':roots-2*X*sp.diff(roots,X),
        'square_root_kinetic_coefficient':-sp.diff(roots,X)-2*X*sp.diff(roots,X,2),
        'conserved_count_pressure':sp.diff(-n*Ncount*E,V),
        'contact_state_cancellation':(a*a+b)*E-a*a*E-b*E,
        'lapse_contact_state_cancellation':2*a*E+4*(a*a+b)*E-4*a*a*E-(2*a+4*b)*E,
    }
    out={key:str(sp.simplify(expr)) for key,expr in tests.items()}
    assert set(out.values())=={'0'},out
    return out


def random_controls():
    rng=np.random.default_rng(36017);rows=[];example=None
    for i in range(24):
        m=1+i%4
        O=rng.uniform(.7,1.6);w=rng.uniform(2.,7.,m);g=rng.uniform(.3,2.5,m)
        alpha=rng.uniform(-.35,.35,1+2*m);beta=rng.uniform(-.25,.25,1+2*m)
        parts=parameter_matrices(O,w,g,alpha,beta)
        source=shift_source(parts)
        f=lambda X:energy_at(X,O,w,g,alpha,beta)
        gradient_fd=first(f,1.);hessian_fd=second(f,1.)
        errors={'ground_gradient':abs(source['gradient']-gradient_fd),
                'ground_hessian':abs(source['hessian']-hessian_fd)}
        # The coordinate Hamiltonian is n H(X=n^-2), with fixed proper model.
        lc=lambda n:-n*f(n**-2)
        rho=source['energy']-2*source['gradient']
        Aval=-source['gradient']-2*source['hessian']
        errors['lapse_density']=abs(-first(lc,1.)-rho)
        errors['lapse_hessian']=abs(second(lc,1.)-2*Aval)
        assert errors['ground_gradient']<2e-9 and errors['ground_hessian']<2e-7,(i,errors)
        assert errors['lapse_density']<2e-9 and errors['lapse_hessian']<2e-7,(i,errors)
        total=gaussian_source(*parts[0][1:])
        D=len(total['frequencies']);zero=np.zeros((D,D));eye=np.eye(D)
        Sigma=np.block([[total['QQ'],zero],[zero,total['PP']]])
        J=np.block([[zero,eye],[-eye,zero]])
        purity=float(np.max(np.abs(Sigma@J@Sigma-J/4)))
        assert purity<2e-11
        rows.append({'case':i,'bath_modes':m,'shift':float(source['energy']),
                     'E_X':float(source['gradient']),'contact':float(source['contact']),
                     'static_susceptibility':float(source['chi']),'E_XX':float(source['hessian']),
                     'rho_per_multiplicity':float(rho),'C2_per_multiplicity':float(-source['hessian']),
                     'A_per_multiplicity':float(Aval),'purity_residual':purity,**errors})
        if i==3:
            ref=np.r_[O,w];q=np.sqrt(ref)[:,None]*total['QQ']*np.sqrt(ref)[None,:]
            p=total['PP']/np.sqrt(ref)[:,None]/np.sqrt(ref)[None,:]
            N=.5*(q+p);M=.5*(q-p)
            example={'QQ':total['QQ'].tolist(),'PP':total['PP'].tolist(),
                     'normal_half_quantum_matrix_N':N.tolist(),'pair_matrix_M':M.tolist(),
                     'vertex_in_normal_basis':total['normal_vertex'].tolist(),
                     'pure_global_gaussian_residual':purity,
                     'note':'Full matrices retained; the reduced state is generally mixed.'}
    return rows,example


def scaling_controls():
    finite=[];wide=[]
    O=1.;w=np.array([2.]);g=np.array([3.])
    base=.5*(np.sqrt(np.linalg.eigvalsh(bath.stiffness(O,w,g))).sum()-w.sum()-O)
    wide0=band.log_integral(1.,3.,1e4,73.028468)[0]
    for s in (.6,.8,1.,1.3,1.7):
        K=bath.stiffness(s*O,s*w,s*s*g)
        value=.5*(np.sqrt(np.linalg.eigvalsh(K)).sum()-(s*w).sum()-s*O)
        error=abs(value-s*base);assert error<2e-12
        finite.append({'scale':s,'shift':float(value),'homogeneity_residual':float(error)})
        value=band.log_integral(s,3*s,1e4*s,73.028468)[0]
        error=abs(value-s*wide0);assert error<2e-10
        wide.append({'scale':s,'shift':value,'homogeneity_residual':error})
    return finite,wide,float(base)


def common_scale_parts(a,b):
    O=1.;w=np.array([2.]);g=np.array([3.])
    # s(X)=1+a*dX+b*dX^2/2; frequencies scale as s, couplings as s^2.
    alpha=np.array([a,a,2*a]);beta=np.array([b-a*a,b-a*a,2*(b-a*a)])
    return parameter_matrices(O,w,g,alpha,beta)


def dynamic_control():
    a=-.1;b=-.02;parts=common_scale_parts(a,b)
    static=shift_source(parts)
    frequencies=np.sqrt(np.linalg.eigvalsh(parts[0][1]))
    threshold=2*frequencies.min()
    E=float(static['energy'])
    assert abs(static['contact']-(a*a+b)*E)<2e-13
    assert abs(static['chi']-a*a*E)<2e-13
    assert abs(static['hessian']-b*E)<2e-13
    rows=[]
    for frac in np.linspace(0,.95,191):
        z=frac*threshold;s=shift_source(parts,z)
        C2=-s['hessian'];Aval=-s['gradient']+2*C2
        rows.append({'omega_over_first_pair_pole':float(frac),'probe_frequency':float(z),
                     'chi_over_static':float(s['chi']/static['chi']),
                     'C2_over_reference_density':float(C2/E),
                     'A_over_reference_density':float(Aval/E)})
    return {'a':a,'b':b,'ground_shift':E,'first_pair_pole':float(threshold),
            'normal_frequencies':frequencies.tolist(),'contact':float(static['contact']),
            'static_susceptibility':float(static['chi']),'E_XX':float(static['hessian']),
            'C2_per_multiplicity':float(-static['hessian']),
            'contact_only_C2_error':float(-static['contact']+static['hessian']),
            'reference_rule':'total minus free bath minus uncoupled retained oscillator',
            'frequency_scope':'Ground-state source response below the first pair pole; no damping parameter',
            'rows':rows}


def candidate_table():
    rows=[];a=-.01
    for b in (0.,-.02,-.05,.01):
        K=-a;C2=-b;Aval=K+2*C2
        rows.append({'a':a,'b':b,'rho_over_U0':1-2*a,'pressure_over_U0':-1.,
                     'K_over_U0':K,'C2_over_U0':C2,'A_over_U0':Aval,
                     'intrinsic_cs_squared':K/Aval,
                     'local_kinetic_gradient_signs':'positive' if Aval>0 and K>0 else 'fails kinetic sign'})
    return rows


def make_figures(dynamic):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    b=np.linspace(-.055,.012,300);a=-.01
    fig,ax=plt.subplots(figsize=(7.8,5),constrained_layout=True)
    ax.plot(b,-b,label='C₂ / U₀ = −b',color='#176b87',lw=2)
    ax.plot(b,-a-2*b,label='A / U₀ = −a − 2b',color='#c45532',lw=2)
    ax.axhline(0,color='#444444',lw=.8)
    ax.axvspan(-a/2,.012,color='#c45532',alpha=.12,label='A ≤ 0: kinetic sign fails')
    ax.set(xlabel='Physical spectral curvature b = s″(1)',ylabel='Coefficient / reference density U₀',
           title='A specified metric coupling selects compression')
    ax.text(.30,.94,'Same reference spectrum and slope a = −0.01\nρ / U₀ = 1.02; p / U₀ = −1 for every curve point',
            va='top',transform=ax.transAxes,fontsize=9.5)
    ax.legend(loc='lower left',fontsize=9)
    fig.savefig(HERE/'01_metric_curvature_and_compression.png',dpi=170);plt.close(fig)
    rows=dynamic['rows'];x=[r['omega_over_first_pair_pole'] for r in rows]
    fig,axes=plt.subplots(2,1,figsize=(7.8,6.4),sharex=True,constrained_layout=True)
    axes[0].plot(x,[r['chi_over_static'] for r in rows],color='#176b87',lw=2)
    axes[0].axhline(1,color='#65765b',ls='--',label='Static susceptibility')
    axes[0].set(ylabel='χ(ω) / χ(0)',title='The metric source retains the low-mode pair response')
    axes[0].legend(fontsize=9)
    axes[1].plot(x,[r['C2_over_reference_density'] for r in rows],color='#c45532',lw=2,label='Retarded source + contact')
    axes[1].axhline(-dynamic['b'],color='#65765b',ls='--',label='Local limit C₂ / U₀ = −b')
    axes[1].set(xlabel='Probe frequency / first pair pole (2ωmin)',ylabel='C₂(ω) / U₀')
    axes[1].legend(fontsize=9)
    axes[1].text(.03,.72,'Finite Gaussian ground-state control\na = −0.1, b = −0.02; no fitted damping',transform=axes[1].transAxes,fontsize=9.5)
    fig.savefig(HERE/'02_metric_source_frequency_response.png',dpi=170);plt.close(fig)


def main():
    symbolic=symbolic_checks()
    controls,example=random_controls()
    finite,wide,E=scaling_controls()
    dynamic=dynamic_control();candidates=candidate_table()
    make_figures(dynamic)
    results={'study':'IHD-WEB-036','date_pacific':'2026-12-17',
             'scope':'Conditional covariant local completion and finite Gaussian metric-source checks',
             'physical_measure':'Fixed proper-volume multiplicity for P=-U branch; not derived or fitted',
             'symbolic_residuals':symbolic,'gaussian_controls':controls,'full_covariance_example':example,
             'finite_common_scaling':finite,'wide_band_common_scaling':wide,
             'common_reference_shift':E,'candidate_couplings':candidates,'dynamic_source':dynamic,
             'max_errors':{key:max(row[key] for row in controls) for key in
                           ('ground_gradient','ground_hessian','lapse_density','lapse_hessian','purity_residual')},
             'open_inputs':['Physical selection of mode measure','Physical functions of clock norm and geometry',
                            'Cosmological state and bound-mode preparation','Independent amplitude and band strength',
                            'Finite-k causal response beyond the declared local truncation','Full continuum PSD-8'],
             'interpretation':'C2 is computed for declared candidates; no unique IHD coupling, clustered density or lensing prediction is selected'}
    (HERE/'results.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')
    for filename,rows in [('gaussian_metric_controls.csv',controls),('coupling_candidates.csv',candidates),('metric_frequency_response.csv',dynamic['rows'])]:
        with (HERE/filename).open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (HERE/'environment.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,
         'scipy':scipy.__version__,'sympy':sp.__version__,'matplotlib':matplotlib.__version__,'execution':'local CPython'},indent=2)+'\n')
    print(json.dumps({'symbolic_checks':len(symbolic),'full_matrix_controls':len(controls),'max_errors':results['max_errors'],
                     'common_reference_shift':E,'candidates':candidates,
                     'dynamic_source':{k:v for k,v in dynamic.items() if k!='rows'},
                     'max_band_scaling_residual':max(r['homogeneity_residual'] for r in wide)},indent=2))
    return results


if __name__=='__main__':
    main()
