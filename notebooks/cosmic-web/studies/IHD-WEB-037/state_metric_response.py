"""WEB-037: state protocol, thermal redshift and causal covariance response.

The thermal branch is a conditional stationary Gibbs experiment. It does not
reset the inherited non-KMS IHD state. hbar=k_B=1; fixed proper multiplicity
is used only for comparison with WEB-036. No physical relaxation rate is fitted.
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
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as sp

HERE=Path(__file__).resolve().parent
spec=importlib.util.spec_from_file_location('web033',HERE.parent/'IHD-WEB-033/coarse_bath_dictionary.py')
bath=importlib.util.module_from_spec(spec);spec.loader.exec_module(bath)


def first(f,x,h=3e-4):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)


def second(f,x,h=2e-3):
    return (-f(x+2*h)+16*f(x+h)-30*f(x)+16*f(x-h)-f(x-2*h))/(12*h*h)


def thermo(w,T):
    w=np.asarray(w,dtype=float)
    if T==0:
        return {'F':float(w.sum()/2),'E':float(w.sum()/2),'S':0.,'C':0.,'variance':0.,'nu':np.full_like(w,.5)}
    x=w/T;den=-np.expm1(-x);n=np.exp(-x)/den
    E=float(np.sum(w*(n+.5)))
    F=float(w.sum()/2+T*np.log(den).sum())
    S=float(np.sum(x*n-np.log(den)))
    C=float(np.sum(x*x*n*(n+1)))
    var=float(np.sum(w*w*n*(n+1)))
    return {'F':F,'E':E,'S':S,'C':C,'variance':var,'nu':n+.5}


def model(O,w,g):
    K=bath.stiffness(O,np.asarray(w),np.asarray(g))
    frequencies=np.sqrt(np.linalg.eigvalsh(K))
    return {'K':K,'total':frequencies,'bath':np.asarray(w),'bare':np.array([O]),
            'bare_basis':np.r_[O,w]}


def sector(m,T,which,scale=1.):
    weights=[(1.,'total')] if which=='total' else [(1.,'total'),(-1.,'bath'),(-1.,'bare')]
    terms=[(sign,thermo(scale*m[key],T)) for sign,key in weights]
    return {key:float(sum(sign*t[key] for sign,t in terms)) for key in ('F','E','S','C','variance')}


def scale(X,a,b):
    d=X-1
    return 1+a*d+.5*b*d*d


def stationary_covariance(K,nu):
    lam,O=np.linalg.eigh(K);w=np.sqrt(lam)
    QQ=(O*(nu/w))@O.T;PP=(O*(nu*w))@O.T;zero=np.zeros_like(K)
    return np.block([[QQ,zero],[zero,PP]])


def energy_variance_covariance(K,T):
    w=np.sqrt(np.linalg.eigvalsh(K));nu=thermo(w,T)['nu']
    Sigma=stationary_covariance(K,nu);m=len(K);zero=np.zeros_like(K);eye=np.eye(m)
    G=np.block([[K,zero],[zero,eye]]);J=np.block([[zero,eye],[-eye,zero]])
    return float(.5*np.trace(G@Sigma@G@Sigma)+.125*np.trace(G@J@G@J))


def symbolic_checks():
    X,N,T,a,b,F,E,S,C=sp.symbols('X N T a b F E S C',positive=True)
    f=sp.Function('f');s=1+a*(X-1)+b*(X-1)**2/2
    U=s*f(T*sp.sqrt(X)/s)
    substitutions={f(T):F,sp.diff(f(T),T):-S,sp.diff(f(T),T,2):-C/T}
    d1=sp.diff(U,X).subs(X,1).doit().subs(substitutions).subs(F,E-T*S)
    d2=sp.diff(U,X,2).subs(X,1).doit().subs(substitutions).subs(F,E-T*S)
    r=N*(1+a*(N**-2-1)+b*(N**-2-1)**2/2)
    tests={
        'thermal_U_X':d1-(a*E-T*S/2),
        'thermal_U_XX':d2-(b*E-T*C*(a-sp.Rational(1,2))**2+T*S/4),
        'thermal_A_entropy_cancellation':-d1-2*d2-(-(a+2*b)*E+2*T*C*(a-sp.Rational(1,2))**2),
        'coordinate_scale_first':sp.diff(r,N).subs(N,1)-(1-2*a),
        'coordinate_scale_second':sp.diff(r,N,2).subs(N,1)-(2*a+4*b),
        'clock_locked_coordinate_scale':N*sp.sqrt(N**-2)-1,
        'proper_isothermal_F_XX':sp.diff(s*f(T/s),X,2).subs(X,1).doit().subs(substitutions).subs(F,E-T*S)-(b*E-a*a*T*C),
        'lapse_protocol_difference':2*(-(a+2*b)*E+2*T*C*(a-sp.Rational(1,2))**2)+2*(a+2*b)*E-T*C*(1-2*a)**2,
    }
    t,Gam,om=sp.symbols('t Gam om',positive=True)
    y=(Gam*Gam*sp.cos(om*t)+Gam*om*sp.sin(om*t))/(Gam*Gam+om*om)
    tests['population_relaxation_particular_solution']=sp.diff(y,t)+Gam*(y-sp.cos(om*t))
    out={k:str(sp.simplify(v)) for k,v in tests.items()}
    assert set(out.values())=={'0'},out
    return out


def thermal_checks():
    rng=np.random.default_rng(37017)
    models=[model(1.,[2.],[3.])]
    for j in range(5):
        m=1+j%3
        models.append(model(rng.uniform(.8,1.4),rng.uniform(2.,5.,m),rng.uniform(.3,2.5,m)))
    rows=[];covariance=[];clock=[]
    for i,m in enumerate(models):
        for T in (.12,.5,2.):
            analytic_var=thermo(m['total'],T)['variance']
            matrix_var=energy_variance_covariance(m['K'],T)
            assert abs(matrix_var-analytic_var)<2e-10
            covariance.append({'model':i,'T':T,'variance_from_full_covariance':matrix_var,
                               'variance_from_populations':analytic_var,'error':abs(matrix_var-analytic_var)})
            for a,b in [(0.,0.),(-.1,-.02),(.5,-.25)]:
                for which in ('total','shift'):
                    v=sector(m,T,which);F,E,S,C=(v[k] for k in ('F','E','S','C'))
                    U=lambda X:sector(m,T*np.sqrt(X),which,scale(X,a,b))['F']
                    ux=a*E-T*S/2
                    uxx=b*E-T*C*(a-.5)**2+T*S/4
                    Riso=-2*(a+2*b)*E
                    Rthermal=Riso+T*C*(1-2*a)**2
                    coord=lambda N:-N*sector(m,T/N,which,scale(N**-2,a,b))['F']
                    fixedT=lambda X:sector(m,T,which,scale(X,a,b))['F']
                    errors={'U_X_error':abs(first(U,1.)-ux),'U_XX_error':abs(second(U,1.)-uxx),
                            'density_error':abs(-first(coord,1.)-(1-2*a)*E),
                            'lapse_hessian_error':abs(second(coord,1.)-Rthermal),
                            'proper_isothermal_hessian_error':abs(second(fixedT,1.)-(b*E-a*a*T*C)),
                            'stationary_covariance_identity_error':abs(T*C-v['variance']/T)}
                    assert max(errors.values())<1e-6,(i,T,a,b,which,errors)
                    rows.append({'model':i,'sector':which,'T':T,'a':a,'b':b,'F':F,'E':E,'S':S,'C':C,
                                 'U_X':ux,'U_XX':uxx,'R_lapse_isolated_static':Riso,
                                 'R_lapse_equilibrium':Rthermal,'population_contribution':Rthermal-Riso,**errors})
            # Exact s=sqrt(X), not its local Taylor polynomial: occupations of
            # coordinate energies stay fixed and the coordinate free energy is constant.
            for N in (.7,1.,1.4):
                value=N*sector(m,T/N,'total',1/N)['F']
                err=abs(value-sector(m,T,'total')['F'])
                assert err<2e-11
                clock.append({'model':i,'T':T,'lapse':N,'coordinate_free_energy_residual':err})
    return rows,covariance,clock


def propagator(K,t):
    lam,O=np.linalg.eigh(K);w=np.sqrt(lam)
    co=(O*np.cos(w*t))@O.T
    si_over=(O*(np.sin(w*t)/w))@O.T
    minus=(O*(-w*np.sin(w*t)))@O.T
    return np.block([[co,si_over],[minus,co]])


def covariance_transport():
    m=model(1.,[2.],[3.]);K=m['K'];w,O=np.linalg.eigh(K);w=np.sqrt(w)
    dim=len(K);zero=np.zeros_like(K);eye=np.eye(dim);J=np.block([[zero,eye],[-eye,zero]])
    a=-.1;b=-.02;K1=2*a*K;K2=2*(a*a+b)*K
    A0=J@np.block([[K,zero],[zero,eye]])
    A1=J@np.block([[K1,zero],[zero,zero]])
    thermal=stationary_covariance(K,thermo(w,.7)['nu'])
    nonthermal=stationary_covariance(K,np.array([.9,1.2]))
    r=np.array([.18,-.12]);Sq=(O*np.exp(r))@O.T;Sp=(O*np.exp(-r))@O.T
    squeeze=np.block([[Sq,zero],[zero,Sp]])
    states=[('thermal',thermal,thermo(w,.7)['nu']),('non_KMS_stationary',nonthermal,np.array([.9,1.2])),
            ('squeezed_nonstationary',squeeze@thermal@squeeze.T,None)]
    times=np.linspace(0,20,161);rows=[];summary=[];snapshots={}
    for name,Sigma0,nu in states:
        d=2*dim
        def rhs(t,y):
            S=y[:d*d].reshape(d,d);D=y[d*d:].reshape(d,d)
            return np.r_[(A0@S+S@A0.T).ravel(),(A0@D+D@A0.T+A1@S+S@A1.T).ravel()]
        solution=solve_ivp(rhs,(0,20),np.r_[Sigma0.ravel(),np.zeros(d*d)],t_eval=times,rtol=2e-10,atol=2e-11)
        assert solution.success
        ds=1e-5;errors=[];closed_errors=[];symplectic_errors=[]
        for j,t in enumerate(times):
            S=solution.y[:d*d,j].reshape(d,d);D=solution.y[d*d:,j].reshape(d,d)
            predicted=.5*np.trace(K2@S[:dim,:dim]+K1@D[:dim,:dim])
            def source(X):
                sx=scale(X,a,b);sx1=a+b*(X-1)
                R=propagator(sx*sx*K,t);cov=R@Sigma0@R.T
                return .5*np.trace((2*sx*sx1*K)@cov[:dim,:dim])
            finite=(source(1+ds)-source(1-ds))/(2*ds)
            err=abs(predicted-finite);errors.append(err)
            R0=propagator(K,t);symplectic_errors.append(float(np.max(np.abs(R0@J@R0.T-J))))
            closed=None
            if nu is not None:
                energies=w*nu
                closed=b*energies.sum()+a*a*np.sum(energies*np.cos(2*w*t))
                closed_errors.append(abs(predicted-closed))
            rows.append({'state':name,'time':float(t),'linear_covariance_response':float(predicted),
                         'centered_quench_response':float(finite),'difference':float(err),
                         'stationary_closed_form':None if closed is None else float(closed)})
        assert max(errors)<2e-7,(name,max(errors))
        assert not closed_errors or max(closed_errors)<2e-8
        assert max(symplectic_errors)<2e-12
        final=solution.y[:d*d,-1].reshape(d,d)
        bare=m['bare_basis']
        L=np.c_[np.diag(np.sqrt(bare)),1j*np.diag(1/np.sqrt(bare))]/np.sqrt(2)
        normal=L@final@L.conj().T;pair=L@final@L.T
        snapshots[name]={'final_covariance':final.tolist(),'normal_real':normal.real.tolist(),
                         'normal_imag':normal.imag.tolist(),'pair_real':pair.real.tolist(),'pair_imag':pair.imag.tolist()}
        summary.append({'state':name,'time_samples':len(times),'max_linear_response_error':max(errors),
                        'max_stationary_formula_error':None if not closed_errors else max(closed_errors),
                        'max_symplectic_error':max(symplectic_errors)})
    return rows,summary,snapshots


def dephasing_control():
    energies=np.arange(5)+.5
    psi=np.sqrt(np.array([.2,.4,.25,.1,.05]));rho=np.outer(psi,psi)
    decayed=rho*np.exp(-.4*(energies[:,None]-energies[None,:])**2*5.)
    original_variance=float(np.dot(energies**2,np.diag(rho))-np.dot(energies,np.diag(rho))**2)
    after_variance=float(np.dot(energies**2,np.diag(decayed))-np.dot(energies,np.diag(decayed))**2)
    assert np.max(np.abs(np.diag(decayed)-np.diag(rho)))==0.
    assert abs(np.trace(decayed)-1)<2e-15 and np.linalg.eigvalsh(decayed).min()>-1e-14
    return {'population_change':0.,'energy_variance_before':original_variance,'energy_variance_after':after_variance,
            'off_diagonal_norm_before':float(np.linalg.norm(rho-np.diag(np.diag(rho)))),
            'off_diagonal_norm_after':float(np.linalg.norm(decayed-np.diag(np.diag(decayed)))),
            'interpretation':'Pure energy-basis dephasing changes coherences, not populations; it does not supply thermal re-equilibration'}


def thermal_sweep():
    m=model(1.,[2.],[3.]);a=-.1;b=-.02;rows=[]
    for T in np.geomspace(.025,10,160):
        for which in ('total','shift'):
            v=sector(m,T,which)
            Riso=-2*(a+2*b)*v['E'];Req=Riso+T*v['C']*(1-2*a)**2
            rows.append({'T':float(T),'sector':which,**v,'R_isolated':Riso,'R_equilibrium':Req})
    Cv=lambda T:sector(m,T,'shift')['C']
    bracket=None
    grid=np.geomspace(.025,10,200)
    for lo,hi in zip(grid[:-1],grid[1:]):
        if Cv(lo)>0 and Cv(hi)<0:bracket=(lo,hi);break
    assert bracket is not None
    crossing=brentq(Cv,*bracket,xtol=1e-13)
    # High-T coefficient from the counterterm: product-frequency cancellation
    # leaves F_shift = Tr(K-K_ref)/(24 T) + O(T^-3), hbar=1.
    counterterm=3.**2/2.**2
    high=[]
    for T in (5.,10.,20.):
        v=sector(m,T,'shift')
        high.append({'T':T,'T_times_F_shift':T*v['F'],'T_times_E_shift':T*v['E'],
                     'T_squared_C_shift':T*T*v['C']})
    return rows,{'heat_capacity_sign_change_T':crossing,'high_temperature_F_coefficient':counterterm/24,
                 'high_temperature_E_coefficient':counterterm/12,'high_temperature_C_coefficient':-counterterm/12,
                 'high_temperature_controls':high,
                 'scope':'Scaled excess contribution; a negative difference is not a negative total-system heat capacity or a demonstrated dynamical ghost'}


def figures(sweep,transport):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,axes=plt.subplots(2,1,figsize=(7.8,7.6),sharex=True,constrained_layout=True)
    for ax,which,title in zip(axes,('total','shift'),('Complete coupled system','Coupling-induced excess: total − free bath − bare mode')):
        data=[r for r in sweep if r['sector']==which]
        ax.plot([r['T'] for r in data],[r['R_equilibrium'] for r in data],color='#176b87',lw=2,label='Re-equilibrated lapse Hessian')
        ax.plot([r['T'] for r in data],[r['R_isolated'] for r in data],color='#c45532',lw=2,ls='--',label='Isolated static limit')
        ax.axhline(0,color='#555555',lw=.7);ax.set_xscale('log')
        ax.set(title=title,ylabel=r'$R_{NN}/(\mathfrak{n}_*\,\hbar\Omega_0)$')
    axes[0].legend(fontsize=9)
    axes[1].set_xlabel('Reference temperature T / (ℏΩ), kB = 1')
    fig.suptitle('The state protocol changes the metric response\nScaled control: Ω = 1, ωB = 2, g = 3, a = −0.1, b = −0.02\nNo cosmological temperature assigned',fontsize=11)
    fig.savefig(HERE/'01_state_protocol_and_lapse_response.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(7.8,6.7),sharex=True,constrained_layout=True)
    for ax,name,title in zip(axes,('thermal','squeezed_nonstationary'),('Initially thermal, then isolated','Initially squeezed and nonstationary')):
        data=[r for r in transport if r['state']==name]
        ax.plot([r['time'] for r in data],[r['linear_covariance_response'] for r in data],color='#176b87',lw=2,label='Linearized full covariance')
        sample=data[::10]
        ax.scatter([r['time'] for r in sample],[r['centered_quench_response'] for r in sample],marker='o',facecolors='none',edgecolors='#c45532',s=32,label='Independent finite quench')
        ax.set(title=title,ylabel=r'$\partial_X\langle H_X\rangle/(\hbar\Omega_0)$')
    axes[0].legend(fontsize=9);axes[1].set_xlabel('Proper time × Ω')
    fig.suptitle('State evolution is retained without a thermal reset',fontsize=13)
    fig.savefig(HERE/'02_full_covariance_response.png',dpi=170);plt.close(fig)


def main():
    symbolic=symbolic_checks()
    thermal,covariance,clock=thermal_checks()
    transport,transport_summary,snapshots=covariance_transport()
    dephasing=dephasing_control();sweep,excess=thermal_sweep()
    figures(sweep,transport)
    error_keys=[k for k in thermal[0] if k.endswith('_error')]
    result={'study':'IHD-WEB-037','date_pacific':'2026-12-17',
            'scope':'Conditional state protocols and their metric response; no IHD thermal reset or fitted relaxation',
            'symbolic_residuals':symbolic,'thermal_controls':thermal,'stationary_variance_controls':covariance,
            'clock_locked_controls':clock,'covariance_transport':transport_summary,'full_covariance_snapshots':snapshots,
            'dephasing_control':dephasing,'excess_heat_capacity_control':excess,
            'max_errors':{k:max(r[k] for r in thermal) for k in error_keys},
            'protocols':{'isolated':'Fixed occupations in an adiabatic change; exact covariance dynamics for finite-time controls',
                         'thermal':'Stationary Gibbs ensemble at fixed coordinate temperature, with Tolman redshift T_local=T_ref/N',
                         'population_relaxation':'If a separate rate is specified, its low-frequency transfer is Gamma/(Gamma-i omega); no rate selected'},
            'open_inputs':['Physical mode measure','Actual IHD coarse state and two-time covariance','Physical coupling s(X) or more general G[g]',
                           'Population exchange/relaxation kernel','Independent amplitude','Finite-k gravitational response and continuum PSD-8'],
            'interpretation':'Hydrostatic Hessians are not automatically real-time compression coefficients; reference differences are not standalone positive reservoirs'}
    (HERE/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    for name,rows in [('thermal_metric_controls.csv',thermal),('covariance_transport.csv',transport),('temperature_sweep.csv',sweep)]:
        with (HERE/name).open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (HERE/'environment.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,
          'scipy':scipy.__version__,'sympy':sp.__version__,'matplotlib':matplotlib.__version__,'execution':'local CPython'},indent=2)+'\n')
    print(json.dumps({'symbolic_checks':len(symbolic),'thermal_cases':len(thermal),'stationary_variance_cases':len(covariance),
                     'clock_locked_cases':len(clock),'max_errors':result['max_errors'],'covariance_transport':transport_summary,
                     'dephasing':dephasing,'excess_control':excess},indent=2))
    return result


if __name__=='__main__':
    main()
