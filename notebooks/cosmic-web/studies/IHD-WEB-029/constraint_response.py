"""IHD-WEB-029: scalar metric constraints for the conditional expansion operator.

The actual retained background includes matter/radiation. Local B and C2 controls
are declared examples, not fits. A separate stationary memory test inherits only
the WEB028 response shape. Internal q labels are never spatial wavenumbers.
"""
from pathlib import Path
import json,csv
import numpy as np
import sympy as sp
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
from scipy.linalg import eigvalsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
P27=json.loads((ROOT/'inputs/WEB027_results.json').read_text())
P28=json.loads((ROOT/'inputs/WEB028_results.json').read_text())
CONFIG=P27['inherited_background']


def symbolic_checks():
    m,A,B,H,K,k2=sp.symbols('M2 A B H K k2',positive=True)
    Hd,U,Ud,J,pi,v,vd,Ad,Kd=sp.symbols('Hdot U Udot J pi v vdot Adot Kdot',real=True)
    phi,phid,ps,shiftlap,phidot,zeta,zdot,n,s=sp.symbols('Phi Phidot Psi shiftlap phi_dot zeta zdot n s',real=True)
    # Vary the quadratic expansion action before setting the scalar shift to zero.
    j=-phid-H*ps-shiftlap/3+(k2/3-Hd)*pi
    density=-sp.diff(-B*j*j/2,ps)
    momentum=sp.diff(-B*j*j/2,shiftlap)*(-1)
    checks={
        'density_vertex':sp.expand(density+B*H*j),
        'momentum_vertex':sp.expand(momentum+B*j/3),
        'expansion_poisson_cancellation':-H*U-3*H*(-U/3),
        'expansion_momentum_identity':-Ud/3-H*U+(Ud+3*H*U)/3,
        'expansion_energy_identity':-Hd*U-H*Ud+3*H*(-H*U+(Ud+3*H*U)/3)+k2*U/3-(k2/3-Hd)*U,
    }
    rho=-6*H*K*pi+2*A*v-H*U
    q=-2*K*pi-U/3
    checks['total_clock_poisson_source']=sp.expand(rho-3*H*q-2*A*v)
    p=(2*Kd+6*H*K)*pi+2*K*v+(Ud+3*H*U)/3
    checks['full_momentum_identity']=sp.expand(-2*Kd*pi-2*K*(v+ps)-Ud/3+3*H*q+p+2*K*ps)
    rhod=-6*(Hd*K+H*Kd)*pi-6*H*K*(v+ps)+2*Ad*v+2*A*vd-Hd*U-H*Ud
    energy=rhod+3*H*(rho+p)-6*K*phid-k2*q
    expected=2*A*vd+2*(Ad+3*H*A)*v+6*K*(-phid-H*ps+(k2/3-Hd)*pi)+(k2/3-Hd)*U
    checks['clock_equation_from_energy']=sp.expand(energy-expected)
    Wo,qo=sp.symbols('other_enthalpy other_momentum',real=True)
    Y=(K*pi+U/6-qo/2)/m
    actual_j=-Y+(k2/3-Hd)*pi
    constraint_j=(k2/3+Wo/(2*m))*pi+qo/(2*m)-U/(6*m)
    checks['momentum_constraint_reduction']=sp.expand((actual_j-constraint_j).subs(Hd,-(K+Wo/2)/m))
    Be=B/(1+B/(6*m))
    source=sp.symbols('source',real=True)
    checks['local_response_after_constraint']=sp.simplify(Be*source-B*(source-Be*source/(6*m)))
    # Independent unitary-gauge elimination: only for a self-consistent single clock.
    L=-3*m*(zdot-H*n)**2+A*n*n+2*m*(zdot-H*n)*s+m*k2*zeta*zeta+2*m*k2*n*zeta-B*(zdot-H*n-s/3)**2/2
    sstar=sp.solve(sp.diff(L,s),s)[0]
    D=3*m+18*m*m/B
    Ls=sp.factor(L.subs(s,sstar))
    checks['shift_elimination']=sp.simplify(Ls-(D*(zdot-H*n)**2+A*n*n+m*k2*zeta*zeta+2*m*k2*n*zeta))
    nstar=(D*H*zdot-m*k2*zeta)/(A+D*H*H)
    checks['lapse_elimination']=sp.simplify(sp.diff(Ls,n).subs(n,nstar))
    Q=D*A/(A+D*H*H);F=D*H*m/(A+D*H*H);C4=m*m/(A+D*H*H)
    reduced=Q*zdot*zdot+2*F*k2*zeta*zdot+m*k2*zeta*zeta-C4*k2*k2*zeta*zeta
    checks['full_reduced_action']=sp.simplify(Ls.subs(n,nstar)-reduced)
    checks['minimal_kinetic_limit']=sp.simplify(sp.limit(Q,B,0)-A/(H*H))
    checks['minimal_cross_limit']=sp.simplify(sp.limit(F,B,0)-m/H)
    checks['minimal_quartic_limit']=sp.limit(C4,B,0)
    dispersion=Be*k2*k2/(18*A)-Be*k2/(18*m)
    checks['minkowski_dispersion']=sp.simplify((-m*k2+C4.subs(H,0)*k2*k2)/Q.subs(H,0)-dispersion)
    checks['jeans_threshold']=sp.simplify(dispersion.subs(k2,A/m))
    checks['peak_growth_rate']=sp.simplify(-dispersion.subs(k2,A/(2*m))-Be*A/(72*m*m))
    out={name:bool(sp.simplify(value)==0) for name,value in checks.items()}
    assert all(out.values()),out
    return out


def background(N):
    """M^2=H0=1; epsilon_I=3 alpha follows from the inherited Friedmann equation."""
    a=np.exp(N);Om=CONFIG['omega_m'];Or=CONFIG['omega_r'];alpha=CONFIG['alpha'];L=CONFIG['Llog']
    matter=Om/a**3;radiation=Or/a**4
    F=lambda y:1-(np.arctanh(np.sqrt(alpha/(alpha+y)))+np.sqrt(alpha/(alpha+y)))/L
    y=brentq(lambda y:y-matter-radiation-alpha*F(y),matter+radiation,matter+radiation+alpha+2,xtol=1e-13)
    H=np.sqrt(y);delta=np.sqrt(alpha/(alpha+y))
    f=delta*(2-delta**2)/L;eh=(3*matter+4*radiation)/(2*y-alpha*f)
    dp=delta*(1-delta**2)*eh;fp=(2-3*delta**2)*dp/L
    num=3*matter+4*radiation;den=2*y-alpha*f
    ehp=((-9*matter-16*radiation)*den-num*(-4*eh*y-alpha*fp))/den**2
    FIprime=-f*eh;FIsecond=-fp*eh-f*ehp
    K=-alpha*FIprime/2;Kd=-alpha*H*FIsecond/2
    return dict(a=a,H=H,Hd=-eh*y,K=K,Kd=Kd,rhom=3*matter,rhor=3*radiation,
                FI=F(y),alpha=alpha)


def state_quantities(N,y,k,B,ratio=4.5):
    """Clock + potential + dust/radiation perturbations with all constraints imposed."""
    pi,phi,dm,qm,dr,qr=y;g=background(N)
    H,K=g['H'],g['K'];A=(1+2*ratio)*K;k2=k*k/g['a']**2
    qo=qm+qr;Wo=g['rhom']+4*g['rhor']/3;Delta=dm+dr-3*H*qo
    source=(k2/3+Wo/2)*pi+qo/2
    Be=B/(1+B/6);U=Be*source;J=source/(1+B/6)
    v=-(k2*phi+Delta/2)/A
    pid=phi+v;phid=-H*phi+K*pi+U/6-qo/2
    dmd=-3*H*dm+3*g['rhom']*phid+k2*qm
    qmd=-3*H*qm-g['rhom']*phi
    drd=-4*H*dr+4*g['rhor']*phid+k2*qr
    qrd=-3*H*qr-dr/3-4*g['rhor']*phi/3
    derivative=np.array([pid,phid,dmd,qmd,drd,qrd])
    qod=qmd+qrd;Wod=-3*H*g['rhom']-16*H*g['rhor']/3
    Ud=Be*((-2*H*k2/3+Wod/2)*pi+(k2/3+Wo/2)*pid+qod/2)
    Ad=(1+2*ratio)*g['Kd'];Deltad=dmd+drd-3*g['Hd']*qo-3*H*qod
    vd=-(-2*H*k2*phi+k2*phid+Deltad/2)/A-Ad*v/A
    rhoI=-6*H*K*pi+2*A*v-H*U
    pI=(2*g['Kd']+6*H*K)*pi+2*K*v+(Ud+3*H*U)/3
    qI=-2*K*pi-U/3
    phidd=-g['Hd']*phi-H*phid+g['Kd']*pi+K*pid+Ud/6-qod/2
    residuals=dict(
        Hamiltonian=2*k2*phi+6*H*(phid+H*phi)+rhoI+dm+dr,
        momentum=2*(phid+H*phi)+qI+qo,
        spatial_trace=2*(phidd+4*H*phid+(2*g['Hd']+3*H*H)*phi)-pI-dr/3,
        clock_energy=2*A*vd+2*(Ad+3*H*A)*v+6*K*J+(k2/3-g['Hd'])*U,
        expansion_poisson=-H*U-3*H*(-U/3))
    return dict(g=g,A=A,Ad=Ad,k2=k2,U=U,Ud=Ud,J=J,v=v,vd=vd,
                rhoI=rhoI,pI=pI,qI=qI,derivative=derivative,residuals=residuals,
                source_scale=max(1e-14,abs(rhoI)+abs(dm)+abs(dr)+abs(pI)+abs(k2*phi)))


def coupled_controls():
    """Constraint/conservation controls, not fitted growth or adiabatic-mode forecasts."""
    start=-np.log(4.);g0=background(start);rows=[];cases=[]
    for B in [0.,.1,1.]:
        for k in [.3,3.]:
            phi=-1e-6;y0=np.array([0.,phi,-2*(k/g0['a'])**2*phi,0.,0.,0.])
            sol=solve_ivp(lambda N,y:state_quantities(N,y,k,B)['derivative']/background(N)['H'],
                (start,0.),y0,method='DOP853',rtol=2e-11,atol=2e-14,max_step=.008,dense_output=True)
            assert sol.success,sol.message
            errs={name:0. for name in ['Hamiltonian','momentum','spatial_trace','clock_energy','expansion_poisson']}
            max_perturbation=0.
            for N in np.linspace(start,0,101):
                y=sol.sol(N);d=state_quantities(N,y,k,B)
                for key in errs:errs[key]=max(errs[key],abs(d['residuals'][key])/d['source_scale'])
                max_perturbation=max(max_perturbation,float(max(abs(y[1]),abs(y[2]/d['g']['rhom']),abs(y[4]/d['g']['rhor']))))
                rows.append(dict(B_over_M2=B,k_over_H0=k,a=d['g']['a'],rho_expansion=-d['g']['H']*d['U'],
                    minus_3H_q_expansion=d['g']['H']*d['U'],direct_poisson_sum=d['residuals']['expansion_poisson'],
                    Phi=y[1],pi=y[0],density_other=y[2]+y[4],momentum_other=y[3]+y[5],clock_rest_source=2*d['A']*d['v']))
            # Independent five-point time derivatives of the integrated dense solution.
            fd_clock=fd_trace=0.;h=.001
            for N in np.linspace(start+.02,-.02,12):
                ys=[sol.sol(N+i*h) for i in [-2,-1,0,1,2]]
                ds=[state_quantities(N+i*h,ys[j],k,B) for j,i in enumerate([-2,-1,0,1,2])]
                d=ds[2];g=d['g'];H=g['H'];arr=np.array(ys)
                yp=(arr[0]-8*arr[1]+8*arr[3]-arr[4])/(12*h)
                ypp=(-arr[0]+16*arr[1]-30*arr[2]+16*arr[3]-arr[4])/(12*h*h)
                first=lambda key:(ds[0][key]-8*ds[1][key]+8*ds[3][key]-ds[4][key])/(12*h)*H
                vd=first('v');Ud=first('U');pI=(2*g['Kd']+6*H*g['K'])*ys[2][0]+2*g['K']*d['v']+(Ud+3*H*d['U'])/3
                trace=2*(H*H*ypp[1]+g['Hd']*yp[1]+4*H*H*yp[1]+(2*g['Hd']+3*H*H)*ys[2][1])-pI-ys[2][4]/3
                clock=2*d['A']*vd+2*(d['Ad']+3*H*d['A'])*d['v']+6*g['K']*d['J']+(d['k2']/3-g['Hd'])*d['U']
                fd_trace=max(fd_trace,abs(trace)/d['source_scale']);fd_clock=max(fd_clock,abs(clock)/d['source_scale'])
            assert max(errs.values())<1e-8,errs
            assert max(fd_clock,fd_trace)<1e-4,(B,k,fd_clock,fd_trace)
            cases.append(dict(B_over_M2=B,k_over_H0=k,C2_over_K=4.5,algebraic_normalized_residuals=errs,
                              independent_finite_derivative_clock=fd_clock,independent_finite_derivative_spatial_trace=fd_trace,
                              maximum_metric_or_fluid_contrast=max_perturbation))
    write_csv('constraint_controls.csv',rows)
    return cases,rows


def memory_control():
    """Inherited stationary response shape, explicitly arbitrary B(0)/M2=0.1."""
    ref=P28['reference'];omega=np.array(ref['omega']);q=np.array(ref['q']);mu=np.array(ref['mu'])
    alpha=ref['alpha'];FH=(8*alpha+16)/(q*q);nu=2*omega
    rawc=mu*FH*FH/omega;rawD=-P28['matching']['contact_static']
    scale=.1/P28['matching']['B_H'];c=scale*rawc;D=scale*rawD;den=1+D/6
    def response(z):
        b=D-np.sum(c/(nu*nu-z*z));return b/(1+b/6)
    stiffness=np.diag(nu*nu)-np.outer(np.sqrt(c),np.sqrt(c))/(6+D)
    eigenvalues=eigvalsh(stiffness)
    assert min(eigenvalues)>0
    errors=[]
    for freq in [0.,.5,1.,3.,4.4,5.,6.]:
        z=freq+.037j
        x=np.linalg.solve(np.diag(nu*nu-z*z)-np.outer(c,np.ones(3))/(6+D),c/den)
        numerical=(D-np.sum(x))/den
        errors.append(abs(numerical-response(z)))
    assert max(errors)<2e-12,errors
    def source(t):
        r=(t-1.)/.5;return (1-r*r)**4 if abs(r)<1 else 0.
    def rhs(t,y):
        x,xd=y[:3],y[3:];J=(source(t)+np.sum(x)/6)/den
        return np.r_[xd,c*J-nu*nu*x]
    t=np.linspace(0,8,801)
    sol=solve_ivp(rhs,(0,8),np.zeros(6),t_eval=t,method='DOP853',rtol=2e-11,atol=2e-13,max_step=.01)
    assert sol.success
    src=np.array([source(x) for x in t]);U=(D*src-np.sum(sol.y[:3],axis=0))/den
    local=response(0).real*src;J=src-U/6
    rows=[dict(t=float(ti),source=float(si),expansion=float(ji),retarded_response=float(ui),local_response=float(li)) for ti,si,ji,ui,li in zip(t,src,J,U,local)]
    write_csv('retarded_constraint_pulse.csv',rows)
    tail=t>1.5
    result=dict(B0_over_M2=.1,shape_scale=scale,instantaneous_contact=D,static_after_constraint=float(response(0).real),
        original_pair_frequencies=nu.tolist(),constrained_pair_frequencies=np.sqrt(eigenvalues).tolist(),
        independent_resolvent_error=float(max(errors)),maximum_tail_response=float(max(abs(U[tail]))),
        status='Stationary shape and chosen normalization control only; not the two-time evolving cosmological response.')
    return result,rows


def reduced_action_check():
    """Independent numeric Schur complement of the lapse/shift action Hessian."""
    rng=np.random.default_rng(29);error=0.
    for _ in range(25):
        m,A,B,H,k2=np.exp(rng.uniform(-2,1,5));D=3*m+18*m*m/B
        # Variables [zeta_dot,zeta,n,s], use an independently constructed quadratic form.
        q=np.array([1.,0.,-H,0.]);unit_n=np.array([0.,0.,1.,0.]);unit_s=np.array([0.,0.,0.,1.]);unit_z=np.array([0.,1.,0.,0.])
        form=-3*m*np.outer(q,q)+A*np.outer(unit_n,unit_n)+m*(np.outer(q,unit_s)+np.outer(unit_s,q))
        form+=m*k2*np.outer(unit_z,unit_z)+m*k2*(np.outer(unit_n,unit_z)+np.outer(unit_z,unit_n))-B*np.outer(q-unit_s/3,q-unit_s/3)/2
        reduced=form[:2,:2]-form[:2,2:]@np.linalg.solve(form[2:,2:],form[2:,:2])
        target=np.array([[D*A/(A+D*H*H),D*H*m*k2/(A+D*H*H)],
                         [D*H*m*k2/(A+D*H*H),m*k2-m*m*k2*k2/(A+D*H*H)]])
        error=max(error,float(np.max(abs(reduced-target))))
    assert error<1e-10,error
    return dict(random_geometries=25,maximum_schur_complement_error=error)


def write_csv(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def plots(control_rows,memory_rows):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    chosen=[r for r in control_rows if r['B_over_M2']==.1 and r['k_over_H0']==.3]
    a=np.array([r['a'] for r in chosen]);first=np.array([r['rho_expansion'] for r in chosen]);second=np.array([r['minus_3H_q_expansion'] for r in chosen]);norm=max(abs(first))
    fig,ax=plt.subplots(figsize=(7,5))
    ax.plot(a,first/norm,label='Density contribution δρ',color='#157f86',lw=2)
    ax.plot(a,second/norm,label='Momentum contribution −3H q',color='#bc713a',lw=2)
    ax.plot(a,(first+second)/norm,label='Direct potential source: their sum',color='#5d598a',lw=2,ls='--')
    ax.set(xlabel='Scale factor a',ylabel='Contribution / peak absolute density term',title='The expansion term has no direct Poisson source')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
    fig.text(.12,.02,'Conditional trace operator • Arbitrary linear consistency control',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(ROOT/'01_density_momentum_cancellation.png',dpi=170);plt.close(fig)
    x=np.linspace(0,1.4,400)
    fig,ax=plt.subplots(figsize=(7,5))
    ax.plot(x,4*(x**4-x**2),lw=2,color='#157f86')
    ax.axhline(0,color='#777',lw=.8);ax.axvline(1,color='#bc713a',ls=':')
    ax.fill_between(x,4*(x**4-x**2),0,where=x<1,color='#bc713a',alpha=.18,label='Jeans growth band')
    ax.scatter([1/np.sqrt(2)],[-1],color='#bc713a',zorder=3,label='Fastest growth in this control')
    ax.set(xlabel='Physical wavenumber / Jeans threshold',ylabel='Frequency squared / peak growth rate squared',title='Positive quartic stiffness does not exclude Jeans growth')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
    fig.text(.12,.02,'Exact Minkowski control: H = K = 0, A > 0 • Not the IHD background',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(ROOT/'02_constraint_reduced_jeans_control.png',dpi=170);plt.close(fig)
    t=np.array([r['t'] for r in memory_rows]);u=np.array([r['retarded_response'] for r in memory_rows]);local=np.array([r['local_response'] for r in memory_rows]);norm=.1/(1+.1/6)
    fig,axs=plt.subplots(2,1,figsize=(7,6),sharex=True)
    axs[0].plot(t,[r['source'] for r in memory_rows],color='#555',lw=2)
    axs[0].set(ylabel='Constraint source',title='Solving the constraint preserves response memory')
    axs[1].plot(t,u/norm,label='Retarded response after constraint',color='#157f86',lw=2)
    axs[1].plot(t,local/norm,label='Local static approximation',color='#bc713a',ls='--',lw=1.5)
    axs[1].set(xlabel='Time in inherited reference units',ylabel='Response / static coefficient')
    axs[1].legend(frameon=False,fontsize=9)
    for ax in axs:ax.axvline(1.5,color='#777',ls=':');ax.grid(alpha=.15)
    fig.text(.12,.015,'Frozen spectral shape • Declared B(0)/M² = 0.1 • No fitted damping',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(ROOT/'03_retarded_constraint_response.png',dpi=170);plt.close(fig)


def run():
    symbols=symbolic_checks();schur=reduced_action_check()
    cases,rows=coupled_controls();memory,mrows=memory_control();plots(rows,mrows)
    g=background(0);today=dict(K_over_M2H02=g['K'],H=g['H'],Hdot_over_H02=g['Hd'],
        enthalpy_identity_error=abs(g['Hd']+g['K']+(g['rhom']+4*g['rhor']/3)/2),
        inherited_K_error=abs(g['K']/(3*CONFIG['alpha'])-P27['today']['K_over_epsilon']))
    assert today['enthalpy_identity_error']<1e-12 and today['inherited_K_error']<1e-12
    out=dict(study='IHD-WEB-029',symbolic_checks=symbols,independent_schur_check=schur,
        inherited_background=CONFIG,today=today,coupled_constraint_controls=cases,memory_control=memory,
        outcome='For the conditional expansion-trace operator, delta rho_exp-3H q_exp=0. The clock and gravity constraints are reduced with other fluids retained. Local kinetic and Jeans controls are distinct; C2, physical B and the spatial/two-time kernel remain unselected.',
        scope='No abundance fit, no matter replacement, no observational growth or lensing forecast. Shear not added.')
    (ROOT/'results.json').write_text(json.dumps(out,indent=2)+'\n')
    return out


if __name__=='__main__':print(json.dumps(run(),indent=2))
