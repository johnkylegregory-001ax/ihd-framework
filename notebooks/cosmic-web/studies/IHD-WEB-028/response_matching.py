"""Joint lapse/expansion matching using full Gaussian covariance response.

Finite stationary adiabatic reference; not the evolving WEB026 state reset to
equilibrium. hbar=H0=Vc=a=1. Internal labels are not physical spatial momenta.
No background or abundance fit. Contacts and retarded covariance both retained.
"""
from pathlib import Path
import json,csv
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
P26=json.loads((ROOT/'inputs/WEB026_results.json').read_text())
P27=json.loads((ROOT/'inputs/WEB027_results.json').read_text())
alpha=P27['inherited_background']['alpha']


def Jmat(n):
    return np.block([[np.zeros((n,n)),np.eye(n)],[-np.eye(n),np.zeros((n,n))]])


def reference():
    q=np.array(P26['diagnostic_normalization']['q'])
    beta=P26['diagnostic_normalization']['beta']
    # Recover the original mode order using the archived native initial geometry.
    z=3.;Om=P27['inherited_background']['omega_m'];Or=P27['inherited_background']['omega_r']
    L=P27['inherited_background']['Llog']
    from scipy.optimize import brentq
    base=Om*(1+z)**3+Or*(1+z)**4
    FI=lambda y: 1-(np.arctanh(np.sqrt(alpha/(alpha+y)))+np.sqrt(alpha/(alpha+y)))/L
    H2=brentq(lambda y:y-base-alpha*FI(y),base,base+alpha+2,xtol=1e-13)
    ui=(q*4)**2;Fi=ui+(4*alpha*H2+4*H2*H2)/ui
    mu=.5/np.tanh(beta*np.sqrt(Fi)/2)
    H=1.;u=q*q;W=4*alpha+4;W1=8*alpha+16;W2=8*alpha+48
    F=u+W/u;FH=W1/u;FHH=W2/u;omega=np.sqrt(F)
    n=len(q);Z=np.zeros((n,n));G=np.block([[np.diag(F),Z],[Z,np.eye(n)]])
    Sigma=np.diag(np.r_[mu/omega,mu*omega])
    # Interaction convention: delta H = -f_A O_A, O_A=z^T V_A z/2.
    Vn=-np.block([[np.diag(F-H*FH),Z],[Z,np.eye(n)]])
    Ve=-np.block([[np.diag(H*FH),Z],[Z,Z]])
    D=float(np.dot(mu,H*H*FHH/(2*omega)))
    return dict(q=q,mu=mu,H=H,F=F,FH=FH,FHH=FHH,omega=omega,
                G=G,Sigma=Sigma,vertices=[Vn,Ve],contact=D,
                energy=float(mu@omega),volume=1.)


def covariance_response(G,Sigma,vertices,zfreq):
    """Exact finite Gaussian tangent resolvent, all real covariance blocks retained."""
    d=len(G);J=Jmat(d//2);A=J@G
    L=np.kron(A,np.eye(d))+np.kron(np.eye(d),A)
    result=np.zeros((len(vertices),len(vertices)),complex)
    for b,V in enumerate(vertices):
        dA=-J@V
        source=dA@Sigma+Sigma@dA.T
        cov=np.linalg.solve(-1j*zfreq*np.eye(d*d)-L,source.ravel()).reshape(d,d)
        for a,U in enumerate(vertices):result[a,b]=np.trace(U@cov)/2
    return result


def wick_kernel(G,Sigma,vertices,t):
    """Connected ordered quadratic covariance; ordinary transpose on the last W."""
    J=Jmat(len(G)//2)
    W=expm(J@G*t)@(Sigma+.5j*J)
    return np.array([[np.trace(U@W@V@W.T)/2 for V in vertices] for U in vertices])


def analytic_response(d,zfreq):
    w=d['omega'];mu=d['mu'];v=d['H']*d['FH']
    return np.sum(mu*v*v/(w*(4*w*w-zfreq*zfreq)))


def symbolic_checks():
    n,e,H=sp.symbols('n e H',positive=True)
    energy=sp.Function('E')
    L=-n*energy(H*(1+e)/n)
    hessian=sp.hessian(L,(n,e)).subs({n:1,e:0})
    D=H*H*sp.diff(energy(H),H,2)
    vv=sp.Matrix([[1,-1],[-1,1]])
    checks={'joint_metric_hessian':all(sp.simplify(v)==0 for v in hessian+D*vv),
            'joint_null_direction':all(sp.simplify(v)==0 for v in hessian*sp.Matrix([1,1]))}
    u,a=sp.symbols('u alpha',positive=True)
    F=u+(4*a*H*H+4*H**4)/u
    numerator=sp.expand(2*F*sp.diff(F,H,2)-sp.diff(F,H)**2)
    positive=16*a+96*H*H+(192*a*H**4+128*H**6)/u**2
    checks['positive_native_curvature']=sp.simplify(numerator-positive)==0
    mu=sp.symbols('mu',positive=True)
    response=mu*sp.diff(F,H)**2/(4*F**sp.Rational(3,2))
    contact=-mu*sp.diff(F,H,2)/(2*sp.sqrt(F))
    checks['Kubo_plus_contact_equals_energy_curvature']=sp.simplify(sp.together(response+contact+mu*sp.diff(sp.sqrt(F),H,2)))==0
    K,V,C=sp.symbols('K V C2',real=True)
    X=1/n**2
    P=-V+K*X+C*(X-1)**2/2
    checks['clock_only_lapse_hessian']=sp.simplify(sp.diff(n*P,n,2).subs(n,1)-2*K-4*C)==0
    checks['clock_only_expansion_hessian']=sp.diff(n*P,e,2)==0
    # A pure volume term cannot change the lapse curvature.
    r=sp.symbols('rho0',real=True)
    checks['constant_vacuum_lapse_curvature']=sp.diff(-n*r,n,2)==0
    assert all(checks.values()),checks
    return checks


def independent_checks(d):
    G,Sigma,vertices=d['G'],d['Sigma'],d['vertices'];n=len(G)//2
    vv=np.array([[1.,-1.],[-1.,1.]])
    rng=np.random.default_rng(28)
    R=rng.normal(size=G.shape);R=(R+R.T)/2
    T=expm(.12*Jmat(n)@R);Ti=np.linalg.inv(T)
    Gp=Ti.T@G@Ti;Sp=T@Sigma@T.T
    Vp=[Ti.T@V@Ti for V in vertices]
    errors=dict(symplectic_basis= float(np.max(abs(T@Jmat(n)@T.T-Jmat(n)))),
                matrix_resolvent=0.,basis_invariance=0.,wick_vs_covariance=0.,
                response_null_direction=0.,energy_noise=0.)
    for w in [0.,.3,1.,2.,3.5]:
        z=w+.013j
        exact=analytic_response(d,z)*vv
        computed=covariance_response(G,Sigma,vertices,z)
        rotated=covariance_response(Gp,Sp,Vp,z)
        errors['matrix_resolvent']=max(errors['matrix_resolvent'],float(np.max(abs(computed-exact))))
        errors['basis_invariance']=max(errors['basis_invariance'],float(np.max(abs(rotated-computed))))
        errors['response_null_direction']=max(errors['response_null_direction'],float(np.max(abs(computed@np.ones(2)))))
    energy_noise=float(np.sum(d['omega']**2*(d['mu']**2-.25)))
    for t in np.linspace(0,8,41):
        w=d['omega'];v=d['H']*d['FH'];mu=d['mu']
        target=np.sum(mu*v*v*np.sin(2*w*t)/(2*w*w))*vv
        ordered=wick_kernel(G,Sigma,vertices,t)
        response=-2*ordered.imag
        errors['wick_vs_covariance']=max(errors['wick_vs_covariance'],float(np.max(abs(response-target))))
        errors['energy_noise']=max(errors['energy_noise'],abs(float(np.ones(2)@ordered.real@np.ones(2))-energy_noise))
    # Independent finite Hessian of the adiabatic effective action.
    def action(nl,ex):
        hh=d['H']*(1+ex)/nl
        F=d['q']**2+(4*alpha*hh*hh+4*hh**4)/(d['q']**2)
        return -nl*float(d['mu']@np.sqrt(F))
    h=2e-4;f0=action(1,0)
    nn=(-action(1+2*h,0)+16*action(1+h,0)-30*f0+16*action(1-h,0)-action(1-2*h,0))/(12*h*h)
    ee=(-action(1,2*h)+16*action(1,h)-30*f0+16*action(1,-h)-action(1,-2*h))/(12*h*h)
    ne=(action(1+h,h)-action(1+h,-h)-action(1-h,h)+action(1-h,-h))/(4*h*h)
    computed=np.array([[nn,ne],[ne,ee]])
    target=(analytic_response(d,0)-d['contact'])*vv
    errors['action_finite_hessian']=float(np.max(abs(computed-target)))
    assert max(v for k,v in errors.items() if k!='action_finite_hessian')<2e-9,errors
    assert errors['action_finite_hessian']<3e-6,errors
    return errors,energy_noise


def locality_bound(d):
    """Solve for a 1% error in replacing the frozen retarded kernel by its zero-frequency value."""
    from scipy.optimize import brentq
    C0=float(analytic_response(d,0)-d['contact'])
    first=2*min(d['omega'])
    error=lambda w:abs((analytic_response(d,w)-d['contact'])/C0-1)
    limit=brentq(lambda w:error(w)-.01,0,.9*first)
    return dict(first_pair_pole=float(first),one_percent_frequency=float(limit),
                fractional_error_at_frequency_H=float(error(d['H'])),
                status='Frozen reference only; no stationary-spectrum claim for the evolving squeezed state.')


def evolving_lapse_pulse(d):
    """Actual evolving WEB026 preparation, fixed initial state, compact metric pulse."""
    q=d['q'];nmode=len(q);J=Jmat(nmode);dim=2*nmode
    Om=P27['inherited_background']['omega_m'];Or=P27['inherited_background']['omega_r']
    L=P27['inherited_background']['Llog'];start=-np.log(4.)
    def pulse(N):
        r=(N+.65)/.2
        return ((1-r*r)**4,-8*r*(1-r*r)**3/.2) if abs(r)<1 else (0.,0.)
    def geom(N,amplitude=0.):
        a=np.exp(N);base=Om/a**3+Or/a**4
        FI=lambda y:1-(np.arctanh(np.sqrt(alpha/(alpha+y)))+np.sqrt(alpha/(alpha+y)))/L
        y=brentq(lambda y:y-base-alpha*FI(y),base,base+alpha+2,xtol=1e-13)
        Hb=np.sqrt(y);delta=np.sqrt(alpha/(alpha+y))
        eh=(3*Om/a**3+4*Or/a**4)/(2*y-alpha*delta*(2-delta*delta)/L)
        Hp=-eh*Hb
        f,fp=pulse(N);nl=1+amplitude*f;np_=amplitude*fp
        H=Hb/nl;Hprime=Hp/nl-Hb*np_/nl**2
        u=(q/a)**2;W=4*alpha*H*H+4*H**4
        W1=8*alpha*H+16*H**3;W2=8*alpha+48*H*H;W3=96*H
        F=u+W/u;FH=W1/u;FHH=W2/u
        aFa=-2*u+2*W/u
        D=-aFa+Hb/nl*(2*W1+W2*Hprime)/u
        G=np.diag(np.r_[F,np.ones(nmode)])
        R=np.diag(np.r_[F-H*FH,np.ones(nmode)])
        return dict(a=a,Hb=Hb,Hp=Hp,H=H,n=nl,F=F,FH=FH,FHH=FHH,D=D,
                    G=G,R=R,A=nl*J@G/Hb,u=u,W2=W2,W3=W3,f=f,fp=fp)
    initial=geom(start);wi=np.sqrt(initial['F']);mu=d['mu']
    Sigma0=np.diag(np.r_[mu/wi,mu*wi])
    def rhs(N,y):
        Sigma,tangent=y.reshape(2,dim,dim);g=geom(N)
        A=g['A'];dA=g['f']*J@g['R']/g['Hb']
        return np.array([A@Sigma+Sigma@A.T,
            A@tangent+tangent@A.T+dA@Sigma+Sigma@dA.T]).ravel()
    grid=np.linspace(start,0,241)
    sol=solve_ivp(rhs,(start,0),np.array([Sigma0,np.zeros_like(Sigma0)]).ravel(),
        t_eval=grid,method='DOP853',rtol=2e-11,atol=2e-12,max_step=.01)
    assert sol.success
    step=5e-5;finite=[]
    for sign in [-1,1]:
        def finite_rhs(N,y):
            A=geom(N,sign*step)['A'];Sigma=y.reshape(dim,dim)
            return (A@Sigma+Sigma@A.T).ravel()
        fs=solve_ivp(finite_rhs,(start,0),Sigma0.ravel(),t_eval=grid,method='DOP853',
                     rtol=2e-12,atol=2e-13,max_step=.01)
        assert fs.success;finite.append(fs.y.T.reshape(-1,dim,dim))
    def stress(Sigma,g):
        X=np.diag(Sigma)[:nmode];Z=np.diag(Sigma)[nmode:]
        C=np.diag(Sigma[:nmode,nmode:]);V=g['a']**3
        return np.array([np.sum(Z+(g['F']-g['H']*g['FH'])*X)/(2*V),
                         np.sum(g['D']*X+2*g['FH']*C)/(6*V)])
    rows=[];errors=dict(covariance_tangent=0.,density_tangent=0.,pressure_tangent=0.)
    for i,N in enumerate(grid):
        Sigma,T=sol.y[:,i].reshape(2,dim,dim);g=geom(N);V=g['a']**3
        X=np.diag(Sigma)[:nmode];C=np.diag(Sigma[:nmode,nmode:])
        H,Hp,f,fp=g['H'],g['Hp'],g['f'],g['fp']
        drho=np.trace(g['R']@T)/(2*V)+H*H*np.dot(g['FHH'],X)*f/(2*V)
        dD=-(2*H*g['W2']*Hp*f+2*H*H*g['W2']*f+H*H*g['W3']*Hp*f+H*H*g['W2']*fp)/g['u']
        dFH=-H*g['FHH']*f
        dp=(np.dot(g['D'],np.diag(T)[:nmode])+2*np.dot(g['FH'],np.diag(T[:nmode,nmode:]))
            +np.dot(dD,X)+2*np.dot(dFH,C))/(6*V)
        fd=(stress(finite[1][i],geom(N,step))-stress(finite[0][i],geom(N,-step)))/(2*step)
        errors['covariance_tangent']=max(errors['covariance_tangent'],float(np.max(abs((finite[1][i]-finite[0][i])/(2*step)-T))))
        errors['density_tangent']=max(errors['density_tangent'],abs(float(fd[0]-drho)))
        errors['pressure_tangent']=max(errors['pressure_tangent'],abs(float(fd[1]-dp)))
        energy=np.trace(g['G']@Sigma)/2
        rows.append(dict(N=float(N),a=g['a'],pulse=f,
             delta_rho_per_amplitude=float(drho),delta_p_per_amplitude=float(dp),
             canonical_density=float(energy/V)))
    assert max(errors.values())<5e-5,errors
    with (ROOT/'evolving_lapse_pulse.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    last=rows[-1]
    result=dict(errors=errors,probe_amplitude_for_finite_check=step,
                pulse_N_support=[-.85,-.45],final_pulse=last['pulse'],
                final_density_response_over_canonical_density=last['delta_rho_per_amplitude']/last['canonical_density'],
                final_pressure_response_over_canonical_density=last['delta_p_per_amplitude']/last['canonical_density'],
                interpretation='Response per infinitesimal lapse amplitude. Nonzero after the pulse establishes retained state memory; no thermal reset or fitted damping.')
    assert last['pulse']==0 and abs(result['final_density_response_over_canonical_density'])>1e-5
    return result,rows


def plots(d,summary):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    fig,ax=plt.subplots(figsize=(7,5))
    vals=[summary['covariance_static'],summary['contact_static'],summary['net_static']]
    colors=['#157f86','#bc713a','#5d598a']
    ax.bar(['Covariance\nresponse','Explicit metric\ncontact','Full lapse\nresponse'],vals,color=colors)
    ax.axhline(0,color='#555',lw=.8)
    for i,val in enumerate(vals):ax.text(i,val+(.35 if val>=0 else -.35),f'{val:.4f}',ha='center',va='bottom' if val>=0 else 'top')
    ax.set(ylabel='Finite-reference action curvature',title='The metric contact changes the inferred sign',ylim=(-17.5,7.7))
    fig.text(.13,.025,'Stationary reference • No physical density or abundance normalization inferred',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'01_covariance_and_metric_contact.png',dpi=170);plt.close(fig)
    w=np.linspace(0,.9*summary['locality']['first_pair_pole'],500)
    response=np.array([(analytic_response(d,x)-d['contact'])/summary['net_static'] for x in w])
    fig,ax=plt.subplots(figsize=(7,5))
    ax.plot(w,response,color='#157f86',lw=2)
    ax.axhline(1,color='#777',ls='--',label='Local zero-frequency approximation')
    ax.axvline(summary['locality']['one_percent_frequency'],color='#bc713a',ls=':',label='1% approximation boundary')
    ax.set(xlabel='External frequency / H₀',ylabel='Full response / its zero-frequency value',title='The expansion response retains memory')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
    fig.text(.13,.025,'Frozen reference • Pair poles limit a local approximation',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'02_response_memory_window.png',dpi=170);plt.close(fig)


def run():
    checks=symbolic_checks();d=reference()
    errors,noise=independent_checks(d)
    chi=float(analytic_response(d,0));contact=-d['contact'];net=chi+contact
    B=-net/(d['volume']*d['H']**2)
    locality=locality_bound(d)
    pulse,pulse_rows=evolving_lapse_pulse(d)
    summary=dict(covariance_static=chi,contact_static=contact,net_static=net,
                 B_H=B,B_H_H2_over_epsilon_can=-net/d['energy'],locality=locality)
    plots(d,summary)
    fig,axs=plt.subplots(3,1,figsize=(7,8),gridspec_kw={'height_ratios':[.7,1.1,1.]})
    a=np.array([r['a'] for r in pulse_rows]);norm=pulse_rows[-1]['canonical_density']
    rho=np.array([r['delta_rho_per_amplitude']/norm for r in pulse_rows])
    pressure=np.array([r['delta_p_per_amplitude']/norm for r in pulse_rows])
    pulse_end=np.exp(-.45);tail=a>=pulse_end
    axs[0].plot(a,[r['pulse'] for r in pulse_rows],color='#555',lw=2)
    axs[0].set(ylabel='Lapse pulse shape',title='A finite metric pulse leaves a state response')
    axs[1].plot(a,rho,label='Density response',color='#157f86',lw=2)
    axs[1].plot(a,pressure,label='Pressure response',color='#bc713a',lw=2)
    axs[1].set(xlabel='Scale factor a',ylabel='Normalized response',title='Full response history')
    axs[1].legend(frameon=False,fontsize=9)
    axs[2].plot(a[tail],rho[tail],color='#157f86',lw=2)
    axs[2].plot(a[tail],pressure[tail],color='#bc713a',lw=2)
    axs[2].axhline(0,color='#777',lw=.8)
    axs[2].set(xlabel='Scale factor a',ylabel='Normalized response',title='After the pulse: enlarged response',xlim=(pulse_end,1.07))
    axs[2].annotate(f'{rho[-1]:.3f}',(a[-1],rho[-1]),xytext=(5,6),textcoords='offset points',color='#157f86',fontsize=10)
    axs[2].annotate(f'{pressure[-1]:.3f}',(a[-1],pressure[-1]),xytext=(5,-2),textcoords='offset points',color='#bc713a',fontsize=10)
    for ax in axs:ax.axvline(pulse_end,ls=':',color='#777');ax.grid(alpha=.15)
    fig.text(.13,.032,'Response per infinitesimal pulse amplitude / final canonical density',fontsize=9)
    fig.text(.13,.013,'Original preparation • Fixed initial state • Dimensionless finite reference',fontsize=9)
    fig.tight_layout(rect=(0,.05,1,1));fig.savefig(ROOT/'03_evolving_metric_pulse.png',dpi=170);plt.close(fig)
    with (ROOT/'joint_response.csv').open('w',newline='') as f:
        writer=csv.writer(f);writer.writerow(['frequency_over_H0','covariance_response','metric_contact','net_nn','net_n_expansion','net_expansion_expansion'])
        for w in np.linspace(0,.9*locality['first_pair_pole'],201):
            c=float(analytic_response(d,w));k=c+contact
            writer.writerow([w,c,contact,k,-k,k])
    out=dict(study='IHD-WEB-028',
        scope='Coarse joint lapse and expansion response in a finite stationary reference of the inherited canonical dispersion. No cosmological fit.',
        conventions=dict(source='delta H=-f_A O_A',channels=['eta=delta lapse','xi=delta coordinate expansion / H'],
                         units='hbar=H0=Vc=a=1',state='Frozen adiabatic reference with the original invariant mode weights; not the actual evolved squeezed state.'),
        reference=dict(q=d['q'].tolist(),mu=d['mu'].tolist(),omega=d['omega'].tolist(),alpha=alpha,energy=d['energy'],volume=d['volume']),
        symbolic_checks=checks,independent_errors=errors,matching=summary,
        joint_static_matrix=(net*np.array([[1.,-1.],[-1.,1.]])).tolist(),
        conserved_energy_noise=noise,
        evolving_lapse_pulse=pulse,
        disposition='The inherited response is an expansion channel with a rank-one joint metric block. It cannot be represented by C2 alone. A local expansion-trace operator is identified conditionally, while native C2, physical normalization and coupled perturbations remain open.')
    (ROOT/'results.json').write_text(json.dumps(out,indent=2)+'\n')
    return out


if __name__=='__main__':print(json.dumps(run(),indent=2))
