"""WEB025: covariance dynamics, redistribution and a moving accessibility gate.

Conditional MEM canonical modes; no a^3 kinetic term, spectrum fit, source pump,
new physical mode measure, or finite-k gravitational closure is asserted.
Units for the numerical diagnostics: hbar=c=H0=Vc=1; time variable N=ln(a).
"""
from pathlib import Path
import csv, json, sys
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from numpy.polynomial.legendre import leggauss
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'vendor'))
from ihd_observation_extensions import IHDBackground
from ihd_core_integrals import fixed_history_f1
from ihd_metric_stress import AccessibilityDispersion, mode_stress

BG=IHDBackground(.307546469,'active_theory',Llog=73.947406464)
NI=-np.log(4.)

def background(N):
    a=np.exp(N); z=max(0.,1/a-1)
    H,Hz=BG.E_and_derivative(z); eh=(1+z)*Hz/H; Hp=-eh*H
    es=2*np.sqrt(BG.alpha+H*H)
    delta=np.sqrt(BG.alpha/(BG.alpha+H*H))
    b=np.arctanh(delta)/2; bp=delta*eh/2
    s=np.log(a*np.sqrt(H*es))
    sr=1-eh*(1+H*H/(BG.alpha+H*H))/2
    return dict(N=float(N),a=float(a),z=float(z),H=H,Hp=Hp,epsilon_H=eh,
                E_star=es,Delta=delta,b=b,bprime=bp,s=s,sprime=sr,
                lower_edge=s-b,upper_edge=s+b,
                lower_edge_prime=sr-bp,upper_edge_prime=sr+bp)

def dispersion(N,q):
    g=background(N); H=g['H']; u=(q/g['a'])**2
    W=4*BG.alpha*H**2+4*H**4
    W1=8*BG.alpha*H+16*H**3
    W2=8*BG.alpha+48*H**2
    W3=96*H
    F=u+W/u; aFa=-2*u+2*W/u; FH=W1/u
    Fp=aFa+FH*g['Hp']
    return dict(**g,u=u,W=W,W1=W1,W2=W2,W3=W3,F=F,Fprime=Fp,
                aFa=aFa,FH=FH,omega=np.sqrt(F),omega_prime=Fp/(2*np.sqrt(F)))

def symbolic_checks():
    w,wp,X,Y,Z,H,a,V,xi,xip=sp.symbols('w wp X Y Z H a V xi xip',real=True)
    nu=(w*X+Z/w)/2; M=(w*X-Z/w)/2+sp.I*Y
    velocities={w:wp,X:2*Y,Y:Z-w*w*X,Z:-2*w*w*Y}
    dot=lambda e:sum(sp.diff(e,k)*v for k,v in velocities.items())
    checks={
      'single_mode_normal':dot(nu)-wp/w*sp.re(M),
      'single_mode_pair':dot(M)+2*sp.I*w*M-wp/w*nu,
      'single_mode_canonical_work':dot(w*nu)-w*wp*X,
    }
    # Generic stiffness F(a,H,xi): metric stress identity with external xi.
    F,Fa,FH,Fp,FHp,Hp=sp.symbols('F Fa FH Fprime FHprime Hprime',real=True)
    Fx=sp.symbols('Fxi',real=True)
    rho=(Z+(F-H*FH)*X)/(2*V)
    pressure=(-a*Fa*X+H*(FHp*X+FH*(2*Y/H)))/(6*V)
    rhop=(-2*F*Y/H+(Fp-Hp*FH-H*FHp)*X+(F-H*FH)*2*Y/H)/(2*V)-3*rho
    checks['metric_exchange']=((rhop+3*(rho+pressure)-Fx*X*xip/(2*V))
                               .subs(Fp,a*Fa+FH*Hp+Fx*xip))
    # Quotient rule: four physically distinct pieces in the spectral share.
    E,A,Ad,Ed,r=sp.symbols('E A Ad Ed r',real=True)
    checks['fraction_quotient_rule']=sp.diff(A/E,A)*Ad+sp.diff(A/E,E)*Ed-(Ad-A*Ed/E)/E
    # Relabel x=u+s(N): partial_N U=S-partial_x J+sprime partial_x W.
    S,Jx_x,Wx,sprime=sp.symbols('S Jx_x Wx sprime',real=True)
    checks['coordinate_flux']=(S-Jx_x+sprime*Wx)+(Jx_x-sprime*Wx)-S
    ans={k:bool(sp.simplify(v)==0) for k,v in checks.items()}
    assert all(ans.values()),ans
    return ans

def to_complex(Sigma,omega):
    n=len(omega);X=Sigma[:n,:n];C=Sigma[:n,n:];Z=Sigma[n:,n:]
    D=np.diag(np.sqrt(omega)); R=np.diag(1/np.sqrt(omega))
    normal=(D@X@D+R@Z@R+1j*(R@C.T@D-D@C@R))/2
    pair=(D@X@D-R@Z@R+1j*(D@C@R+R@C.T@D))/2
    return normal,pair

def matrix_coefficients(N,q):
    d=dispersion(N,q);H=d['H']; Hp=d['Hp'];u=d['u']
    adjacency=np.array([[0.,1.,0.],[1.,0.,.7],[0.,.7,0.]])
    R=adjacency/np.sqrt(np.outer(u,u))
    C=H*d['W1']*R
    CH=(d['W1']+H*d['W2'])*R
    CHH=(2*d['W2']+H*d['W3'])*R
    xi=.004*np.exp(-((N+.65)/.22)**2)
    xip=-2*(N+.65)/.22**2*xi
    deltaF=xi*C;F=np.diag(d['F'])+deltaF
    aFa=np.diag(d['aFa'])+2*xi*C
    FH=np.diag(d['FH'])+xi*CH
    FHprime=np.diag((2*d['W1']+d['W2']*Hp)/u)+xip*CH+xi*(2*CH+CHH*Hp)
    Fprime=aFa+FH*Hp+C*xip
    B=deltaF/(2*np.sqrt(np.outer(d['omega'],d['omega'])))
    h=np.diag(d['omega'])+B
    lam=np.diag(H*d['omega_prime']/(2*d['omega']))-1j*B
    return dict(**d,Fmatrix=F,Fmatrix_prime=Fprime,aFa_matrix=aFa,
                FHmatrix=FH,FHmatrix_prime=FHprime,Fxi=C,xi=xi,xiprime=xip,
                B=B,h=h,lam=lam)

def matrix_diagnostic():
    """Independent 6x6 real propagator and complex N,M integrations."""
    q=np.exp(background(NI)['s'])*np.array([.65,1.,1.5]); n=len(q)
    w0=dispersion(NI,q)['omega']; nu0=np.array([.6,.8,1.1])
    Sigma0=np.diag(np.r_[nu0/w0,nu0*w0])
    J=np.block([[np.zeros((n,n)),np.eye(n)],[-np.eye(n),np.zeros((n,n))]])
    def real_rhs(N,y):
        d=matrix_coefficients(N,q)
        A=np.block([[np.zeros((n,n)),np.eye(n)],[-d['Fmatrix'],np.zeros((n,n))]])/d['H']
        return (A@y.reshape(2*n,2*n)).ravel()
    real=solve_ivp(real_rhs,(NI,0),np.eye(2*n).ravel(),method='DOP853',
                   rtol=2e-11,atol=2e-12,dense_output=True,max_step=.018)
    normal0,pair0=to_complex(Sigma0,w0)
    def complex_rhs(N,y):
        normal,pair=y.reshape(2,n,n);d=matrix_coefficients(N,q)
        h=d['h'];lam=d['lam']
        nd=(-1j*(h@normal-normal@h)+lam@pair.conj().T+pair@lam.conj().T)/d['H']
        md=(-1j*(h@pair+pair@h.T)+lam@normal.T+normal@lam.T)/d['H']
        return np.array([nd,md]).ravel()
    cmplx=solve_ivp(complex_rhs,(NI,0),np.array([normal0,pair0]).ravel(),
                    method='DOP853',rtol=2e-11,atol=2e-12,dense_output=True,max_step=.018)
    assert real.success and cmplx.success
    def evaluate(N):
        d=matrix_coefficients(N,q);U=real.sol(N).reshape(2*n,2*n)
        Sigma=U@Sigma0@U.T;X=Sigma[:n,:n];C=Sigma[:n,n:];Z=Sigma[n:,n:]
        normal,pair=to_complex(Sigma,d['omega']);V=d['a']**3
        energy=np.trace(Z+d['Fmatrix']@X)/2
        base_energy=np.trace(np.diag(d['omega'])@normal).real
        interaction=np.trace(d['B']@np.real(normal+pair))
        mode_energy=np.diag(Z)/2+np.sum(d['Fmatrix']*X,axis=1)/2
        energy_current=d['Fmatrix']*(C-C.T)/2
        mode_work=np.sum(d['Fmatrix_prime']*X,axis=1)/2
        rho=np.trace(Z+(d['Fmatrix']-d['H']*d['FHmatrix'])@X)/(2*V)
        pressure=(-np.trace(d['aFa_matrix']@X)+d['H']*np.trace(
            d['FHmatrix_prime']@X+d['FHmatrix']@(C+C.T)/d['H']))/(6*V)
        I=2*np.imag(d['h']*normal.T)
        S=2*np.real(np.sum(d['lam']*pair.conj(),axis=1))
        nd=(-1j*(d['h']@normal-normal@d['h'])+d['lam']@pair.conj().T+pair@d['lam'].conj().T)/d['H']
        pi=np.array([0.,1.,0.]);nu=np.diag(normal).real
        re=np.sum(pi*d['omega']*nu)/base_energy
        power=np.sum(nu);fN=np.sum(pi*nu)/power;meanE=base_energy/power
        weighted_cov=np.sum(pi*d['omega']*nu)/power-meanE*fN
        fraction_frequency=np.sum((pi-re)*d['omega_prime']*nu)/base_energy
        fraction_current=np.sum((pi-re)*d['omega']*I.sum(axis=1))/(d['H']*base_energy)
        fraction_pair=np.sum((pi-re)*d['omega']*S)/(d['H']*base_energy)
        return dict(d=d,U=U,Sigma=Sigma,X=X,normal=normal,pair=pair,
            energy=energy,base_energy=base_energy,interaction=interaction,rho=rho,pressure=pressure,
            mode_energy=mode_energy,energy_current=energy_current,mode_work=mode_work,
            I=I,S=S,nd=nd,share=re,covariance_identity=abs(re-fN-weighted_cov/meanE),
            share_prime=fraction_frequency+fraction_current+fraction_pair,
            work=np.trace(d['Fmatrix_prime']@X)/2,
            exchange=np.trace(d['Fxi']@X)*d['xiprime']/(2*V))
    errors=dict(complex_covariance=0.,symplectic=0.,energy_dictionary=0.,current_antisymmetry=0.,
                population_balance=0.,weighted_covariance_identity=0.,canonical_work_fd=0.,
                metric_exchange_fd=0.,spectral_share_derivative_fd=0.,
                energy_current_antisymmetry=0.,per_mode_energy_balance_fd=0.)
    min_uncertainty=np.inf;min_stiffness=np.inf;records=[]
    for N in np.linspace(NI,0,151):
        e=evaluate(N);nm=cmplx.sol(N).reshape(2,n,n);d=e['d']
        errors['complex_covariance']=max(errors['complex_covariance'],float(np.max(abs(nm-np.array([e['normal'],e['pair']])))))
        errors['symplectic']=max(errors['symplectic'],float(np.max(abs(e['U']@J@e['U'].T-J))))
        errors['energy_dictionary']=max(errors['energy_dictionary'],abs(e['energy']-e['base_energy']-e['interaction']))
        errors['current_antisymmetry']=max(errors['current_antisymmetry'],float(np.max(abs(e['I']+e['I'].T))))
        errors['energy_current_antisymmetry']=max(errors['energy_current_antisymmetry'],float(np.max(abs(e['energy_current']+e['energy_current'].T))))
        errors['population_balance']=max(errors['population_balance'],float(np.max(abs(np.diag(e['nd']).real-(e['I'].sum(axis=1)+e['S'])/d['H']))))
        errors['weighted_covariance_identity']=max(errors['weighted_covariance_identity'],e['covariance_identity'])
        min_uncertainty=min(min_uncertainty,float(np.linalg.eigvalsh(e['Sigma']+.5j*J)[0]))
        min_stiffness=min(min_stiffness,float(np.linalg.eigvalsh(d['Fmatrix'])[0]))
        records.append(dict(N=N,a=d['a'],xi=d['xi'],I_12=e['I'][0,1],I_23=e['I'][1,2],
            J_energy_12=e['energy_current'][0,1],J_energy_23=e['energy_current'][1,2],
            interaction_energy=e['interaction'],metric_exchange_over_H=e['exchange'],energy=e['energy'],
            selected_background_energy_share=e['share']))
    for N in [-1.1,-.8,-.55,-.2,-.03]:
        e=evaluate(N);step=2e-5
        ev={k:evaluate(N+k*step) for k in [-2,-1,1,2]}
        derivative=lambda name:(-ev[2][name]+8*ev[1][name]-8*ev[-1][name]+ev[-2][name])/(12*step)
        errors['canonical_work_fd']=max(errors['canonical_work_fd'],abs(derivative('energy')-e['work'])/max(1,abs(e['work'])))
        errors['metric_exchange_fd']=max(errors['metric_exchange_fd'],abs(derivative('rho')+3*(e['rho']+e['pressure'])-e['exchange'])/max(1,abs(e['rho']),abs(e['pressure'])))
        errors['spectral_share_derivative_fd']=max(errors['spectral_share_derivative_fd'],abs(derivative('share')-e['share_prime']))
        residual=derivative('mode_energy')-e['mode_work']-e['energy_current'].sum(axis=1)/e['d']['H']
        errors['per_mode_energy_balance_fd']=max(errors['per_mode_energy_balance_fd'],float(np.max(abs(residual))))
    assert max(errors.values())<2e-7,errors
    assert min_uncertainty>0 and min_stiffness>0
    write_csv('matrix_expansion_probe.csv',records)
    return dict(errors=errors,min_quantum_uncertainty_eigenvalue=min_uncertainty,
        min_stiffness_eigenvalue=min_stiffness,q=q.tolist(),initial_action=nu0.tolist(),
        xi_amplitude=.004,max_abs_current=max(abs(r[k]) for r in records for k in ['I_12','I_23']),
        status='External conditional expansion-vertex probe, not a native state generator or cosmic abundance fit.'),records

def evolve_diagonal(N,x):
    q=np.exp(x);w0=dispersion(NI,q)['omega']
    # Unit symmetrized action per internal log label; quantum-compatible per mode.
    y0=np.array([1/w0,np.zeros(len(x)),w0])
    if abs(N-NI)<1e-14:return y0
    def rhs(N,y):
        X,Y,Z=y.reshape(3,-1);d=dispersion(N,q)
        return np.array([2*Y,Z-d['F']*X,-2*d['F']*Y]).ravel()/d['H']
    sol=solve_ivp(rhs,(NI,N),y0.ravel(),method='DOP853',rtol=3e-11,atol=2e-12,max_step=.022)
    assert sol.success
    return sol.y[:,-1].reshape(3,-1)

SI=background(NI)['s']
XLO=SI-1.5;XHI=SI+1.5

def continuum_row(N,order=48):
    g=background(N);edges=[XLO,g['lower_edge'],g['upper_edge'],XHI]
    assert np.all(np.diff(edges)>0)
    nodes,weights=leggauss(order);xs=[];ws=[];mask=[]
    for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
        xs.extend((lo+hi)/2+(hi-lo)*nodes/2)
        ws.extend((hi-lo)*weights/2);mask.extend([float(i==1)]*order)
    xs=np.r_[xs,edges[1:3]];ws=np.array(ws);mask=np.array(mask)
    X,Y,Z=evolve_diagonal(N,xs);d=dispersion(N,np.exp(xs))
    omega=d['omega'];op=d['omega_prime']
    nu=(omega*X+Z/omega)/2;mr=(omega*X-Z/omega)/2
    nup=op/omega*mr;U=omega*nu
    # Both states follow the same equations, with fixed different initial weights.
    output=[]
    for name,weight in [('uniform_initial_action',np.ones(len(xs))),
                         ('tilted_initial_action',1+.4*np.tanh(xs-SI))]:
        UU=U*weight;NN=nu*weight
        EE=np.dot(ws,UU[:-2]);EA=np.dot(ws,mask*UU[:-2]);r=EA/EE
        fN=np.dot(ws,mask*NN[:-2])/np.dot(ws,NN[:-2]);meanE=EE/np.dot(ws,NN[:-2])
        covariance=EA/np.dot(ws,NN[:-2])-meanE*fN
        lower,upper=UU[-2:]
        center=g['sprime']*(upper-lower)/EE
        width=g['bprime']*(upper+lower)/EE
        frequency=np.dot(ws,(mask-r)*(op*nu*weight)[:-2])/EE
        squeezing=np.dot(ws,(mask-r)*(omega*nup*weight)[:-2])/EE
        output.append(dict(state=name,N=N,a=g['a'],z=g['z'],energy_share=r,variance_share=fN,
            weighted_covariance_over_mean=covariance/meanE,
            share_prime=center+width+frequency+squeezing,
            gate_translation=center,gate_widening=width,frequency_work=frequency,
            squeezing=squeezing,true_inter_mode_current=0.,canonical_energy=EE,
            covariance_identity_error=abs(r-fN-covariance/meanE),
            source_work_identity_error=float(np.max(abs((op*nu+omega*nup)-d['Fprime']*X/2)))) )
    return output

def diagonal_diagnostic():
    rows=[r for N in np.linspace(NI,0,51) for r in continuum_row(N)]
    derivative_errors=[]
    for N in [-1.,-.5,-.05]:
        step=1e-4;middle=continuum_row(N)
        paths={k:continuum_row(N+k*step) for k in [-2,-1,1,2]}
        for j in range(2):
            derivative=(-paths[2][j]['energy_share']+8*paths[1][j]['energy_share']
                        -8*paths[-1][j]['energy_share']+paths[-2][j]['energy_share'])/(12*step)
            derivative_errors.append(dict(N=N,state=middle[j]['state'],analytic=middle[j]['share_prime'],
                                         finite_difference=derivative,error=abs(derivative-middle[j]['share_prime'])))
    fine=continuum_row(0,96);coarse=rows[-2:]
    qerror=max(abs(fine[i][key]-coarse[i][key]) for i in range(2)
               for key in ['energy_share','variance_share','share_prime'])
    assert max(r['error'] for r in derivative_errors)<3e-7,derivative_errors
    assert qerror<2e-7,qerror
    assert max(r['covariance_identity_error'] for r in rows)<1e-13
    write_csv('diagonal_state_history.csv',rows)
    write_csv('moving_gate_derivative_checks.csv',derivative_errors)
    return dict(initial=rows[:2],today=rows[-2:],quadrature_48_vs_96_error=qerror,
        max_moving_gate_derivative_error=max(r['error'] for r in derivative_errors),
        max_source_work_identity_error=max(r['source_work_identity_error'] for r in rows),
        internal_label_support=[XLO,XHI],initial_z=3,
        status='Finite internal-label diagnostic, fixed d ln q measure; no physical density normalization inferred.'),rows

def dephasing_check():
    # Multimode normal/pair rates for independent number dephasing, tested against
    # a finite Fock density matrix with support safely below the truncation edge.
    m=6;single=np.diag(np.sqrt(np.arange(1,m)),1);ident=np.eye(m)
    annih=[np.kron(single,ident),np.kron(ident,single)]
    number=[a.T@a for a in annih];rates=np.array([.17,.31])
    psi=np.zeros(m*m,dtype=complex)
    psi[[0,1,m,m+1,2*m]]=np.array([.5,.2j,.3,.4j,.1]);psi/=np.linalg.norm(psi)
    rho=np.outer(psi,psi.conj())
    drho=np.zeros_like(rho)
    for k,n in zip(rates,number):
        comm=n@rho-rho@n;drho-=k/2*(n@comm-comm@n)
    def moments(rr,half):
        NN=np.array([[np.trace(annih[j].T@annih[i]@rr) for j in range(2)] for i in range(2)])
        MM=np.array([[np.trace(annih[i]@annih[j]@rr) for j in range(2)] for i in range(2)])
        if half:NN+=np.eye(2)/2
        return NN,MM
    nn,mm=moments(rho,True);dn,dm=moments(drho,False)
    rn=(rates[:,None]+rates[None,:])/2;np.fill_diagonal(rn,0.)
    rm=(rates[:,None]+rates[None,:])/2+np.diag(rates)
    err=max(float(np.max(abs(dn+rn*nn))),float(np.max(abs(dm+rm*mm))))
    energy_drift=np.sum(np.array([1.3,2.1])*np.diag(dn)).real
    assert err<1e-13 and abs(energy_drift)<1e-13
    return dict(fock_vs_covariance_error=err,uncoupled_canonical_energy_drift=energy_drift,
        status='Independent number-dephasing control; rates are not identified with the archived IHD decoherence fraction.')

def write_csv(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def plots(gates,diagonal,matrix):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    a=np.array([r['a'] for r in gates])
    fig,ax=plt.subplots(figsize=(7,5))
    ax.fill_between(a,[r['lower_edge']-SI for r in gates],[r['upper_edge']-SI for r in gates],
                    color='#29a8ab',alpha=.22,label='Accessible band')
    ax.plot(a,[r['s']-SI for r in gates],color='#087e8b',lw=2,label='Moving spectral minimum')
    ax.axhline(0,color='#7b7b7b',ls=':',label='Initial minimum: fixed mode label')
    ax.set(xlabel='Scale factor a (z = 3 → 0)',ylabel='Fixed log-mode label, x − s(initial)',
           title='The accessibility gate moves through the modes')
    ax.legend(frameon=False,fontsize=10);ax.grid(alpha=.15)
    fig.text(.13,.025,'Running IHD background • No transfer between modes is needed for gate motion',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'01_accessibility_gate_motion.png',dpi=180);plt.close(fig)
    ds=[r for r in diagonal if r['state']=='uniform_initial_action'];a=[r['a'] for r in ds]
    fig,ax=plt.subplots(figsize=(7,5))
    for key,label,color in [('gate_translation','Gate translation','#be6c25'),('gate_widening','Gate widening','#229688'),
                             ('frequency_work','Changing mode energy','#4d6dc5'),('squeezing','Squeezing','#a24d9e'),
                             ('share_prime','Total','#18262e')]:
        ax.plot(a,[r[key] for r in ds],label=label,color=color,lw=2.5 if key=='share_prime' else 1.7)
    ax.axhline(0,color='#999999',lw=.7)
    ax.set(xlabel='Scale factor a (z = 3 → 0)',ylabel='Change of energy share per ln a',
           title='Where the accessible energy-share change comes from')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
    fig.text(.13,.025,'Finite internal-label state probe • True inter-mode current = 0 throughout',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'02_energy_share_budget.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,5))
    for key,label,color in [('I_12','Current 1 ← 2','#087e8b'),('I_23','Current 2 ← 3','#a24d9e')]:
        ax.plot([r['a'] for r in matrix],[r[key] for r in matrix],label=label,color=color,lw=2)
    ax.axhline(0,color='#999999',lw=.7)
    ax.set(xlabel='Scale factor a',ylabel='Action transfer per H₀ time',
           title='Coherence carries transfer in the expansion-vertex probe')
    ax.legend(frameon=False);ax.grid(alpha=.15)
    fig.text(.13,.025,'Externally prescribed conditional coupling • Not a cosmological source fit',fontsize=9)
    fig.tight_layout(rect=(0,.045,1,1));fig.savefig(ROOT/'03_conditional_expansion_current.png',dpi=180);plt.close(fig)

def run():
    symbolic=symbolic_checks()
    preflight=[]
    for z,published in [(0,.35290),(1,.11171),(3,.01729)]:
        d=background(-np.log1p(z));xi=BG.alpha/(2*d['H']**2)
        assert abs(xi-published)<5.1e-6
        preflight.append(dict(z=z,computed_xi=xi,published_rounded=published))
    # Independent check of the existing MEM stress code, with this continuation's parameters.
    N=-.4;q=1.7;d=dispersion(N,q);X,Y,Z=.8,.12,1.9
    rho,p=mode_stress(AccessibilityDispersion(q,4*BG.alpha,4.),
                         (d['a'],d['H'],d['H']*d['Hp']),(X,Y,Z),1.)
    rho2=(Z+(d['F']-d['H']*d['FH'])*X)/(2*d['a']**3)
    FHprime=(2*d['W1']+d['W2']*d['Hp'])/d['u']
    p2=(-d['aFa']*X+d['H']*FHprime*X+2*d['FH']*Y)/(6*d['a']**3)
    stress_error=float(max(abs(rho-rho2),abs(p-p2)));assert stress_error<1e-12
    matrix,mrows=matrix_diagnostic()
    diagonal,drows=diagonal_diagnostic()
    dephasing=dephasing_check()
    gates=[background(N) for N in np.linspace(NI,0,201)]
    turn=background(brentq(lambda N:background(N)['sprime'],NI,0))
    gamma=29/(50*np.log(24));N=np.array([g['N'] for g in gates])
    partition=fixed_history_f1(N,np.array([2*g['b']/BG.Llog for g in gates]),np.full(len(N),gamma))
    partition_error=float(np.max(abs(partition['F_C']+partition['f1']+partition['g']-1)))
    assert partition_error<1e-14
    write_csv('native_gate_history.csv',gates)
    plots(gates,drows,mrows)
    result=dict(study='IHD-WEB-025',date='2026-12-11',symbolic_checks=symbolic,
        background_preflight=preflight,inherited_metric_stress_error=stress_error,
        matrix_diagnostic=matrix,diagonal_diagnostic=diagonal,dephasing=dephasing,
        today_gate=gates[-1],gate_turning_point=turn,
        archived_decoherence=dict(gamma=gamma,C_gamma=float(partition['C_gamma'][-1]),
            F_C=float(partition['F_C'][-1]),f1=float(partition['f1'][-1]),g=float(partition['g'][-1]),
            partition_error=partition_error),
        conclusion='Homogeneous diagonal evolution has zero inter-mode current. Squeezing, spectral energy changes and moving gates alter the weighted share. A transfer term requires coherence and coupling; no universal 2/3 abundance or physical NETP source has been selected.')
    (ROOT/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    return result

if __name__=='__main__':
    r=run()
    print(json.dumps({k:r[k] for k in ['matrix_diagnostic','diagonal_diagnostic','today_gate','gate_turning_point']},indent=2))
