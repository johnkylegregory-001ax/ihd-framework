"""WEB023: finite expanding local-field diagnostic, not a native IHD source.

The recovered SPR003 parameters and active IHD background are unchanged.
Spatial mode counting and metric stress are tested without an abundance fit.
All numerics use hbar=c=H0=1; densities have no asserted physical normalization.
"""
from pathlib import Path
import sys, json, csv
from collections import Counter
from itertools import product
import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp, quad
from scipy.linalg import eigvalsh
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'vendor'))
from ihd_observation_extensions import IHDBackground
from local_parent import LocalParent

BG=IHDBackground(0.307546469,'active_theory',Llog=73.947406464)
MODEL=LocalParent()
D=np.diag([1.,MODEL.v**2])
M=np.array([[MODEL.mq2,MODEL.g],[MODEL.g,MODEL.mx2]])
I2=np.eye(2)
J=np.block([[np.zeros((2,2)),I2],[-I2,np.zeros((2,2))]])

def background(N):
    z=max(0.,np.exp(-N)-1.)
    h,hz=BG.E_and_derivative(z)
    eh=(1+z)*hz/h
    delta=np.sqrt(BG.alpha/(BG.alpha+h*h))
    fi=BG.F(delta)
    deltap=delta*(1-delta*delta)*eh
    fip=-(1/(1-delta*delta)+1)*deltap/BG.Llog
    return dict(H=h,epsilon_H=eh,F_I=fi,w_I=-1-fip/(3*fi))

def symbolic_checks():
    a,h,hd,Vc=sp.symbols('a H Hdot Vc',positive=True)
    x,c,z=sp.symbols('X C Z',real=True)
    f=sp.Function('K')(a,h)
    fa,fh=sp.diff(f,a),sp.diff(f,h)
    vol=Vc*a**3
    velocities={a:a*h,h:hd,x:2*c+3*h*x,c:z-f*x,z:-2*f*c-3*h*z}
    dot=lambda e:sum(sp.diff(e,q)*v for q,v in velocities.items())
    rho=(z+(f-h*fh)*x)/(2*vol)
    press=(z-f*x)/(2*vol)-a*fa*x/(6*vol)+dot(fh*x)/(6*vol)
    checks={'general_homogeneous_metric_conservation':dot(rho)+3*h*(rho+press)}
    q,p,qd=sp.symbols('Q P Qdot',real=True)
    b=3*h/2
    lag=((qd-b*q)**2-f*q*q)/2
    ham=(p*qd-lag).subs(qd,p+b*q)
    checks['canonical_transform_hamiltonian']=ham-((p*p+f*q*q)/2+b*q*p)
    qdd=(-f*q-b*p)+3*hd*q/2+b*(p+b*q)
    checks['transformed_second_order_frequency']=qdd+(f-b*b-3*hd/2)*q
    # H-dependent interaction, with independent cross-covariance C12,C21.
    r,c12,c21=sp.symbols('R C12 C21',real=True)
    g=sp.Function('g')(h); gh=sp.diff(g,h)
    dr=c12+c21+3*h*r
    ri=(g-h*gh)*r/vol
    pi=-g*r/vol+(sp.diff(gh,h)*hd*r+gh*dr)/(3*vol)
    dri=sp.diff(ri,a)*a*h+sp.diff(ri,h)*hd+sp.diff(ri,r)*dr
    checks['interaction_full_stress_balance']=dri+3*h*(ri+pi)-g*(c12+c21)/vol
    kin,grad,pot=sp.symbols('kin grad pot',nonnegative=True)
    w=(kin-grad/3-pot)/(kin+grad+pot)
    checks['pressure_budget_identity']=1+w-2*(kin+grad/3)/(kin+grad+pot)
    lam,nu=sp.symbols('Lambda nu',positive=True)
    rad=nu*lam**4/(8*sp.pi**2)
    flux=h*nu*lam**4/(2*sp.pi**2)
    checks['moving_window_radiation_control']=3*h*(rad+rad/3)-flux
    ans={k:bool(sp.simplify(v)==0) for k,v in checks.items()}
    assert all(ans.values()),ans
    return ans

def action_variation_check():
    """Off-shell finite variation of the physical-field action, independently
    testing lapse and scale-factor derivatives, including an H-dependent g.
    This fixture is not the numerical cosmological model.
    """
    def data(t):
        a=np.exp(.2*t+.03*t*t); h=.2+.06*t; hd=.06
        phi=np.array([.7*np.cos(.8*t)+.2*np.sin(.3*t),
                      .5*np.sin(.6*t)+.4*np.cos(1.1*t)])
        vel=np.array([-.56*np.sin(.8*t)+.06*np.cos(.3*t),
                       .3*np.cos(.6*t)-.44*np.sin(1.1*t)])
        bump=(1-t*t)**3; bumpdot=-6*t*(1-t*t)**2
        return a,h,hd,phi,vel,bump,bumpdot
    def matrices(a,h):
        grad=(1.3/a)**2*D
        g=.4+.07*h*h
        K=grad+np.array([[4.,g],[g,5.]])
        KH=np.array([[0.,.14*h],[.14*h,0.]])
        return K,grad,KH
    def action(eps,kind):
        def integrand(t):
            a,h,hd,phi,vel,f,fd=data(t)
            lapse=1+eps*f if kind=='lapse' else 1.
            if kind=='spatial': a*=np.exp(eps*f); h+=eps*fd
            h/=lapse; vel=vel/lapse
            K,_,_=matrices(a,h)
            return .5*lapse*a**3*(vel@vel-phi@K@phi)
        return quad(integrand,-1,1,epsabs=2e-12,epsrel=2e-12)[0]
    def prediction(t,kind):
        a,h,hd,phi,vel,f,fd=data(t); K,G,KH=matrices(a,h)
        rho=.5*(vel@vel+phi@(K-h*KH)@phi)
        dotKH=np.array([[0.,.14*hd],[.14*hd,0.]])
        press=.5*(vel@vel-phi@K@phi)+(phi@G@phi)/3
        press+=(3*h*(phi@KH@phi)+2*(vel@KH@phi)+phi@dotKH@phi)/6
        return a**3*f*(-rho if kind=='lapse' else 3*press)
    result={}
    eps=2e-4
    for kind in ['lapse','spatial']:
        finite=(-action(2*eps,kind)+8*action(eps,kind)-8*action(-eps,kind)+action(-2*eps,kind))/(12*eps)
        exact=quad(lambda t:prediction(t,kind),-1,1,epsabs=2e-12,epsrel=2e-12)[0]
        err=abs(finite-exact)/max(1.,abs(exact))
        assert err<2e-8,(kind,err)
        result[kind]={'action_derivative':finite,'stress_integral':exact,'scaled_error':err}
    return result

def mode_shells(radius=3):
    counts=Counter(sum(i*i for i in n) for n in product(range(-radius,radius+1),repeat=3)
                   if sum(i*i for i in n)<=radius*radius)
    rows=[(n,counts[n]) for n in sorted(counts)]
    # One real k=0 mode and two real sine/cosine modes per nonzero pair.
    vectors=[n for n in product(range(-radius,radius+1),repeat=3) if sum(i*i for i in n)<=radius*radius]
    representatives=[n for n in vectors if n!=(0,0,0) and next(i for i in n if i)!=abs(next(i for i in n if i))]
    assert len(vectors)==1+2*len(representatives)
    return np.array([n for n,d in rows],float),np.array([d for n,d in rows],float)

def evolution():
    shell,deg=mode_shells(); ns=len(shell); a0=.25; N0=np.log(a0)
    nodes=np.linspace(N0,0,161); volume_comoving=(2*np.pi)**3
    def kval(a):return shell[:,None,None]*D[None,:,:]/a**2+M[None,:,:]
    K0=kval(a0); omega=np.sqrt(np.diagonal(K0,axis1=1,axis2=2))
    weights=np.array([.5,.8])
    sigma0=np.zeros((ns,4,4))
    for j in range(2):
        sigma0[:,j,j]=weights[j]/omega[:,j]
        sigma0[:,j+2,j+2]=weights[j]*omega[:,j]
    def generator(N,physical=False):
        a=np.exp(N); h=background(N)['H']; K=kval(a)
        A=np.zeros((ns,4,4))
        if physical:
            A[:,:2,2:]=I2/a**3; A[:,2:,:2]=-a**3*K
        else:
            A[:,:2,:2]=1.5*h*I2; A[:,:2,2:]=I2
            A[:,2:,:2]=-K; A[:,2:,2:]=-1.5*h*I2
        return A/h
    def rhs(N,y):
        S=y[:16*ns].reshape(ns,4,4)
        ds=generator(N)@S
        sigma=S@sigma0@np.swapaxes(S,-1,-2)
        X=sigma[:,:2,:2]; Z=sigma[:,2:,2:]
        G=shell[:,None,None]*D[None,:,:]/np.exp(2*N)
        # Accumulated pressure work: dW/dln(a)=3 V p for each real mode.
        pnum=.5*np.trace(Z-(M[None,:,:]+G/3)@X,axis1=1,axis2=2)
        return np.r_[ds.ravel(),3*pnum]
    init=np.r_[np.broadcast_to(np.eye(4),(ns,4,4)).copy().ravel(),np.zeros(ns)]
    sol=solve_ivp(rhs,(N0,0.),init,t_eval=nodes,method='DOP853',rtol=2e-11,atol=2e-13)
    assert sol.success,sol.message
    S=sol.y[:16*ns].T.reshape(-1,ns,4,4)
    sig=S@sigma0[None,:,:,:]@np.swapaxes(S,-1,-2)
    # Independent canonical phi,pi equations with no Hubble mixing block.
    direct=solve_ivp(lambda n,y:(generator(n,True)@y.reshape(ns,4,4)).ravel(),
       (N0,0),init[:16*ns],t_eval=nodes,method='DOP853',rtol=2e-11,atol=2e-13)
    assert direct.success,direct.message
    Sp=direct.y.T.reshape(-1,ns,4,4)
    Ti=np.diag([a0**-1.5]*2+[a0**1.5]*2)
    mapped=[]
    for n,s in zip(nodes,Sp):
        a=np.exp(n); T=np.diag([a**1.5]*2+[a**-1.5]*2)
        mapped.append(T@s@Ti)
    mapped=np.array(mapped)
    transform_error=float(np.max(abs(S-mapped))/max(1,np.max(abs(S))))
    symplectic_error=float(np.max(abs(np.swapaxes(S,-1,-2)@J@S-J)))
    uncertainty_min=float(np.min(np.linalg.eigvalsh(sig+.5j*J)))
    e0=.5*np.trace(sigma0[:,2:,2:]+K0@sigma0[:,:2,:2],axis1=1,axis2=2)
    rows=[]; max_identity=0.; max_sector=0.; max_integrated=0.; max_budget=0.
    max_drop=0.; max_int=0.
    for i,N in enumerate(nodes):
        a=np.exp(N); h=background(N)['H']; V=volume_comoving*a**3
        K=kval(a); G=K-M; sigma=sig[i]
        X=sigma[:,:2,:2]; C=sigma[:,:2,2:]; Z=sigma[:,2:,2:]
        ds=generator(N)*h@sigma+sigma@np.swapaxes(generator(N)*h,-1,-2)
        xd=ds[:,:2,:2]; zd=ds[:,2:,2:]; kd=-2*h*G
        tr=lambda m:np.trace(m,axis1=-2,axis2=-1)
        enum=.5*tr(Z+K@X); pnum=.5*tr(Z-(M+G/3)@X)
        rhodotnum=.5*tr(zd+kd@X+K@xd)-3*h*enum
        residual=rhodotnum+3*h*(enum+pnum)
        max_identity=max(max_identity,float(np.max(abs(residual)/(h*enum))))
        integrated=enum+sol.y[16*ns:,i]-e0
        max_integrated=max(max_integrated,float(np.max(abs(integrated)/e0)))
        ri=MODEL.g*X[:,0,1]; pi=-ri
        q1=-MODEL.g*C[:,1,0]; q2=-MODEL.g*C[:,0,1]
        qi=MODEL.g*(C[:,0,1]+C[:,1,0])
        # Independent sector derivative check, excluding the interaction piece.
        r1=.5*(Z[:,0,0]+K[:,0,0]*X[:,0,0]); r2=enum-ri-r1
        p1=.5*(Z[:,0,0]-(M[0,0]+G[:,0,0]/3)*X[:,0,0]); p2=pnum-pi-p1
        d1=.5*(zd[:,0,0]+kd[:,0,0]*X[:,0,0]+K[:,0,0]*xd[:,0,0])-3*h*r1
        d2=.5*(zd[:,1,1]+kd[:,1,1]*X[:,1,1]+K[:,1,1]*xd[:,1,1])-3*h*r2
        di=MODEL.g*xd[:,0,1]-3*h*ri
        sr=np.array([d1+3*h*(r1+p1)-q1,d2+3*h*(r2+p2)-q2,di+3*h*(ri+pi)-qi])
        max_sector=max(max_sector,float(np.max(abs(sr)/(h*enum))))
        total=lambda value:float(deg@value/V)
        rho=total(enum); pressure=total(pnum); kinet=total(.5*tr(Z)); grad=total(.5*tr(G@X))
        mass=total(.5*tr(M@X)); w=pressure/rho
        max_budget=max(max_budget,abs(1+w-2*(kinet+grad/3)/rho))
        dropped=abs(total(q1+q2))/(h*rho)
        max_drop=max(max_drop,dropped); max_int=max(max_int,abs(total(ri))/rho)
        pos=shell>0
        nonzero_w=float(deg[pos]@pnum[pos]/(deg[pos]@enum[pos]))
        rows.append(dict(N=float(N),a=a,z=1/a-1,H=h,rho=rho,p=pressure,w=w,
          w_I=background(N)['w_I'],rho_field1=total(r1),rho_field2=total(r2),rho_interaction=total(ri),
          p_interaction=total(pi),Q_field1=total(q1),Q_field2=total(q2),Q_interaction=total(qi),
          kinetic_fraction=kinet/rho,gradient_fraction=grad/rho,mass_fraction=mass/rho,
          nonzero_band_w=nonzero_w,zero_mode_energy_fraction=float(enum[0]/(deg@enum)),
          omitted_interaction_residual_over_Hrho=dropped))
    assert transform_error<2e-8,transform_error
    assert symplectic_error<2e-8,symplectic_error
    assert uncertainty_min>-2e-8,uncertainty_min
    assert max_integrated<2e-8,max_integrated
    assert max_identity<2e-12 and max_sector<2e-12 and max_budget<2e-12
    diagnostics=dict(independent_canonical_transform_scaled_error=transform_error,
      max_symplectic_defect=symplectic_error,minimum_quantum_uncertainty_eigenvalue=uncertainty_min,
      max_total_local_balance_over_Hrho=max_identity,max_sector_balance_over_Hrho=max_sector,
      max_integrated_pressure_work_relative_error=max_integrated,max_pressure_budget_identity_error=max_budget,
      max_omitted_interaction_residual_over_Hrho=max_drop,max_abs_interaction_energy_fraction=max_int,
      physical_real_modes_per_field=int(sum(deg)),internal_field_components=2,
      total_real_oscillators=int(2*sum(deg)),includes_spatial_zero_mode=True,
      initial_weights=weights.tolist(),volume_comoving=volume_comoving,
      a_initial=a0,a_final=1.,rho_final_over_initial=rows[-1]['rho']/rows[0]['rho'])
    return rows,diagnostics,[{'k_squared':int(n),'degeneracy':int(d)} for n,d in zip(shell,deg)]

def pressure_gate():
    wi=background(0)['w_I']; budget=(1+wi)/2
    # Positive local stress: min generalized gradient ratio for a fixed p.
    invsqrtD=np.diag(1/np.sqrt(np.diag(D)))
    mu=float(np.linalg.eigvalsh(invsqrtD@M@invsqrtD)[-1])
    allow=3*budget
    pcrit=float(np.sqrt(mu*allow/(1-allow)))
    samples=np.geomspace(.001,30,241)
    bound=-1+(2/3)*samples**2/(samples**2+mu)
    direct=np.array([-1+2*eigvalsh(p*p*D,p*p*D+M)[0]/3 for p in samples])
    err=float(max(abs(bound-direct))); assert err<2e-14,err
    return dict(w_I_today=wi,kinetic_plus_one_third_gradient_fraction_required=budget,
      kinetic_fraction_upper=budget,gradient_fraction_upper=3*budget,
      mass_fraction_lower=1-3*budget,mu_max_scaled=mu,p_max_for_possible_target=pcrit,
      nonzero_box_band_bound_today=float(-1+2/(3*(1+mu))),
      analytic_bound_vs_generalized_eigenvalue_error=err),samples,bound

def window_control():
    # Collisionless massless distribution with constant action weight nu.
    # A finite physical window is an open subsystem, not a vacuum prescription.
    nu=.8; cutoff=2.1; h=.7
    density=quad(lambda p:nu*p**3/(2*np.pi**2),0,cutoff)[0]
    pressure=density/3
    flux=h*nu*cutoff**4/(2*np.pi**2)
    error=abs(3*h*(density+pressure)-flux)
    assert error<2e-14
    return dict(rho=density,p=pressure,w=pressure/density,
      window_flux=flux,flux_over_Hrho=flux/(h*density),balance_error=error,
      effective_bookkeeping_w=(pressure-flux/(3*h))/density)

def write_csv(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def plots(rows,gate,momenta,bound):
    plt.rcParams.update({'font.size':13,'axes.spines.top':False,'axes.spines.right':False,
       'axes.titleweight':'bold','figure.facecolor':'white','savefig.facecolor':'white'})
    z=np.array([r['z'] for r in rows])
    fig,ax=plt.subplots(figsize=(7.3,5.2),layout='constrained')
    ax.plot(z,[r['w'] for r in rows],lw=2.8,color='#167b8c',label='Evolved local two-field state')
    ax.plot(z,[r['w_I'] for r in rows],lw=2.5,color='#a44226',label='Adopted IHD background target')
    ax.axhline(-1,color='#666666',lw=.8,ls=':')
    ax.set(xlim=(3,0),ylim=(-1.08,.48),xlabel='Redshift z  (evolution →)',ylabel='Total pressure / density,  w',
       title='Conservation closes; pressure does not match')
    ax.legend(loc='center left',frameon=False,fontsize=11)
    ax.text(.02,.98,'Prescribed IHD expansion • finite SPR003 diagnostic\nNo abundance fit • spatial zero mode included',
       transform=ax.transAxes,va='top',fontsize=10,color='#555555')
    ax.grid(alpha=.15)
    fig.savefig(ROOT/'01_expanding_stress_test.png',dpi=180);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.3,5.2),layout='constrained')
    ax.loglog(momenta,1+bound,color='#167b8c',lw=2.8,label='Lower bound for 1 + w at fixed momentum')
    target=1+gate['w_I_today']
    ax.axhline(target,color='#a44226',lw=2.4,label=f'IHD target today: 1 + w = {target:.5f}')
    ax.axvline(gate['p_max_for_possible_target'],color='#555555',ls=':',lw=1.4)
    ax.fill_between(momenta,1e-8,1+bound,color='#167b8c',alpha=.09)
    ax.set(xlim=(.001,30),ylim=(1e-7,1),xlabel='Physical momentum p / H₀  (c = 1)',
       ylabel='Departure from w = −1',title='A quantitative target for the covariance')
    ax.legend(loc='lower right',fontsize=10,frameon=False)
    ax.text(.02,.98,'Constant positive mass matrix; inherited scaled coefficients\nShaded region excluded by positive local stress',
       transform=ax.transAxes,va='top',fontsize=10,color='#555555')
    ax.annotate(f'p ≈ {gate["p_max_for_possible_target"]:.3f} H₀',
       xy=(gate['p_max_for_possible_target'],target),xytext=(.38,.49),textcoords='axes fraction',
       arrowprops={'arrowstyle':'-','color':'#555555'},fontsize=11)
    ax.grid(alpha=.12,which='both')
    fig.savefig(ROOT/'02_covariance_pressure_gate.png',dpi=180);plt.close(fig)

def run():
    symbols=symbolic_checks(); metric=action_variation_check()
    rows,numerical,shells=evolution(); gate,p,bound=pressure_gate(); window=window_control()
    write_csv('expanding_stress.csv',rows);write_csv('mode_shells.csv',shells)
    write_csv('pressure_bound.csv',[{'p_over_H0':float(k),'w_min':float(w)} for k,w in zip(p,bound)])
    plots(rows,gate,p,bound)
    results={'study':'IHD-WEB-023','date':'2026-12-11','symbolic_checks':symbols,
      'independent_action_variation':metric,'evolution_checks':numerical,
      'initial_state':rows[0],'final_state':rows[-1],'pressure_gate':gate,
      'moving_window_control':window,'model':{'mQ_squared':MODEL.mq2,'mX_squared':MODEL.mx2,
       'v':MODEL.v,'g':MODEL.g,'active_H0_km_s_Mpc':67.8134755,'alpha':BG.alpha,
       'frequency_unit_assumption':'SPR003 frequency unit identified with H0 for this diagnostic; not derived from native IHD',
       'normalization':'hbar=c=H0=1; finite diagnostic, no asserted IHD abundance'}}
    (ROOT/'results.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps(results,indent=2));return results

if __name__=='__main__':run()
