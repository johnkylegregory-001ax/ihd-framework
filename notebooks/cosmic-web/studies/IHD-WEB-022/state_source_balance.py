"""IHD-WEB-022: conditional expansion/state/source consistency constraints.

This computes necessary conditions for the MEM-005 canonical dictionary,
not an independently normalized IHD source or a fitted pumping model.
The active background is reused unchanged. Results have no asserted SI
abundance. Pure number dephasing is a control, not an IHD interaction.
"""
from pathlib import Path
import sys, json, csv
import numpy as np
import sympy as sp
from scipy.linalg import expm
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE/"vendor"))
from ihd_observation_extensions import IHDBackground
from ihd_metric_stress import AccessibilityDispersion, mode_stress
from local_parent import LocalParent

BG=IHDBackground(0.307546469,"active_theory",Llog=73.947406464)
H0=67.8134755

def background_row(z):
    h,hz=BG.E_and_derivative(z)
    eh=(1+z)*hz/h
    delta=np.sqrt(BG.alpha/(BG.alpha+h*h))
    fi=BG.F(delta); d=1-fi
    chip=(BG.alpha+h*h)/(BG.alpha+2*h*h)
    zeta=(BG.alpha+6*h*h)/(BG.alpha+2*h*h)
    deltap=delta*(1-delta*delta)*eh
    fip=-(1/(1-delta*delta)+1)*deltap/BG.Llog
    lower=3+d*(eh-chip)
    upper=5+d*(eh-2*chip)
    unsq=4+d*(eh-2*chip)
    return dict(z=float(z),a=1/(1+z),H_over_H0=h,H_km_s_Mpc=h*H0,
        epsilon_H=eh,Delta=delta,F_I=fi,d=d,chi_W=chip,zeta_W=zeta,
        Q_lower_over_H_epsilon=lower,Q_upper_over_H_epsilon=upper,
        Q_unsqueezed_over_H_epsilon=unsq,
        p_unsqueezed_over_epsilon=(1+2*d*(1-chip)-eh*d*zeta)/3,
        w_unsqueezed=(1+2*d*(1-chip)-eh*d*zeta)/(3*fi),
        w_I=-1-fip/(3*fi),p_I_over_epsilon=-fi-fip/3,
        accessibility_f=np.arctanh(delta)/BG.Llog,
        accessibility_fprime=delta*eh/BG.Llog)

def symbolic_checks():
    a,h,hd,k,e,r,v=sp.symbols("a h hd k e r v", positive=True)
    X,Y,Z,jx,jy,jz=sp.symbols("X Y Z jx jy jz", real=True)
    u=k*k/a**2; W=e*h*h+r*h**4; F=u+W/u; V=v*a**3
    Fa=sp.diff(F,a); FH=sp.diff(F,h)
    Fdot=Fa*a*h+FH*hd
    FHdot=sp.diff(FH,a)*a*h+sp.diff(FH,h)*hd
    eps=(Z+F*X)/(2*V);rho=(Z+(F-h*FH)*X)/(2*V)
    pold=(-a*Fa*X+FHdot*X+2*FH*Y)/(6*V)
    pfull=pold+FH*jx/(6*V)
    velocities={a:a*h,h:hd,X:2*Y+jx,Y:Z-F*X+jy,Z:-2*F*Y+jz}
    def dot(expr):return sum(sp.diff(expr,q)*dq for q,dq in velocities.items())
    qc=(jz+F*jx)/(2*V)
    residuals={
      "canonical_work_with_state_exchange":dot(eps)-(Fdot*X/(2*V)-3*h*eps+qc),
      "inherited_metric_operator_exchange":dot(rho)+3*h*(rho+pold)-(jz+(F-h*FH)*jx)/(2*V),
      "full_derivative_pressure_exchange":dot(rho)+3*h*(rho+pfull)-qc,
    }
    kk,ff=sp.symbols("kappa_deph F",positive=True)
    jxd=kk*(Z/ff-X);jzd=kk*(ff*X-Z);jyd=-2*kk*Y
    residuals["number_dephasing_zero_energy_moment"]=jzd+ff*jxd
    residuals["dephasing_covariance_determinant"]=Z*jxd+X*jzd-2*Y*jyd-kk*((Z/sp.sqrt(ff)-sp.sqrt(ff)*X)**2+4*Y**2)
    # Moment reduction independent of a particular mode list.
    ep,U,B,ww,w1,w2,ee,dd=sp.symbols("ep U B W W1 W2 epsilon_H d",positive=True)
    required=3*h*ep+2*h*U-(-ee*h*h*w1+2*h*ww)*B
    predicted=h*ep*(3+2*U/ep+dd*(ee-2*ww/(h*w1)))
    residuals["required_power_moment_reduction"]=(required-predicted).subs(B,ep*dd/(h*w1))
    pp=(2*U+(-2*ww+2*h*w1-ee*h*h*w2)*B)/3
    rhs=ep*(1+2*dd*(1-2*ww/(h*w1))-ee*dd*h*w2/w1)/3
    residuals["unsqueezed_pressure_reduction"]=(pp-rhs).subs({B:ep*dd/(h*w1),U:ep/2-ep*dd*ww/(h*w1)})
    result={name:bool(sp.simplify(expr)==0) for name,expr in residuals.items()}
    if not all(result.values()):raise AssertionError(result)
    return result

def finite_metric_check():
    """Independent central difference of inherited rho on a directed state path."""
    d=AccessibilityDispersion(2.4,4*BG.alpha,4.)
    a,h,hd=.8,1.4,-1.1
    v=2.3
    X,Y,Z=1.7,.2,2.8
    jx,jy,jz=.17,-.11,.31
    F=d.coefficients(a,h,hd)["F"]
    path=np.array([a*h,hd,2*Y+jx,Z-F*X+jy,-2*F*Y+jz])
    base=np.array([a,h,X,Y,Z])
    def density(s):
        aa,hh,xx,yy,zz=s
        return mode_stress(d,(aa,hh,hd),(xx,yy,zz),v)[0]
    step=2e-5
    deriv=(-density(base+2*step*path)+8*density(base+step*path)
           -8*density(base-step*path)+density(base-2*step*path))/(12*step)
    rho,p=mode_stress(d,(a,h,hd),(X,Y,Z),v)
    c=d.coefficients(a,h,hd)
    rhs=(jz+c["C"]*jx)/(2*v*a**3)
    error=abs(deriv+3*h*(rho+p)-rhs)
    if error>2e-9:raise AssertionError(error)
    return error

def fock_dephasing_check():
    """Exact finite-density-matrix control with support far from the cutoff."""
    size=16;omega=1.7;kappa=1.0
    aa=np.diag(np.sqrt(np.arange(1,size)),1)
    nn=np.diag(np.arange(size))
    qq=(aa+aa.T)/np.sqrt(2*omega)
    pp=-1j*np.sqrt(omega/2)*(aa-aa.T)
    HH=omega*(nn+np.eye(size)/2)
    psi=np.zeros(size,dtype=complex);psi[0]=np.sqrt(.7);psi[2]=np.sqrt(.3)*np.exp(.4j)
    rho0=np.outer(psi,psi.conj())
    index=np.arange(size);dm=index[:,None]-index[None,:]
    def moment(op,rho):return np.trace(op@rho)
    E0=moment(HH,rho0).real;m0=moment(aa@aa,rho0)
    records=[];max_error=0.;min_uncertainty=np.inf
    for exposure in np.linspace(0,4,101):
        rho=rho0*np.exp(-.5*dm**2*exposure)
        E=moment(HH,rho).real
        m=moment(aa@aa,rho)
        X=moment(qq@qq,rho).real;Z=moment(pp@pp,rho).real
        Y=moment((qq@pp+pp@qq)/2,rho).real
        drho=-.5*kappa*dm**2*rho
        jx=moment(qq@qq,drho).real;jy=moment((qq@pp+pp@qq)/2,drho).real;jz=moment(pp@pp,drho).real
        exact=np.array([kappa*(Z/omega**2-X),-2*kappa*Y,kappa*(omega**2*X-Z)])
        err=max(abs(E/E0-1),abs(m/m0-np.exp(-2*exposure)),
                np.max(abs(np.array([jx,jy,jz])-exact)))
        max_error=max(max_error,float(err));min_uncertainty=min(min_uncertainty,X*Z-Y*Y)
        records.append(dict(exposure=float(exposure),energy_ratio=float(E/E0),
            pair_coherence_ratio=float(abs(m/m0)),covariance_determinant=float(X*Z-Y*Y)))
    assert max_error<2e-13 and min_uncertainty>=.25-1e-12
    return dict(max_error=max_error,min_covariance_determinant=float(min_uncertainty),
      note="Number dephasing is generally not a Gaussian-preserving channel; these are exact second moments."),records

def projected_exchange_check():
    """Reuse the SPR003 diagnostic to check cross-covariance exchange accounting.

    This is a frozen finite-dimensional conservation control, not an expanding
    IHD completion. Interaction energy is retained rather than erased.
    """
    model=LocalParent()
    K=model.matrices(1.)
    G=np.array([[K[0,0],0,K[0,1],0],[0,1,0,0],
                [K[1,0],0,K[1,1],0],[0,0,0,1.]])
    J2=np.array([[0,1],[-1,0.]])
    J=np.zeros((4,4));J[:2,:2]=J2;J[2:,2:]=J2
    A=J@G
    omega=np.sqrt(np.diag(K))
    covariance=np.diag([.5/omega[0],.5*omega[0],.8/omega[1],.8*omega[1]])
    initial_energy=.5*np.trace(G@covariance)
    maximum_power=0.;max_balance=0.;max_drift=0.;min_quantum=1.
    eigenvalues,rotation=np.linalg.eigh(K)
    frequencies=np.sqrt(eigenvalues)
    max_propagator_difference=0.
    entries=[]
    for t in np.linspace(0,10,201):
        cc=(rotation*np.cos(frequencies*t))@rotation.T
        ss=(rotation*(np.sin(frequencies*t)/frequencies))@rotation.T
        vv=(rotation*(-frequencies*np.sin(frequencies*t)))@rotation.T
        grouped=np.block([[cc,ss],[vv,cc]])
        order=[0,2,1,3]
        S=grouped[np.ix_(order,order)]
        max_propagator_difference=max(max_propagator_difference,float(np.max(abs(S-expm(A*t)))))
        V=S@covariance@S.T;Vdot=A@V+V@A.T
        R=V[:2,:2];U=V[2:,2:];cross=V[:2,2:]
        Jr=A[:2,2:]@cross.T+cross@A[:2,2:].T
        Ju=A[2:,:2]@cross+cross.T@A[2:,:2].T
        qr=.5*np.trace(G[:2,:2]@Jr)
        qu=.5*np.trace(G[2:,2:]@Ju)
        eint=np.trace(G[:2,2:]@cross.T)
        eintdot=np.trace(G[:2,2:]@Vdot[2:,:2])
        total=.5*np.trace(G@V)
        max_balance=max(max_balance,abs(qr+qu+eintdot))
        max_drift=max(max_drift,abs(total/initial_energy-1))
        maximum_power=max(maximum_power,abs(qr))
        min_quantum=min(min_quantum,float(np.linalg.eigvalsh(V+.5j*J).min()))
        assert np.max(abs(Vdot[:2,:2]-(A[:2,:2]@R+R@A[:2,:2].T+Jr)))<2e-14
        entries.append(dict(t=float(t),resolved_energy=float(.5*np.trace(G[:2,:2]@R)),
            unresolved_energy=float(.5*np.trace(G[2:,2:]@U)),interaction_energy=float(eint),
            resolved_power=float(qr),unresolved_power=float(qu),interaction_power=float(eintdot)))
    assert max_balance<1e-13 and max_drift<2e-13 and min_quantum>-2e-13 and maximum_power>1e-3, (
        max_balance,max_drift,min_quantum,maximum_power)
    assert max_propagator_difference<2e-12
    return dict(max_energy_balance_residual=float(max_balance),max_total_energy_relative_drift=float(max_drift),
        min_quantum_matrix_eigenvalue=float(min_quantum),max_resolved_power=float(maximum_power),
        normal_mode_vs_expm_difference=max_propagator_difference,
        source="SPR003 unchanged LocalParent defaults, k=1; declared product state action weights 0.5 and 0.8",
        scope="Checks an exchange mechanism without nonzero means; does not supply the required cosmological power or physical normalization."),entries

def conditional_state_checks(rows):
    """Direct inherited stress/work on admissible states with required density ratio.

    Amplitude rescaling is solely to generate quantum-admissible test fixtures;
    it supplies no prediction of a physical energy floor.
    """
    errors=[];detmin=np.inf
    pressure_error=0.;rng=np.random.default_rng(2241)
    for row in rows:
        a=row["a"];h=row["H_over_H0"];eh=row["epsilon_H"];d=row["d"]
        e=4*BG.alpha;W=e*h*h+4*h**4;W1=2*e*h+16*h**3
        b=d/(h*W1);v=a**3
        cap=1-W*b
        for fraction in rng.uniform(.03,.97,12):
            xfrac=fraction*cap
            u=np.sqrt(xfrac/b)
            dispersion=AccessibilityDispersion(a*np.sqrt(u),e,4.)
            c=dispersion.coefficients(a,h,-eh*h*h)
            eps=1.
            X=2*v*eps*b*u
            Z=2*v*eps*(1-xfrac-W*b)
            Y=.35*np.sqrt(X*Z)
            scale=max(1.,1/np.sqrt(X*Z-Y*Y))
            X*=scale;Y*=scale;Z*=scale;eps*=scale
            rho,p=mode_stress(dispersion,(a,h,-eh*h*h),(X,Y,Z),1.)
            actual_eps=(Z+c["F"]*X)/(2*v)
            fdot=c["A"]*h+c["B"]*(-eh*h*h)
            q_direct=3*h*actual_eps-fdot*X/(2*v)
            q_formula=h*eps*(3+2*xfrac+d*(eh-row["chi_W"]))
            errors.extend([abs(actual_eps/eps-1),abs(rho/eps-row["F_I"]),
                           abs(q_direct/(h*eps)-q_formula/(h*eps))])
            assert row["Q_lower_over_H_epsilon"]-1e-12<=q_direct/(h*eps)<=row["Q_upper_over_H_epsilon"]+1e-12
            detmin=min(detmin,X*Z-Y*Y)
        # Unsqueezed single-mode density match, independent amplitude nu=2.
        u=np.sqrt(h*W1/(2*d)-W)
        dispersion=AccessibilityDispersion(a*np.sqrt(u),e,4.)
        c=dispersion.coefficients(a,h,-eh*h*h);omega=np.sqrt(c["F"])
        X=2/omega;Y=0.;Z=2*omega
        rho,p=mode_stress(dispersion,(a,h,-eh*h*h),(X,Y,Z),1.)
        eps=(Z+c["F"]*X)/(2*v)
        pressure_error=max(pressure_error,abs(p/eps-row["p_unsqueezed_over_epsilon"]))
    assert max(errors)<3e-12 and pressure_error<3e-12 and detmin>=.25
    return dict(max_matching_and_work_error=float(max(errors)),
        max_unsqueezed_pressure_error=float(pressure_error),
        min_covariance_determinant=float(detmin),
        state_fixtures=len(rows)*12)

def partition_check(rows):
    gamma=29/(50*np.log(24));Ni=-np.log(4.)
    errs=[];r0=None
    for row in rows:
        N=np.log(row["a"]);C=np.exp(-gamma*(N-Ni));f=row["accessibility_f"]
        fc=f*C;f1=f*(1-C);g=1-f
        fp=row["accessibility_fprime"]
        fcp=fp*C-f*gamma*C
        f1p=fp*(1-C)+f*gamma*C
        gp=-fp
        errs.extend([abs(fc+f1+g-1),abs(fcp+f1p+gp)])
        if row["z"]==0:
            r0=dict(gamma_per_efold=float(gamma),start_z=3.,C_gamma=float(C),f=f,
              f1=float(f1),intrinsic_term=float(f*gamma*C),
              accessibility_term=float(fp*(1-C)),f1prime=float(f1p),
              scope="Archived constant-gamma clock/partition control, not a prediction or mass fraction.")
    assert max(errs)<3e-15
    return dict(max_partition_error=float(max(errs)),present_control=r0)

def write_table(path,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def run():
    rows=[background_row(z) for z in np.linspace(0,3,301)]
    checkpoints=[background_row(z) for z in [0,.5,1,2,3]]
    checks=symbolic_checks()
    fd=finite_metric_check()
    fock,fock_rows=fock_dephasing_check()
    exchange,exchange_rows=projected_exchange_check()
    physical=conditional_state_checks(checkpoints)
    partition=partition_check(rows)
    assert abs(rows[0]["H_over_H0"]-1)<1e-12
    assert all(0<x["d"]<1 and x["epsilon_H"]>=0 and .5<=x["chi_W"]<=1
               and x["Q_lower_over_H_epsilon"]>2 for x in rows)
    assert all(x["w_unsqueezed"]>0 and x["w_I"]<-.99 for x in rows)
    results=dict(study="IHD-WEB-022",status="PASS",
      scope="Necessary conditions for a declared canonical source dictionary; no physical interaction, abundance, or cosmological fit derived.",
      calibration=dict(namespace="active_theory",H0=H0,Omega_m0=BG.omega_m,Omega_r0=BG.omega_r,
          Llog=BG.Llog,alpha_I=BG.alpha,running_Estar="E_star^2=4 hbar^2 H0^2 (alpha_I+Ecal^2)",
          scaled_e0_squared=4*BG.alpha,r=4.,
          interpretation="Inherited background consistency test, not independent microscopic determination of e0 or epsilon_I."),
      symbolic_identities=checks,finite_metric_derivative_error=fd,
      fock_dephasing=fock,projected_exchange=exchange,physical_state_controls=physical,decoherence_partition=partition,
      background_checkpoints=checkpoints,
      minimum_required_power_lower_bound=float(min(x["Q_lower_over_H_epsilon"] for x in rows)),
      manifest_note="Vendor modules are unchanged source copies. Outputs are generated in this study only.")
    (HERE/"results.json").write_text(json.dumps(results,indent=2))
    write_table(HERE/"background_constraints.csv",rows)
    write_table(HERE/"dephasing_control.csv",fock_rows)
    write_table(HERE/"projected_exchange_control.csv",exchange_rows)
    plt.rcParams.update({"font.size":11,"figure.dpi":150,"axes.spines.top":False,
                        "axes.spines.right":False,"savefig.facecolor":"white"})
    z=np.array([x["z"] for x in rows])
    fig,ax=plt.subplots(figsize=(8,4.8))
    lo=np.array([x["Q_lower_over_H_epsilon"] for x in rows])
    hi=np.array([x["Q_upper_over_H_epsilon"] for x in rows])
    uu=np.array([x["Q_unsqueezed_over_H_epsilon"] for x in rows])
    ax.fill_between(z,lo,hi,color="#20708a",alpha=.15,label="Necessary positivity envelope")
    ax.plot(z,lo,color="#20708a",lw=2,label="Lower bound")
    ax.plot(z,hi,color="#20708a",lw=1.5,ls="--",label="Upper bound")
    ax.plot(z,uu,color="#c16e17",lw=2,label="Instantaneously unsqueezed class")
    ax.axhline(0,color="#525252",ls=":",label="Pure dephasing: no canonical energy input")
    ax.set(xlabel="Redshift z",ylabel=r"Required $\mathcal{Q}_{\rm can}/(H\epsilon_I)$",
           title="Stationary canonical floor + adopted density dressing")
    ax.set_ylim(-.3,5.6);ax.legend(loc="center right",fontsize=9)
    fig.text(.13,.01,"Conditional MEM-005 dictionary; fixed background; no amplitude fit.",fontsize=9,color="#555")
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(HERE/"01_required_exchange.png");plt.close(fig)
    fig,ax=plt.subplots(figsize=(8,4.6))
    ax.plot(z,[x["w_unsqueezed"] for x in rows],color="#c16e17",lw=2,label="Density-matched unsqueezed canonical modes")
    ax.plot(z,[x["w_I"] for x in rows],color="#20708a",lw=2,label="Adopted IHD source")
    ax.axhline(0,color="#aaa",lw=.7)
    ax.set(xlabel="Redshift z",ylabel=r"$w=p/\rho$",ylim=(-1.15,.5),
           title="Matching the density does not match the pressure")
    ax.legend(loc="center",fontsize=9)
    fig.text(.13,.01,"Inherited metric stress only; general squeezed states and interaction stress are outside this class.",fontsize=8.4,color="#555")
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(HERE/"02_pressure_mismatch.png");plt.close(fig)
    print(json.dumps({"status":results["status"],"symbolic_identities":len(checks),
        "finite_metric_error":fd,"fock_error":fock["max_error"],
        "source_matching_error":physical["max_matching_and_work_error"],
        "present":checkpoints[0]},indent=2))
    return results

if __name__=="__main__":run()
