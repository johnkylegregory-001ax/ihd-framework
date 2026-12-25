"""WEB-038: coarse exchange, backreaction and a conserved population response.

The dynamical driver and thermal conductance are declared coarse controls, not
inferred IHD parameters. The exact covariance example has no Markov relaxation.
The two-sector Onsager example is a separate near-equilibrium local model.
"""
from pathlib import Path
import csv
import json
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import sympy as sp

HERE=Path(__file__).resolve().parent


def symbolic_checks():
    a,H,Hd,V,F,Fa,FH,FHd,Fxi,x,y,z,v,kappa,Wp=sp.symbols(
        "a H Hd V F Fa FH FHd Fxi x y z v kappa Wp", real=True)
    Fd=a*H*Fa+Hd*FH+v*Fxi
    rho=(z+(F-H*FH)*x)/(2*V)
    pressure=(-a*Fa*x+FHd*x+2*FH*y)/(6*V)
    rhod=(-2*F*y+(Fd-Hd*FH-H*FHd)*x+2*(F-H*FH)*y)/(2*V)-3*H*rho
    power=v*Fxi*x/(2*V)
    driver_acc=-3*H*v-Wp/kappa-Fxi*x/(2*V*kappa)
    CR,CU,T,dr,du,G=sp.symbols("CR CU T dr du G",positive=True)
    ce=CR*CU/(CR+CU);rate=G*(1/CR+1/CU)
    canonical=T*(CR*dr**2+CU*du**2)
    conserved=T*(CR*dr+CU*du)**2/(CR+CU)
    q,p,xb,pb,g,gp,w,Om=sp.symbols("q p xb pb g gp w Om",real=True,nonzero=True)
    energy=(p*p+Om*Om*q*q+pb*pb+w*w*(xb-g*q/w**2)**2)/2
    rows={
        "metric_exchange_identity":rhod+3*H*(rho+pressure)-power,
        "driver_opposite_exchange":kappa*v*driver_acc+Wp*v+3*H*kappa*v*v+power,
        "counterterm_complete_force":sp.diff(energy,g)*gp-gp*(g*q*q/w**2-q*xb),
        "thermal_conserved_projection":canonical-conserved-T*ce*(dr-du)**2,
        "two_sector_rate":rate*ce-G,
        "noise_stationary_variance":T*T*G/rate-T*T*ce,
        "universal_vertex_null":(canonical-conserved).subs(du,dr),
    }
    out={name:str(sp.simplify(value)) for name,value in rows.items()}
    assert set(out.values())=={"0"},out
    return out


def stiffness(xi):
    Om=1.;w=np.array([2.,3.5]);g0=np.array([1.1,.65]);lam=np.array([.8,-.35])
    g=g0*(1+lam*xi);gp=g0*lam
    K=np.diag(np.r_[Om*Om,w*w])
    K[0,0]+=np.sum(g*g/(w*w));K[0,1:]=-g;K[1:,0]=-g
    Kxi=np.zeros_like(K);Kxi[0,0]=np.sum(2*g*gp/(w*w))
    Kxi[0,1:]=-gp;Kxi[1:,0]=-gp
    return K,Kxi,g,gp,w


def geometry(t,expanding):
    h0=.03 if expanding else 0.;h1=-.0005 if expanding else 0.
    H=h0+h1*t;Hd=h1;a=np.exp(h0*t+.5*h1*t*t)
    return a,H,Hd,a**3


def matrices(t,xi,v,expanding):
    a,H,Hd,V=geometry(t,expanding)
    K,Kxi,g,gp,w=stiffness(xi)
    exponent=.2;eta=.3;pref=a**(-2*exponent)
    s2=pref*(1+eta*H*H);F=s2*K
    Fa=-2*exponent*F/a
    FH=2*eta*H*pref*K
    FHd=pref*((2*eta*Hd-4*exponent*eta*H*H)*K+2*eta*H*Kxi*v)
    Fxi=s2*Kxi
    return F,Fa,FH,FHd,Fxi,V,H


def initial_covariance():
    K,*_=stiffness(.12);freq=np.sqrt(np.diag(K))
    temperatures=np.array([1.1,.3,.45])
    nu=.5+1/np.expm1(freq/temperatures)
    return np.diag(np.r_[nu/freq,nu*freq])


def driver_run(expanding):
    m=3;dim=6;I=np.eye(m);zero=np.zeros((m,m))
    J=np.block([[zero,I],[-I,zero]])
    kappa=3.;wd=.25
    def rhs(t,state):
        xi,v=state[:2];S=state[2:].reshape(dim,dim)
        F,_,_,_,Fxi,V,H=matrices(t,xi,v,expanding)
        A=np.block([[zero,I],[-F,zero]])
        force=.5*np.trace(Fxi@S[:m,:m])/V
        acceleration=-3*H*v-wd*wd*xi-force/kappa
        return np.r_[v,acceleration,(A@S+S@A.T).ravel()]
    initial=np.r_[.12,.16,initial_covariance().ravel()]
    sol=solve_ivp(rhs,(0,20),initial,dense_output=True,rtol=2e-11,atol=2e-12)
    assert sol.success
    def observe(t):
        xi,v=sol.sol(t)[:2];S=sol.sol(t)[2:].reshape(dim,dim)
        Q=S[:m,:m];C=S[:m,m:];P=S[m:,m:]
        F,Fa,FH,FHd,Fxi,V,H=matrices(t,xi,v,expanding)
        rhoQ=.5*np.trace(P+(F-H*FH)@Q)/V
        pQ=(-np.trace(geometry(t,expanding)[0]*Fa@Q)+np.trace(FHd@Q+FH@(C+C.T)))/(6*V)
        rhoD=.5*kappa*(v*v+wd*wd*xi*xi)
        pD=.5*kappa*(v*v-wd*wd*xi*xi)
        power=.5*v*np.trace(Fxi@Q)/V
        er=.5*(P[0,0]+F[0,0]*Q[0,0])
        eu=.5*(np.trace(P[1:,1:])+np.dot(np.diag(F)[1:],np.diag(Q)[1:]))
        eint=np.dot(F[0,1:],Q[0,1:])
        bare_input=-np.dot(F[0,1:],C[1:,0])
        bath_input=-np.dot(F[0,1:],C[0,1:])
        uncertainty=float(np.linalg.eigvalsh(S+.5j*J).min())
        return {"time":float(t),"xi":float(xi),"xi_velocity":float(v),
                "rho_modes":float(rhoQ),"pressure_modes":float(pQ),"rho_driver":float(rhoD),
                "pressure_driver":float(pD),"power_into_modes":float(power),
                "retained_energy":float(er),"unresolved_energy":float(eu),
                "interaction_energy":float(eint),"canonical_mode_energy":float(er+eu+eint),
                "total_canonical_plus_driver":float(er+eu+eint+V*rhoD),
                "retained_bare_input":float(bare_input),"unresolved_bare_input":float(bath_input),
                "uncertainty_min_eigenvalue":uncertainty,"H":float(H)}
    rows=[observe(t) for t in np.linspace(0,20,241)]
    checks=[]
    h=2e-4
    for t in np.linspace(.05,19.95,61):
        o=observe(t);om2,om1,op1,op2=[observe(t+k*h) for k in (-2,-1,1,2)]
        derivative=lambda key:(om2[key]-8*om1[key]+8*op1[key]-op2[key])/(12*h)
        rm=derivative("rho_modes")+3*o["H"]*(o["rho_modes"]+o["pressure_modes"])-o["power_into_modes"]
        rd=derivative("rho_driver")+3*o["H"]*(o["rho_driver"]+o["pressure_driver"])+o["power_into_modes"]
        checks.append({"time":float(t),"mode_balance_residual":float(rm),"driver_balance_residual":float(rd)})
    maxerr=max(max(abs(x["mode_balance_residual"]),abs(x["driver_balance_residual"])) for x in checks)
    assert maxerr<2e-7,maxerr
    assert min(r["uncertainty_min_eigenvalue"] for r in rows)>-1e-9
    drift=max(abs(r["total_canonical_plus_driver"]-rows[0]["total_canonical_plus_driver"]) for r in rows)
    if not expanding: assert drift<2e-8,drift
    final=sol.sol(20)[2:].reshape(dim,dim)
    bare=np.array([1.,2.,3.5])
    basis=np.c_[np.diag(np.sqrt(bare)),1j*np.diag(1/np.sqrt(bare))]/np.sqrt(2)
    normal=basis@final@basis.conj().T;pair=basis@final@basis.T
    return rows,checks,{"expanding":expanding,"max_balance_residual":maxerr,
                       "energy_drift_fixed_volume":None if expanding else drift,
                       "max_transfer_without_interaction_compensation":max(abs(r["retained_bare_input"]+r["unresolved_bare_input"]) for r in rows),
                       "minimum_uncertainty_eigenvalue":min(r["uncertainty_min_eigenvalue"] for r in rows),
                       "max_power_into_modes":max(r["power_into_modes"] for r in rows),
                       "min_power_into_modes":min(r["power_into_modes"] for r in rows),
                       "full_covariance_final":final.tolist(),
                       "symmetric_normal_real":normal.real.tolist(),"symmetric_normal_imag":normal.imag.tolist(),
                       "pair_real":pair.real.tolist(),"pair_imag":pair.imag.tolist(),
                       "covariance_basis_frequencies":bare.tolist()}


def force_checks():
    rng=np.random.default_rng(38018);rows=[]
    for i in range(24):
        xi=rng.uniform(-.3,.3);K,Kxi,g,gp,w=stiffness(xi)
        lam,O=np.linalg.eigh(K);freq=np.sqrt(lam);nu=rng.uniform(.5,1.8,3)
        Q=(O*(nu/freq))@O.T
        matrix=.5*np.trace(Kxi@Q)
        explicit=np.sum(gp*(g*Q[0,0]/(w*w)-Q[0,1:]))
        h=1e-5
        difference=.5*np.trace((stiffness(xi+h)[0]-stiffness(xi-h)[0])@Q)/(2*h)
        err=max(abs(matrix-explicit),abs(matrix-difference))
        assert err<2e-9,(i,err)
        rows.append({"case":i,"xi":float(xi),"matrix_force":float(matrix),
                     "correlation_force":float(explicit),"finite_parameter_derivative":float(difference),
                     "error":float(err)})
    return rows


def projection_checks():
    # Independent finite-state check: perturb the oscillator levels and solve
    # for the temperature preserving the Gibbs entropy. At first order this
    # sets the energy moment of population changes to zero; explicit source
    # work is retained. This is not an exact finite microcanonical covariance.
    rng=np.random.default_rng(38017);rows=[]
    for i in range(24):
        m=2+i%5;eps=rng.uniform(.3,3.,m);T=rng.uniform(.4,2.)
        d=np.full(m,1.2) if i%4==0 else rng.uniform(-.4,1.6,m)
        b=d*eps;n=1/np.expm1(eps/T);weights=n*(n+1)
        covariance=np.diag(weights)
        varH=float(eps@covariance@eps)
        varB=float(b@covariance@b);covBH=float(b@covariance@eps)
        chi=(varB-covBH*covBH/varH)/T
        def entropy(levels,temp):
            u=levels/temp;occupation=1/np.expm1(u)
            return float(np.sum(u*occupation-np.log(-np.expm1(-u))))
        Sbase=entropy(eps,T)
        def populations(h):
            levels=eps+h*b
            temp=brentq(lambda temp:entropy(levels,temp)-Sbase,.05*T,5*T,xtol=1e-14)
            return 1/np.expm1(levels/temp)
        h=2e-5;fd=-float(b@(populations(h)-populations(-h)))/(2*h)
        err=abs(fd-chi)
        assert err<2e-7,(i,err)
        if i%4==0: assert abs(chi)<2e-13
        rows.append({"case":i,"modes":m,"temperature":T,"common_coupling":i%4==0,
                     "projected_susceptibility":chi,"finite_state_response":fd,"error":err})
    return rows


def exchange_controls():
    T=.7;CR=2.;CU=5.;G=.3;dR=1.2;dU=.4
    ce=CR*CU/(CR+CU);rate=G*(1/CR+1/CU)
    delta=dR-dU;chi=T*ce*delta*delta
    frequencies=rate*np.geomspace(.015,100,180)
    data=[]
    L=T*G*np.array([[1.,-1.],[-1.,1.]])
    D=np.diag([T*CR,T*CU]);d=np.array([dR,dU])
    M=L@np.linalg.inv(D)
    S=T*(D-D@np.ones((2,2))@D/np.trace(D))
    noise=2*T*L
    lyapunov=M@S+S@M.T-noise
    assert np.max(np.abs(lyapunov))<2e-14
    assert np.max(np.abs(S@np.ones(2)))<2e-14
    for omega in frequencies:
        full=d@np.linalg.solve(M-1j*omega*np.eye(2),L@d)
        analytic=chi*rate/(rate-1j*omega)
        common=np.array([1.2,1.2])
        null=common@np.linalg.solve(M-1j*omega*np.eye(2),L@common)
        assert abs(full-analytic)<2e-12 and abs(null)<2e-12
        data.append({"omega":float(omega),"omega_over_rate":float(omega/rate),
                     "response_real":float(full.real),"response_imag":float(full.imag),
                     "common_coupling_magnitude":float(abs(null))})
    # Direct forced evolution, independent of the frequency-domain solve.
    h0=.001;omega=rate*1.7;period=2*np.pi/omega
    def rhs(t,e): return -M@e-L@d*h0*np.cos(omega*t)
    sol=solve_ivp(rhs,(0,16*period),[0.,0.],dense_output=True,rtol=1e-10,atol=1e-13)
    ts=np.linspace(12*period,16*period,1501);es=sol.sol(ts)
    output=-(d@es)/h0
    fit=np.linalg.lstsq(np.c_[np.cos(omega*ts),np.sin(omega*ts)],output,rcond=None)[0]
    target=chi*rate/(rate-1j*omega)
    fit_error=float(np.max(np.abs(fit-[target.real,target.imag])))
    conservation=float(np.max(np.abs(es.sum(axis=0))))
    assert fit_error<2e-8 and conservation<2e-12
    summary={"T":T,"heat_capacity_retained":CR,"heat_capacity_unresolved":CU,"conductance":G,
             "d_retained":dR,"d_unresolved":dU,"exchange_rate":rate,
             "effective_heat_capacity":ce,"closed_redistribution_susceptibility":chi,
             "fixed_temperature_susceptibility":T*(CR*dR*dR+CU*dU*dU),
             "conserved_mode_subtraction":T*(CR*dR+CU*dU)**2/(CR+CU),
             "exchange_variance":T*T*ce,"noise_current_covariance":noise.tolist(),
             "stationary_energy_covariance":S.tolist(),
             "lyapunov_residual":float(np.max(np.abs(lyapunov))),
             "forced_time_response_error":fit_error,"conserved_energy_residual":conservation,
             "scope":"Conditional near-equilibrium, low-frequency classical noise; no physical IHD conductance is inferred"}
    return data,summary


def figures(fixed,frequency,exchange):
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})
    fig,ax=plt.subplots(figsize=(7.2,5.3),layout="constrained")
    for key,label,color in [
        ("retained_energy","Retained modes","#176b87"),
        ("unresolved_energy","Unresolved modes","#bb752b"),
        ("interaction_energy","Interaction","#8b57a5"),
        ("rho_driver","Coarse driver","#579654"),
        ("total_canonical_plus_driver","Combined total","#222222")]:
        ax.plot([r["time"] for r in fixed],[r[key]-fixed[0][key] for r in fixed],label=label,
                color=color,lw=1.8,ls="--" if key=="total_canonical_plus_driver" else "-")
    ax.set(xlabel="Time × reference frequency",ylabel="Change in scaled energy",
           title="Energy exchange includes the coupling and driver")
    ax.legend(fontsize=9);ax.axhline(0,color="#888888",lw=.5)
    fig.savefig(HERE/"01_coarse_energy_budget.png",dpi=170);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.2,5.3),layout="constrained")
    x=[r["omega_over_rate"] for r in frequency]
    ax.plot(x,[r["response_real"] for r in frequency],label="Different couplings: real part",color="#176b87",lw=2)
    ax.plot(x,[r["response_imag"] for r in frequency],label="Different couplings: imaginary part",color="#c45532",lw=2)
    ax.plot(x,[r["common_coupling_magnitude"] for r in frequency],label="Identical couplings: zero",color="#555555",ls="--")
    ax.set_xscale("log")
    ax.set(xlabel="Probe frequency / exchange rate",ylabel="Population susceptibility (scaled energy)",
           title="Internal exchange responds to coupling differences")
    ax.legend(fontsize=9)
    fig.savefig(HERE/"02_conserved_metric_response.png",dpi=170);plt.close(fig)


def main():
    symbolic=symbolic_checks();fixed,fc,fs=driver_run(False);expanding,ec,es=driver_run(True)
    forces=force_checks();projected=projection_checks();frequency,exchange=exchange_controls()
    figures(fixed,frequency,exchange)
    result={"study":"IHD-WEB-038","date_pacific":"2026-12-17","symbolic_residuals":symbolic,
            "driver_checks":[fs,es],"coupling_force_controls":forces,
            "projection_controls":projected,"exchange_control":exchange,
            "max_projection_error":max(r["error"] for r in projected),
            "scope":"Coarse coupling and conserved energy exchange; conditional controls, no cosmological fit",
            "open_inputs":["Native resolved/unresolved coupling and metric vertices","Physical mode measure",
                           "Actual coarse initial covariance","Irreversible exchange kernel and noise",
                           "Independent gravitational amplitude and finite-k response"]}
    (HERE/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    groups=[("fixed_volume_energy_budget.csv",fixed),("expanding_energy_budget.csv",expanding),
            ("continuity_controls.csv",[{"geometry":name,**r} for name,rs in (("fixed",fc),("expanding",ec)) for r in rs]),
            ("coupling_force_controls.csv",forces),
            ("conserved_population_controls.csv",projected),("metric_exchange_response.csv",frequency)]
    for filename,rows in groups:
        with (HERE/filename).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (HERE/"environment.json").write_text(json.dumps({"python":platform.python_version(),
        "numpy":np.__version__,"scipy":scipy.__version__,"sympy":sp.__version__,
        "matplotlib":matplotlib.__version__,"execution":"local CPython"},indent=2)+"\n")
    concise=[{k:v for k,v in row.items() if not isinstance(v,list)} for row in (fs,es)]
    print(json.dumps({"symbolic_checks":len(symbolic),"driver_checks":concise,
                      "coupling_force_cases":len(forces),"max_force_error":max(r["error"] for r in forces),
                      "projected_population_cases":len(projected),"max_projection_error":result["max_projection_error"],
                      "exchange_control":exchange},indent=2))
    return result


if __name__=="__main__":main()
