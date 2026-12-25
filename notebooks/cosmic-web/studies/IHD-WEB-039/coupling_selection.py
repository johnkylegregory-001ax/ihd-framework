"""WEB-039: native lapse-vertex and energy-conserving coupling selection.

All numerical values are scaled controls. The thermal exchange matrices and
positive quartic example test allowed channels; no native rate is inferred.
Internal spectral labels are interpreted as physical momenta only in the
explicitly conditional momentum-selection example.
"""
from pathlib import Path
import csv
import itertools
import json
import platform

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import scipy
from scipy.linalg import null_space
from scipy.optimize import brentq
import sympy as sp

HERE=Path(__file__).resolve().parent


def symbolic_checks():
    p,H,A,B,N=sp.symbols("p H A B N",positive=True)
    W=A*H**2+B*H**4;F=p**2+W/p**2
    d=1-H*sp.diff(F,H)/(2*F)
    frequency=N*sp.sqrt(p**2+(A*(H/N)**2+B*(H/N)**4)/p**2)
    eta=H*sp.diff(W,H)/(2*W)
    v,e=sp.symbols("v e",positive=True)
    du=1-e/(1+v);dm=1-e/(1+1/v)
    tests={
        "lapse_eigenvalue_derivative":sp.diff(frequency,N).subs(N,1)/sp.sqrt(F)-d,
        "native_vertex_rational_form":d-(p**4-B*H**4)/(p**4+W),
        "eta_polynomial":eta-(A+2*B*H**2)/(A+B*H**2),
        "mirror_contrast":du-dm-e*(v-1)/(v+1),
        "mirror_sum":du+dm-(2-e),
        "mirror_energy_equality":(p**2+W/p**2)-((sp.sqrt(W)/p)**2+W/(sp.sqrt(W)/p)**2),
        "moving_label_derivative":sp.diff(N*(A*(H/N)**2+B*(H/N)**4)**sp.Rational(1,4),N).subs(N,1)/W**sp.Rational(1,4)-(1-eta/2),
    }
    out={k:str(sp.simplify(x)) for k,x in tests.items()}
    assert set(out.values())=={"0"},out
    return out


def native(u,H=1.,A=1.,B=1.):
    W=A*H*H+B*H**4;eta=(A+2*B*H*H)/(A+B*H*H)
    p=W**.25*np.exp(np.asarray(u))
    F=p*p+W/(p*p);FH=(2*A*H+4*B*H**3)/(p*p)
    d=1-H*FH/(2*F)
    return p,np.sqrt(F),d,eta,FH


def first(f,x=1.,h=2e-4):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)


def native_vertex_checks():
    rows=[];pair_errors=[]
    for A,B,H in ((1.,0.,.5),(1.,1.,1.),(.7,2.,1.4)):
        W=A*H*H+B*H**4
        for u in np.linspace(-1.8,1.8,25):
            p,w,d,eta,FH=native(u,H,A,B)
            fixed=lambda lapse:lapse*np.sqrt(p*p+(A*(H/lapse)**2+B*(H/lapse)**4)/(p*p))
            moving=lambda lapse:lapse*(A*(H/lapse)**2+B*(H/lapse)**4)**.25*np.sqrt(2*np.cosh(2*u))
            fd=first(fixed)/w;wrong=first(moving)/w
            error=max(abs(fd-d),abs(wrong-(1-eta/2)))
            assert error<2e-9,error
            # Independent canonical oscillator matrices retain the pair vertex.
            cut=8;ann=np.diag(np.sqrt(np.arange(1,cut)),1);cre=ann.T
            q=(ann+cre)/np.sqrt(2*w);mom=-1j*np.sqrt(w/2)*(ann-cre)
            direct=.5*(mom@mom+(w*w-H*FH)*q@q)
            expected=w*(d*np.diag(np.arange(cut)+.5)-(1-d)/2*(ann@ann+cre@cre))
            err=float(np.max(np.abs((direct-expected)[:cut-2,:cut-2])))
            assert err<2e-11
            pair_errors.append(err)
            rows.append({"A":A,"B":B,"H":H,"u":float(u),"p_label":float(p),
                         "frequency":float(w),"lapse_coefficient":float(d),
                         "fixed_label_derivative":float(fd),"moving_label_derivative":float(wrong),
                         "eta":eta,"error":error})
    return rows,max(pair_errors)


def heat_capacity(w,T):
    x=np.asarray(w)/T;n=np.exp(-x)/(-np.expm1(-x))
    return x*x*n*(n+1)


def laplacian(n,edges):
    L=np.zeros((n,n))
    for i,j,weight in edges:
        v=np.zeros(n);v[i]=1;v[j]=-1
        L+=weight*np.outer(v,v)
    return L


def conserved_projection(D,L):
    charges=null_space(L,rcond=1e-11)
    if charges.shape[1]==0:return D
    return D-D@charges@np.linalg.solve(charges.T@D@charges,charges.T@D)


def graph_checks():
    rng=np.random.default_rng(39017);rows=[]
    u=np.array([-1.,-.35,.35,1.])
    _,w,d,eta,_=native(u);native_d=d.copy();T=1.
    D=np.diag(T*heat_capacity(w,T))
    graphs={"no_exchange":[],
            "mirror_components":[(0,3,.2),(1,2,.3)],
            "connected_control":[(0,1,.2),(1,2,.3),(2,3,.25)]}
    for name,edges in graphs.items():
        L=laplacian(4,edges);Dp=conserved_projection(D,L)
        chi=float(d@Dp@d)
        S=np.diag(1/np.sqrt(np.diag(D)))
        R=S@L@S;ev,O=np.linalg.eigh(R);v=np.sqrt(np.diag(D))*d
        spectral=float(np.sum((O[:,ev>1e-10].T@v)**2))
        common=np.full(4,.8)
        assert abs(chi-spectral)<2e-12
        assert np.max(np.abs(L@common))<1e-14
        if name=="no_exchange":assert abs(chi)<1e-13
        # The frozen harmonic action conserves every individual energy.
        rows.append({"graph":name,"exchange_edges":len(edges),
                     "conserved_directions":int(np.sum(ev<1e-10)),
                     "static_susceptibility":chi,"spectral_projection":spectral,
                     "L_times_d_norm":float(np.linalg.norm(L@d))})
    # General graph criterion: L d=0 iff the source is constant on each component.
    random_errors=[]
    for case in range(30):
        n=3+case%5
        edges=[(j,j+1,rng.uniform(.1,1.)) for j in range(n-1) if (case%3!=0 or j!=1)]
        L=laplacian(n,edges);D=np.diag(rng.uniform(.1,2.,n));Q=null_space(L)
        d=rng.normal(size=n);Dp=conserved_projection(D,L)
        conserved=Q@rng.normal(size=Q.shape[1])
        null_error=abs(float(conserved@Dp@conserved))
        assert null_error<5e-13
        S=np.diag(1/np.sqrt(np.diag(D)));R=S@L@S;val,O=np.linalg.eigh(R)
        projections=O.T@(np.sqrt(np.diag(D))*d)
        omega=.73
        direct=d@np.linalg.solve(L@np.linalg.inv(D)-1j*omega*np.eye(n),L@d)
        active=val>1e-10
        modal=np.sum(projections[active]**2*val[active]/(val[active]-1j*omega))
        error=abs(direct-modal);random_errors.append(float(error));assert error<5e-12
    return rows,{"random_cases":30,"max_dynamic_modal_error":max(random_errors),
                 "native_u":u.tolist(),"native_d":native_d.tolist(),"thermal_reference_T":T,
                 "scope":"Declared exchange graphs, not derived IHD interactions or rates"}


def thermal_mirror_sweep():
    rows=[]
    for T in (.5,1.,2.):
        for u in np.linspace(0,2.5,181):
            _,w,d,eta,_=native(np.array([-u,u]))
            C=float(heat_capacity(w[0],T))
            contrast=float(d[1]-d[0]);chi=T*C*.5*contrast*contrast
            rows.append({"T":T,"u":float(u),"frequency":float(w[0]),
                         "coupling_contrast":contrast,"single_mode_C":C,"pair_susceptibility":chi})
    # Constant-entropy finite Gibbs comparison of each exactly degenerate pair.
    errors=[]
    for u in (.1,.4,.8,1.2):
        for T in (.5,1.,2.):
            _,w,d,_,_=native(np.array([-u,u]));b=w*d
            def entropy(levels,temp):
                x=levels/temp;n=1/np.expm1(x)
                return float(np.sum(x*n-np.log(-np.expm1(-x))))
            S0=entropy(w,T)
            def populations(h):
                levels=w+h*b
                temp=brentq(lambda temp:entropy(levels,temp)-S0,.05*T,5*T,xtol=1e-14)
                return 1/np.expm1(levels/temp)
            h=2e-5
            fd=-float(b@(populations(h)-populations(-h)))/(2*h)
            predicted=T*heat_capacity(w[0],T)*.5*(d[1]-d[0])**2
            err=abs(fd-predicted);errors.append(float(err));assert err<2e-8
    return rows,{"constant_entropy_cases":len(errors),"max_error":max(errors),
                 "zero_temperature_population_response":0.}


def fock_basis(total):
    return [t for t in itertools.product(range(total+1),repeat=4) if sum(t)==total]


def annihilate_pair(basis,lower,i,j):
    out=np.zeros((len(lower),len(basis)));index={t:k for k,t in enumerate(lower)}
    for k,state in enumerate(basis):
        n=list(state)
        if n[j]==0:continue
        value=np.sqrt(n[j]);n[j]-=1
        if n[i]==0:continue
        value*=np.sqrt(n[i]);n[i]-=1
        out[index[tuple(n)],k]=value
    return out


def bilinear(basis,i,j):
    out=np.zeros((len(basis),len(basis)));index={t:k for k,t in enumerate(basis)}
    for k,state in enumerate(basis):
        n=list(state)
        if n[j]==0:continue
        value=np.sqrt(n[j]);n[j]-=1;value*=np.sqrt(n[i]+1);n[i]+=1
        out[index[tuple(n)],k]=value
    return out+out.T


def quartic_selection():
    p,w,d,eta,_=native(np.array([-.6,.6]));rows=[]
    momenta=np.array([p[0],-p[0],p[1],-p[1]])
    frequencies=np.array([w[0],w[0],w[1],w[1]])
    metric=np.array([d[0],d[0],d[1],d[1]])*frequencies
    comm=lambda x,y:x@y-y@x
    for number in (2,3,4):
        basis=fock_basis(number);lower=fock_basis(number-2);occup=np.array(basis)
        AR=annihilate_pair(basis,lower,0,1);AU=annihilate_pair(basis,lower,2,3)
        V=(AR-AU).T@(AR-AU)
        H=np.diag(occup@frequencies);P=np.diag(occup@momenta);N=np.diag(occup.sum(axis=1))
        B=np.diag(occup@metric);bil=bilinear(basis,0,2)
        transfer=AR.T@AU
        current=1j*comm(V,np.diag(occup[:,0]))
        current_identity=float(np.max(np.abs(current-1j*(transfer-transfer.T))))
        assert current_identity<1e-12
        energy_error=float(np.linalg.norm(comm(H,V)));momentum_error=float(np.linalg.norm(comm(P,V)))
        number_error=float(np.linalg.norm(comm(N,V)));metric_comm=float(np.linalg.norm(comm(B,V)))
        assert energy_error<1e-11 and momentum_error<1e-11 and number_error<1e-12
        assert metric_comm>1e-2 and np.linalg.eigvalsh(V).min()>-2e-12
        forbidden=float(np.linalg.norm(comm(P,bil)));assert forbidden>.1
        shifted=frequencies.copy();shifted[2:]*=1.03
        off_resonant=float(np.linalg.norm(comm(np.diag(occup@shifted),V)));assert off_resonant>.01
        rows.append({"total_excitation_number":number,"basis_dimension":len(basis),
                     "energy_commutator_norm":energy_error,"momentum_commutator_norm":momentum_error,
                     "number_commutator_norm":number_error,"metric_vertex_commutator_norm":metric_comm,
                     "fourth_moment_current_identity_error":current_identity,
                     "positive_interaction_min_eigenvalue":float(np.linalg.eigvalsh(V).min()),
                     "bilinear_momentum_commutator_norm":forbidden,
                     "detuned_free_energy_commutator_norm":off_resonant})
    return rows,{"u":.6,"inner_label":float(p[0]),"outer_label":float(p[1]),
                 "degenerate_frequency":float(w[0]),"inner_d":float(d[0]),"outer_d":float(d[1]),
                 "pair_metric_contrast":float(2*w[0]*(d[1]-d[0])),
                 "scope":"Positive frozen-background quartic candidate; momentum interpretation conditional; no coefficient or full metric completion derived"}


def quartic_state_checks():
    """Exact two-pair sector: state selection is separate from commutators."""
    _,w,d,_,_=native(np.array([-.6,.6]))
    B=np.diag(2*w*d);contrast=float(B[1,1]-B[0,0])
    V=np.array([[1.,-1.],[-1.,1.]])
    rho_flat=np.eye(2)/2
    # The free Gibbs state is identity within this degenerate invariant sector.
    silent=float(np.linalg.norm(B@rho_flat-rho_flat@B))
    assert silent==0 and np.linalg.norm(V@rho_flat-rho_flat@V)==0
    rows=[]
    for coupling in (.03,.1,.3):
        H=coupling*V
        energies,O=np.linalg.eigh(H);Bbasis=O.T@B@O
        for T in (.5,1.,2.):
            def source_mean(h):
                E,U=np.linalg.eigh(H+h*B)
                weights=np.exp(-(E-E.min())/T);weights/=weights.sum()
                rho=(U*weights)@U.T
                return float(np.trace(rho@B))
            weights=np.exp(-(energies-energies.min())/T);weights/=weights.sum()
            kubo=2*(weights[0]-weights[1])*abs(Bbasis[0,1])**2/(energies[1]-energies[0])
            exact=contrast**2/(4*coupling)*np.tanh(coupling/T)
            finite=-first(source_mean,x=0.,h=2e-5)
            error=max(abs(kubo-exact),abs(finite-exact))
            assert error<2e-8,error
            rows.append({"lambda_energy":coupling,"T":T,"pair_source_contrast":contrast,
                         "coherent_gap_hbar_one":2*coupling,
                         "interacting_gibbs_static_susceptibility":float(kubo),
                         "independent_source_finite_difference":float(finite),
                         "analytic_susceptibility":float(exact),"max_error":float(error),
                         "free_gibbs_source_commutator_norm":silent})
    return rows,{"cases":len(rows),"max_error":max(r["max_error"] for r in rows),
                 "free_gibbs_state_population_response":0.,
                 "scope":"Exact two-state pair sector; interacting Gibbs preparation is a conditional comparison, not the inherited IHD state"}


def figures(native_rows,thermal):
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False})
    grid=np.linspace(-1.8,1.8,361)
    _,_,vertex,eta,_=native(grid)
    fig,ax=plt.subplots(figsize=(7.1,5.1),layout="constrained")
    ax.plot(grid,vertex,lw=2.2,color="#176b87",label="Fixed canonical label")
    ax.plot(grid,np.full_like(grid,1-eta/2),lw=1.8,ls="--",color="#c45532",label="Moving label: different variation")
    ax.axvline(0,color="#888888",lw=.7);ax.axhline(0,color="#888888",lw=.7)
    ax.set(xlabel="Logarithmic position u = ln[p / W^(1/4)]",ylabel="Diagonal lapse coupling d(u)",
           title="The inherited spectrum has a differential lapse vertex")
    ax.legend(fontsize=9);fig.savefig(HERE/"01_native_lapse_selection.png",dpi=170);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.1,5.1),layout="constrained")
    for T,color in zip((.5,1.,2.),("#8b57a5","#176b87","#c45532")):
        data=[r for r in thermal if r["T"]==T]
        ax.plot([r["u"] for r in data],[r["pair_susceptibility"] for r in data],color=color,lw=2,label=f"Scaled temperature T = {T}")
    ax.set(xlabel="Distance of mirror branches from the minimum |u|",
           ylabel="Potential thermal population response (scaled energy)",
           title="Coupling contrast also needs populated exchange modes")
    ax.legend(fontsize=9);fig.savefig(HERE/"02_mirror_population_weight.png",dpi=170);plt.close(fig)


def main():
    symbolic=symbolic_checks();vertices,pair_error=native_vertex_checks()
    graphs,graph_summary=graph_checks();thermal,thermal_summary=thermal_mirror_sweep()
    quartic,quartic_summary=quartic_selection()
    state_controls,state_summary=quartic_state_checks();figures(vertices,thermal)
    result={"study":"IHD-WEB-039","date_pacific":"2026-12-17","symbolic_residuals":symbolic,
            "native_vertex_controls":vertices,"max_native_vertex_error":max(r["error"] for r in vertices),
            "max_full_pair_vertex_error":pair_error,"graph_controls":graphs,"graph_summary":graph_summary,
            "thermal_mirror_checks":thermal_summary,"quartic_controls":quartic,"quartic_example":quartic_summary,
            "quartic_state_controls":state_controls,"quartic_state_summary":state_summary,
            "open_inputs":["Native interaction coefficient and full metric completion",
                           "Physical label-to-momentum identification","Actual state and mode measure",
                           "Projected memory/noise and irreversible rate","Independent amplitude and finite-k gravitational response"]}
    (HERE/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    for name,rows in (("native_vertex_controls.csv",vertices),("exchange_graph_controls.csv",graphs),
                      ("mirror_thermal_sweep.csv",thermal),("quartic_selection_controls.csv",quartic),
                      ("quartic_state_controls.csv",state_controls)):
        with (HERE/name).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    (HERE/"environment.json").write_text(json.dumps({"python":platform.python_version(),
         "numpy":np.__version__,"scipy":scipy.__version__,"sympy":sp.__version__,
         "matplotlib":matplotlib.__version__,"execution":"local CPython"},indent=2)+"\n")
    print(json.dumps({"symbolic_checks":len(symbolic),"native_vertex_cases":len(vertices),
                     "max_native_vertex_error":result["max_native_vertex_error"],
                     "max_full_pair_vertex_error":pair_error,"graphs":graphs,"graph_summary":graph_summary,
                     "thermal_mirror_checks":thermal_summary,"quartic_controls":quartic,
                     "quartic_example":quartic_summary,"quartic_state_summary":state_summary},indent=2))
    return result


if __name__=="__main__":main()
