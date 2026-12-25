"""Fixed-expansion compression matching: identifiability, not an abundance fit."""
from pathlib import Path
import json,csv
import numpy as np
import sympy as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parent
P27=json.loads((ROOT/'inputs/IHD-WEB-027_results.json').read_text())
P28=json.loads((ROOT/'inputs/IHD-WEB-028_results.json').read_text())

def symbolic_checks():
    H,V,A,B,K,C2,Cmix,k2=sp.symbols('H V A B K C2 Cmix k2',positive=True)
    eta,xi,v,J=sp.symbols('eta xi v J',real=True)
    T=sp.Matrix([[-1,0],[-1,1/H]])
    Rsource=sp.Matrix([[2*A,Cmix],[Cmix,-B]])
    Ti=T.inv();Rmetric=V*Ti.T*Rsource*Ti
    d=sp.Matrix([1,1]);n=sp.symbols('n',positive=True);X=1/n**2
    potential=sp.symbols('potential',real=True)
    P=-potential+K*X+C2*(X-1)**2/2
    checks={
        'source_transform_v':(T*sp.Matrix([v,J]))[0]+v,
        'source_transform_J':H*((T*sp.Matrix([v,J]))[1]-(T*sp.Matrix([v,J]))[0])-J,
        'full_congruence':T.T*Rmetric*T-V*Rsource,
        'compression_projection':(d.T*Rmetric*d)[0]/(2*V)-A,
        'expansion_projection':-Rmetric[1,1]/(V*H*H)-B,
        'mixed_projection':(T.T*Rmetric*T)[0,1]/V-Cmix,
        'clock_lapse_hessian':sp.diff(n*P,n,2).subs(n,1)-2*(K+2*C2),
        'finite_k_fixed_J_probe':H*v+k2*(-3*H*v/k2)/3,
        'native_null_projection':(d.T*(-V*B*H*H*sp.Matrix([[1,-1],[-1,1]]))*d)[0],
        'C2_recovery_formula':((d.T*Rmetric*d)[0]/(4*V)-K/2).subs(A,K+2*C2)-C2,
    }
    x,f=sp.symbols('X f',real=True)
    deltaP=f*(x-1)**2/2
    checks['free_quadratic_value']=deltaP.subs(x,1)
    checks['free_quadratic_first_variation']=sp.diff(deltaP,x).subs(x,1)
    checks['free_quadratic_second_variation']=sp.diff(deltaP,x,2)-f
    result={}
    for name,expr in checks.items():
        vals=list(expr) if isinstance(expr,sp.MatrixBase) else [expr]
        result[name]=all(sp.simplify(value)==0 for value in vals)
    assert all(result.values()),result
    return result

def projection_checks():
    rng=np.random.default_rng(30);err=0.
    for _ in range(50):
        H,V,A,B=np.exp(rng.uniform(-3,3,4));mix=rng.normal()
        T=np.array([[-1.,0.],[-1.,1/H]]);Ti=np.linalg.inv(T)
        target=np.array([[2*A,mix],[mix,-B]])
        R=V*Ti.T@target@Ti;measured=T.T@R@T/V
        err=max(err,float(np.max(abs(measured-target))))
    ref=P28['reference'];w=np.array(ref['omega']);mu=np.array(ref['mu']);q=np.array(ref['q'])
    FH=(8*ref['alpha']+16)/(q*q);D=-P28['matching']['contact_static']
    native_error=0.;rows=[];T=np.array([[-1.,0.],[-1.,1.]])
    for omega in np.linspace(0,4,81):
        z=omega+.01j;chi=np.sum(mu*FH*FH/(w*(4*w*w-z*z)))
        R=(chi-D)*np.array([[1.,-1.],[-1.,1.]])
        projected=T.T@R@T
        native_error=max(native_error,float(np.max(abs(projected[0,:]))))
        rows.append({'frequency_over_H0':omega,'compression_real':projected[0,0].real,'compression_imag':projected[0,0].imag,'expansion_real':projected[1,1].real})
    assert err<1e-10 and native_error<1e-12
    return dict(random_response_matrices=50,maximum_congruence_error=err,native_compression_projection_error=native_error),rows

def family_and_metric_check():
    K=P27['today']['K_over_epsilon'];V=P27['today']['V_over_epsilon'];B=.2
    rows=[];error=0.;step=1e-5
    for ratio in [0.,.5,4.5,49.5]:
        C=ratio*K;A=K+2*C
        def density(v):
            X=1/(1-v)**2;P=-V+K*X+C*(X-1)**2/2
            return 2*X*(K+C*(X-1))-P
        finite=(density(step)-density(-step))/(2*step)
        error=max(error,abs(finite-2*A))
        rows.append(dict(C2_over_K=ratio,A_over_epsilon=A,dDelta_dv_over_epsilon=2*A,
            sound_speed_squared=K/A,rho_background=K+V,p_background=K-V,
            common_B_control=B))
    assert error<1e-8,error
    assert len(set(r['rho_background'] for r in rows))==1
    return rows,dict(independent_density_variation_error=error)

def csvout(name,rows):
    with (ROOT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)

def plots(family,native):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    K=P27['today']['K_over_epsilon'];ratios=np.linspace(0,50,401)
    fig,ax=plt.subplots(figsize=(7,5));ax.plot(ratios,1+2*ratios,color='#157f86',lw=2)
    ax.scatter([r['C2_over_K'] for r in family],[r['A_over_epsilon']/K for r in family],color='#bc713a',zorder=3)
    ax.set(xlabel='Independent coefficient C₂ / K',ylabel='Compression response / its C₂ = 0 value',title='The background and expansion response do not fix compression')
    ax.grid(alpha=.15);fig.text(.12,.02,'Same background K, V and same expansion coefficient • Unselected examples',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(ROOT/'01_compression_identifiability.png',dpi=170);plt.close(fig)
    fig,ax=plt.subplots(figsize=(7,5));freq=[r['frequency_over_H0'] for r in native]
    ax.plot(freq,[r['expansion_real'] for r in native],color='#157f86',lw=2,label='Inherited expansion response')
    ax.plot(freq,[r['compression_real'] for r in native],color='#bc713a',lw=2,ls='--',label='Fixed-expansion compression projection')
    ax.set(xlabel='External frequency / H₀',ylabel='Real projected response, reference units',title='The supplied kernel contains no independent compression channel')
    ax.legend(frameon=False,fontsize=9);ax.grid(alpha=.15)
    fig.text(.12,.02,'Stationary reference • This zero does not select physical C₂',fontsize=9)
    fig.tight_layout(rect=(0,.04,1,1));fig.savefig(ROOT/'02_projected_native_response.png',dpi=170);plt.close(fig)

def run():
    symbolic=symbolic_checks();projection,native=projection_checks();family,finite=family_and_metric_check()
    plots(family,native);csvout('response_family.csv',family);csvout('native_projection.csv',native)
    out=dict(study='IHD-WEB-030',symbolic_checks=symbolic,projection_checks=projection,metric_check=finite,response_family=family,
        conclusion='The fixed-J projection isolates A=K+2C2, including in a general mixed response matrix. The supplied stationary expansion kernel projects to zero in that channel. This does not select C2: the canonical source has not matched the coarse background, and an arbitrary quadratic X term preserves all background and expansion data.',
        disposition='Matching protocol and non-identifiability established. Physical compression response, spatial measure, metric vertices and state transport remain open. No abundance or lensing fit.')
    (ROOT/'results.json').write_text(json.dumps(out,indent=2)+'\n');return out

if __name__=='__main__':print(json.dumps(run(),indent=2))
