"""WEB-035: measure-preserving logarithmic bins for the inherited bath.

Canonical real-frequency weight and a specified ground-shift allocation are
different measures. hbar=1, unit canonical inertia; no cosmological fit.
The code imports WEB-034 without changing or regenerating its files.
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
from scipy.integrate import quad
import sympy as sp

HERE=Path(__file__).resolve().parent
SOURCE=HERE.parent/'IHD-WEB-034'
spec=importlib.util.spec_from_file_location('web034',SOURCE/'gapped_bath_metric.py')
native=importlib.util.module_from_spec(spec)
spec.loader.exec_module(native)
LN10=float(np.log(10.))
ACCEPTED_L=73.028468


def log_edges(lower,upper,bins_per_decade):
    """Equal base-ten steps anchored at lower; only the final bin may be short."""
    width=np.log10(upper/lower)
    offsets=np.arange(int(np.floor(width*bins_per_decade))+1)/bins_per_decade
    if width-offsets[-1]>1e-13:
        offsets=np.append(offsets,width)
    else:
        offsets[-1]=width
    edges=lower*np.power(10.,offsets)
    edges[0]=lower;edges[-1]=upper
    return edges


def canonical_density_omega(w,O,g,w1,w2):
    if not w1<w<w2:
        return 0.
    real=native.inverse_response_real(w,O,g,w1,w2)
    J=g*w
    return 2/np.pi*w*J/(real*real+J*J)


def canonical_log_bins(O,g,w1,w2,bpd,reference):
    edges=log_edges(w1,w2,bpd)
    rows=[]
    for i,(left,right) in enumerate(zip(edges[:-1],edges[1:])):
        xl,xr=np.log10(left/reference),np.log10(right/reference)
        def density(x):
            w=reference*10**x
            return LN10*w*canonical_density_omega(w,O,g,w1,w2)
        weight,error=quad(density,xl,xr,epsabs=2e-12,epsrel=2e-11,limit=150)
        midpoint=(xr-xl)*density((xl+xr)/2)
        rows.append({'bin':i,'omega_left':left,'omega_right':right,
                     'x_left':xl,'x_right':xr,'weight':float(weight),
                     'weight_per_decade':float(weight/(xr-xl)),
                     'midpoint_weight':float(midpoint),'quad_error':float(error)})
    return rows


def A(s,O,g,w1,w2):
    return s*native.gamma_laplace(s,g,w1,w2)/(s*s+O*O)


def log_ratio(a):
    """ln(1+a)/a, continuously extended to 1 at a=0."""
    if a<1e-5:
        return 1-a/2+a*a/3-a**3/4+a**4/5
    return np.log1p(a)/a


def allocated_bin(O,g,w1,w2,left,right):
    """Ground shift allocated by turning every J(omega) on with the same lambda.

    Delta E_i = integral dnu A_i(nu) ln(1+A_total)/A_total / (2 pi).
    This is additive for the declared path, not a measured energy spectrum.
    """
    lo=np.log(min(O,w1))-25
    hi=np.log(max(O,w2))+25
    knots=sorted(set([lo,np.log(O),np.log(w1),np.log(w2),
                      np.log(left),np.log(right),hi]))
    def integrand(y):
        s=np.exp(y)
        return s/(2*np.pi)*A(s,O,g,left,right)*log_ratio(A(s,O,g,w1,w2))
    values=[quad(integrand,a,b,epsabs=2e-12,epsrel=2e-11,limit=150)
            for a,b in zip(knots[:-1],knots[1:])]
    high_tail=g*(right-left)/(np.pi*np.pi*np.exp(hi))
    return float(sum(v[0] for v in values)+high_tail),float(sum(v[1] for v in values))


def ground_log_bins(O,g,w1,w2,bpd):
    edges=log_edges(w1,w2,bpd)
    rows=[]
    for i,(left,right) in enumerate(zip(edges[:-1],edges[1:])):
        energy,error=allocated_bin(O,g,w1,w2,left,right)
        width=np.log10(right/left)
        # Analytic first order in band strength; no strong-coupling claim.
        linear=g/(2*np.pi)*np.log((O+right)/(O+left))
        rows.append({'bin':i,'omega_left':left,'omega_right':right,
                     'x_left':np.log10(left/w1),'x_right':np.log10(right/w1),
                     'decades':width,'allocated_shift':energy,
                     'shift_per_decade':energy/width,'linear_shift':float(linear),
                     'linear_shift_per_decade':float(linear/width),
                     'quad_error':error})
    return rows


def symbolic_checks():
    x,w,wr,z=sp.symbols('x w wr z',positive=True)
    O,b=sp.symbols('O b',positive=True)
    nu=sp.symbols('nu',positive=True)
    v=wr*10**x
    primitive=sp.log((O+b)/(O+w))
    # Primitive for the first-order frequency integral.
    q=(b*sp.atan(nu/b)-O*sp.atan(nu/O))/(b*b-O*O)
    checks={
        'log_jacobian':sp.diff(v,x)-sp.log(10)*v,
        'ratio_independent_of_reference':sp.simplify(sp.diff(sp.log(w/wr)/sp.log(10)-sp.log(b/wr)/sp.log(10),wr)),
        'uniform_coupling_allocation':sp.integrate(z/(1+sp.Symbol('lam')*z),(sp.Symbol('lam'),0,1))-sp.log(1+z),
        'first_order_integral_primitive':sp.diff(q,nu)-nu**2/((nu**2+O**2)*(nu**2+b**2)),
        'first_order_integral_limit':sp.limit(q,nu,sp.oo)-sp.pi/(2*(O+b)),
    }
    out={k:str(sp.simplify(v)) for k,v in checks.items()}
    assert all(v=='0' for v in out.values()),out
    return out


def write_csv(name,rows):
    with (HERE/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)


def figures(representative,canonical_rows,ground_sets):
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False})
    s=representative
    fig,axes=plt.subplots(2,1,figsize=(7.8,6.5),sharex=True,constrained_layout=True)
    edges=[r['x_left'] for r in canonical_rows]+[canonical_rows[-1]['x_right']]
    axes[0].stairs([r['weight_per_decade'] for r in canonical_rows],edges,color='#176b87',lw=1.8,fill=True,alpha=.65)
    axes[0].set(ylabel='Continuum weight per decade',title='The canonical spectrum on logarithmic intervals')
    axes[0].text(.025,.95,'Scaled control: Ω = 1, γ_B = 4, band 2–8\nContinuum area = 0.487149',
                 va='top',transform=axes[0].transAxes,fontsize=10)
    pos=np.log10([s['low_pole'],s['upper_pole']]);weights=[s['low_pole_weight'],s['upper_pole_weight']]
    axes[1].vlines(pos,0,weights,color='#c45532',lw=2.5)
    axes[1].scatter(pos,weights,color='#c45532',s=45)
    for x,value in zip(pos,weights):
        axes[1].annotate(f'{value:.6f}',(x,value),xytext=(8,6),textcoords='offset points')
    axes[1].set(xlabel='log₁₀(ω / Ω)',ylabel='Isolated pole weight',ylim=(0,.60),xlim=(-.25,1.15))
    axes[1].text(.35,.76,'Pole weights + continuum area = 1\nPole weights are discrete masses, not heights per decade.',
                 transform=axes[1].transAxes,fontsize=9.5)
    fig.savefig(HERE/'01_canonical_weight_per_decade.png',dpi=170);plt.close(fig)
    fig,axes=plt.subplots(2,1,figsize=(7.8,7),constrained_layout=True)
    for ax,(label,p,rows) in zip(axes,ground_sets):
        O,g,w1,w2=p
        edges=[r['x_left'] for r in rows]+[rows[-1]['x_right']]
        ax.stairs([r['shift_per_decade'] for r in rows],edges,color='#176b87',lw=2,label='Uniform coupling allocation')
        ax.stairs([r['linear_shift_per_decade'] for r in rows],edges,color='#c45532',linestyle='--',lw=1.7,label='First order in γ_B')
        plateau=g*LN10/(2*np.pi)
        ax.axhline(plateau,color='#65765b',ls=':',label='High-band leading plateau')
        ax.set(xlabel='log₁₀(ω / ω₁)',ylabel='Allocated ΔE₀ / (ℏΩ), per decade',title=label,ylim=(0,plateau*1.15))
    axes[0].legend(loc='lower right',fontsize=9)
    axes[1].text(.035,.10,'Width = 73.028468 / ln(10) decades\nΩ = 1, γ_B = 3, ω₁ = 10⁴ are scaled control parameters.',transform=axes[1].transAxes,fontsize=9.5)
    fig.suptitle('Ground-shift allocation across real bath frequencies',fontsize=13)
    fig.savefig(HERE/'02_ground_shift_per_decade.png',dpi=170);plt.close(fig)


def main():
    symbolic=symbolic_checks()
    inherited=json.loads((SOURCE/'results.json').read_text())['spectral_controls']
    canonical=[];reference_checks=[];all_rows=[]
    representative_rows=None
    for j,s in enumerate(inherited):
        p=(s['omega'],s['gamma_B'],s['omega_1'],s['omega_2'])
        for bpd in (10,30,100,300):
            rows=canonical_log_bins(*p,bpd,reference=p[0])
            total=sum(r['weight'] for r in rows)
            residual=abs(total-s['continuum_weight'])
            complete=total+s['low_pole_weight']+s['upper_pole_weight']
            assert residual<2e-10 and abs(complete-1)<2e-10,(j,bpd,total,complete)
            canonical.append({'control':j,'bins_per_decade':bpd,'bins':len(rows),
                              'continuum_weight':total,'coordinate_integral_residual':residual,
                              'complete_weight':complete,'sum_rule_residual':abs(complete-1),
                              'midpoint_absolute_error':abs(sum(r['midpoint_weight'] for r in rows)-s['continuum_weight'])})
            if j==1 and bpd==100:
                representative_rows=rows
                all_rows=rows
        for ratio in (1e-8,1.,1e8):
            rows=canonical_log_bins(*p,30,reference=p[0]*ratio)
            error=abs(sum(r['weight'] for r in rows)-s['continuum_weight'])
            assert error<2e-10
            reference_checks.append({'control':j,'reference_ratio':ratio,'integral_error':error})
    write_csv('canonical_log_bins.csv',all_rows)
    write_csv('canonical_convergence.csv',canonical)
    O=1.;g=3.;w1=1e4;w2=w1*np.exp(ACCEPTED_L)
    wide_p=(O,g,w1,w2)
    energy_controls=[];all_ground=[];wide_rows=None
    # Real bath-frequency allocations, not Euclidean-frequency histograms.
    strong_p=(1.,4.,2.,8.)
    strong_rows=ground_log_bins(*strong_p,100)
    for name,p,bpd_values in [('scaled',strong_p,(10,30,100)),('wide',wide_p,(1,3,10))]:
        O,g,w1,w2=p
        exact,quad_error=native.log_integral(O,g,w1,np.log(w2/w1))
        for bpd in bpd_values:
            rows=strong_rows if name=='scaled' and bpd==100 else ground_log_bins(*p,bpd)
            summed=sum(r['allocated_shift'] for r in rows)
            error=abs(summed-exact)
            assert error<2e-9,(name,bpd,error)
            linear=sum(r['linear_shift'] for r in rows)
            analytic_linear=g/(2*np.pi)*np.log((O+w2)/(O+w1))
            assert abs(linear-analytic_linear)<2e-11
            energy_controls.append({'control':name,'bins_per_decade':bpd,'bins':len(rows),
                                    'exact_shift':exact,'allocated_sum':summed,
                                    'allocation_sum_residual':error,'linear_sum_residual':abs(linear-analytic_linear),
                                    'first_order_shift':analytic_linear,'leading_log_shift':g*np.log(w2/w1)/(2*np.pi),
                                    'leading_per_decade':g*LN10/(2*np.pi),
                                    'determinant_quad_error_estimate':quad_error})
            if (name=='scaled' and bpd==100) or (name=='wide' and bpd==10):
                all_ground.extend(dict(control=name,**r) for r in rows)
                if name=='wide':wide_rows=rows
    write_csv('ground_shift_log_bins.csv',all_ground)
    # Same total energy, distinct band allocations for different coupling paths.
    p=strong_p;split=4.
    full=native.log_integral(p[0],p[1],p[2],np.log(p[3]/p[2]))[0]
    low_only=native.log_integral(p[0],p[1],p[2],np.log(split/p[2]))[0]
    high_only=native.log_integral(p[0],p[1],split,np.log(p[3]/split))[0]
    low_uniform=allocated_bin(*p,p[2],split)[0]
    high_uniform=allocated_bin(*p,split,p[3])[0]
    allocation_paths={
        'uniform':{'lower':low_uniform,'upper':high_uniform},
        'lower_first':{'lower':low_only,'upper':full-low_only},
        'upper_first':{'lower':full-high_only,'upper':high_only},
    }
    for row in allocation_paths.values():
        assert abs(sum(row.values())-full)<2e-10
    assert abs(allocation_paths['lower_first']['lower']-allocation_paths['upper_first']['lower'])>1e-3
    # Check the numerical change of logarithm base in the actual continuum.
    s=inherited[1];p=(s['omega'],s['gamma_B'],s['omega_1'],s['omega_2'])
    natural=quad(lambda y:np.exp(y)*canonical_density_omega(np.exp(y),*p),np.log(p[2]),np.log(p[3]),epsabs=2e-12)[0]
    assert abs(natural-s['continuum_weight'])<2e-10
    result={'study':'IHD-WEB-035','date_pacific':'2026-12-17',
            'scope':'Measure-preserving log bins and an explicitly specified ground-shift allocation',
            'symbolic_residuals':symbolic,'canonical_controls':canonical,'reference_checks':reference_checks,
            'natural_log_continuum_residual':abs(natural-s['continuum_weight']),
            'energy_controls':energy_controls,'allocation_paths':allocation_paths,
            'accepted_width':{'natural_log':ACCEPTED_L,'decades':ACCEPTED_L/LN10,'source':'corpus/CURRENT_STATUS.md'},
            'grid_examples':[{'bins_per_decade':b,'fractional_width':10**(1/b)-1} for b in (1,10,100,1000)],
            'max_errors':{'canonical_coordinate_change':max(r['coordinate_integral_residual'] for r in canonical),
                          'canonical_sum_rule':max(r['sum_rule_residual'] for r in canonical),
                          'reference_change':max(r['integral_error'] for r in reference_checks),
                          'energy_allocation_sum':max(r['allocation_sum_residual'] for r in energy_controls)},
            'open_inputs':['Physical mode measure','Bound-sector state and full N/M covariance','Metric coupling and compression response','Band-strength normalization','Full continuum PSD-8'],
            'interpretation':'Changing coordinates and specifying an allocation do not select a physical state or a measured energy spectrum'}
    figures(inherited[1],representative_rows,[('Resolved scaled band: Ω = 1, γ_B = 4, ω₁ = 2, ω₂ = 8',strong_p,strong_rows),
                                           ('Wide-band control: approximately equal shift per decade',wide_p,wide_rows)])
    (HERE/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    (HERE/'environment.json').write_text(json.dumps({'python':platform.python_version(),'numpy':np.__version__,
                        'scipy':scipy.__version__,'sympy':sp.__version__,'matplotlib':matplotlib.__version__,
                        'execution':'local CPython'},indent=2)+'\n')
    print(json.dumps({'symbolic_checks':len(symbolic),'canonical_cases':len(canonical),'reference_cases':len(reference_checks),
                     'accepted_width':result['accepted_width'],'max_errors':result['max_errors'],
                     'energy_controls':energy_controls,'allocation_paths':allocation_paths},indent=2))
    return result


if __name__=='__main__':
    main()
