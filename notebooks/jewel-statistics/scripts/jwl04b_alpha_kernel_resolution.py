"""How many independent features of g(eps) can eight temperatures resolve?

Once D_I is a field the geometry supplies (spec rev7 5h), g = g(eps) varies across
the spectrum, while Gate 4 fits ONE alpha per temperature. So alpha_T is a linear
transform of g(eps),

    alpha_T = INT g(eps) K_T(eps) deps ,      K_T = (d slope_T / d g(eps)) / (s1 - s0)

and the question "what can this dataset say about g(eps)?" is the conditioning of K.
This is a Fredholm problem of the first kind: the singular values decay fast and the
number above the noise floor is the number of resolvable features.

BLIND-SAFE. Uses the forward model only -- no measured alpha, no Fig3b. It is a
property of the experiment DESIGN and may be run before Gate 4.

CAVEAT: level_cap is truncated to 2500 for speed. At the hottest temperatures the
default cap is 40*t_reduced ~ 5500, so the high-T rows are truncated -- visible as
row sums drifting from 1.0 to ~0.86. The singular-value DECAY is robust to this
(it is generic for smooth kernels); the exact mode count is not. Re-run with the
full cap before quoting a number.
"""
import sys, time
sys.path.insert(0,'src')
import numpy as np
from haldane_wu import solve_haldane_wu_log_w
from thermodynamics import _default_level_cap, level_sum_internal_energy
from gate4 import omega_z, reduced_t, ges_slope, SlopeInverter, PRIMARY_DOMAIN

def occ_perlevel(t_red, beta_mu, gvec, cap):
    """Level occupations with a PER-LEVEL g. Reduces to the scalar path when gvec is flat."""
    k=np.arange(cap,dtype=float); lev=(k+0.5)/t_red; x=lev-beta_mu
    w=np.empty(cap)
    for gval in np.unique(gvec):
        m=(gvec==gval)
        if gval<=0.0:   w[m]=np.expm1(x[m])
        elif gval>=1.0: w[m]=np.exp(x[m])
        else:           w[m]=np.exp(np.asarray(solve_haldane_wu_log_w(x[m],gval),float))
    return lev, 1.0/(w+gvec)

def internal_energy_perlevel(n_tot,t_red,gvec,cap):
    lo,hi=-200.0,200.0
    if np.any(gvec<=0.0): hi=0.5/t_red-1e-15
    for _ in range(60):
        mid=0.5*(lo+hi)
        lev,o=occ_perlevel(t_red,mid,gvec,cap)
        if o.sum()<n_tot: lo=mid
        else: hi=mid
    bm=0.5*(lo+hi); lev,o=occ_perlevel(t_red,bm,gvec,cap)
    N=o.sum()
    # E_internal = E_total/2 exactly (harmonic virial), matching level_sum_internal_energy
    return 0.5*float((lev*o).sum()/N), lev, o

def slope_perlevel(y,t_red,gvec,cap,step=1e-3):
    h=step*max(y,1e-3)
    hot=internal_energy_perlevel((y+h)*t_red,t_red,gvec,cap)[0]
    cold=internal_energy_perlevel((y-h)*t_red,t_red,gvec,cap)[0]
    return (hot-cold)/(2*h)

T=840.0; fz=omega_z(T); t_red=reduced_t(T,fz); cap=min(_default_level_cap(t_red),4000)
y=6.0
print(f"T={T} nK  t_reduced={t_red:.2f}  level_cap={cap}")
print("\nVALIDATION: per-level path vs the frozen scalar path, flat g")
for gv in (1.0,0.5,0.0):
    a=slope_perlevel(y,t_red,np.full(cap,gv),cap)
    b=ges_slope(y,t_red,max(gv,1e-9))
    print(f"  g={gv:4.2f}: per-level {a:.8f}   scalar {b:.8f}   diff {abs(a-b):.2e}")

print("\n" + "="*78)
print("THE KERNEL   alpha_T = INT g(eps) K_T(eps) deps   -- computed from the forward")
print("model only. No measured alpha, no sealed figure. This is a property of the")
print("EXPERIMENT DESIGN, available before Gate 4 runs.")
print("="*78)
NB=14
TEMPS=[t for t in PRIMARY_DOMAIN]
K=[]; t0=time.time()
for Tn in TEMPS:
    fz=omega_z(float(Tn)); tr=reduced_t(float(Tn),fz); cp=min(_default_level_cap(tr),2500)
    inv=SlopeInverter(6.0,tr); span=inv.s1-inv.s0
    base=np.full(cp,0.5)
    s0=slope_perlevel(6.0,tr,base,cp)
    edges=np.linspace(0,cp,NB+1).astype(int)
    row=[]
    for b in range(NB):
        gp=base.copy(); gp[edges[b]:edges[b+1]]+=0.05
        row.append((slope_perlevel(6.0,tr,gp,cp)-s0)/0.05/span)
    K.append(row)
    print(f"  T={Tn:>5} nK  t_red={tr:6.1f}  row sum = {sum(row):+.4f} (should be ~1: a "
          f"uniform +dg shifts alpha by dg)")
K=np.array(K); print(f"  [{time.time()-t0:.0f}s]")
U,S,Vt=np.linalg.svd(K,full_matrices=False)
print(f"\n  Singular values of the {K.shape[0]}x{K.shape[1]} kernel:")
print("   "+"  ".join(f"{s:.3e}" for s in S))
print(f"\n  ratio s_i/s_0:")
print("   "+"  ".join(f"{s/S[0]:.2e}" for s in S))
n_res=int(np.sum(S/S[0] > 1e-3))
print(f"\n  Modes above 1e-3 of the leading singular value: {n_res}")
print(f"  => eight temperatures resolve about {n_res} independent feature(s) of g(eps).")
