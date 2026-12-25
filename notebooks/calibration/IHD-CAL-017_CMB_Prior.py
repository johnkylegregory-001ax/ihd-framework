
"""IHD-CAL-017: IHD at L_hbar on SDSS or DESI BAO with the DESI DR2 compressed CMB prior (theta_*, omega_b, omega_bc).

Needs camb, IHD-CAL-017_BAO.py, and de_fit.py from the DESI fits. Takes about 4 minutes on two cores.
    BAO_DATA=/path/to/bao_data python IHD-CAL-017_CMB_Prior.py
"""
import sys, json, time, numpy as np
import os
from pathlib import Path
# de_fit.py lives with the earlier DESI fits
for _p in ("../desi", "../revision-analysis/desi", "../../analysis/desi"): sys.path.append(str((Path(__file__).resolve().parent / _p).resolve()))
def _load(f):
    """Load a script by file name; the IHD-SSS-NNN names have hyphens, so a plain import cannot."""
    import importlib.util as u; p=Path(__file__).resolve().parent/f; s=u.spec_from_file_location(p.stem,p); m=u.module_from_spec(s); sys.modules[p.stem]=m; s.loader.exec_module(m); return m
import de_fit as DE; K=_load("IHD-CAL-017_BAO.py")
from scipy.optimize import minimize
S={n:K.Survey(n) for n in ("SDSS","DESI DR2")}
def total(model,x,s,L=K.L_HBAR,parts=False):
    DE.L_LOG=L; wb,wc,h=x
    if not(.015<wb<.03 and .05<wc<.2 and .5<h<.9): return 1e30
    r=DE.background(model,wb,wc,h); d=r.get_derived_params(); z=s.zall; rd=d["rdrag"]
    DM=r.comoving_radial_distance(z)/rd; DH=K.CK/r.hubble_parameter(z)/rd; T={"DM":DM,"DH":DH,"DV":(z*DM**2*DH)**(1/3)}; c=0; i=0
    for k in s.g:
        t=np.array([T[q][i+j] for j,q in enumerate(k["q"])]); v=k["d"]-t; c+=v@k["ic"]@v; i+=len(t)
    for zz,q,f in s.grids:
        c+=float(f(T["DV"][i])) if q=="DV" else float(f(T["DM"][i],T["DH"][i])); i+=1
    v=np.array([d["thetastar"]/100,wb,wb+wc])-DE.CMB_MEAN; cm=v@DE.CMB_ICOV@v
    return (float(c),float(cm)) if parts else float(c+cm)
def best(model,s,L=K.L_HBAR,x0=(.02223,.1198,.682)):
    b=None
    for _ in range(3):
        m=minimize(lambda x:total(model,x,s,L),x0,method="Nelder-Mead",options=dict(initial_simplex=np.array([x0]+[np.add(x0,e) for e in np.diag([3e-4,2e-3,1e-2])]),xatol=1e-7,fatol=1e-6,maxiter=600)); x0=m.x
        if b is None or m.fun<b.fun: b=m
    return b.x,float(b.fun)
def chain(a):
    n,seed,N=a; s=S[n]; rng=np.random.default_rng(seed); x,c=best("ihd",s); C=np.array([[1.4e-4,0,0],[0,7e-4,0],[0,0,3e-3]])**2; out=[]; hist=[]
    for i in range(N):
        if i in(300,900): C=np.cov(np.array(hist[-i//2:]).T)
        y=rng.multivariate_normal(x,C*2.4**2/3); cy=total("ihd",y,s)
        if np.log(rng.random())<(c-cy)/2: x,c=y,cy
        hist.append(x)
        if i>=1200: out.append(list(x)+[c])
    return n,seed,out
def job(a): return ("chain",)+chain(a[1]) if a[0]=="chain" else ("best",a[1],a[2],a[3])+best(a[1],S[a[2]],a[3])

if __name__=="__main__":
    import multiprocessing as mp
    t=[("chain",(n,sd,7200)) for n in S for sd in (1,2)]+[("best",m,n,K.L_HBAR) for n in S for m in ("ihd","lcdm")]
    with mp.get_context("fork").Pool(2) as p: r=p.map(job,t,chunksize=1)
    OMNU=.06/93.14; out={}; DE.L_LOG=K.L_HBAR
    for n in S:
        X=np.vstack([np.array(a[3])[::40] for a in r if a[0]=="chain" and a[1]==n]); h=X[:,2]
        al=np.array([DE.ihd_sector(*x[:3])[3] for x in X]); e=al*K.RHO100*h*h
        q=dict(H0=100*h,Omega_m=(X[:,0]+X[:,1]+OMNU)/h**2,alpha_I=al,eps_I_1e10=e*1e10,eps_over_L2u=e/(K.L_HBAR**2*K.U_GAMMA))
        out[n]={k:[float(v.mean()),float(v.std())] for k,v in q.items()}
        for a in r:
            if a[0]=="best" and a[2]==n: out[n]["chi2_"+a[1]]=a[5]
        print(n,{k:np.round(v,4).tolist() for k,v in out[n].items()})
    json.dump(out,open("IHD-CAL-017_cmb.json","w"),indent=1)
