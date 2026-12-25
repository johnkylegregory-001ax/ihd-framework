"""IHD-CAL-018: the odd-integer series closure eps_I = c L^2 u_gamma against SDSS, DESI DR2, the compressed CMB prior and supernovae.

c_N = 2 sum_{n<N} 1/(2n+1)^2, which converges to pi^2/4 (Revision 16.1, eq. 9).
Free fit: omega_b, omega_c, h.   Closure fit: omega_b, h; omega_c follows from the floor.

Needs camb, de_fit.py, IHD-CAL-017_BAO.py and the supernova files (data/fetch_sn.sh). About 2 minutes on two cores.
    BAO_DATA=/path/to/bao_data python IHD-CAL-018_Series.py
"""
import sys, json, numpy as np
import os
from pathlib import Path
# de_fit.py lives with the earlier DESI fits
for _p in ("../desi", "../revision-analysis/desi", "../../analysis/desi"): sys.path.append(str((Path(__file__).resolve().parent / _p).resolve()))
def _load(f):
    """Load a script by file name; the IHD-SSS-NNN names have hyphens, so a plain import cannot."""
    import importlib.util as u; p=Path(__file__).resolve().parent/f; s=u.spec_from_file_location(p.stem,p); m=u.module_from_spec(s); sys.modules[p.stem]=m; s.loader.exec_module(m); return m
import de_fit as DE; K=_load("IHD-CAL-017_BAO.py")
from scipy.optimize import minimize
DE.L_LOG=K.L_HBAR; LU=K.L_HBAR**2*K.U_GAMMA; CINF=np.pi**2/4
S={n:K.Survey(n) for n in ("SDSS","DESI DR2")}
SN=("pantheonplus","union3","desy5","dovekie")
def c_N(N): return 2*np.sum(1/(2*np.arange(N)+1.)**2)
def omega_c(wb,h,c):
    al=c*LU/(K.RHO100*h*h); ode=al*(1-K.g(np.sqrt(al/(1+al)))/K.L_HBAR)
    r=DE.camb.get_background(DE._params(wb,.12,h),no_thermo=True).get_Omega("de")
    return .12+(r-ode)*h*h
def chi2(model,wb,wc,h,survey=None,sn=None,cmb=True,parts=False):
    if not(.015<wb<.03 and .05<wc<.2 and .5<h<.9): return 1e30
    r=DE.background(model,wb,wc,h); d=r.get_derived_params(); out={}
    if survey:
        s=S[survey]; z=s.zall; rd=d["rdrag"]; DM=r.comoving_radial_distance(z)/rd; DH=K.CK/r.hubble_parameter(z)/rd; T={"DM":DM,"DH":DH,"DV":(z*DM**2*DH)**(1/3)}; c=0; i=0
        for k in s.g:
            v=k["d"]-np.array([T[q][i+j] for j,q in enumerate(k["q"])]); c+=v@k["ic"]@v; i+=len(v)
        for zz,q,f in s.grids: c+=float(f(T["DV"][i])) if q=="DV" else float(f(T["DM"][i],T["DH"][i])); i+=1
        out["bao"]=float(c)
    if cmb: v=np.array([d["thetastar"]/100,wb,wb+wc])-DE.CMB_MEAN; out["cmb"]=float(v@DE.CMB_ICOV@v)
    if sn: g=r.comoving_radial_distance(DE._ZGRID); out["sn"]=float(DE.supernovae(sn).chi2(lambda z:np.interp(z,DE._ZGRID,g)))
    return out if parts else sum(out.values())
def nm(f,x0,st):
    x0=np.array(x0); b=None
    for _ in range(4):
        m=minimize(f,x0,method="Nelder-Mead",options=dict(initial_simplex=np.vstack([x0,x0+np.diag(st)]),xatol=1e-7,fatol=1e-6,maxiter=600))
        if b is not None and abs(b.fun-m.fun)<1e-5: b=m if m.fun<b.fun else b; break
        b=m if b is None or m.fun<b.fun else b; x0=b.x
    return b.x,float(b.fun)
def free(model,survey,sn): 
    x,f=nm(lambda x:chi2(model,*x,survey,sn),[.0223,.1195,.68],[3e-4,2e-3,1e-2]); return [float(v) for v in x],f
def closed(c,survey,sn):
    f=lambda x:chi2("ihd",x[0],omega_c(x[0],x[1],c),x[1],survey,sn) if .5<x[1]<.9 and .015<x[0]<.03 else 1e30
    x,v=nm(f,[.0223,.679],[3e-4,4e-3]); return [float(x[0]),float(omega_c(x[0],x[1],c)),float(x[1])],v
def sig(c,survey,sn,x,f0):
    """68 per cent error on H0 with the closure held, by profiling omega_b."""
    from scipy.optimize import minimize_scalar, brentq
    pr=lambda h:minimize_scalar(lambda wb:chi2("ihd",wb,omega_c(wb,h,c),h,survey,sn),bounds=(.0215,.0232),method="bounded",options=dict(xatol=1e-7)).fun-f0-1
    return 50*(brentq(pr,x[2],x[2]+.02,xtol=1e-5)-brentq(pr,x[2]-.02,x[2],xtol=1e-5))
def job(a):
    k=a[0]
    if k=="free": x,f=free(*a[1:]); 
    else: x,f=closed(*a[1:])
    r=dict(kind=k,args=list(a[1:]),x=x,chi2=f,om=(x[0]+x[1]+.06/93.14)/x[2]**2,parts=chi2(a[1] if k=="free" else "ihd",*x,a[2],a[3],parts=True))
    if k=="closed" and abs(a[1]-CINF)<1e-12: r["sH0"]=sig(a[1],a[2],a[3],x,f)
    return r

if __name__=="__main__":
    import multiprocessing as mp
    t=[]
    for s in S:
        for sn in (None,)+SN: t+=[("free","ihd",s,sn),("free","lcdm",s,sn),("closed",CINF,s,sn)]
        t+=[("closed",float(c),s,None) for c in [c_N(n) for n in (1,2,3,4,5,6,8,10,15,20,37,100)]+[2.5,2.55,2.6]]
    with mp.get_context("fork").Pool(2) as p: r=p.map(job,t,chunksize=1)
    json.dump(r,open("IHD-CAL-018_results.json","w"),indent=1)
    for x in r: print(x["kind"],x["args"],"chi2 %.3f  H0 %.3f  Omega_m %.5f"%(x["chi2"],100*x["x"][2],x["om"]))
