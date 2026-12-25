"""IHD-CAL-020: does the floor coefficient c = eps_I / (L^2 u_gamma) converge on pi^2/4 = 2.4674?

Theory branch: c = pi^2/4 (complete odd-integer series).  Data: free IHD fits, c left free.
The CMB prior is used once per fit.  "SDSS and DESI" adds both surveys as if independent, which they are not
(shared sky), so its error is a lower limit.

Needs the files of IHD-CAL-018.   BAO_DATA=/path/to/bao_data python IHD-CAL-020_Convergence.py
"""
import sys, json, numpy as np
from pathlib import Path
def _load(f):
    """Load a script by file name; the IHD-SSS-NNN names have hyphens, so a plain import cannot."""
    import importlib.util as u; p=Path(__file__).resolve().parent/f; s=u.spec_from_file_location(p.stem,p); m=u.module_from_spec(s); sys.modules[p.stem]=m; s.loader.exec_module(m); return m
M=_load("IHD-CAL-018_Series.py")
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq, minimize_scalar
K=M.K; C8=M.CINF; GRID=np.linspace(2.26,2.66,11)
def total(wb,h,c,surveys,sn):
    wc=M.omega_c(wb,h,c); t=0
    for k,s in enumerate(surveys): t+=M.chi2("ihd",wb,wc,h,s,sn if k==0 else None,cmb=(k==0))
    return t
def at(c,surveys,sn):
    x,f=M.nm(lambda x: total(x[0],x[1],c,surveys,sn) if .5<x[1]<.9 and .015<x[0]<.03 else 1e30,[.0223,.679+(c-2.467)*.083],[3e-4,4e-3]); return f
def job(a):
    s,sn=a; y=np.array([at(c,s,sn) for c in GRID]); f=CubicSpline(GRID,y); m=minimize_scalar(f,bounds=(GRID[0],GRID[-1]),method="bounded"); g=lambda c:f(c)-m.fun-1
    lo,hi=brentq(g,GRID[0],m.x),brentq(g,m.x,GRID[-1]); d=float(f(C8)-m.fun)
    return dict(surveys=list(s),sn=sn,c=float(m.x),lo=float(lo),hi=float(hi),chi2=float(m.fun),dchi2_theory=d,pull=float(np.sign(m.x-C8)*np.sqrt(max(d,0))))
if __name__=="__main__":
    import multiprocessing as mp
    t=[(s,sn) for s in (("SDSS",),("DESI DR2",),("SDSS","DESI DR2")) for sn in (None,)+M.SN]
    with mp.get_context("fork").Pool(2) as p: r=p.map(job,t,chunksize=1)
    json.dump(r,open("IHD-CAL-020_results.json","w"),indent=1)
    for x in r: print("%-22s %-13s c = %.4f  +%.4f -%.4f   theory: %+.2f sigma"%("+".join(x["surveys"]),x["sn"],x["c"],x["hi"]-x["c"],x["c"]-x["lo"],x["pull"]))
