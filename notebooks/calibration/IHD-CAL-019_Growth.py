"""IHD-CAL-019: the clustering amplitude sigma_8 on the frozen IHD background, from SDSS growth data.

Background (frozen, D17.3A-6): L = 73.028468, alpha_I = 0.7058279389, H_0 = 67.777941.
Growth: linear, smooth information sector (mu = Sigma = 1, D16-13).  f sigma_8(z) = sigma_8 f(z) D(z)/D(0).
Free: sigma_8 and the ruler scale r_d.  Data: SDSS BAO + redshift-space distortions (DR7, DR12, DR16).
Then: sigma_8 predicted from the Planck primordial amplitude through the same growth, and the growth index gamma.

Needs numpy, scipy, camb, IHD-CAL-017_BAO.py and github.com/CobayaSampler/bao_data.
    BAO_DATA=/path/to/bao_data python IHD-CAL-019_Growth.py
"""
import os, sys, json, numpy as np
from pathlib import Path
def _load(f):
    """Load a script by file name; the IHD-SSS-NNN names have hyphens, so a plain import cannot."""
    import importlib.util as u; p=Path(__file__).resolve().parent/f; s=u.spec_from_file_location(p.stem,p); m=u.module_from_spec(s); sys.modules[p.stem]=m; s.loader.exec_module(m); return m
K=_load("IHD-CAL-017_BAO.py")
from scipy.integrate import solve_ivp
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import minimize, brentq
AL,H0,OR,L=0.7058279389,67.777941,K.OR,K.L_HBAR
OM=1-OR-AL*(1-K.g(np.sqrt(AL/(1+AL)))/L)
assert abs(K.alpha_of(OM,L)-AL)<1e-10
E={"IHD":lambda z:K.E_ihd(OM,z),"LCDM":lambda z:K.E_lcdm(OM,z)}
def growth(m,gamma=None):
    """Returns f(z) and D(z), D = a deep in matter domination."""
    e=E[m]; N=np.linspace(np.log(1/301.),0,6001); z=np.exp(-N)-1; e2=e(z)**2; eps=-.5*np.gradient(np.log(e2),N,edge_order=2); om=OM*np.exp(-3*N)/e2
    if gamma is None:
        fn=lambda n,y:[y[1],-(2-np.interp(n,N,eps))*y[1]+1.5*np.interp(n,N,om)*y[0]]
        y=solve_ivp(fn,[N[0],0],[np.exp(N[0])]*2,t_eval=N,rtol=1e-9,atol=1e-13).y; D,f=y[0],y[1]/y[0]
    else:
        f=om**gamma; D=np.exp(np.concatenate([[0],np.cumsum(.5*(f[1:]+f[:-1])*np.diff(N))])); D*=growth(m)[2][0]/D[0]
    return N,f,D
class Data:
    def __init__(s):
        d=K.DD; r=lambda f:[l.split() for l in open(d/f) if l.strip()]
        s.g=[]
        for t in ("LRG","QSO"):
            q=r(f"sdss_DR16_BAOplus_{t}_FSBAO_DMDHfs8.dat"); s.g.append((np.array([float(x[0]) for x in q]),np.array([float(x[1]) for x in q]),[x[2] for x in q],np.linalg.inv(np.loadtxt(d/f"sdss_DR16_BAOplus_{t}_FSBAO_DMDHfs8_covtot.txt"))))
        t=np.loadtxt(d/"sdss_DR16_ELG_FSBAO_DMDHfs8gridlikelihood.txt"); ax=[np.unique(t[:,i]) for i in range(3)]; n=[len(a) for a in ax]
        o=np.lexsort((t[:,2],t[:,1],t[:,0])); s.elg=RegularGridInterpolator(ax,-2*np.log(t[o,3].reshape(n)/t[:,3].max()+1e-300),bounds_error=False,fill_value=1e3)
        s.mgs=(.15,.53,.16)                                                   # Alam et al. 2021, Table III
    def model(s,m,gamma=None):
        N,f,D=growth(m,gamma); F=f*D/D[-1] if gamma is None else f*D
        fD=lambda z:np.interp(-np.log(1+np.asarray(z,float)),N,F)
        dist=lambda z:K.dist(lambda om,t,l:E[m](t),OM,np.atleast_1d(z)); return fD,dist
    def chi2(s,s8,rd,mod,parts=False):
        fD,dist=mod; A=K.CK/(H0*rd); out={}
        for (z,d,q,ic),nm in zip(s.g,("BOSS+LRG","QSO")):
            c,e=dist(z); th=np.array([A*c[i] if k[:2]=="DM" else A/e[i] if k[:2]=="DH" else s8*fD(z[i]) for i,k in enumerate(q)]); v=d-th; out[nm]=float(v@ic@v)
        c,e=dist(.845); out["ELG"]=float(s.elg([[A*c[0],A/e[0],s8*fD(.845)]])[0]); out["MGS"]=float(((s8*fD(.15)-s.mgs[1])/s.mgs[2])**2)
        return out if parts else sum(out.values())
def fit(D,mod,fixed=None):
    m=minimize(lambda p:D.chi2(p[0],p[1],mod),[.82,147.5],method="Nelder-Mead",options=dict(xatol=1e-5,fatol=1e-7,maxiter=2000))
    pr=lambda x:minimize(lambda p:D.chi2(x,p[0],mod),[m.x[1]],method="Nelder-Mead",options=dict(xatol=1e-4,fatol=1e-7)).fun-m.fun-1
    return m.x,m.fun,brentq(pr,m.x[0]-.12,m.x[0]),brentq(pr,m.x[0],m.x[0]+.12)
def sigma8_cmb(model,lnA=3.044,ns=.9649,wb=.02237):
    import camb
    h=H0/100; mnu=.06; wc=OM*h*h-wb-mnu/93.14
    p=camb.set_params(H0=H0,ombh2=wb,omch2=wc,mnu=mnu,num_massive_neutrinos=1,nnu=3.044,TCMB=2.7255,As=np.exp(lnA)*1e-10,ns=ns,tau=.0544)
    if model=="IHD":
        a=np.geomspace(1e-5,1,3001); e2=K.E_ihd(OM,1/a-1)**2; lr=np.log(e2-OM/a**3-OR/a**4) if False else np.log(AL*(1-K.g(np.sqrt(AL/(AL+e2)))/L)); w=-1-np.gradient(lr,np.log(a),edge_order=2)/3
        de=camb.dark_energy.DarkEnergyPPF(); de.set_w_a_table(a,w); p.DarkEnergy=de
    p.set_matter_power(redshifts=[0.],kmax=5.); r=camb.get_results(p); return float(r.get_sigma8()[0]),float(r.get_fsigma8()[0])
if __name__=="__main__":
    D=Data(); out=dict(Omega_m0=OM)
    for m in E:
        mod=D.model(m); x,c,lo,hi=fit(D,mod); s,fs=sigma8_cmb(m)
        out[m]=dict(sigma8=x[0],lo=lo,hi=hi,r_d=x[1],chi2=c,parts=D.chi2(*x,mod,parts=True),sigma8_cmb=s,fsigma8_0_cmb=fs,chi2_at_cmb=min(D.chi2(s,r,mod) for r in np.linspace(142,153,221)))
        z=[.07,.15,.38,.51,.698,.845,1.48]; out[m]["fsigma8_fit"]={str(q):float(x[0]*mod[0](q)) for q in z}; out[m]["fsigma8_cmb"]={str(q):float(s*mod[0](q)) for q in z}
        # growth index with the early amplitude fixed by the CMB
        _,_,Dg=growth(m); gam=np.linspace(.3,1.,71); amp=s/Dg[-1]
        ch=np.array([min(D.chi2(amp,r,D.model(m,g_)) for r in np.linspace(143,152,37)) for g_ in gam])
        from scipy.interpolate import CubicSpline
        sp=CubicSpline(gam,ch); gg=np.linspace(.3,1,70001); v=sp(gg); i=v.argmin(); ok=gg[v<v[i]+1]
        out[m]["gamma"]=[float(gg[i]),float(ok[0]),float(ok[-1])]; out[m]["gamma_chi2"]=float(v[i]); out[m]["gamma_055"]=float(sp(.55))
    json.dump(out,open("IHD-CAL-019_results.json","w"),indent=1); print(json.dumps(out,indent=1))
