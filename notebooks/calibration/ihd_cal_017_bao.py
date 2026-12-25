
"""IHD-CAL-017: calibrate the IHD background (alpha_I, H0) on SDSS and DESI DR2 BAO at L = ln(T_P/T_gamma).

Needs numpy, scipy and a copy of github.com/CobayaSampler/bao_data.
    BAO_DATA=/path/to/bao_data python ihd_cal_017_bao.py
The fits are comparison values: the framework keeps its frozen alpha_I and H0 (D17.3A-6).
"""
import os, sys, json, numpy as np
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.interpolate import UnivariateSpline, RectBivariateSpline
HERE=Path(__file__).resolve().parent
DD=Path(os.environ.get("BAO_DATA", HERE.parent/"bao_data"))      # github.com/CobayaSampler/bao_data
OR,CK=9e-5,299792.458
L_HBAR=np.log(1.416784e32/2.72548)
HB,C,G,KB=1.054571817e-34,2.99792458e8,6.67430e-11,1.380649e-23; MPC=3.0856775814913673e22
U_GAMMA=np.pi**2*(KB*2.72548)**4/(15*(HB*C)**3); RHO100=3*(1e5/MPC)**2*C**2/(8*np.pi*G)
g=lambda D:np.arctanh(D)+D
def alpha_of(om,L): return brentq(lambda a:a*(1-g(np.sqrt(a/(1+a)))/L)-(1-om-OR),.01,3,xtol=1e-14)
def E_ihd(om,z,L=L_HBAR):
    z=np.asarray(z,float); al=alpha_of(om,L); m=om*(1+z)**3+OR*(1+z)**4; x=m+al
    for _ in range(200):
        n=m+al*(1-g(np.sqrt(al/(al+x)))/L)
        if np.max(abs(n-x))<1e-14: break
        x=n
    return np.sqrt(n)
def E_lcdm(om,z,L=None): z=np.asarray(z,float); return np.sqrt(om*(1+z)**3+OR*(1+z)**4+1-om-OR)
GX,GW=np.polynomial.legendre.leggauss(40)
def dist(E,om,zs,L=L_HBAR):
    zs=np.asarray(zs,float); t=.5*zs[:,None]*(GX+1); chi=(.5*zs[:,None]*GW/E(om,t,L)).sum(1); return chi,E(om,zs,L)
def rd_vec(f):
    r=[l.split() for l in open(f) if l.strip() and l[0]!="#"]; return np.array([float(x[0]) for x in r]),np.array([float(x[1]) for x in r]),[x[2][:2] for x in r]
def gauss(m,c):
    z,d,q=rd_vec(DD/m); return dict(z=z,d=d,q=q,ic=np.linalg.inv(np.loadtxt(DD/c)))
class Survey:
    def __init__(s,name):
        s.name=name; s.g=[]; s.grids=[]; s.n=0
        if name=="DESI DR2": s.g=[gauss("desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_mean.txt","desi_bao_dr2/desi_gaussian_bao_ALL_GCcomb_cov.txt")]
        else:
            s.g=[gauss("sdss_DR12_LRG_BAO_DMDH.dat","sdss_DR12_LRG_BAO_DMDH_covtot.txt"),gauss("sdss_DR16_LRG_BAO_DMDH.dat","sdss_DR16_LRG_BAO_DMDH_covtot.txt"),gauss("sdss_DR16_QSO_BAO_DMDH.txt","sdss_DR16_QSO_BAO_DMDH_covtot.txt")]
            c=np.loadtxt(DD/"sdss_MGS_prob.txt"); al=np.linspace(.8005,1.1985,len(c)); f=UnivariateSpline(al,c-c.min(),s=0,ext=3); s.grids.append((.15,"DV",lambda v:f(np.clip(v/4.29720761315,.8005,1.1985))))
            t=np.loadtxt(DD/"sdss_DR16_ELG_BAO_DVtable.txt"); lo,hi=t[0,0],t[-1,0]; f2=UnivariateSpline(t[:,0],-2*np.log(t[:,1]/t[:,1].max()),s=0,ext=3); s.grids.append((.845,"DV",lambda v:f2(np.clip(v,lo,hi))))
            for fn in ("sdss_DR16_LYAUTO_BAO_DMDHgrid.txt","sdss_DR16_LYxQSO_BAO_DMDHgrid.txt"):
                t=np.loadtxt(DD/fn); x,y=np.unique(t[:,0]),np.unique(t[:,1]); Z=np.full((len(x),len(y)),np.nan)
                Z[np.searchsorted(x,t[:,0]),np.searchsorted(y,t[:,1])]=-2*np.log(t[:,2]/t[:,2].max())
                if np.isnan(Z).any(): raise ValueError(fn)
                h=RectBivariateSpline(x,y,Z); s.grids.append((2.334,"2D",lambda a,b,h=h,x=x,y=y:h.ev(np.clip(a,x[0],x[-1]),np.clip(b,y[0],y[-1]))))
        s.n=sum(len(k["z"]) for k in s.g)+sum(2 if k[1]=="2D" else 1 for k in s.grids)
        s.zall=np.concatenate([k["z"] for k in s.g]+[[k[0] for k in s.grids]])
    def chi2(s,E,om,A,L=L_HBAR):
        """A = c/(H0 r_d); may be an array."""
        A=np.atleast_1d(np.asarray(A,float)); chi,e=dist(E,om,s.zall,L); T={"DM":chi,"DH":1/e,"DV":(s.zall*chi**2/e)**(1/3)}; out=np.zeros(len(A)); i=0
        for k in s.g:
            n=len(k["z"]); th=np.array([T[q][i+j] for j,q in enumerate(k["q"])]); r=k["d"][None]-A[:,None]*th[None]; out+=np.einsum("ai,ij,aj->a",r,k["ic"],r); i+=n
        for z,q,f in s.grids:
            out+= f(A*T["DV"][i]) if q=="DV" else f(A*T["DM"][i],A*T["DH"][i]); i+=1
        return out
OMNU=.06/93.14
def r_drag(omh2,wb): return 55.154*np.exp(-72.3*(OMNU+.0006)**2)/((omh2-OMNU)**.25351*wb**.12807)

def wq(x,w,qs):
    i=np.argsort(x); c=np.cumsum(w[i]); return np.interp(qs,(c-.5*w[i])/c[-1],x[i])
def st(x,w):
    m=(x*w).sum()/w.sum(); q=wq(x,w,[.16,.5,.84,.025,.975]); return dict(mean=float(m),sd=float(np.sqrt((w*(x-m)**2).sum()/w.sum())),q16=float(q[0]),med=float(q[1]),q84=float(q[2]),q025=float(q[3]),q975=float(q[4]))
def shape_post(s,E,oms,hrd,L=L_HBAR):
    return np.array([s.chi2(E,o,CK/100/hrd,L) for o in oms])
def background(om,L=L_HBAR):
    al=alpha_of(om,L); D=np.sqrt(al/(1+al)); m=3*om+4*OR; eps=m/2/(1-al*D*(2-D*D)/(2*L)); F=1-g(D)/L
    return al,D,-1+D*(2-D*D)*eps/(3*L*F),eps-1
if __name__=="__main__":
    S={n:Survey(n) for n in ("SDSS","DESI DR2")}; out={}
    oms=np.linspace(.18,.44,261); hr=np.linspace(90,113,461); hs=np.linspace(.58,.80,331)
    x,wg=np.polynomial.hermite_e.hermegauss(9)
    save={}
    bgv=np.array([background(o) for o in oms])
    for mod,E in (("IHD",E_ihd),("LCDM",E_lcdm)):
        cs={n:shape_post(s,E,oms,hr) for n,s in S.items()}; cs["both, as if independent"]=cs["SDSS"]+cs["DESI DR2"]
        for n,c in cs.items():
            w=np.exp(-.5*(c-c.min())); O,H=np.meshgrid(oms,hr,indexing="ij"); i=np.unravel_index(c.argmin(),c.shape)
            R=dict(chi2=float(c.min()),om_best=float(oms[i[0]]),hrd_best=float(hr[i[1]]),Omega_m=st(O.ravel(),w.ravel()),h_rd=st(H.ravel(),w.ravel()))
            R["corr"]=float(((O-R["Omega_m"]["mean"])*(H-R["h_rd"]["mean"])*w).sum()/w.sum()/R["Omega_m"]["sd"]/R["h_rd"]["sd"])
            wm=w.sum(1)
            if mod=="IHD":
                for k,v in zip(("alpha_I","Delta_0","w_0","q_0"),bgv.T): R[k]=st(v,wm)
                R["Omega_I"]=st(1-OR-oms,wm)
            # BBN: marginalise omega_b
            lp=np.zeros((len(oms),len(hs)))
            for xx,ww in zip(x,wg):
                wb=.02218+.00055*xx
                for a,o in enumerate(oms):
                    v=hs*r_drag(o*hs**2,wb); lp[a]+=ww*np.interp(v,hr,w[a],left=0,right=0)
            O2,H2=np.meshgrid(oms,hs,indexing="ij"); R["H0_BBN"]=st(100*H2.ravel(),lp.ravel()); R["Omega_m_BBN"]=st(O2.ravel(),lp.ravel())
            if mod=="IHD":
                e=(bgv[:,0][:,None]*RHO100*hs[None]**2); R["eps_I_1e-10"]=st(e.ravel()*1e10,lp.ravel()); R["c=eps/(L2 u)"]=st(e.ravel()/(L_HBAR**2*U_GAMMA),lp.ravel()); save[n]=w; save[n+"_bbn"]=lp; R["alpha_I_BBN"]=st(np.broadcast_to(bgv[:,0][:,None],lp.shape).ravel(),lp.ravel())
            out[mod+" | "+n]=R
    # frozen test: IHD-CAL-016 background, ruler free / ruler from BBN
    fz=0.307680442; h0=.67777941
    for n,s in S.items():
        c=s.chi2(E_ihd,fz,CK/100/hr); j=c.argmin()
        rds=[(wb,s.chi2(E_ihd,fz,CK/(100*h0*r_drag(fz*h0*h0,wb)))[0]+((wb-.02218)/.00055)**2) for wb in np.linspace(.0195,.025,551)]; b=min(rds,key=lambda t:t[1])
        out["frozen | "+n]=dict(points=s.n,chi2_ruler_free=float(c.min()),h_rd=float(hr[j]),chi2_BBN=float(b[1]),wb=float(b[0]),rd=float(r_drag(fz*h0*h0,b[0])))
    # joint BBN reference minima
    for n,s in S.items():
        from scipy.optimize import minimize
        f=lambda p:s.chi2(E_ihd,p[0],CK/(100*p[1]*r_drag(p[0]*p[1]**2,p[2])))[0]+((p[2]-.02218)/.00055)**2
        m=minimize(f,[.3,.68,.0222],method="Nelder-Mead",options=dict(xatol=1e-6,fatol=1e-7,maxiter=4000)); out["frozen | "+n]["chi2_BBN_free"]=float(m.fun); out["frozen | "+n]["free"]=[float(v) for v in m.x]
    # band length from data
    Ls=np.array([4,5,6,7,8,10,12,15,20,30,50,73.028468,150,1000]); 
    for n,s in S.items():
        out["L profile | "+n]=[[float(L),float(min(s.chi2(E_ihd,o,CK/100/hr,L).min() for o in np.linspace(.2,.4,81)))] for L in Ls]
    np.savez(HERE/"IHD-CAL-017_grids.npz",oms=oms,hr=hr,hs=hs,**save)
    json.dump(out,open(HERE/"IHD-CAL-017_bao.json","w"),indent=1)
