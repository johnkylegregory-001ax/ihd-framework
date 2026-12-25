"""IHD-CAL-022: the Planck-only IHD curve against four supernova sets.

The curve is the IHD-CAL-021 best fit to Planck 2018 alone with c = pi^2/4 held.  Nothing is refitted here except each set's absolute magnitude, which is marginalised.
Reads IHD-CAL-021_results.json.  Needs the IHD-CAL-021 scripts beside it, and de_fit.py with its supernova files (data/fetch_sn.sh).  Writes IHD-CAL-022_results.json and IHD-CAL-022_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from pathlib import Path
from scipy.stats import chi2
from scipy.optimize import minimize_scalar,brentq
for _p in ("../desi","../revision-analysis/desi","../../analysis/desi","desi"): sys.path.append(str((Path(__file__).resolve().parent/_p).resolve()))
import de_fit as DE
s=importlib.util.spec_from_file_location("cal021model","IHD-CAL-021_Model.py"); M=importlib.util.module_from_spec(s); sys.modules["cal021model"]=M; s.loader.exec_module(M)
SETS=(("pantheonplus","Pantheon+"),("union3","Union3"),("desy5","DES-SN5YR"),("dovekie","DES, recalibrated"))
Z=np.concatenate([[0],np.geomspace(1e-4,2.6,1200)]); CK=299792.458
def distance(m,x):
    p=M.base(*x[:6])
    if m=="ihd": d=M.camb.dark_energy.DarkEnergyPPF(); d.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=d
    r=M.camb.get_background(p); return r.comoving_radial_distance(Z)
def flat(om,h=.68,r=9e-5):
    f=lambda z:CK/(100*h)/np.sqrt(om*(1+z)**3+r*(1+z)**4+1-om-r); q=np.zeros_like(Z); gx,gw=np.polynomial.legendre.leggauss(8); a,b=Z[:-1],Z[1:]
    q[1:]=np.cumsum((f((b-a)[:,None]/2*gx+((a+b)/2)[:,None])*gw).sum(1)*(b-a)/2); return q
at=lambda D:(lambda z:np.interp(z,Z,D))
def residual(S,D):
    """Magnitude minus the curve, with the best absolute magnitude taken out, and averages in redshift bins (full covariance)."""
    mu=5*np.log10((1+S.zhel)*np.interp(S.zcmb,Z,D))+25; r=S.mag-mu; o=(S.icov@r).sum()/S.icov.sum(); r=r-o; n=len(r)
    if n<40: return r,S.zcmb,r,np.sqrt(np.diag(np.linalg.pinv(S.icov)))
    e=np.unique(np.quantile(S.zcmb,np.linspace(0,1,13))); k=np.clip(np.searchsorted(e,S.zcmb,"right")-1,0,len(e)-2); X=np.eye(len(e)-1)[k]; C=np.linalg.inv(X.T@S.icov@X)
    return r,np.array([S.zcmb[k==i].mean() for i in range(len(e)-1)]),C@(X.T@(S.icov@r)),np.sqrt(np.diag(C))
def compute():
    B={b["branch"]:b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None}; D=distance("ihd",B["theory"]["x"]); DL=distance("lcdm",B["lcdm"]["x"]); E=flat(1.)
    J=dict(curve="IHD-CAL-021 best fit to Planck 2018, c = pi^2/4",sets=[]); R=dict(z=Z,D=D,E=E,DL=DL)
    for k,n in SETS:
        S=DE.supernovae(k); f=lambda om:float(S.chi2(at(flat(om)))); o=minimize_scalar(f,bounds=(.1,.6),method="bounded",options=dict(xatol=1e-6)); c=float(S.chi2(at(D))); N=len(S.mag)
        lo,hi=(brentq(lambda v:f(v)-o.fun-1,*b) for b in ((.1,o.x),(o.x,.7)))
        J["sets"].append(dict(set=n,values=N,z_max=float(S.zcmb.max()),chi2_ihd=c,p=float(chi2.sf(c,N-1)),chi2_lcdm_planck=float(S.chi2(at(DL))),omega_m_alone=o.x,minus=o.x-lo,plus=hi-o.x,chi2_alone=o.fun,distance_sigma=(max(c-o.fun,0))**.5,chi2_matter_only=float(S.chi2(at(E))))); R[k]=(S.zcmb,*residual(S,D))
    json.dump(J,open("IHD-CAL-022_results.json","w"),indent=1); return R,J
def style():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":"#0B1124","axes.facecolor":"#0B1124","savefig.facecolor":"#0B1124","text.color":"#F4F0E6","axes.labelcolor":"#F4F0E6","axes.edgecolor":"#6B779C","xtick.color":"#B4BEDA","ytick.color":"#B4BEDA"}); return plt
def draw(R,J,name="IHD-CAL-022_fig1.png"):
    plt=style(); OR,BL,RO,PT,MU,BG="#FFB547","#8FC2FF","#FF8FA3","#DCE4F7","#B4BEDA","#0B1124"; z,D,E=R["z"][1:],R["D"][1:],R["E"][1:]; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.47,.888,.385]); bx=fig.add_axes([.082,.135,.888,.27],sharex=ax)
    mu=lambda d:5*np.log10((1+z)*d)+25; k=z>.0095; zp,rp=R["pantheonplus"][:2]; ax.plot(zp,np.interp(zp,z,mu(D))+rp,".",ms=4.5,color=PT,alpha=.55,mew=0); ax.plot(z[k],mu(D)[k],color=OR,lw=3); i=np.argmin(abs(z-.01)); d=mu(E)-mu(D); d=d-d[i]; ax.plot(z[k],(mu(D)+d)[k],color=MU,lw=1.8,ls=(0,(5,4)))
    ax.set_xscale("log"); ax.set_xlim(.0095,2.6); ax.set_ylabel("Distance modulus (mag)\nfainter, farther \u2192"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True); ax.tick_params(labelbottom=False); ax.text(.0115,43.6,"Pantheon+: %s light curves"%format(J["sets"][0]["values"],","),color=PT); ax.text(.0115,42.2,"IHD, set by Planck alone",color=OR,fontsize=15,fontweight="bold")
    bx.plot(z[k],d[k],color=MU,lw=1.8,ls=(0,(5,4))); bx.axhline(0,color=OR,lw=3); bx.text(.30,-.40,"A universe with\nmatter only",color=MU,ha="right",va="center",fontsize=12.5)
    for (key,n),c,m,f in zip(SETS,(PT,RO,BL,BL),"os^D",(PT,RO,BG,BL)): _,_,zb,rb,eb=R[key]; bx.errorbar(zb*dict(union3=1.0,desy5=.985,dovekie=1.015).get(key,1),rb,yerr=eb,fmt=m,color=c,mfc=f,ms=7,lw=1.4,label=n,zorder=4)
    bx.set_ylim(-.82,.30); bx.set_ylabel("Minus the IHD curve (mag)"); bx.set_xlabel("Redshift z"); bx.set_xticks([.01,.02,.05,.1,.2,.5,1,2],["0.01","0.02","0.05","0.1","0.2","0.5","1","2"]); bx.minorticks_off(); bx.legend(frameon=False,loc="lower left",fontsize=12.5,handletextpad=.3)
    T=lambda y,t,s,c="#F4F0E6",**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); T(.957,"Exploding stars follow the curve set by the oldest light",27,fontweight="bold"); T(.906,"The IHD line is fitted to Planck only. Each supernova set adds nothing but its own brightness scale.",14.5,"#D5DBEC")
    T(.036,"\u03c7\u00b2 / values: "+",  ".join("%s %.1f / %d"%(a["set"],a["chi2_ihd"],a["values"]) for a in J["sets"])+".\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-022.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__":
    a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
