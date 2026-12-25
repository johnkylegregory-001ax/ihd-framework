"""IHD-CAL-040: the information fraction from shape alone, with no ruler, no clock and no brightness.

A pattern with no preferred direction looks round only if distances across and along the line of sight are converted correctly (Alcock and Paczynski 1979).  Galaxy surveys therefore measure
F_AP(z) = D_M / D_H = E(z) * integral dz'/E(z').  The sound horizon and H0 both cancel.  On the IHD curve F_AP depends on one number, Omega_I0 = 1 - Omega_m0 - Omega_r0.
A universe with no information (matter only) has F_AP = 2 [(1+z)^(3/2) - (1+z)].
Data: DESI DR2 (arXiv:2503.14738) and SDSS (arXiv:2007.08991), with the published correlation between D_M and D_H.
Run beside IHD-CAL-017_BAO.py and the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Needs BAO_DATA.  Writes IHD-CAL-040_results.json and IHD-CAL-040_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from scipy.stats import chi2
def load(n,f): s=importlib.util.spec_from_file_location(n,f); m=importlib.util.module_from_spec(s); sys.modules[n]=m; s.loader.exec_module(m); return m
K=load("cal017","IHD-CAL-017_BAO.py"); S22=load("cal022","IHD-CAL-022_Supernovae.py"); OM=np.linspace(.12,.60,481); EDS=lambda z:2*((1+z)**1.5-(1+z)); OR0=K.OR
def fap(om,z): c,e=K.dist(K.E_ihd,om,np.atleast_1d(z)); return c*e
def measured():
    out=[]
    for sv in ("DESI DR2","SDSS"):
        S=K.Survey(sv)
        for k in S.g:
            C=np.linalg.inv(k["ic"]); q=list(k["q"])
            for z in sorted(set(np.round(k["z"],4))):
                i=[j for j in range(len(q)) if abs(k["z"][j]-z)<1e-3]; m=[j for j in i if q[j]=="DM"]; h=[j for j in i if q[j]=="DH"]
                if m and h: m,h=m[0],h[0]; f=k["d"][m]/k["d"][h]; v=C[m,m]/k["d"][m]**2+C[h,h]/k["d"][h]**2-2*C[m,h]/(k["d"][m]*k["d"][h]); out.append(dict(survey=sv,z=float(z),F=float(f),error=float(f*v**.5),correlation=float(C[m,h]/(C[m,m]*C[h,h])**.5)))
    G=[g for g in K.Survey("SDSS").grids if g[1]=="2D"]; a=np.linspace(28,48,401); b=np.linspace(7,11.5,361); A,B=np.meshgrid(a,b,indexing="ij"); p=np.exp(-.5*sum(np.asarray(g[2](A,B)) for g in G)); f=A/B; m=(p*f).sum()/p.sum(); s=((p*(f-m)**2).sum()/p.sum())**.5; out.append(dict(survey="SDSS",z=2.334,F=float(m),error=float(s),correlation=None)); return out
def compute():
    P=measured(); b=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]["x"]; om0=(b[0]+b[1]+K.OMNU)/b[2]**2; J=dict(omega_I0_planck=1-om0-OR0,points=P,surveys=[]); T={p["z"]:np.array([fap(o,p["z"])[0] for o in OM]) for p in P}
    for p in P: t=T[p["z"]]; inv=lambda f:float(1-np.interp(f,t,OM)-OR0); p.update(ihd=float(fap(om0,p["z"])[0]),matter_only=float(EDS(p["z"])),omega_I0=inv(p["F"]),lo=inv(p["F"]+p["error"]),hi=inv(p["F"]-p["error"]))
    for sv in ("DESI DR2","SDSS"):
        q=[p for p in P if p["survey"]==sv]; c=sum(((T[p["z"]]-p["F"])/p["error"])**2 for p in q); i=c.argmin(); f=np.linspace(OM[0],OM[-1],48001); g=np.interp(f,OM,c-c[i]); k=np.where(g<=1)[0]; ci=sum(((p["ihd"]-p["F"])/p["error"])**2 for p in q); ce=sum(((p["matter_only"]-p["F"])/p["error"])**2 for p in q); J["surveys"].append(dict(survey=sv,values=len(q),omega_I0=float(1-OM[i]-OR0),minus=float(f[k[-1]]-OM[i]),plus=float(OM[i]-f[k[0]]),chi2_best=float(c[i]),chi2_ihd=float(ci),p_ihd=float(chi2.sf(ci,len(q))),chi2_matter_only=float(ce),sigma_from_matter_only=float((ce-c[i])**.5),sigma_from_ihd=float(max(np.interp(om0,OM,c)-c[i],0)**.5)))
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-040_results.json","w"),indent=1); return dict(om0=om0),J
def draw(R,J,name="IHD-CAL-040_fig1.png"):
    plt=S22.style(); plt.rcParams["mathtext.fontset"]="dejavusans"; OR,MU,BG,FG,BL,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#FF8FA3"; STY={"DESI DR2":(BL,"o",-.012),"SDSS":(RO,"s",.012)}; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.092,.42,.878,.435]); bx=fig.add_axes([.092,.135,.878,.215]); z=np.linspace(.02,2.6,200); f=fap(R["om0"],z)
    ax.fill_between(z,f/z,EDS(z)/z,color=OR,alpha=.10,lw=0); ax.plot(z,EDS(z)/z,color=MU,lw=2.4,ls=(0,(4,3))); ax.plot(z,f/z,color=OR,lw=4)
    for p in J["points"]:
        c,m,d=STY[p["survey"]]; ax.errorbar(p["z"]+d,p["F"]/p["z"],yerr=p["error"]/p["z"],fmt=m,color=c,ms=10.5,lw=2.4,mec=BG,mew=.8,zorder=5); bx.errorbar(p["z"]+d,p["omega_I0"],yerr=[[max(p["omega_I0"]-p["lo"],0)],[max(p["hi"]-p["omega_I0"],0)]],fmt=m,color=c,ms=10.5,lw=2.4,mec=BG,mew=.8,zorder=5)
    ax.set_xlim(0,2.6); ax.set_ylim(.95,2.6); ax.set_yticks([1,1.5,2,2.5]); ax.set_xticks([0,.5,1,1.5,2,2.5],[]); ax.set_ylabel("Shape of the pattern, $D_M/(z\\,D_H)$"); ax.text(1.02,1.88,"Matter only, no information",color=MU,fontweight="bold",ha="right",va="center"); ax.text(1.55,1.45,"IHD, $\\Omega_{\\mathrm{I}0}$ = %.3f"%J["omega_I0_planck"],color=OR,fontweight="bold",fontsize=16,va="center")
    for i,(s,(c,m,_)) in enumerate(STY.items()): ax.plot(.09,2.45-.13*i,m,color=c,ms=10.5); ax.text(.14,2.45-.13*i,s,color=c,fontweight="bold",va="center")
    bx.axhline(J["omega_I0_planck"],color=OR,lw=3.4,zorder=2); bx.set_xlim(0,2.6); bx.set_ylim(.38,.90); bx.set_yticks([.4,.6,.8]); bx.set_xticks([0,.5,1,1.5,2,2.5]); bx.set_xlabel("Redshift z   (today \u2192 past)"); bx.set_ylabel("Information\nfraction today")
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"Shape alone sees the information",27,fontweight="bold"); T(.906,"A round pattern looks squashed if the wrong universe is assumed. That needs no ruler, no clock and no brightness.",14.5,"#D5DBEC")
    q=J["surveys"]; T(.033,"From shape alone, today: "+",  ".join("%s %.3f +%.3f \u2212%.3f"%(s["survey"],s["omega_I0"],s["plus"],s["minus"]) for s in q)+". The surveys overlap on the sky.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-040.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1]))
