"""IHD-CAL-055: the whole distance ladder against the IHD curve.  Which rung opens the gap?

Rung 1: geometry (parallax, eclipsing binaries, water masers) against Cepheids, in the Milky Way, the Large Magellanic Cloud and NGC 4258.
Rung 2: Cepheids against Type Ia supernovae, in 37 galaxies with 42 supernovae.
Rung 3: Type Ia supernovae against the IHD curve, 277 supernovae at 0.023 < z < 0.15.
Data: SH0ES 2022 release (Riess et al., arXiv:2112.04510) as one data vector with its full covariance, in the cleaned text copy of Hogas and Mortsell (arXiv:2412.07840, github.com/marcushogas/Cepheid-Distance-Ladder-Data).  Redshifts: Pantheon+SH0ES (arXiv:2202.04077).  Curve: IHD-CAL-021 best fit to Planck 2018, c = pi^2/4.  Nothing on the curve is adjusted.
The ladder is one linear fit, y = L q with covariance C (generalised least squares).
Set LADDER to the folder SH0ES2022 of that copy and PANTHEON to the folder with Pantheon+SH0ES.dat.  Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-055_results.json and IHD-CAL-055_fig1.png.
"""
import importlib.util,sys,os,json,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
CK=S22.CK; K5=5/np.log(10); LY=32.6156   # light-years in 10 parsecs
NCEPH,NCAL,NHF=3130,77,277   # rows of the data vector: Cepheids, supernovae in Cepheid galaxies, distant supernovae
kin=lambda z:CK*z*(1+.5*1.55*z-(1/6)*(1+.55-3*.55**2+1)*z**2)   # expansion used by SH0ES, q0 = -0.55, j0 = 1
class Ladder:
    def __init__(s):
        P=os.environ["LADDER"]; s.q=[l.strip() for l in open(P+"/q_R22.txt") if l.strip()]; r=[l.split() for l in open(P+"/y_R22.txt")][1:]; s.src=np.array([a[0] for a in r]); s.y=np.array([float(a[1]) for a in r]); s.L=np.loadtxt(P+"/L_R22.txt"); s.C=np.loadtxt(P+"/C_R22.txt"); s.n=len(s.y); s.ceph=np.arange(s.n)<NCEPH
        s.cal=np.arange(NCEPH,NCEPH+NCAL); s.hf=np.arange(NCEPH+NCAL,NCEPH+NCAL+NHF); s.hosts=[a[3:] for a in s.q if a.startswith("mu_") and a[3:] not in ("N4258","LMC","M31")]; s.I=np.linalg.inv(s.C); s.logP=s.L[:,s.q.index("bW")]+1; s.per=10**s.logP; s.row={a:int(np.where(s.src==a)[0][-1]) for a in ("MHW1_HST","MHW1_Gaia","mu_N4258","mu_LMC","ZW_MW","grnd")}
    def fit(s,rows=None,extra=None,drop=(),y=None):
        """Least squares on the chosen rows.  extra: {name: column}."""
        y=s.y if y is None else y; L,q=s.L,list(s.q)
        if extra: L=np.c_[L,np.array(list(extra.values())).T]; q+=list(extra)
        k=np.arange(s.n) if rows is None else np.asarray(rows); c=[i for i in range(len(q)) if q[i] not in drop and np.any(L[k,i]!=0)]; X=L[np.ix_(k,c)]; I=s.I if rows is None else np.linalg.inv(s.C[np.ix_(k,k)]); A=np.linalg.inv(X.T@I@X); b=A@(X.T@(I@y[k])); r=y[k]-X@b
        return {q[i]:(float(v),float(e)) for i,v,e in zip(c,b,np.sqrt(np.diag(A)))},float(r@I@r),len(k)-len(c)
    def without(s,*rows): return np.setdiff1d(np.arange(s.n),[s.row[r] for r in rows])
    def redshifts(s):
        T=[l.split() for l in open(os.environ["PANTHEON"]+"/Pantheon+SH0ES.dat")]; H,T=T[0],T[1:]; z={(t[H.index("CID")],t[H.index("IDSURVEY")]):float(t[H.index("zHD")]) for t in T}; return np.array([z[tuple(a.rsplit("_",1))] for a in s.src[s.hf]])
def curve():
    b=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]; return 100*b["x"][2],S22.distance("ihd",b["x"])
def rate(p): h=10**(p[0]/5); return h,h*p[1]/K5
def gap(p,h): return p[0]-5*np.log10(h),p[1]
def compute():
    S=Ladder(); h,D=curve(); b,x2,df=S.fit(); J=dict(H0_ihd=h,cepheids=NCEPH,host_galaxies=len(S.hosts),calibrator_supernovae=len(set("_".join(a.split("_")[:2]) for a in S.src[S.cal])),distant_supernovae=NHF,chi2=x2,degrees=df,H0=rate(b["5logH0"]),M_B=b["MB"],gap=gap(b["5logH0"],h),M_B_needed=b["MB"][0]-gap(b["5logH0"],h)[0])
    # rung 1: each anchor from the other two
    g=[]
    for nm,rows,par,sign in (("Milky Way",("MHW1_HST","MHW1_Gaia"),"MHW1",-1),("Large Magellanic Cloud",("mu_LMC",),"mu_LMC",1),("NGC 4258",("mu_N4258",),"mu_N4258",1)):
        p=S.fit(S.without(*rows))[0][par]; w=np.array([S.C[S.row[r],S.row[r]]**-1 for r in rows]); v=np.array([S.y[S.row[r]] for r in rows]); d=sign*(p[0]-(w*v).sum()/w.sum()); g.append(dict(name=nm,mu=None if par=="MHW1" else p[0],difference=float(d),error=float((p[1]**2+1/w.sum())**.5)))
    J["rung1"]=dict(anchors=g)
    # rung 2: Cepheid distance from Cepheids alone, supernova brightness from the supernovae alone
    a,_,_=S.fit(np.setdiff1d(np.arange(S.n),np.r_[S.cal,S.hf])); M=b["MB"][0]; r2=[]
    hh=np.array([t.split("_")[0] for t in S.src[S.cal]])
    for t in S.hosts:
        k=S.cal[hh==t]; I=np.linalg.inv(S.C[np.ix_(k,k)]); v=I.sum(); m=(I.sum(0)@S.y[k])/v; mu,e=a["mu_"+t]; r2.append(dict(galaxy=t,mu=mu,mu_error=e,supernovae=len(set(c.split("_")[1] for c in S.src[k])),supernova_mu=float(m-M),difference=float(m-M-mu),error=float((1/v+e*e)**.5)))
    v=np.array([c["difference"] for c in r2]); w=np.array([c["error"]**-2 for c in r2]); J["rung2"]=dict(galaxies=r2,mean=float((v*w).sum()/w.sum()),error=b["MB"][1],scatter=float(v.std(ddof=1)),chi2=float((w*(v-(v*w).sum()/w.sum())**2).sum()))
    # rung 3: supernova distance with the Cepheid zero point against the IHD distance
    z=S.redshifts(); mu=S.y[S.hf]-M+5*np.log10(kin(z))+25; ihd=5*np.log10((1+z)*np.interp(z,S22.Z,D))+25; d=mu-ihd; I=np.linalg.inv(S.C[np.ix_(S.hf,S.hf)]); m=(I.sum(0)@d)/I.sum(); J["rung3"]=dict(mean=float(m),error=float((1/I.sum()+b["MB"][1]**2)**.5),error_scatter_only=float(I.sum()**-.5),curve_against_kinematic=float((ihd-5*np.log10(kin(z)/h)-25).mean()),bins=[])
    J["rung3"]["error"]=b["5logH0"][1]
    for lo,hi in zip((.0233,.03,.04,.055,.075,.1),(.03,.04,.055,.075,.1,.15)): k=(z>=lo)&(z<hi); Q=np.linalg.inv(S.C[np.ix_(S.hf[k],S.hf[k])]); J["rung3"]["bins"].append(dict(z=float(z[k].mean()),mu=float(ihd[k].mean()),n=int(k.sum()),difference=float((Q.sum(0)@d[k])/Q.sum()),error=float(Q.sum()**-.5)))
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-055_results.json","w"),indent=1); return dict(ihd=ihd,mu=mu),J
def draw(R,J,name="IHD-CAL-055_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN,BL,RO,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3","#C3A6FF"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.135,.415,.84,.445]); bx=fig.add_axes([.135,.135,.84,.235],sharex=ax); ly=lambda m:10**(m/5)*LY
    P=np.array([17.4,39.9]); ax.plot(ly(P),ly(P),color=OR,lw=3,zorder=2); g=[a for a in J["rung1"]["anchors"] if a["mu"]]; r2=J["rung2"]["galaxies"]; r3=J["rung3"]
    ax.scatter(ly(R["ihd"]),ly(R["mu"]),s=20,color=BL,alpha=.75,lw=0,zorder=3); ax.scatter([ly(c["mu"]) for c in r2],[ly(c["supernova_mu"]) for c in r2],s=62,marker="s",color=RO,ec=BG,lw=.6,zorder=4); ax.scatter([ly(a["mu"]) for a in g],[ly(a["mu"]-a["difference"]) for a in g],s=190,marker="D",color=GN,ec=BG,lw=.8,zorder=5)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(ly(17.4),ly(39.9)); ax.set_ylim(ly(17.0),ly(40.3)); T=[1e6,1e7,1e8,1e9]; L=["1 million","10 million","100 million","1 billion"]; ax.set_yticks(T,L); ax.minorticks_off(); ax.set_ylabel("Distance by the second\nmethod (light-years)"); ax.tick_params(labelbottom=False); ax.grid(color="#26304F",lw=.7); ax.set_axisbelow(True)
    ax.text(ly(18.9),ly(18.0),"Large Magellanic Cloud",color=GN,fontsize=13,va="center"); ax.text(ly(29.0),ly(29.75),"NGC 4258",color=GN,fontsize=13,va="center",ha="right")
    ax.text(ly(17.75),ly(36.6),"1  Geometry and Cepheids",color=GN,fontweight="bold",fontsize=15,va="center"); ax.text(ly(17.75),ly(34.6),"2  Cepheids and supernovae",color=RO,fontweight="bold",fontsize=15,va="center"); ax.text(ly(17.75),ly(32.6),"3  Supernovae and the IHD curve",color=BL,fontweight="bold",fontsize=15,va="center"); ax.text(ly(17.75),ly(38.6),"The three rungs",color=FG,fontsize=14,va="center"); ax.text(ly(24.6),ly(23.4),"Both methods agree",color=OR,fontweight="bold",fontsize=14,va="center")
    bx.axhline(0,color=OR,lw=3,zorder=1); E=dict(mec=BG,mew=.8,lw=2.2,zorder=4)
    bx.errorbar([ly(a["mu"]) for a in g],[a["difference"] for a in g],yerr=[a["error"] for a in g],fmt="D",color=GN,ms=11,**E)
    v=np.array([c["difference"] for c in r2]); m=np.array([c["mu"] for c in r2]); w=np.array([c["error"]**-2 for c in r2]); o=np.argsort(m)
    for k in np.array_split(o,4): bx.errorbar(ly((m[k]).mean()),(v[k]*w[k]).sum()/w[k].sum(),yerr=w[k].sum()**-.5,fmt="s",color=RO,ms=10,**E)
    bx.errorbar([ly(c["mu"]) for c in r3["bins"]],[c["difference"] for c in r3["bins"]],yerr=[c["error"] for c in r3["bins"]],fmt="o",color=BL,ms=10,**E); bx.set_ylim(-.27,.15); bx.set_yticks([-.2,-.1,0,.1],["\u22120.2","\u22120.1","0","0.1"]); bx.set_ylabel("Second minus\nfirst (magnitudes)"); bx.set_xticks(T,L); bx.minorticks_off(); bx.set_xlabel("Distance by the first method (light-years)"); bx.grid(axis="y",color="#26304F",lw=.7); bx.set_axisbelow(True)
    q=r3["mean"],r3["error"]; bx.text(ly(34.6),-.215,("Rung 3 is off by %.2f \u00b1 %.2f"%(abs(q[0]),q[1])),color=BL,fontweight="bold",fontsize=14,va="center",ha="right"); bx.text(ly(17.75),-.115,"Rung 1 agrees",color=GN,fontweight="bold",fontsize=14,va="center"); bx.text(ly(28.4),.095,"Rung 2 sets how bright supernovae are",color=RO,fontweight="bold",fontsize=14,va="center",ha="right")
    F=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); F(.957,"Which rung opens the gap?",27,fontweight="bold"); F(.906,"Each rung measures the same distances in two ways. The nearby gap opens where supernovae meet the expansion curve.",14.5,"#D5DBEC")
    F(.033,"SH0ES 2022 ladder with its full errors, 3,130 Cepheids and 42 + 277 supernovae. Lower points of rungs 2 and 3 are averages.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: arXiv:2112.04510, 2202.04077, 2412.07840. IHD-CAL-055.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); J=a[1]; print(json.dumps({k:v for k,v in J.items() if k!="rung2"},indent=1)); print({k:v for k,v in J["rung2"].items() if k!="galaxies"})
