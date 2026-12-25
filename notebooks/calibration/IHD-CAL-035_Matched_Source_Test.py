"""IHD-CAL-035: matched source test.  Calibrator supernovae against Hubble-flow supernovae, after the published standardisation.

The gap: calibrators at Cepheid distances against Hubble-flow supernovae at IHD distances.  If the gap comes from the light of the supernovae, the two groups must differ once they are matched.  Four comparisons:
(1) light-curve shape; (2) peak light against light summed over the light curve; (3) rest-frame wavelength; (4) host galaxy.
Two reference cases with the size of the gap: memory (each flash is delayed with a kernel exp(-s/tau)/tau, which keeps the total) and plain loss (peak and total drop together).
Data: Pantheon+SH0ES (arXiv:2202.04077, 2112.03863) and IHD-CAL-035_lightcurves.json from IHD-CAL-035_Light_Curves.py.  Curve: IHD-CAL-021 best fit to Planck 2018, c = pi^2/4.
Set PANTHEON (table and covariance) and PANTHEON_RELEASE (Pantheon+_Data).  Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-035_results.json and the figures.
"""
import importlib.util,sys,os,json,collections,numpy as np
from scipy.optimize import brentq,least_squares
from scipy.stats import ks_2samp
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
K5=5/np.log(10); NEAR=(73.50,.81); ALPHA,BETA=.148,3.09   # Pantheon+ shape and colour coefficients (arXiv:2202.04077)
GROUP=dict(U=(3400,3700),B=(4150,4500),g=(4600,4850),V=(5200,5450),r=(5950,6550),i=(7250,8150)); NETWORK=dict(J=(72.712,1.164),H=(72.459,1.099))   # supernovae in one infrared band only, arXiv:2510.23823, variants V26 and V25
RNG=np.random.default_rng(35)
def table():
    b=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]; h=100*b["x"][2]; D=S22.distance("ihd",b["x"]); P=os.environ["PANTHEON"]; L=[l.split() for l in open(P+"/Pantheon+SH0ES.dat")]; H,R=L[0],L[1:]; c=lambda k:np.array([float(r[H.index(k)]) for r in R]); n=len(R)
    t=dict(h=h,cid=np.array([r[0].replace("2005df_ANU","2005df") for r in R]),z=c("zHD"),m=c("m_b_corr"),x1=c("x1"),c=c("c"),mass=c("HOST_LOGMASS"),cal=c("IS_CALIBRATOR")==1,cep=c("CEPH_DIST"),C=np.loadtxt(P+"/Pantheon+SH0ES_STAT+SYS.cov")[1:].reshape(n,n)); t["hf"]=(c("USED_IN_SH0ES_HF")==1)&~t["cal"]
    mu=5*np.log10((1+c("zHEL"))*np.interp(t["z"],S22.Z,D))+25; t["mass"][t["mass"]<5]=np.nan; t["y"]=np.where(t["cal"],t["m"]-t["cep"],t["m"]-mu); s={}
    for l in open(os.environ["PANTHEON_RELEASE"]+"/1_DATA/header_overrides/HOSTGAL_sSFR.txt"):
        q=l.split()
        if l.startswith("SN:"): s[q[1].lower()]=float(q[2])
    t["ssfr"]=np.array([s.get(v.lower(),np.nan) for v in t["cid"]]); t["ssfr"][(t["ssfr"]<-13)|(t["ssfr"]>-7)]=np.nan; return t
def gls(X,y,V): I=np.linalg.inv(V); A=np.linalg.inv(X.T@I@X); return A@(X.T@(I@y)),A
def step(t,a,b,extra=()):
    k=np.where(a|b)[0]; X=np.column_stack([a[k],b[k]]+[v[k]-np.mean(v[k]) for v in extra]).astype(float); p,A=gls(X,t["y"][k],t["C"][np.ix_(k,k)]); return dict(step=float(p[0]-p[1]),error=float((A[0,0]+A[1,1]-2*A[0,1])**.5),calibrators=len(set(t["cid"][a])),flow=len(set(t["cid"][b])),slopes=[[float(v),float(e)] for v,e in zip(p[2:],np.sqrt(np.diag(A))[2:])])
def per_sn(t,mask,v): return np.array([np.mean(v[mask&(t["cid"]==s)]) for s in sorted(set(t["cid"][mask]))])
def compare(a,b): return dict(calibrators=float(a.mean()),flow=float(b.mean()),difference=float(a.mean()-b.mean()),error=float((a.var(ddof=1)/len(a)+b.var(ddof=1)/len(b))**.5),sd=[float(a.std(ddof=1)),float(b.std(ddof=1))])
def contrast(rows,n=2000):
    """Calibrator minus flow for rows (supernova, filter, calibrator, value); each filter has its own zero point.  Errors: bootstrap over supernovae."""
    sn=np.array([r[0] for r in rows]); f=np.unique([r[1] for r in rows],return_inverse=True)[1]; c=np.array([r[2] for r in rows],float); v=np.array([r[3] for r in rows]); keep=np.ones(len(v),bool); nf=f.max()+1; F=np.eye(nf)[f]; w=np.array([1/(sn==s).sum() for s in sn]); names=np.unique(sn); ix={s:np.where(sn==s)[0] for s in names}
    def est(w):
        # zero points are only informed by both groups where a filter saw both
        X=np.column_stack([c,F]); A=X.T@(w[:,None]*X); return np.linalg.lstsq(A,X.T@(w*v),rcond=None)[0]
    for _ in range(5):
        p=est(w*keep); q=v-c*p[0]-F@p[1:]; s=1.4826*np.median(abs(q[keep])); keep=abs(q)<4.5*s
    b=[]; ca=[s for s in names if c[ix[s][0]]==1]; fl=[s for s in names if c[ix[s][0]]==0]
    for _ in range(n):
        W=np.zeros(len(v)); [W.__setitem__(ix[s],W[ix[s]]+1) for g in (ca,fl) for s in RNG.choice(g,len(g))]; b.append(est(W*w*keep)[0])
    return dict(difference=float(p[0]),error=float(np.std(b)),calibrators=len({s for s,k,q in zip(sn,keep,c) if k and q}),flow=len({s for s,k,q in zip(sn,keep,c) if k and not q}),dropped=int((~keep).sum()))
def memory(target):
    """Delay every flash with exp(-s/tau)/tau, refit SALT2 as the survey does, and find the tau whose standardised offset equals the gap."""
    import sncosmo; S=sncosmo.SALT2Source(modeldir=os.environ.get("SALT_DIR","salt2_b21"),clfile="salt2_color_correction_final.dat"); lam={"B":4320.,"V":5300.,"r":6150.}; dt=.25; g=np.arange(-20,50,dt); ph=np.arange(-8,35.1,2.)
    def flux(p,l,x1=0.,c=0.,x0=1.): S.set(x0=x0,x1=x1,c=c); w=np.linspace(l-350,l+350,15); return S.flux(np.clip(p,-19.9,49.9),w).mean(1)*(p>-20)
    base={b:flux(g,l) for b,l in lam.items()}
    def smooth(f,tau):
        if tau<=0: return f
        e=np.exp(-dt/tau); o=np.zeros_like(f); a=0.
        for j,v in enumerate(f): a=a*e+v*(1-e); o[j]=a
        return o
    def case(tau):
        M={b:smooth(f,tau) for b,f in base.items()}; d=np.concatenate([np.interp(ph,g-0,M[b]) for b in lam]); s=np.concatenate([np.full(len(ph),.05*base[b].max()) for b in lam])
        res=lambda p:(np.concatenate([flux(ph-p[3],l,p[1],p[2],np.exp(p[0])) for l in lam.values()])-d)/s; q=least_squares(res,[0,0,0,tau*.5],x_scale=[.1,1,.1,1]).x; off=-1.0857*q[0]+ALPHA*q[1]-BETA*q[2]; t0=q[3]; o=dict(tau=float(tau),shift=float(t0),brightness=float(-1.0857*q[0]),dx1=float(q[1]),dc=float(q[2]),standardised=float(off))
        for b in ("B","V"):
            pk=-2.5*np.log10(M[b].max()/base[b].max()); w=(g>=-20); o["peak_"+b]=float(pk); a=g[M[b].argmax()]; inw=lambda f,z:f[(g>=z-8)&(g<z+35)].sum(); o["total_"+b]=float(-2.5*np.log10(inw(M[b],a)/inw(base[b],g[base[b].argmax()])))
            cen=np.arange(-7.5,33,5); o["phase_"+b]=[[float(x),float(-2.5*np.log10(np.interp(x+a,g,M[b])/np.interp(x+g[base[b].argmax()],g,base[b])))] for x in cen]
        return o
    lo=case(.0); tau=brentq(lambda v:case(v)["standardised"]-target,.3,15,xtol=.01); out=case(tau); out["template"]={b:[g.tolist(),(base[b]/base[b].max()).tolist(),(smooth(base[b],tau)/base[b].max()).tolist()] for b in ("B","V")}; out["scan"]=[{k:v for k,v in case(x).items() if not k.startswith("phase")} for x in (1,2,3,4,6,8)]; out["null_check"]=dict(x1=lo["dx1"],c=lo["dc"],offset=lo["standardised"]); return out
def compute():
    t=table(); a,b=t["cal"],t["hf"]; J=dict(H0_ihd=t["h"],needed=5*np.log10(NEAR[0]/t["h"]),needed_error=K5*NEAR[1]/NEAR[0]); base=step(t,a,b); J["gap"]=base
    q=lambda m,k:per_sn(t,m,t[k]); ok=lambda m,k:m&np.isfinite(t[k]); J["properties"]={k:compare(q(ok(a,k),k),q(ok(b,k),k)) for k in ("x1","c","mass","ssfr")}; J["distributions"]={k:dict(calibrators=q(ok(a,k),k).tolist(),flow=q(ok(b,k),k).tolist()) for k in ("x1","c","mass","ssfr")}
    cut=lambda k,lo,hi:(t[k]>=lo)&(t[k]<hi); S=J["splits"]={}; J["ks_p"]={k:float(ks_2samp(v["calibrators"],v["flow"]).pvalue) for k,v in J["distributions"].items()}
    for n,k,lo,hi in (("Slow fading (x1 > 0)","x1",0,9),("Fast fading (x1 < 0)","x1",-9,0),("Blue (c < 0)","c",-9,0),("Red (c > 0)","c",0,9),("High-mass host","mass",10,14),("Low-mass host","mass",5,10),("Star-forming host","ssfr",-10.5,0),("Quiet host","ssfr",-20,-10.5)):
        m=cut(k,lo,hi)
        if len(set(t["cid"][a&m]))>=5: S[n]=step(t,a&m,b&m)
    J["with_terms"]=step(t,a,b,(t["x1"],t["c"],(t["mass"]>10).astype(float)))
    # nearest matches: for each calibrator the k Hubble-flow supernovae closest in shape, colour and host mass
    hm=np.where(np.isfinite(t["mass"]),np.clip(t["mass"],7,12),np.nanmedian(t["mass"])); Z=np.column_stack([t["x1"]/np.std(t["x1"][b]),t["c"]/np.std(t["c"][b]),hm/np.std(hm[b])]); J["matched"]=[]
    for k in (1,2,3,5):
        use=np.zeros(len(a),bool); dist=[]
        for s in set(t["cid"][a]):
            v=Z[a&(t["cid"]==s)].mean(0); j=np.where(b)[0]; d=((Z[j]-v)**2).sum(1)**.5; o=j[np.argsort(d)[:k]]; use[o]=True; dist.append(float(np.sort(d)[:k].mean()))
        r=step(t,a,use); r.update(neighbours=k,mean_distance=float(np.mean(dist)),x1=compare(q(a,"x1"),q(use,"x1")),c=compare(q(a,"c"),q(use,"c")),mass=compare(q(ok(a,"mass"),"mass"),q(ok(use,"mass"),"mass"))); J["matched"].append(r)
    O=[o for o in json.load(open("IHD-CAL-035_lightcurves.json")) if o["calibrator"] or o["hubble_flow"]]; [o.update(sn=o["sn"].replace("2005df_ANU","2005df")) for o in O]; J["light_curves"]=dict(calibrators=len({o["sn"] for o in O if o["calibrator"]}),flow=len({o["sn"] for o in O if not o["calibrator"]})); grp=lambda l:next((g for g,(p,q) in GROUP.items() if p<=l<q),None)
    def rows(g,key,need=()): return [(o["sn"],o["system"]+f,o["calibrator"],d[key]) for o in O for f,d in o["bands"].items() if grp(d["lam"]) in g and key in d and all(n in d for n in need) and abs(d[key]+12.3)<1.6]
    J["bands"]={g:dict(contrast(rows((g,),"peak")),lam=float(np.median([d["lam"] for o in O for d in o["bands"].values() if grp(d["lam"])==g]))) for g in GROUP}
    J["peak"]={g:contrast(rows(g.split("+"),"peak",("total",))) for g in ("B","V","B+V")}; J["total"]={g:contrast(rows(g.split("+"),"total",("peak",))) for g in ("B","V","B+V")}
    J["peak_minus_total"]={g:contrast([(o["sn"],o["system"]+f,o["calibrator"],d["peak"]-d["total"]) for o in O for f,d in o["bands"].items() if grp(d["lam"]) in g.split("+") and "peak" in d and "total" in d]) for g in ("B","V","B+V")}
    J["phase"]={g:[] for g in ("B","V")}
    for g in J["phase"]:
        for x in np.arange(-7.5,33,5): J["phase"][g].append(dict(phase=float(x),**contrast([(o["sn"],o["system"]+f,o["calibrator"],v) for o in O for f,d in o["bands"].items() if grp(d["lam"])==g for p,v in d.get("ratio_by_phase",[]) if abs(p-x)<.1],600)))
    # width in magnitudes (peak minus summed light) and mean light-curve shape, both against a standard supernova in the same filter at the same redshift
    J["width"]={g:contrast([(o["sn"],"all",o["calibrator"],d["width"]) for o in O for f,d in o["bands"].items() if grp(d["lam"]) in g.split("+") and "width" in d]) for g in ("B","V","B+V")}
    J["shape"]={g:[] for g in ("B","V")}
    for g in J["shape"]:
        for x in np.arange(-7.5,33,5):
            u=collections.defaultdict(list); [u[o["sn"],o["calibrator"]].append(v) for o in O for f,d in o["bands"].items() if grp(d["lam"])==g for p,v in d.get("shape_by_phase",[]) if abs(p-x)<.1]; A,B=[np.array([np.mean(v) for (n,c),v in u.items() if c==w]) for w in (True,False)]; J["shape"][g].append(dict(phase=float(x),**compare(A,B)))
    J["memory"]=memory(J["gap"]["step"]); m=J["memory"]; w=J["width"]; J["tests"]=dict(memory_shape=(m["dx1"]-J["properties"]["x1"]["difference"])/J["properties"]["x1"]["error"],memory_width_B=(m["peak_B"]-m["total_B"]-w["B"]["difference"])/w["B"]["error"],dust_dc=J["gap"]["step"]/(4.1-BETA),dust_sigma=(J["gap"]["step"]/(4.1-BETA)-J["properties"]["c"]["difference"])/J["properties"]["c"]["error"]); X=J["properties"]["x1"]; u=X["difference"]+1.645*X["error"]; J["memory_limit_95"]=dict(dx1=u,offset=float(np.interp(max(u,0),[0]+[v["dx1"] for v in m["scan"]],[0]+[v["standardised"] for v in m["scan"]])),tau=float(np.interp(max(u,0),[0]+[v["dx1"] for v in m["scan"]],[0]+[v["tau"] for v in m["scan"]])))
    import sncosmo; S0=sncosmo.SALT2Source(modeldir=os.environ.get("SALT_DIR","salt2_b21"),clfile="salt2_color_correction_final.dat"); dc=J["properties"]["c"]   # undo the colour correction: mean colour difference times (beta + colour law)
    for d in J["bands"].values(): k=BETA+float(S0.colorlaw(np.array([d["lam"]]))[0]); d["before_colour"]=J["gap"]["step"]+d["difference"]+k*dc["difference"]; d["before_colour_error"]=(d["error"]**2+(k*dc["error"])**2)**.5
    J["dust"]=dict(reddening_needed_in_V=J["gap"]["step"]/3.1,reddening_seen=dc["difference"],error=dc["error"],sigma=(J["gap"]["step"]/3.1-dc["difference"])/dc["error"])
    J["distance_network"]={k:dict(H0=v,error=e,offset=5*np.log10(v/t["h"]),offset_error=K5*e/v) for k,(v,e) in NETWORK.items()}; J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-035_results.json","w"),indent=1); return J
OR,MU,BG,FG,GN,BL,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3"; M=lambda v:v.replace("-","\u2212")
def frame(plt,title,sub,foot): fig=plt.figure(figsize=(12,9.4)); T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.957,title,27,fontweight="bold"); T(.906,sub,14.5,"#D5DBEC"); T(.033,foot+"\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-035.",11.5,MU,linespacing=1.5); return fig
def draw_shape(J,name="IHD-CAL-035_fig1.png"):
    plt=S22.style(); fig=frame(plt,"Nearby and distant supernovae fade alike","Average light curves of the supernovae that set the distance scale and the distant ones it is applied to.","Blue light (B band), against a standard supernova seen through the same filter at the same redshift. %d calibrators, %d distant supernovae."%(J["width"]["B"]["calibrators"],J["width"]["B"]["flow"])); ax=fig.add_axes([.092,.44,.878,.415]); bx=fig.add_axes([.092,.135,.878,.225]); g,b,m=[np.array(v) for v in J["memory"]["template"]["B"]]; pk=J["memory"]["peak_B"]; x0=g[m.argmax()]-g[b.argmax()]
    ax.plot(g,b,color=MU,lw=1.6,zorder=2); ax.plot(g-x0,m/m.max(),color=GN,lw=3,ls=(0,(4,3)),zorder=2); P=J["shape"]["B"]
    for k,c,mk,dx in (("flow",BL,"s",-.45),("calibrators",RO,"o",.45)):
        v=np.array([[p["phase"],p[k]] for p in P]); f=np.interp(v[:,0]+dx,g,b)*10**(-.4*v[:,1]); ax.plot(v[:,0]+dx,f,mk,color=c,ms=11,mec=BG,mew=.8,zorder=5)
    ax.set_xlim(-10.5,36); ax.set_ylim(0,1.12); ax.set_yticks([0,.5,1],["0","half","peak"]); ax.set_ylabel("Brightness"); ax.set_xticks([-10,0,10,20,30],[]); ax.text(15.5,.93,"Calibrators (Cepheid distances)",color=RO,fontweight="bold"); ax.text(15.5,.83,"Distant supernovae",color=BL,fontweight="bold"); ax.text(15.5,.73,"Calibrators, if delayed light made the gap",color=GN,fontweight="bold")
    d=[p["phase"] for p in P]; bx.axhline(0,color=BL,lw=2.4); mm=np.array(J["memory"]["phase_B"]); fine=np.linspace(-9,34.5,200); lm=-2.5*np.log10(np.interp(fine+x0,g,m)/m.max()/np.interp(fine,g,b)); bx.plot(fine,lm,color=GN,lw=3,ls=(0,(4,3))); bx.errorbar(d,[p["difference"] for p in P],yerr=[p["error"] for p in P],fmt="o",color=RO,ms=10.5,lw=2.4,mec=BG,mew=.8,zorder=5); bx.set_xlim(-10.5,36); bx.set_ylim(.2,-.42); bx.set_yticks([.1,0,-.1,-.2,-.3],["0.1","0","0.1","0.2","0.3"]); bx.set_xticks([-10,0,10,20,30],M("-10 0 10 20 30").split()); bx.set_xlabel("Days from peak, in the supernova\u2019s own time"); bx.set_ylabel("Calibrators minus\ndistant (magnitudes)"); bx.text(-9.8,-.36,"brighter",color=MU,fontsize=12.5,va="center"); bx.text(-9.8,.155,"fainter",color=MU,fontsize=12.5,va="center"); fig.savefig(name,dpi=250); plt.close(fig)
def draw_gap(J,name="IHD-CAL-035_fig2.png"):
    plt=S22.style(); fig=frame(plt,"The gap survives every match","Offset between supernovae at Cepheid distances and distant supernovae on the IHD curve, one match at a time.","Pantheon+ standardised brightness with its full covariance. Bars are one standard error. Rows share supernovae, so they are not independent."); ax=fig.add_axes([.335,.14,.635,.72]); G,E=J["gap"]["step"],J["gap"]["error"]; w=J["width"]["B"]; S=J["splits"]; N=J["matched"]
    R=[("All supernovae",G,E,FG),None,("Closest match in shape,\ncolour and host mass",N[0]["step"],N[0]["error"],RO),("Five closest matches",N[3]["step"],N[3]["error"],RO),None,("Slow fading",)+tuple(S["Slow fading (x1 > 0)"][k] for k in ("step","error"))+(OR,),("Fast fading",)+tuple(S["Fast fading (x1 < 0)"][k] for k in ("step","error"))+(OR,),None,("Peak light",G,E,"#C3A6FF"),("Light summed over 43 days",G-w["difference"],(E**2+w["error"]**2)**.5,"#C3A6FF"),None]+[(n,S[n]["step"],S[n]["error"],BL) for n in ("High-mass host","Low-mass host","Star-forming host","Quiet host")]
    y=0; Y=[]; L=[]; ax.axvspan(G-E,G+E,color=FG,alpha=.10,lw=0); ax.axvline(0,color=OR,lw=3)
    for r in R:
        if r is None: y-=.45; continue
        n,v,e,c=r; ax.errorbar(v,y,xerr=e,fmt="o",color=c,ms=11,lw=2.8,zorder=4); ax.text(.36,y,"%.3f \u00b1 %.3f"%(v,e),color=c,va="center",ha="right"); Y.append(y); L.append(n); y-=1
        if n.startswith("Light summed"): q=G-(J["memory"]["peak_B"]-J["memory"]["total_B"]); ax.plot(q,y+1,"D",mfc=BG,mec=GN,mew=2.4,ms=10,zorder=5); ax.text(q-.008,y+1.02,"delayed light",color=GN,ha="right",va="center",fontweight="bold",fontsize=12.5)
    ax.set_yticks(Y,L); ax.tick_params(axis="y",length=0,labelcolor=FG,labelsize=13.5); ax.spines["left"].set_visible(False); ax.set_xlim(-.03,.362); ax.set_ylim(y+.4,.95); ax.set_xticks([0,.1,.2],["0","0.1","0.2"]); ax.set_xlabel("Calibrators fainter than the IHD curve needs (magnitudes)"); ax.text(.004,.72,"No gap",color=OR,fontweight="bold",fontsize=13); fig.savefig(name,dpi=250); plt.close(fig)
def draw_colour(J,name="IHD-CAL-035_fig3.png"):
    plt=S22.style(); fig=frame(plt,"The gap does not look like dust","The offset before any colour correction, band by band. Dust would dim blue light most and spare the infrared.","Pantheon+ light curves (circles); infrared from the Distance Network, arXiv:2510.23823 (squares). Pale band: error shared by all circles."); ax=fig.add_axes([.092,.13,.878,.73]); G,E=J["gap"]["step"],J["gap"]["error"]; ax.axhspan(G-E,G+E,color=RO,alpha=.13,lw=0); ax.axhline(G,color=RO,lw=1.6,alpha=.7); ax.axhline(0,color=OR,lw=3)
    import extinction; l=np.linspace(3300,17500,300); a=extinction.fitzpatrick99(l,3.1); av=extinction.fitzpatrick99(np.array([5300.]),3.1)[0]; ax.plot(l/1e4,G*a/av,color=GN,lw=3,ls=(0,(4,3)))
    for g,d in J["bands"].items(): ax.errorbar(d["lam"]/1e4,d["before_colour"],yerr=d["before_colour_error"],fmt="o",color=RO,ms=13,lw=2.8,mec=BG,mew=.8,zorder=5); ax.text(d["lam"]/1e4,d["before_colour"]-d["before_colour_error"]-.013,g,color=FG,ha="center",va="center",fontweight="bold")
    for g,x in (("J",1.25),("H",1.65)): d=J["distance_network"][g]; ax.errorbar(x,d["offset"],yerr=d["offset_error"],fmt="s",color=BL,ms=12,lw=2.8,mec=BG,mew=.8,zorder=5); ax.text(x,d["offset"]-d["offset_error"]-.013,g,color=FG,ha="center",va="center",fontweight="bold")
    ax.set_xscale("log"); ax.set_xlim(.325,1.85); ax.set_xticks([.35,.5,.75,1.,1.5],["0.35","0.5","0.75","1","1.5"]); ax.minorticks_off(); ax.set_ylim(-.03,.36); ax.set_yticks([0,.1,.2,.3],["0","0.1","0.2","0.3"]); ax.set_xlabel("Wavelength in the supernova\u2019s own frame (micrometres)"); ax.set_ylabel("Offset, calibrators against distant (magnitudes)"); ax.text(1.8,.012,"IHD curve",color=OR,fontweight="bold",ha="right",va="center"); ax.text(.96,.055,"If dust like the Milky Way\u2019s made the gap",color=GN,fontweight="bold",va="center",ha="right"); ax.text(.43,.325,"Observed in each band",color=RO,fontweight="bold",va="center"); ax.text(1.8,.215,"Infrared only",color=BL,fontweight="bold",va="center",ha="right"); fig.savefig(name,dpi=250); plt.close(fig)
def draw_match(J,name="IHD-CAL-035_fig4.png"):
    plt=S22.style(); fig=frame(plt,"Same supernovae, heavier hosts","Share of each sample below a given value: light-curve width, colour, host mass, and star formation in the host.","p is the chance of a difference at least this large between two samples of the same population (Kolmogorov\u2013Smirnov). Upright steps are repeated catalogue values."); A=J["distributions"]
    for i,(k,l,lo,hi,t) in enumerate((("x1","Light-curve width x\u2081  (fast \u2192 slow)",-3,3,(-2,0,2)),("c","Colour c  (blue \u2192 red)",-.2,.2,(-.1,0,.1)),("mass","Host mass, log\u2081\u2080 of solar masses",7.5,11.8,(8,9,10,11)),("ssfr","Star formation per unit mass, log\u2081\u2080 per year",-12.4,-7.6,(-12,-11,-10,-9,-8)))):
        ax=fig.add_axes([.092+.468*(i%2),.55-.41*(i//2),.41,.305])
        for q,c in (("flow",BL),("calibrators",RO)): v=np.sort(A[k][q]); ax.step(np.r_[-99,v,99],np.r_[0,np.arange(1,len(v)+1)/len(v),1],where="post",color=c,lw=3)
        ax.set_xlim(lo,hi); ax.set_ylim(0,1.02); ax.set_yticks([0,.5,1],["0","half","all"]); ax.set_xticks(t,[M("%g"%v) for v in t]); ax.set_xlabel(l,fontsize=13.5); ax.text(.97,.07,"p = %.*f"%(2 if J["ks_p"][k]>.02 else 3,J["ks_p"][k]),transform=ax.transAxes,ha="right",color=FG)
        if i==0: ax.text(.04,.88,"Calibrators",color=RO,fontweight="bold",transform=ax.transAxes); ax.text(.04,.77,"Distant",color=BL,fontweight="bold",transform=ax.transAxes)
    fig.savefig(name,dpi=250); plt.close(fig)
def draw(J): draw_shape(J); draw_gap(J); draw_colour(J); draw_match(J)
if __name__=="__main__":
    J=compute(); draw(J); K={k:v for k,v in J.items() if k not in ("distributions","memory")}; print(json.dumps(K))
