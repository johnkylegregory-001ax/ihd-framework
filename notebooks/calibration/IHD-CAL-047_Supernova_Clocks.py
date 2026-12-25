"""IHD-CAL-047: supernovae as clocks.  Does time in distant explosions run slow by 1 + z, as stretching space demands?

A type Ia supernova brightens and fades on a known schedule.  If space stretches by 1 + z, the light stretches in time by the same factor.
Each supernova is fitted with one average light curve (SALT2 template, x1 = 0) whose time axis is multiplied by a free factor w.  The fit starts from w = 0.8 to 2.6 with no use of the redshift.  The redshift, from spectra of the supernova or its galaxy, only says which rest-frame colour each filter sees.
Free per supernova: w, the date of peak, and one brightness per filter.  Used: measurements between 12 days before and 40 days after peak on the template's own clock, filters centred between 3300 and 7800 Angstrom at rest, 4% model error.
Then ln w = a + b ln(1 + z) is fitted with a free intrinsic scatter.  Stretching space: b = 1.  No expansion: b = 0.
Nearby: Pantheon+ release photometry (as in IHD-CAL-035), z < 0.12.  Distant: DES five-year photometry, the supernovae of the DES-Dovekie Hubble diagram.  The same DES supernovae gave b = 1.003 +- 0.005 +- 0.010 with another method (White et al. 2024, arXiv:2406.05050).
Slow and fast supernovae exist at every distance, and the mix changes with distance and survey.  A second fit removes that with the published shape parameter x1.  That parameter was itself measured assuming 1 + z, so this second fit checks consistency and is not a separate test.
The published x1 cut could hide unstretched supernovae.  So supernovae that DES confirmed with a spectrum are also fitted without any cut on shape (spectra_no_shape_cut).
The violet points are the 55 light black-hole mergers of IHD-CAL-046.
Needs numpy, scipy, sncosmo, astropy.  Set PANTHEON, PANTHEON_RELEASE and SALT_DIR as for IHD-CAL-035, and DES5 to a clone of des-science/DES-SN5YR.  Run beside the IHD-CAL-021, 022, 035, 044 and 046 scripts and results.
Writes IHD-CAL-047_widths.json (one row per supernova), IHD-CAL-047_results.json and IHD-CAL-047_fig1.png.  The fits take a few minutes; they are skipped if IHD-CAL-047_widths.json is there.
"""
import os,sys,json,importlib.util,warnings,collections,numpy as np
warnings.filterwarnings("ignore"); from scipy.optimize import least_squares,minimize
def load(k,f): s=importlib.util.spec_from_file_location(k,f); m=importlib.util.module_from_spec(s); sys.modules[k]=m; s.loader.exec_module(m); return m
D5=os.environ.get("DES5","DES-SN5YR"); PH=np.arange(-20,50.5,.5); LO,HI=-12.,40.; ERR=.04; STARTS=(.8,1.05,1.35,1.75,2.2,2.6)
def template(S,b,z,c):
    import sncosmo; m=sncosmo.Model(S); m.set(z=z,t0=0,x0=1e-5,x1=0,c=c); v=m.bandflux(b,PH*(1+z),zp=27.5,zpsys="ab"); return v/np.abs(v).max()
def fit(t,y,e,band,T,t0):
    U=sorted(set(band)); band=np.array(band); best=None
    def resid(p,k):
        w=np.exp(p[0]); q=(t-p[1])/w; r=[]
        for b in U:
            i=(band==b)&k
            if not i.any(): continue
            m=np.interp(q[i],PH,T[b],left=0); a0=max(y[i].max(),1e-3); v=e[i]**2+(ERR*np.maximum(y[i],0))**2; A=(m*y[i]/v).sum()/max((m*m/v).sum(),1e-12); v=e[i]**2+(ERR*A*m)**2+(.01*a0)**2; r.append((y[i]-A*m)/np.sqrt(v))
        return np.concatenate(r)
    for w0 in STARTS:
        p=np.array([np.log(w0),t0]); ok=True
        for _ in range(6):
            q=(t-p[1])/np.exp(p[0]); k=(q>LO)&(q<HI)
            if k.sum()<8: ok=False; break
            try: f=least_squares(resid,p,args=(k,),bounds=([np.log(.45),t0-25],[np.log(4),t0+25]),loss="soft_l1",x_scale=[.1,1])
            except Exception: ok=False; break
            if abs(f.x-p).max()<2e-3: p=f.x; break
            p=f.x
        if not ok: continue
        q=(t-p[1])/np.exp(p[0]); sn=y/e; n=k.sum(); use=[b for b in U if ((band==b)&k&(sn>5)).sum()>=3]
        pre=((q>-10)&(q<1)&(sn>5)).sum(); post=((q>8)&(q<35)&(sn>4)).sum()
        try: C=np.linalg.inv(f.jac.T@f.jac)
        except Exception: continue
        x2=float((f.fun**2).sum()/max(n-2-len(U),1)); R=dict(w=float(np.exp(p[0])),err=float(np.sqrt(C[0,0]*max(x2,1))),t0=float(p[1]),n=int(n),bands=len(use),pre=int(pre),post=int(post),chi2=x2)
        if best is None or R["chi2"]<best["chi2"]: best=R
    return best
def near(L):
    T=[l.split() for l in open(os.environ["PANTHEON"]+"/Pantheon+SH0ES.dat")]; H,T=T[0],T[1:]; g=lambda r,k:float(r[H.index(k)]); N=collections.defaultdict(list); [N[r[0].lower()].append(r) for r in T if g(r,"zHD")<.12]; F=L.filters(); C={}
    for sn,sv,d,t,fl,y,e in L.curves():
        key="FOUNDATION" if sv=="PS1MD" else "KAITM" if sv=="KAITW" else next((k for k in ("CFA","CSP","KAITM","KAIT","SWIFT","FOUNDATION","ASASSN","LOWZ") if sv.startswith(k)),None); r=[r for r in N.get(sn.lower(),[]) if int(r[1]) in L.SID.get(sv,())]
        if not r or key in (None,"SWIFT","ASASSN"): continue
        r=r[0]; z=g(r,"zHEL"); B={c:L.band(C,F,key,c) for c in set(fl)}; yield dict(sn=sn,z=z,x1=g(r,"x1"),set="near",survey=sv),t,y,e,np.array(fl),{c:b for c,b in B.items() if b is not None and 3300<b.eff/(1+z)<7800},g(r,"c"),g(r,"PKMJD")
def far(L):
    import sncosmo; from astropy.io import fits
    M=[l.split() for l in open(D5+"/4_DISTANCES_COVMAT/DES-Dovekie_Metadata.csv")]; H=M[0]; M=[dict(zip(H,l)) for l in M if l[0]=="SN:"]; M={m["CID"]:m for m in M if m["IDSURVEY"]=="10"}; h=fits.open(D5+"/0_DATA/DES-SN5YR_DES/DES-SN5YR_DES_HEAD.FITS.gz")[1].data; ph=fits.open(D5+"/0_DATA/DES-SN5YR_DES/DES-SN5YR_DES_PHOT.FITS.gz")[1].data; bc="BAND" if "BAND" in ph.names else "FLT"; P=os.environ["PANTHEON_RELEASE"]+"/2_CALIBRATION/filters/DES-SN3YR_DECam/"; K={}
    for c in "griz": a=np.array([[float(v) for v in l.split()[:2]] for l in open(P+f"DECam_{c}.dat") if l.strip() and l.strip()[0] not in "#w"]); K[c]=sncosmo.Bandpass(a[:,0],np.clip(a[:,1],0,None),name="d"+c); K[c].eff=float((a[:,0]*a[:,1]).sum()/a[:,1].sum())
    for r in h:
        i=str(r["SNID"]).strip()
        hd=i in M; ty=int(r["SNTYPE"]); m=M.get(i,dict(zHEL=r["REDSHIFT_HELIO"],PKMJD=r["PEAKMJD"],x1="nan",c=0,PROB_SNNV19=1))
        if not hd and (ty!=1 or not .01<float(m["zHEL"])<1.3): continue
        z=float(m["zHEL"]); o=ph[int(r["PTROBS_MIN"])-1:int(r["PTROBS_MAX"])]; b=np.array([str(x).strip()[-1] for x in o[bc]]); t,y,e=[np.asarray(o[x],float) for x in ("MJD","FLUXCAL","FLUXCALERR")]; t0=float(m["PKMJD"]); k=abs(t-t0)<130
        yield dict(sn=i,z=z,x1=float(m["x1"]) if hd else None,set="far",survey="DES",hubble_diagram=hd,prob=float(m["PROB_SNNV19"]),type=ty),t[k],y[k],e[k],b[k],{c:K[c] for c in "griz" if 3300<K[c].eff/(1+z)<7800},float(m["c"]),t0
def widths(L,S):
    O={}
    for J,t,y,e,b,B,c,t0 in (*near(L),*far(L)):
        T={}
        for k,v in B.items():
            try: T[k]=template(S,v,J["z"],c)
            except Exception: pass
        i=np.isin(b,list(T))&np.isfinite(y)&(e>0)
        if i.sum()<10: continue
        R=fit(t[i],y[i],e[i],list(b[i]),T,t0); q=(J["set"],J["sn"].lower())
        if R and (q not in O or R["err"]<O[q]["err"]): O[q]=dict(R,**J)
    json.dump(list(O.values()),open("IHD-CAL-047_widths.json","w"),indent=0)
good=lambda r:r["chi2"]<3 and r["err"]<(.06 if r["set"]=="near" else .12) and r["pre"]>=2 and r["post"]>=3 and r["bands"]>=2 and .5<r["w"]<3.8
def slope(z,w,e,free=True):
    x,y=np.log1p(z),np.log(w); X=np.vstack([np.ones(len(x)),x]).T
    def f(s): v=e**2+s*s; C=np.linalg.inv(X.T@(X/v[:,None])); b=C@(X.T@(y/v)); r=y-X@b; return .5*(r*r/v+np.log(v)).sum()-.5*np.log(np.linalg.det(C)),b,C
    g=np.linspace(.01,.3,581); i=int(np.argmin([f(s)[0] for s in g])); _,b,C=f(g[i]); return dict(slope=float(b[1]),error=float(C[1,1]**.5),width_at_zero=float(np.exp(b[0])),scatter=float(g[i]),supernovae=len(z))
def pack(R): z=np.array([r["z"] for r in R]); w=np.array([r["w"] for r in R]); e=np.array([r["err"] for r in R]); return z,w,e
def clip(R,n=4):
    for _ in range(5):
        z,w,e=pack(R); s=slope(z,w,e); d=(np.log(w)-np.log(s["width_at_zero"])-s["slope"]*np.log1p(z))/np.hypot(e,s["scatter"]); K=[r for r,k in zip(R,abs(d)<n) if k]
        if len(K)==len(R): break
        R=K
    return R
def stack(L,S,R):    # brightness against days, in the filter that sees blue light (3900 to 5000 Angstrom at rest)
    Q={(r["set"],r["sn"].lower()):r for r in R if r["z"]<.08 or .45<r["z"]<.6 or .7<r["z"]<.95}; P=[]
    for J,t,y,e,b,B,c,t0 in (*near(L),*far(L)):
        r=Q.get((J["set"],J["sn"].lower()))
        if r is None or r["survey"]!=J["survey"]: continue
        k=[(abs(v.eff/(1+J["z"])-4400),n) for n,v in B.items() if 3900<v.eff/(1+J["z"])<5000]
        if not k: continue
        n=min(k)[1]; i=(b==n)&(e>0)&np.isfinite(y); d=t[i]-r["t0"]; m=np.interp(d/r["w"],PH,template(S,B[n],J["z"],c),left=0,right=0); v=e[i]**2; j=(d/r["w"]>LO)&(d/r["w"]<HI)
        if j.sum()<4: continue
        A=(m*y[i]/v)[j].sum()/(m*m/v)[j].sum(); o=(d>-45)&(d<100)&(e[i]/A<.25); P+=[(0 if J["z"]<.08 else 1 if J["z"]<.6 else 2,float(a),float(u),float(s)) for a,u,s in zip(d[o],y[i][o]/A,e[i][o]/A)]
    return np.array(P)
def compute():
    L=load("cal035","IHD-CAL-035_Light_Curves.py"); S=L.source()
    if not os.path.exists("IHD-CAL-047_widths.json"): widths(L,S)
    A=json.load(open("IHD-CAL-047_widths.json")); X=[r for r in A if good(r)]; G=[r for r in X if r["set"]=="near" or r["hubble_diagram"]]; R=clip(G); z,w,e=pack(R); s=slope(z,w,e); far_=[r for r in R if r["set"]=="far"]; g=np.random.default_rng(47); bs=[]
    for _ in range(400): i=g.integers(0,len(z),len(z)); bs.append(slope(z[i],w[i],e[i])["slope"])
    J=dict(fitted=sum(r["set"]=="near" or r["hubble_diagram"] for r in A),kept=len(R),near=len(R)-len(far_),far=len(far_),clipped=len(G)-len(R),z_max=float(z.max()),fit=s,resampled_error=float(np.std(bs)),sigma_from_no_expansion=s["slope"]/float(np.std(bs)),checks=dict(distant_only=slope(*pack(far_)),no_clipping=slope(*pack(G)),below_0p6=slope(*pack([r for r in R if r["z"]<.6])),spectroscopic_types=slope(*pack([r for r in R if r["set"]=="near" or r["type"]==1])),good_fits=slope(*pack([r for r in R if r["chi2"]<1.5]))),bins=[])
    x=np.array([r["x1"] for r in R]); n=np.array([r["set"]=="near" for r in R]); c=np.polyfit(x[n],np.log(w[n]/(1+z[n])),2); J["shape_removed"]=dict(all=slope(z,w/np.exp(np.polyval(c,x)),e),distant_only=slope(z[~n],(w/np.exp(np.polyval(c,x)))[~n],e[~n]))
    Y=[r for r in X if r["set"]=="far" and r["type"]==1]; q=np.array([r["w"]/(1+r["z"]) for r in Y]); u=[r for r in Y if r["z"]>.35]; J["spectra_no_shape_cut"]=dict(slope(*pack([r for r in R if r["set"]=="near"]+Y)),distant=len(Y),distant_not_in_hubble_diagram=sum(not r["hubble_diagram"] for r in Y),beyond_0p35=len(u),shortest_beyond_0p35=min(r["w"] for r in u),median_beyond_0p35=float(np.median([r["w"] for r in u])),median_stretch_beyond_0p35=float(np.median([1+r["z"] for r in u])),shorter_than_1p1_beyond_0p35=sum(r["w"]<1.1 for r in u)); a=1.
    for lo,hi in ((0,.03),(.03,.12),(.12,.25),(.25,.35),(.35,.45),(.45,.55),(.55,.65),(.65,.75),(.75,.9),(.9,1.2)):
        i=(z>=lo)&(z<hi)
        if i.sum()<4: continue
        v=1/(e[i]**2+s["scatter"]**2); J["bins"].append(dict(low=lo,high=hi,supernovae=int(i.sum()),stretch=float((np.log1p(z[i])*v).sum()/v.sum()),duration=float(np.exp((np.log(w[i])*v).sum()/v.sum())/a),error=float(v.sum()**-.5)))
    for b in J["bins"]: b["stretch"]=float(np.exp(b["stretch"])); i=(z>=b["low"])&(z<b["high"]); b["mean_x1"]=float(x[i].mean())
    S44=load("cal044","IHD-CAL-044_Do_Waves_Fade_Like_Light.py"); bg=S44.curve(); zz=np.linspace(0,1,2001); dl=bg.luminosity_distance(zz); W=json.load(open("IHD-CAL-046_results.json"))["stretch"]; J["gravitational_waves"]=[dict(mergers=q["mergers"],stretch=1+float(np.interp(q["distance"],dl,zz)),heard=q["heard"]/W["one_mass"],error=q["heard_error"]/W["one_mass"]) for q in W["groups"]]
    P=stack(L,S,R); json.dump(J,open("IHD-CAL-047_results.json","w"),indent=1); return dict(z=z,w=w/a,e=e,P=P),J
def draw(R,J,name="IHD-CAL-047_fig1.png"):
    S22=load("cal022","IHD-CAL-022_Supernovae.py"); plt=S22.style(); OR,MU,BG,FG,BL,GN,VI,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#7FE0B0","#C3A6FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.085,.135,.505,.725]); x=np.linspace(1,2.2,50)
    ax.plot(1+R["z"],R["w"],"o",color=BL,ms=3.2,mew=0,alpha=.33,zorder=2,rasterized=True); ax.plot(x,x,color=OR,lw=4,zorder=4); ax.plot(x,np.ones_like(x),color=MU,lw=2,ls=(0,(5,4)),zorder=3)
    for b in J["bins"]: ax.errorbar(b["stretch"],b["duration"],yerr=b["duration"]*b["error"],fmt="o",color=FG,ms=9.5,mec=BG,mew=1.2,lw=2.6,zorder=6)
    for q in J["gravitational_waves"]: ax.errorbar(q["stretch"],q["heard"],yerr=q["error"],fmt="D",color=VI,ms=9,mec=BG,mew=1.1,lw=2.4,zorder=7)
    m=1.06*(1+J["z_max"]); ax.set_xlim(.97,min(m,2.2)); ax.set_ylim(.6,2.55); ax.set_xticks([1,1.2,1.4,1.6,1.8,2.0]); ax.set_xlabel("How much space has stretched, 1 + z"); ax.set_ylabel("How long the explosion takes\n(average supernova at rest = 1)"); u=lambda y,c,t,k:(ax.plot(1.02,y,k,color=c,ms=9),ax.text(1.055,y,t,color=c,fontweight="bold",va="center",fontsize=13.5)); u(2.45,BL,"%s supernovae, one by one"%format(J["kept"],","),"o"); u(2.34,FG,"Average of each group","o"); u(2.23,VI,"Gravitational waves, 55 mergers","D"); ax.text(1.95,.93,"If space did not stretch",color=MU,ha="right",va="center",fontsize=13); ax.text(1.50,1.90,"Stretching space",color=OR,fontweight="bold",fontsize=15,ha="right",va="center")
    P=R["P"]; T=json.dumps
    for k,(y0,c,t) in enumerate(((.655,GN,"Nearby"),(.395,BL,"Space stretched by 1.5"),(.135,RO,"Space stretched by 1.8"))):
        bx=fig.add_axes([.665,y0,.305,.205]); p=P[P[:,0]==k]; e=np.arange(-30,78,3.); bx.axhline(0,color=MU,lw=1); X=[]
        for lo,hi in zip(e[:-1],e[1:]):
            i=(p[:,1]>=lo)&(p[:,1]<hi)
            if i.sum()<5: continue
            X.append(((lo+hi)/2,np.median(p[i,2]),*np.percentile(p[i,2],[16,84])))
        X=np.array(X); bx.fill_between(X[:,0],X[:,2],X[:,3],color=c,alpha=.25,lw=0); bx.plot(X[:,0],X[:,1],color=c,lw=3.4); h=[np.interp(.5,X[:,1][X[:,0]<0],X[:,0][X[:,0]<0]) if 0 else None]
        j=X[:,0]>0; q=X[j]; d=float(np.interp(-.5,-q[:,1],q[:,0])); bx.plot([0,d],[.5,.5],color=FG,lw=1.6); bx.plot([0,d],[.5,.5],"|",color=FG,ms=9,mew=1.6); bx.text(d+3,.55,"%.0f days"%d,color=FG,fontweight="bold",va="center",fontsize=13); J.setdefault("days_to_half",[]).append(d) if len(J.get("days_to_half",[]))<3 else None
        bx.set_xlim(-30,75); bx.set_ylim(-.12,1.32); bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xticks([-20,0,20,40,60]); bx.text(74,1.17,t,color=c,fontweight="bold",va="center",ha="right",fontsize=13.5); bx.set_xticklabels(["\u221220","Peak","20","40","60"] if k==2 else []); 
        if k==2: bx.set_xlabel("Days, on our clock")
    T=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); f=J["fit"]; T(.957,"Distant explosions run in slow motion",27,fontweight="bold"); T(.906,"Stretching space stretches time too. Supernovae and gravitational waves show the same stretch.",14.5,"#D5DBEC"); T(.033,"Duration grows as (1 + z) to the power %.2f \u00b1 %.2f, or %.2f \u00b1 %.2f with each supernova's own pace taken out. Stretching space gives 1.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: DES, Pantheon+, LIGO\u2013Virgo\u2013KAGRA. IHD-CAL-047."%(f["slope"],J["resampled_error"],J["shape_removed"]["all"]["slope"],J["shape_removed"]["all"]["error"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig); json.dump(J,open("IHD-CAL-047_results.json","w"),indent=1)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
