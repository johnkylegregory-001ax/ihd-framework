"""IHD-CAL-051: distances measured without any brightness, object by object, against the IHD curve.

The nearby expansion rate from Cepheids and supernovae (73.50) lies above the IHD value (67.89).  Both of those steps use the brightness of stars.  Fifteen objects give a distance with no brightness at all:
  - water masers: gas circles a black hole.  Its speed and the angle it covers give the distance;
  - a neutron-star merger: the strength of its gravitational wave gives the distance;
  - lensed quasars: one flicker arrives several times.  The delay gives a distance (the time-delay distance D_dt).
For each object: ratio = measured distance / distance on the IHD curve of IHD-CAL-021.  IHD predicts 1.  If nearby space really expanded at 73.50, every ratio would be 67.89/73.50 = 0.924.
Masers: Pesce et al. 2020 (arXiv:2001.09213), velocities in the frame of the oldest light, with 250 km/s for motions of the galaxies.  GW170817: Abbott et al. 2017, Nature 551, 85 (43.8 +2.9 -6.9 Mpc, 3017 +- 166 km/s).
Lenses: the TDCOSMO 2025 release (github.com/TDCOSMO/TDCOSMO2025_public, arXiv:2506.03023).  Each D_dt assumes that the mass of the lens follows a power law, and is corrected for mass along the way: D = D_model / (1 - kappa).
TDCOSMO also lets the mass profile differ from a power law and uses the speeds of the stars to limit it.  That widens the error; their public chain (ULambdaCDM1, time-delay lenses alone) is read at the matter fraction of the IHD curve.
The release files are read with a loader that accepts numbers only.  Set TDCOSMO to the clone.  Run beside the IHD-CAL-021, 022 and 044 scripts and results.  Writes IHD-CAL-051_results.json and IHD-CAL-051_fig1.png.
"""
import importlib.util,sys,os,json,glob,pickle,numpy as np
def load(k,f): s=importlib.util.spec_from_file_location(k,f); m=importlib.util.module_from_spec(s); sys.modules[k]=m; s.loader.exec_module(m); return m
S44=load("cal044","IHD-CAL-044_Do_Waves_Fade_Like_Light.py"); S22=S44.S22; D=os.environ.get("TDCOSMO","TDCOSMO2025_public"); C=299792.458; NEAR=(73.50,.81); Q=[2.5,15.865,50,84.135,97.5]; A=np.linspace(.4,1.7,2601)
MASERS=(("UGC 3789",51.5,4.0,4.5,3319.9),("NGC 6264",132.1,17,21,10192.6),("NGC 6323",109.4,23,34,7801.5),("NGC 5765b",112.2,5.1,5.4,8525.7),("CGCG 074\u2212064",87.6,7.2,7.9,7172.2),("NGC 4258",7.58,.11,.11,679.3))
class Numbers(pickle.Unpickler):
    def find_class(self,m,n):
        if m in ("numpy","numpy.core.multiarray","numpy._core.multiarray","numpy.core.numeric","numpy._core.numeric") and n in ("ndarray","dtype","_reconstruct","scalar","_frombuffer"): return super().find_class(m,n)
        raise pickle.UnpicklingError("refused "+m+"."+n)
def lenses(n=200000):
    g=np.random.default_rng(51); out=[]
    for f in sorted(glob.glob(D+"/TDCOSMO_sample/*_const_processed.pkl")):
        name=os.path.basename(f).split("_")[0]
        if name.startswith("RXJ1131"):    # this file holds nested lists, so the text files are used
            q=D+"/TDCOSMO_sample/TDCOSMO_data/RXJ1131-1231/"; zl,zs=.295,.654; s=g.choice(np.loadtxt(q+"rxj_powerlaw_Ddt.dat"),n); k=g.choice(np.loadtxt(q+"kappa_powerlaw_rxj.dat"),n)
        else:
            d=Numbers(open(f,"rb")).load(); zl,zs=d["z_lens"],d["z_source"]; w=d["ddt_weights"]; w=None if w is None else np.asarray(w,float)/np.sum(w); s=g.choice(np.asarray(d["ddt_samples"],float),n,p=w); e=np.asarray(d["kappa_bin_edges"],float); p=np.asarray(d["kappa_pdf"],float)*np.diff(e); i=g.choice(len(p),n,p=p/p.sum()); k=e[i]+g.random(n)*(e[i+1]-e[i])
        out.append((name,float(zl),float(zs),s/(1-k)))
    return out
def split(a,m,lo,hi): return np.where(a<m,-.5*((a-m)/lo)**2,-.5*((a-m)/hi)**2)
def summary(l): p=np.exp(l-l.max()); c=np.cumsum(p)/p.sum(); q=[float(v) for v in np.interp(np.array(Q)/100,c,A)]; at=lambda v:float(np.interp(v,A,l)-l.max()); return dict(ratio=q,H0_equivalent=[float(R0/v) for v in q[::-1]],sigma_from_ihd=float(np.sqrt(max(-2*at(1),0))),sigma_from_nearby=float(np.sqrt(max(-2*at(R0/NEAR[0]),0))))
def compute():
    global R0
    from scipy.stats import gaussian_kde; import h5py
    r=S44.curve(); R0=float(r.hubble_parameter(0)); O=[]; L={"masers":0*A,"wave":0*A,"lenses":0*A}
    for n,d,lo,hi,v in MASERS: z=v/C; p=float(r.angular_diameter_distance(z)); s=250/v; m=d/p; a,b=m*np.hypot(lo/d,s),m*np.hypot(hi/d,s); O.append(dict(name=n,kind="masers",z=z,measured=d,ihd=p,ratio=m,minus=a,plus=b)); L["masers"]+=split(A,m,a,b)
    z=3017/C; p=float(r.luminosity_distance(z)); m=43.8/p; a,b=m*np.hypot(6.9/43.8,166/3017),m*np.hypot(2.9/43.8,166/3017); O.append(dict(name="GW170817",kind="wave",z=z,measured=43.8,ihd=p,ratio=m,minus=a,plus=b)); L["wave"]+=split(A,m,a,b)
    for n,zl,zs,s in lenses(): d=lambda q:float(r.angular_diameter_distance(q)); p=(1+zl)*d(zl)*d(zs)/float(r.angular_diameter_distance2(zl,zs)); q=np.percentile(s/p,Q); O.append(dict(name=n,kind="lenses",z=zl,z_source=zs,measured=float(np.median(s)),ihd=p,ratio=float(q[2]),minus=float(q[2]-q[1]),plus=float(q[3]-q[2]))); L["lenses"]+=np.log(np.maximum(gaussian_kde((s/p)[:6000],.25)(A),1e-12))
    h=h5py.File(D+"/chains_export/ULambdaCDM1.h5"); X=h["samples"][:]; om=float(r.Params.omegam); k=abs(X[:,1]-om)<.03; f=np.percentile(R0/X[k,0],Q); lam=np.percentile(X[k,2],Q)
    G={k:summary(v) for k,v in L.items()}; G["masers_and_wave"]=summary(L["masers"]+L["wave"]); ff=R0/X[k,0]; H=gaussian_kde(ff[::40]); lf=np.log(np.maximum(H(A),1e-12)); G["lenses_free_profile"]=dict(summary(lf),samples=int(k.sum()),profile_factor=[float(v) for v in lam]); G["all_with_free_profile"]=summary(L["masers"]+L["wave"]+lf); G["all_with_power_law"]=summary(L["masers"]+L["wave"]+L["lenses"])
    J=dict(ihd_H0=R0,nearby=NEAR,nearby_ratio=R0/NEAR[0],percentiles=Q,objects=O,groups=G); json.dump(J,open("IHD-CAL-051_results.json","w"),indent=1); return {},J
def draw(R,J,name="IHD-CAL-051_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL,GN,VI,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#7FE0B0","#C3A6FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.215,.135,.755,.725]); G=J["groups"]; y=0; T=[]; cut=(.46,1.5)
    def row(l,m,lo,hi,c,big=False,mk="o"):
        nonlocal y
        ax.errorbar(m,y,xerr=[[lo],[hi]],fmt="D" if big else mk,color=c,ms=11 if big else 7,mec=BG,mew=1,lw=3.6 if big else 2,zorder=6 if big else 4,alpha=1 if big else .85); T.append((y,l,c,big)); y+=1
    def head(t,c,k):
        nonlocal y
        ax.text(1.492,y+(.95 if k=="lenses" else -.05),t,color=c,fontweight="bold",fontsize=14,ha="right",va="center")
    av=lambda k:(G[k]["ratio"][2],G[k]["ratio"][2]-G[k]["ratio"][1],G[k]["ratio"][3]-G[k]["ratio"][2])
    for kind,c,t in (("masers",GN,"Water masers: speeds and angles"),("wave",VI,"A gravitational wave"),("lenses",BL,"Lensed quasars: time delays")):
        head(t,c,kind)
        for o in sorted([o for o in J["objects"] if o["kind"]==kind],key=lambda o:o["z"]): row(o["name"],o["ratio"],o["minus"],o["plus"],c)
        if kind=="masers": row("Masers together",*av("masers"),FG,True)
        if kind=="lenses": row("Lenses, simple mass profile",*av("lenses"),FG,True); row("Lenses, profile left open",*av("lenses_free_profile"),FG,True)
        y+=.55
    row("All, profile left open",*av("all_with_free_profile"),OR,True); ax.set_ylim(y-.2,-1.55); ax.set_xlim(*cut); ax.axvline(1,color=OR,lw=4,zorder=2); s=J["nearby_ratio"]; e=J["nearby"][1]/J["nearby"][0]*s; ax.axvspan(s-e,s+e,color=RO,alpha=.35,lw=0,zorder=1); ax.axvline(s,color=RO,lw=2,zorder=1); ax.set_yticks([t[0] for t in T],[t[1] for t in T]); ax.tick_params(axis="y",length=0)
    for l,t in zip(ax.get_yticklabels(),T): l.set_color(t[2]); l.set_fontweight("bold" if t[3] else "normal"); l.set_fontsize(12)
    ax.spines["left"].set_visible(False); ax.set_xticks([.5,.6,.7,.8,.9,1,1.1,1.2,1.3,1.4]); ax.set_xlabel("Measured distance divided by the distance on the IHD curve"); ax.text(1.012,-.95,"IHD curve",color=OR,fontweight="bold",fontsize=15,va="center"); ax.text(s-.018,-.95,"Nearby rate, 73.5",color=RO,fontweight="bold",va="center",ha="right",fontsize=13.5)
    F=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); a=G["all_with_free_profile"]; F(.957,"Distances that need no brightness",27,fontweight="bold"); F(.906,"Fifteen objects measured by motion, time and gravity alone, with no star used as a lamp.",14.5,"#D5DBEC"); F(.033,"With the lens profile open, all fifteen together are %.1f\u03c3 from the IHD curve and %.1f\u03c3 from the nearby rate. They lean towards the nearby rate.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: Pesce et al. 2020, LIGO\u2013Virgo, TDCOSMO 2025. IHD-CAL-051."%(a["sigma_from_ihd"],a["sigma_from_nearby"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
