"""IHD-CAL-033: which causes of the nearby H0 gap are open to IHD, and does the gap follow the light?

Part 1, sizes.  (a) a steady differential accessibility, from IHD-CAL-028.  (b) local structure: dH/H = -(f/3) delta for a sphere of radius R, with the linear matter power of the IHD-CAL-021 best fit.
(c) the response sector of Revisions 10.1 and 14.11, limit from the analysis folder.  Needed: the gap of IHD-CAL-027.
Part 2, a depth that belongs to the nearby light alone.  Revision 13 allows D_I(Z, Y) with a variable Y besides redshift.  Size needed: D = 2 ln(H0_near / H0_IHD).
Such a depth changes only methods that use brightness.  Methods that do not should give the IHD value.
Published values are listed below.  Run beside the IHD-CAL-021 scripts and the results of IHD-CAL-027, 028 and 029.  Writes IHD-CAL-033_results.json and IHD-CAL-033_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal021model","IHD-CAL-021_Model.py"); M=importlib.util.module_from_spec(s); sys.modules["cal021model"]=M; s.loader.exec_module(M); camb=M.camb
NEAR=(73.50,.81); K=2.5/np.log(10)
# no brightness used: label, H0, minus, plus, source
FREE=[("Spinning gas disks (masers)",71.6,3.7,3.7,"arXiv:2609.17684, statistical error"),("Lensed quasars",71.1,2.3,2.4,"arXiv:2610.14781"),("Gravitational waves",68.9,5.8,6.5,"arXiv:2612.23218, GW170817 + 302 dark sirens")]
MASER_OLD=(73.9,3.0)   # arXiv:2001.09213
# brightness used: Distance Network 2026 variants, arXiv:2510.23823
LIGHT=[("All methods",73.499,.809),("without Cepheid stars",72.509,1.296),("without red giants and SBF",73.526,.878),("without supernovae",73.434,1.795),("without Milky Way stars",73.609,.929),("without Magellanic Clouds",73.337,.853),("without NGC 4258",73.084,.920)]
def mean(rows,h):
    """Weighted mean with the error on the side facing the mean; chi2 against the IHD value."""
    v=np.array([r[1] for r in rows]); lo=np.array([r[2] for r in rows]); hi=np.array([r[3] for r in rows]); e=lambda m:np.where(v>m,lo,hi); m=v.mean()
    for _ in range(50): w=e(m)**-2.; m=(w*v).sum()/w.sum()
    s=w.sum()**-.5; return dict(H0=float(m),error=float(s),values=len(v),chi2_at_ihd=float((((v-h)/e(h))**2).sum()),sigma_from_ihd=float((m-h)/s),sigma_from_nearby=float((NEAR[0]-m)/(s**2+NEAR[1]**2)**.5))
def compute():
    h=json.load(open("IHD-CAL-027_results.json"))["prediction"]["H0"]; c=json.load(open("IHD-CAL-029_results.json"))["fits"][0]; A=json.load(open("IHD-CAL-028_results.json")); F=FREE+[("Clock galaxies",c["H0_from_clocks"],c["H0_error"],c["H0_error"],"IHD-CAL-029")]; gap=NEAR[0]-h
    x=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]["x"]; p=M.base(*x[:6]); d=camb.dark_energy.DarkEnergyPPF(); d.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=d; p.set_matter_power(redshifts=[0.],kmax=5.); p.NonLinear=camb.model.NonLinear_none; r=camb.get_results(p); s8=float(np.ravel(r.get_sigma8_0())[0]); f=float(np.ravel(r.get_fsigma8())[0]/s8); k,_,P=r.get_matter_power_spectrum(minkh=1e-4,maxkh=4,npoints=1500); k=k*x[2]; P=P[0]/x[2]**3
    def sig(R): y=k*R; W=3*(np.sin(y)-y*np.cos(y))/y**3; q=P*W**2*k**3/(2*np.pi**2); return float((((q[1:]+q[:-1])/2*np.diff(np.log(k))).sum())**.5)
    need=-3/f*(NEAR[0]/h-1); L=[]
    for z in (.023,.05,.1,.15): R=float(r.comoving_radial_distance(z)); L.append(dict(z=z,R_Mpc=R,sigma_delta=sig(R),H0_scatter=h*f/3*sig(R),needed_in_sigma=abs(need)/sig(R)))
    D=2*np.log(NEAR[0]/h); sh=[q["H0_shift"] for q in A["sets"]]
    J=dict(gap=gap,H0_ihd=h,sizes=dict(steady_accessibility=[min(sh),max(sh)],local_structure=L,growth_rate_f=f,sigma8=s8,check_sigma8=sig(8/x[2]),underdensity_needed=float(need),response_sector=-.7),near_depth=dict(D=float(D),error=float(2*NEAR[1]/NEAR[0]),light_lost_percent=float(100*(1-np.exp(-D))),magnitudes=float(K*D)),no_brightness=[dict(label=a,H0=b,minus=l,plus=u,source=q) for a,b,l,u,q in F],no_brightness_mean=mean(F,h),no_brightness_mean_older_masers=mean([("m",MASER_OLD[0],MASER_OLD[1],MASER_OLD[1],"")]+F[1:],h),no_brightness_without_clocks=mean(F[:3],h),brightness=[dict(label=a,H0=b,error=e) for a,b,e in LIGHT])
    json.dump(J,open("IHD-CAL-033_results.json","w"),indent=1); return dict(),J
def draw(R,J,name="IHD-CAL-033_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,RO,MU,BG,FG,GN="#FFB547","#8FC2FF","#FF8FA3","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.30,.43,.67,.415]); bx=fig.add_axes([.30,.135,.67,.17]); h=J["H0_ihd"]; ax.axvline(h,color=OR,lw=3,zorder=1); ax.axvspan(NEAR[0]-NEAR[1],NEAR[0]+NEAR[1],color=GN,alpha=.22,lw=0); y=0; T=[]
    def row(l,v,lo,hi,c,m,b=0):
        nonlocal y; ax.errorbar(v,y,xerr=[[lo],[hi]],fmt=m,color=c,ms=12 if b else 8.5,lw=3.2 if b else 2.2,zorder=4); T.append((y,l,b)); y-=1
    for q in J["brightness"]: row(q["label"],q["H0"],q["error"],q["error"],GN,"D",q["label"]=="All methods")
    y-=.9
    for q in J["no_brightness"]: row(q["label"],q["H0"],q["minus"],q["plus"],BL,"o")
    q=J["no_brightness_mean"]; row("Average of the four",q["H0"],q["error"],q["error"],FG,"s",1); ax.set_yticks([a for a,_,_ in T],[b for _,b,_ in T]); [t.set_fontweight("bold") for t,(_,_,b) in zip(ax.get_yticklabels(),T) if b]; ax.tick_params(axis="y",length=0,labelcolor=FG,labelsize=12.5); ax.spines["left"].set_visible(False); ax.set_ylim(y+.4,1.05); ax.set_xlim(61.5,79.5); ax.set_xlabel("Expansion rate today, H\u2080 (km/s/Mpc)")
    ax.text(61.8,.0,"Uses brightness",color=GN,fontweight="bold",va="center"); ax.text(61.8,-7.0,"Uses no brightness",color=BL,fontweight="bold",va="center"); ax.text(h-.25,1.12,"IHD 67.9",color=OR,ha="right",va="bottom",fontweight="bold",fontsize=12.5); ax.text(NEAR[0],1.12,"Nearby 73.5",color=GN,ha="center",va="bottom",fontweight="bold",fontsize=12.5)
    S=J["sizes"]; lo,hi=S["steady_accessibility"]; l=S["local_structure"][1]["H0_scatter"]; B=[("Steady change in accessibility",0,hi,BL,"up to +%.1f"%hi),("Local clumps and voids",-l,l,RO,"\u00b1%.1f"%l),("Response sector",S["response_sector"],0,"#C3A6FF","down to \u2212%.1f"%-S["response_sector"]),("Needed",0,J["gap"],GN,"+%.1f"%J["gap"])]
    for i,(n,a,b,c,t) in enumerate(B): bx.barh(-i,b-a,left=a,color=c,height=.56); bx.text(max(b,0)+.12,-i,t,color=c,va="center",fontweight="bold")
    bx.axvline(0,color="#6B779C",lw=1.2); bx.set_yticks([0,-1,-2,-3],[b[0] for b in B]); bx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=12.5); bx.spines["left"].set_visible(False); bx.set_xlim(-1.2,6.8); bx.set_ylim(-3.5,.5); bx.set_xlabel("Shift each IHD effect can give to H\u2080 (km/s/Mpc)")
    X=lambda yy,t,z,c=FG,**k:fig.text(.022,yy,t,fontsize=z,color=c,va="center",**k); X(.957,"Does the gap follow the light?",27,fontweight="bold"); X(.906,"Most nearby methods judge distance by brightness. Four methods do not, and their average sits closer to IHD.",14.5,"#D5DBEC")
    X(.033,"Local clumps and voids: typical size within redshift 0.05, from the IHD matter spectrum. The green rows share most of their data.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-033.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
