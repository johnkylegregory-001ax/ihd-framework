"""IHD-CAL-027: today's expansion rate on the IHD theory branch, against direct measurements.

The IHD values come from IHD-CAL-021 (Planck) and IHD-CAL-023 (ACT DR6).  The direct measurements are published values, listed below with their sources.
Run beside the IHD-CAL-021 scripts, after IHD-CAL-023 and IHD-CAL-029.  Writes IHD-CAL-027_results.json and IHD-CAL-027_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal021model","IHD-CAL-021_Model.py"); M=importlib.util.module_from_spec(s); sys.modules["cal021model"]=M; s.loader.exec_module(M); camb=M.camb
# label, H0, minus, plus, source
DIRECT=(("Distance Network 2026, all methods",73.50,.81,.81,"arXiv:2510.23823, baseline"),("Same, without Cepheid stars",72.51,1.30,1.30,"arXiv:2510.23823, V08"),("Same, without supernovae",73.43,1.80,1.80,"arXiv:2510.23823, V13"),
        ("Red giant stars (CCHP)",70.39,(1.22**2+1.33**2+.70**2)**.5,(1.22**2+1.33**2+.70**2)**.5,"arXiv:2408.06153, errors added in quadrature"),("Lensed quasars (TDCOSMO 2026)",71.1,2.3,2.4,"arXiv:2610.14781"))
BBN=("DESI DR2 + early elements, flat \u039bCDM",68.51,.58,"arXiv:2503.14738, BAO with a nucleosynthesis prior")
CK=299792.458
def compute():
    f=json.load(open("IHD-CAL-021_results.json")); ch={c["branch"]:c for c in f["chains"] if c["bao"] is None}; a={(q["data"],q["branch"]):q for q in json.load(open("IHD-CAL-023_results.json"))["fits"]}; pl=lambda b:[100*float(v) for v in ch[b]["h"][:2]]
    E=[("IHD, c = \u03c0\u00b2/4, Planck",*pl("theory")),("IHD, c = \u03c0\u00b2/4, ACT + Planck",*a["P-ACT","theory"]["H0"]),("IHD, c free, ACT + Planck",*a["P-ACT","free"]["H0"]),("\u039bCDM, ACT + Planck",*a["P-ACT","lcdm"]["H0"])]
    h,e=pl("theory"); J=dict(early=[dict(label=l,H0=v,error=s) for l,v,s in E],direct=[dict(label=l.strip(),H0=v,minus=lo,plus=hi,source=q,sigma_from_ihd_theory=(v-h)/(lo**2+e**2)**.5) for l,v,lo,hi,q in DIRECT])
    x=[b for b in f["best"] if b["bao"] is None and b["branch"]=="theory"][0]["x"]; p=M.base(*x[:6]); d=camb.dark_energy.DarkEnergyPPF(); d.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=d; r=camb.get_background(p); z=np.linspace(0,1.1,221); rd=r.get_derived_params()["rdrag"]
    m=[q for q in json.load(open("IHD-CAL-021_expansion_history.json"))["measurements"] if q["quantity"]=="DH" and q["z"]<1.1]; c=json.load(open("IHD-CAL-029_results.json"))["fits"][0]; J["no_ladder"]=[dict(label=l,H0=v,error=w,source=q,sigma_from_ihd_theory=(v-h)/w) for l,v,w,q in (BBN,("Clock galaxies (IHD-CAL-029)",c["H0_from_clocks"],c["H0_error"],"IHD-CAL-029"))]; n,e=DIRECT[0][1:3]; hr=h*rd; J["prediction"]=dict(H0=h,H0_rd=hr,rd=rd,nearby_scale_offset_mag=5*np.log10(n/h),offset_error=5/np.log(10)*(e**2/n**2+(E[0][2]/h)**2)**.5,distance_factor=h/n,rd_if_nearby_value_is_right=hr/n); json.dump(J,open("IHD-CAL-027_results.json","w"),indent=1); return dict(z=z,H=r.hubble_parameter(z)/(1+z),rd=rd,m=m),J
def draw(R,J,name="IHD-CAL-027_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,RO,MU,BG,FG,GN,LC="#FFB547","#8FC2FF","#FF8FA3","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#A9B5E0"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.585,.888,.265]); bx=fig.add_axes([.34,.135,.63,.36]); ax.plot(R["z"],R["H"],color=OR,lw=3.4)
    for sv,c,m,o in (("SDSS",RO,"s",-.004),("DESI DR2",BL,"o",.004)):
        q=[v for v in R["m"] if v["survey"]==sv]; z=np.array([v["z"] for v in q]); d=np.array([v["value"] for v in q]); lo=np.array([v["minus"] for v in q]); hi=np.array([v["plus"] for v in q]); h=CK/d/R["rd"]/(1+z); ax.errorbar(z+o,h,yerr=[h-CK/(d+hi)/R["rd"]/(1+z),CK/(d-lo)/R["rd"]/(1+z)-h],fmt=m,color=c,ms=9.5,lw=2,mec=BG,mew=.8,zorder=4)
    v=DIRECT[0]; ax.errorbar([.012],[v[1]],yerr=v[2],fmt="D",color=GN,ms=11,lw=2.4,zorder=5,mec=BG,mew=.8); ax.text(.04,73.5,"Measured nearby: %.1f \u00b1 %.1f"%(v[1],v[2]),color=GN,va="center",fontweight="bold"); ax.text(.055,67.4,"IHD, set by Planck alone: %.1f today"%J["early"][0]["H0"],color=OR,va="center",fontweight="bold"); ax.text(.72,66.4,"SDSS",color=RO,fontweight="bold"); ax.text(.79,66.4,"DESI DR2",color=BL,fontweight="bold")
    ax.set_xlim(-.012,1.1); ax.set_ylim(56.5,75.5); ax.set_yticks([60,65,70,75]); ax.set_ylabel("H / (1 + z)  (km/s/Mpc)"); ax.set_xlabel("Redshift z   (today \u2192 long ago)"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True); E=J["early"]; n=len(E)+len(DIRECT)+2; y=n
    bx.axvline(E[0]["H0"],color=OR,lw=2.2,alpha=.75,zorder=0); L=[]
    for q in E: c=OR if q["label"].startswith("IHD") else LC; bx.errorbar(q["H0"],y,xerr=q["error"],fmt="o",color=c,ms=9,lw=2.4,capsize=0); L.append((y,q["label"])); y-=1
    y-=.35; S=lambda yy,v:bx.text(76.3,yy,("%+.1f\u03c3"%v).replace("-","\u2212"),va="center",ha="right")
    for q in J["no_ladder"]: bx.errorbar(q["H0"],y,xerr=q["error"],fmt="s",color=BL,ms=8,lw=2.4); L.append((y,q["label"])); S(y,q["sigma_from_ihd_theory"]); y-=1
    y-=.35
    for q in DIRECT: bx.errorbar(q[1],y,xerr=[[q[2]],[q[3]]],fmt="D",color=GN,ms=8,lw=2.4); L.append((y,q[0])); S(y,[d for d in J["direct"] if d["label"]==q[0].strip()][0]["sigma_from_ihd_theory"]); y-=1
    bx.set_yticks([a for a,_ in L],[b for _,b in L]); bx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=12.5); bx.spines["left"].set_visible(False); bx.set_xlim(65.4,76.4); bx.set_ylim(y+.4,n+.6); bx.set_xlabel("Expansion rate today, H\u2080 (km/s/Mpc)")
    T=lambda yy,t,z,c=FG,**k:fig.text(.022,yy,t,fontsize=z,color=c,va="center",**k); T(.957,"Why do the probes differ?",27,fontweight="bold"); T(.906,"Planck sets the IHD curve, and SDSS and DESI follow it. Most methods built on nearby distances give a faster rate.",14.5,"#D5DBEC")
    T(.033,"The \u03c3 values are distances from the IHD Planck value. \u039bCDM shows the same gap.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-027.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
