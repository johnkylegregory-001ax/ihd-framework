"""IHD-CAL-043: the information ledger of black-hole mergers.

Revision 16 Section 11 keeps the ledger of a horizon in bits.  One bit takes 4 ln 2 Planck areas, so a hole of mass M and spin a holds N = 2 pi (G M^2 / hbar c)(1 + sqrt(1 - a^2)) / ln 2 bits.
For GW250114 the revision gives 3.28e80 bits before the merger and 5.16e80 after.  This script extends the ledger to every binary black hole in the fourth observing run.
Two kinds of number are kept apart.
  1. Catalogue ledger: medians of the released fits.  The remnant's mass and spin come from general relativity, so this is a ledger and not a test of the area law.  The parents' spins are set to |chi_eff|.
  2. GW250114, two halves: the bits before from the signal up to 40 M before the peak, the bits after from the ringing alone from 10.5 M (or 10 M) after it.  The two halves share no data, so this one is a test.
Data, LIGO-Virgo-KAGRA on Zenodo: GWTC-4.1 (20275769), GWTC-5.0 (20348005) and GWTC-6.0 (24406113) summary tables; GW250114 discovery release (16877102).
Set GW_DATA to the folder that holds gwtc41_pesum.hdf5, gwtc5_pesum.hdf5, gwtc6_pesum.hdf5 and the unpacked release in disc/.  Writes IHD-CAL-043_results.json, IHD-CAL-043_ledger.csv and IHD-CAL-043_fig1.png.
"""
import importlib.util,sys,os,json,numpy as np
from scipy.stats import norm
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
G,C,HB,MS=6.67430e-11,299792458.,1.054571817e-34,1.98840987e30; D=os.environ.get("GW_DATA","gw"); NS=3.0; Z=.0878
UNIT=(G*MS/C**2)**2/(4*(HB*G/C**3)*np.log(2)); bits=lambda m,a:8*np.pi*np.square(m)*(1+np.sqrt(1-np.square(a)))*UNIT
def compute():
    import h5py,pandas as pd
    T=[]
    for f,c in (("gwtc41","GWTC-4.1"),("gwtc5","GWTC-5.0"),("gwtc6","GWTC-6.0")):
        d=pd.DataFrame(h5py.File(f"{D}/{f}_pesum.hdf5")["summary_info"][:]); d["cat"]=c
        for k in ("gw_name","result_label"): d[k]=d[k].map(lambda b:b.decode() if isinstance(b,bytes) else b)
        T.append(d)
    T=pd.concat(T); E=[]
    for n,g in T.groupby("gw_name"):
        g=g[~g["final_mass_source_median.mask"].astype(bool)&(g.final_mass_source_median>0)]
        if not len(g): continue
        r=next((g[g.result_label.str.contains(k)].iloc[0] for k in ("NRSur7dq4","Mixed","XPHM-SpinTaylor","XPHM") if g.result_label.str.contains(k).any()),g.iloc[0]); v=lambda k:float(r[k+"_median"])
        if v("mass_2_source")<NS: continue
        m1,m2,mf,a,x=v("mass_1_source"),v("mass_2_source"),v("final_mass_source"),v("final_spin"),abs(v("chi_eff")); E.append(dict(event=n,catalogue=r["cat"],fit=r["result_label"].split(":",1)[1],m1=m1,m2=m2,final_mass=mf,final_spin=a,chi_eff=v("chi_eff"),bits_1=float(bits(m1,x)),bits_2=float(bits(m2,x)),bits_after=float(bits(mf,a)),bits_allowed=float(bits(m1+m2,0))))
    E.sort(key=lambda e:e["event"]); b=np.array([e["bits_1"]+e["bits_2"] for e in E]); A=np.array([e["bits_after"] for e in E]); L=np.array([e["bits_allowed"] for e in E]); r=A/b
    h=h5py.File(D+"/disc/data/area_law_inspiral_data.hdf5"); i=list(h["times"][:]).index(-40); ins=h[f"area_insp_{i}"][:]; rd=h5py.File(D+"/disc/data/ringdown_areas/220_10.5M_final_mass_spin_area.hdf5")["Area_f"][:]; py=np.load(D+"/disc/data/remnant_area_pyring_reweighted.npy")
    below=lambda x:float(np.mean(np.searchsorted(np.sort(x),ins,side="right")/len(x))); p=.5*(below(rd)+below(py)); gs=lambda x:float((x.mean()-ins.mean())/np.hypot(x.std(),ins.std())); g=np.random.default_rng(43); aft=np.concatenate([g.choice(rd,200000),g.choice(py,200000)]); bef=g.choice(ins,400000); q=lambda x:[float(u) for u in np.percentile(x,[5,15.865,50,84.135,95])]; fr=UNIT/(1+Z)**2; one=[e for e in E if e["event"]=="GW250114_082203"][0]
    J=dict(bits_per_solar_mass_squared_nonspinning=float(bits(1,0)),events=len(E),lightest_partner_kept=NS,total_before=float(b.sum()),total_after=float(A.sum()),total_written=float((A-b).sum()),mass_radiated=float(sum(e["m1"]+e["m2"]-e["final_mass"] for e in E)),ratio=dict(median=float(np.median(r)),low=float(r.min()),high=float(r.max()),lowest=E[int(r.argmin())]["event"],highest=E[int(r.argmax())]["event"]),share_of_allowed=dict(median=float(np.median((A-b)/(L-b)))),largest=E[int(A.argmax())]["event"],largest_after=float(A.max()),
      GW250114=dict(revision_16=dict(before=3.28e80,after=5.16e80),catalogue=dict(before=one["bits_1"]+one["bits_2"],after=one["bits_after"]),two_halves=dict(redshift=Z,before=q(bef*fr),after=q(aft*fr),ratio=q(aft/bef),chance_of_no_increase=p,sigma=float(norm.isf(p)),sigma_gaussian=dict(ringdown=gs(rd),pyring=gs(py),mean=.5*(gs(rd)+gs(py))))),ledger=E)
    json.dump(J,open("IHD-CAL-043_results.json","w"),indent=1)
    with open("IHD-CAL-043_ledger.csv","w") as f:
        f.write("event,catalogue,mass_1,mass_2,final_mass,final_spin,chi_eff,bits_before,bits_after,bits_written,after_over_before\n")
        for e,x,y in zip(E,b,A): f.write("%s,%s,%.2f,%.2f,%.2f,%.3f,%.3f,%.4e,%.4e,%.4e,%.4f\n"%(e["event"],e["catalogue"],e["m1"],e["m2"],e["final_mass"],e["final_spin"],e["chi_eff"],x,y,y-x,y/x))
    return J
def draw(J,name="IHD-CAL-043_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF"; E=J["ledger"]; n=len(E); x=np.arange(n); b1,b2,A=[np.array([e[k] for e in E]) for k in ("bits_1","bits_2","bits_after")]; r=A/(b1+b2); fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.085,.375,.885,.485]); bx=fig.add_axes([.085,.125,.885,.205])
    ax.vlines(x,b2,A,color="#54618A",lw=.9,zorder=1); ax.plot(x,b1,"o",color=BL,ms=4.2,mew=0,alpha=.9,zorder=3); ax.plot(x,b2,"o",color=BL,ms=4.2,mew=0,alpha=.55,zorder=2); ax.plot(x,A,"o",color=OR,ms=6.6,mec=BG,mew=.5,zorder=4)
    ax.set_yscale("log"); ax.set_ylim(1.1e78,2.3e82); ax.set_ylabel("Bits on the horizon"); ax.set_yticks([1e79,1e80,1e81,1e82]); ax.minorticks_off(); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True)
    runs=[(0,"2023")]+[(next(i for i,e in enumerate(E) if e["event"][2:4]==y),"20"+y) for y in ("24","25")]
    for u in (ax,bx):
        u.set_xlim(-2.5,n+1.5); u.set_xticks([])
        for i,_ in runs[1:]: u.axvline(i-.5,color="#3A466C",lw=1.1,ls=(0,(4,4)),zorder=0)
    e=runs+[(n,"")]
    for (i,l),(j,_) in zip(e,e[1:]): ax.text((i+j)/2,1.75e78,l,color=MU,ha="center",va="center",fontsize=14)
    k=[e["event"] for e in E].index("GW250114_082203"); m=int(A.argmax()); an=lambda i,t,xy,**w:ax.annotate(t,(i,A[i]),xytext=xy,color=FG,fontsize=12.5,ha="center",va="center",linespacing=1.3,arrowprops=dict(arrowstyle="-",color=FG,lw=1.1,shrinkB=5),**w); an(m,"GW231123, the most\ninformation in one horizon",(m+37,1.25e82)); an(k,"GW250114, the clearest signal",(k-22,5.2e81)); ax.plot(k,A[k],"o",mfc="none",mec=FG,ms=12,mew=1.7,zorder=6)
    ax.plot(2,1.38e82,"o",color=OR,ms=9); ax.text(6,1.38e82,"The new black hole",color=OR,fontweight="bold",va="center"); ax.plot(2,8.4e81,"o",color=BL,ms=6.5); ax.text(6,8.4e81,"The two that merged",color=BL,fontweight="bold",va="center")
    bx.plot(x,r,"o",color=OR,ms=4.4,mew=0,alpha=.8); bx.axhline(1,color=FG,lw=1.8); bx.text(1,1.035,"No information written: the least the area law allows",color=FG,fontsize=12,va="bottom"); q=J["GW250114"]["two_halves"]["ratio"]; bx.errorbar(k,q[2],yerr=[[q[2]-q[1]],[q[3]-q[2]]],fmt="*",color=FG,ms=17,mec=BG,lw=2.2,zorder=6); bx.text(k+4,2.1,"GW250114, measured\nin two separate halves",color=FG,fontsize=12,va="center",linespacing=1.25); bx.set_ylim(.86,2.35); bx.set_yticks([1,1.5,2],["1\u00d7","1.5\u00d7","2\u00d7"]); bx.set_ylabel("Bits after \u00f7 before"); bx.set_xlabel("%d black-hole mergers in the order they arrived"%n,labelpad=9)
    T=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); T(.957,"Every merger writes information",27,fontweight="bold"); T(.906,"Each horizon counted in bits, one for every 4 ln 2 Planck areas. The new black hole always holds more than its two parents.",14.5,"#D5DBEC"); T(.033,"Orange and blue use each event's full fit, which assumes general relativity. The star does not mix the two halves of the signal, so it tests the area law.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: LIGO, Virgo and KAGRA. IHD-CAL-043.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": J=compute(); draw(J); print(json.dumps({k:v for k,v in J.items() if k!="ledger"},indent=1))
