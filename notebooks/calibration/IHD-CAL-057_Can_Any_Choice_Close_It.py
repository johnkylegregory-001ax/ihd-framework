"""IHD-CAL-057: can any choice in the ladder close the gap to the IHD curve?

(1) The brightness of each of the 42 supernovae with a Cepheid distance, against the brightness the IHD curve needs.
(2) The gap, refitted under other choices: geometry, periods, chemistry, slope, galaxies and stars other than Cepheids.
Data: SH0ES 2022 release (arXiv:2112.04510) in the cleaned text copy of arXiv:2412.07840.  Curve: IHD-CAL-021 best fit to Planck 2018, c = pi^2/4.  Set LADDER as in IHD-CAL-055 and run beside it.  Writes IHD-CAL-057_results.json and IHD-CAL-057_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal055","IHD-CAL-055_The_Whole_Ladder.py"); S55=importlib.util.module_from_spec(s); sys.modules["cal055"]=S55; s.loader.exec_module(S55); S22=S55.S22
def compute():
    S=S55.Ladder(); h=S55.curve()[0]; b,x2,df=S.fit(); al=np.arange(S.n); hh=np.array([t.split("_")[0] for t in S.src[S.cal]]); sn=np.array(["_".join(t.split("_")[:2]) for t in S.src[S.cal]]); g0=S55.gap(b["5logH0"],h); need=b["MB"][0]-g0[0]
    # each supernova with the Cepheid distance of its galaxy (Cepheids and anchors only)
    a,_,_=S.fit(np.setdiff1d(al,np.r_[S.cal,S.hf])); one=[]
    for t in dict.fromkeys(sn):
        k=S.cal[sn==t]; I=np.linalg.inv(S.C[np.ix_(k,k)]); m=(I.sum(0)@S.y[k])/I.sum(); mu,e=a["mu_"+t.split("_")[0]]; one.append(dict(supernova=t.split("_")[1],galaxy=t.split("_")[0],mu=mu,M=float(m-mu),error=float((1/I.sum()+e*e)**.5)))
    v=np.array([o["M"] for o in one]); J=dict(H0_ihd=h,M_B=b["MB"],M_B_needed=need,supernovae=one,scatter=float(v.std(ddof=1)),fainter_than_needed=int((v>need).sum()),count=len(one),mean_simple=float(v.mean()),error_simple=float(v.std(ddof=1)/len(v)**.5),refits=[])
    def add(group,name,rows=None,**k): f,_,_=S.fit(rows,**k); J["refits"].append(dict(group=group,name=name,gap=S55.gap(f["5logH0"],h),H0=S55.rate(f["5logH0"]))); return f
    P=("MHW1_HST","MHW1_Gaia"); cut=lambda m:np.concatenate([np.where(S.ceph&m)[0],np.where(~S.ceph)[0]]); mu=sorted(S.hosts,key=lambda t:b["mu_"+t][0])
    def galaxies(keep): d=[t for t in S.hosts if t not in keep]; return np.setdiff1d(al,np.r_[np.where(S.ceph&np.isin(S.src,d))[0],S.cal[np.isin(hh,d)]])
    add("","Everything, as published")
    add("Geometry","Only NGC 4258",S.without("mu_LMC",*P)); add("Geometry","Only the Large Magellanic Cloud",S.without("mu_N4258",*P)); add("Geometry","Only the Milky Way",S.without("mu_N4258","mu_LMC"))
    add("Cepheids","Only periods above 10 days",cut(S.per>10)); add("Cepheids","Only periods below 35 days",cut(S.per<35)); add("Cepheids","No effect of chemistry",drop=("ZW",)); add("Cepheids","Own slope in far galaxies",extra={"d":np.where(S.ceph&np.isin(S.src,S.hosts),S.L[:,S.q.index("bW")],0)})
    add("Galaxies","The 12 nearest",galaxies(mu[:12])); add("Galaxies","The 13 in between",galaxies(mu[12:25])); add("Galaxies","The 12 farthest",galaxies(mu[25:]))
    one_out=[(t,)+S55.rate(S.fit(galaxies([u for u in S.hosts if u!=t]))[0]["5logH0"]) for t in S.hosts]; r=[o[1] for o in one_out]; i,j=int(np.argmin(r)),int(np.argmax(r)); J["leave_one_galaxy_out"]=dict(lowest=one_out[i],highest=one_out[j])
    J["smallest_gap"]=min(J["refits"],key=lambda r:r["gap"][0]); J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-057_results.json","w"),indent=1); return {},J
def draw(R,J,name="IHD-CAL-057_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN,BL,RO,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3","#C3A6FF"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.105,.585,.865,.275]); bx=fig.add_axes([.355,.135,.615,.345]); O=sorted(J["supernovae"],key=lambda o:o["mu"]); need,M=J["M_B_needed"],J["M_B"]
    x=np.arange(len(O)); ax.axhline(need,color=OR,lw=3.2,zorder=2); ax.axhspan(M[0]-M[1],M[0]+M[1],color=BL,alpha=.28,lw=0); ax.axhline(M[0],color=BL,lw=2,ls=(0,(4,3)),zorder=2); ax.errorbar(x,[o["M"] for o in O],yerr=[o["error"] for o in O],fmt="o",color=RO,ms=8.5,mec=BG,mew=.7,lw=1.7,zorder=4)
    ax.set_xlim(-.8,len(O)-.2); ax.set_ylim(-18.68,-19.92); ax.set_yticks([-19,-19.25,-19.5],["\u221219.0","\u221219.25","\u221219.5"]); ax.set_xticks([]); ax.set_xlabel("42 supernovae in galaxies with Cepheids, near \u2192 far",labelpad=8); ax.set_ylabel("Peak magnitude\n(brighter \u2192)"); ax.grid(axis="y",color="#26304F",lw=.7); ax.set_axisbelow(True)
    ax.text(len(O)-.6,-19.84,"The IHD curve needs \u2212%.2f"%-need,color=OR,fontweight="bold",fontsize=14,va="center",ha="right"); ax.text(len(O)-.6,-18.755,("Measured \u2212%.2f \u00b1 %.2f"%(-M[0],M[1])),color=BL,fontweight="bold",fontsize=14,va="center",ha="right")
    C={"":FG,"Geometry":GN,"Cepheids":VI,"Galaxies":RO}; y=0; Y=[]; pr=""
    for r in J["refits"]:
        if r["group"]!=pr: y-=.55
        pr=r["group"]; c=C[pr]; bx.errorbar(r["gap"][0],y,xerr=r["gap"][1],fmt="D" if not pr else "o",color=c,ms=11 if not pr else 9,mec=BG,mew=.7,lw=2.4,zorder=4); bx.text(-.022,y,r["name"],color=c,fontsize=13,ha="right",va="center",fontweight="bold" if not pr else "normal",transform=bx.get_yaxis_transform()); bx.text(.372,y,("%.1f \u00b1 %.1f"%tuple(r["H0"])),color=c,fontsize=13,ha="right",va="center"); y-=1
    g=J["refits"][0]["gap"]; bx.axvspan(g[0]-g[1],g[0]+g[1],color=BL,alpha=.16,lw=0); bx.axvline(0,color=OR,lw=3.2,zorder=2); bx.set_ylim(y+.35,1.75); bx.set_xlim(-.02,.375); bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xticks([0,.1,.2,.3],["0","0.1","0.2","0.3"]); bx.set_xlabel("Gap to the IHD curve (magnitudes)"); bx.text(.006,1.12,"No gap",color=OR,fontweight="bold",fontsize=13,va="center"); bx.text(.372,1.12,"Rate today",color=MU,fontsize=13,va="center",ha="right")
    F=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); F(.957,"Can any choice close the gap?",27,fontweight="bold"); F(.906,"The whole ladder, refitted ten other ways. The gap changes in size, but none of them brings it to zero.",14.5,"#D5DBEC")
    F(.033,"SH0ES 2022 ladder with its full errors. Rates in km/s/Mpc; the IHD curve has 67.89. The refits share most of their data.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: arXiv:2112.04510, 2412.07840. IHD-CAL-057.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); J=a[1]; print(json.dumps({k:v for k,v in J.items() if k!="supernovae"}))
