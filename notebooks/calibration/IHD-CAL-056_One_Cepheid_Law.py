"""IHD-CAL-056: do 3,130 Cepheids in 41 galaxies follow one law?

A Cepheid's brightness follows from its period: W_H = M_H + mu(galaxy) + b (log10 P - 1) + Z [O/H].  The nearby expansion rate assumes one slope b everywhere.
(1) One slope against a slope of its own for each of 42 samples, each with the full covariance.  (2) Galaxies with supernovae against the nearby anchors.  (3) What a separate slope does to the expansion rate.
Data: SH0ES 2022 release (arXiv:2112.04510) in the cleaned text copy of arXiv:2412.07840.  Set LADDER as in IHD-CAL-055 and run beside it.  Writes IHD-CAL-056_results.json and IHD-CAL-056_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from math import erfc
s=importlib.util.spec_from_file_location("cal055","IHD-CAL-055_The_Whole_Ladder.py"); S55=importlib.util.module_from_spec(s); sys.modules["cal055"]=S55; s.loader.exec_module(S55); S22=S55.S22
from scipy.stats import chi2 as X2
NAME={"LMC_GRND":"Large Magellanic Cloud, ground","LMC_HST":"Large Magellanic Cloud, Hubble","SMC":"Small Magellanic Cloud","M31":"Andromeda","N4258":"NGC 4258"}
def compute():
    S=S55.Ladder(); h=S55.curve()[0]; b,x2,df=S.fit(); q=S.q; ib,iz=q.index("bW"),q.index("ZW"); smp=list(dict.fromkeys(S.src[S.ceph])); J=dict(H0_ihd=h,cepheids=int(S.ceph.sum()),slope=b["bW"],metallicity=b["ZW"],zero_point=b["MHW1"],H0=S55.rate(b["5logH0"]),samples=[])
    for t in smp:
        k=np.where((S.src==t)&S.ceph)[0]; x=S.L[k,ib]; I=np.linalg.inv(S.C[np.ix_(k,k)]); X=np.c_[np.ones(len(k)),x]; A=np.linalg.inv(X.T@I@X); v=S.y[k]-S.L[k,iz]*b["ZW"][0]; p=A@(X.T@(I@v)); J["samples"].append(dict(sample=t,cepheids=len(k),slope=p[1],error=A[1,1]**.5,mu=b.get("mu_"+t.replace("_GRND","").replace("_HST",""),(b["mu_LMC"][0]+.5,0))[0]))
    # one slope against one for each sample
    ex={"d_"+t:np.where((S.src==t)&S.ceph,S.L[:,ib],0) for t in smp[1:]}; f,x3,d3=S.fit(extra=ex); J["free_slopes"]=dict(chi2_drop=x2-x3,extra=df-d3,p=float(X2.sf(x2-x3,df-d3)),H0=S55.rate(f["5logH0"]),gap=S55.gap(f["5logH0"],h))
    m=S.ceph&np.isin(S.src,S.hosts); f,x3,d3=S.fit(extra={"d":np.where(m,S.L[:,ib],0)}); J["far_slope"]=dict(anchors=f["bW"],difference=f["d"],chi2_drop=x2-x3,p=float(X2.sf(x2-x3,1)),H0=S55.rate(f["5logH0"]),gap=S55.gap(f["5logH0"],h)); J["far_slope"]["hosts"]=f["bW"][0]+f["d"][0]
    f,_,_=S.fit(drop=("ZW",)); J["no_metallicity"]=S55.rate(f["5logH0"]); J["gap"]=S55.gap(b["5logH0"],h)
    M=S.y.copy()
    for j,n in enumerate(q):
        if n not in ("bW","MHW1") and n in b: M=M-S.L[:,j]*b[n][0]
    R=dict(x=S.logP[S.ceph],M=M[S.ceph],src=S.src[S.ceph],hosts=S.hosts); r=R["M"]-b["MHW1"][0]-b["bW"][0]*(R["x"]-1); J["scatter"]={k:float(r[g].std()) for k,g in (("supernova_galaxies",np.isin(R["src"],S.hosts)),("NGC 4258",R["src"]=="N4258"),("Andromeda",R["src"]=="M31"),("Magellanic Clouds",np.isin(R["src"],["LMC_GRND","LMC_HST","SMC"])))}
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-056_results.json","w"),indent=1); return R,J
def draw(R,J,name="IHD-CAL-056_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN,BL,RO,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3","#C3A6FF"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.092,.45,.878,.41]); bx=fig.add_axes([.092,.135,.878,.215]); a,b=J["zero_point"][0],J["slope"][0]
    G=[("In 37 galaxies with supernovae",np.isin(R["src"],R["hosts"]),BL,9,.45),("NGC 4258",R["src"]=="N4258",VI,11,.6),("Andromeda",R["src"]=="M31",RO,22,.95),("Magellanic Clouds",np.isin(R["src"],["LMC_GRND","LMC_HST","SMC"]),GN,15,.9)]
    for l,g,c,sz,al in G: ax.scatter(R["x"][g],R["M"][g],s=sz,color=c,alpha=al,lw=0,zorder=3)
    x=np.array([.63,2.03]); ax.plot(x,a+b*(x-1),color=OR,lw=3.2,zorder=5); ax.set_xlim(.63,2.03); ax.set_ylim(-3.3,-10.3); ax.set_xticks(np.log10([5,10,20,50,100]),["5","10","20","50","100"]); ax.set_yticks([-4,-6,-8,-10],["\u22124","\u22126","\u22128","\u221210"]); ax.set_xlabel("Period of the pulse (days)"); ax.set_ylabel("Absolute magnitude\n(brighter \u2192)"); ax.grid(color="#26304F",lw=.7); ax.set_axisbelow(True)
    for i,(l,g,c,_,_) in enumerate(G): ax.scatter([.655],[-9.85+.48*i],s=95,color=c,lw=0,zorder=6); ax.text(.675,-9.85+.48*i,"%s, %s"%(l,format(int(g.sum()),",")),color=c,fontsize=14,fontweight="bold",va="center")
    ax.text(2.0,-4.0,"One line for all, slope \u2212%.2f \u00b1 %.2f"%(-b,J["slope"][1]),color=OR,fontsize=14.5,fontweight="bold",ha="right",va="center")
    A=[s for s in J["samples"] if s["sample"] in NAME]; H=[s for s in J["samples"] if s["sample"] not in NAME and s["error"]<.6]; A=sorted(A,key=lambda s:["LMC_GRND","LMC_HST","SMC","M31","N4258"].index(s["sample"])); H=sorted(H,key=lambda s:s["mu"]); C={"LMC_GRND":GN,"LMC_HST":GN,"SMC":GN,"M31":RO,"N4258":VI}; J["shown_hosts"]=len(H)
    bx.axhspan(b-J["slope"][1],b+J["slope"][1],color=OR,alpha=.3,lw=0); bx.axhline(b,color=OR,lw=2.6)
    for i,s in enumerate(A): bx.errorbar(i,s["slope"],yerr=s["error"],fmt="D",color=C[s["sample"]],ms=9,mec=BG,mew=.7,lw=2.2,zorder=4)
    for i,s in enumerate(H): bx.errorbar(i+6,s["slope"],yerr=s["error"],fmt="o",color=BL,ms=7.5,mec=BG,mew=.6,lw=1.7,zorder=4)
    f=J["far_slope"]; bx.plot([5.5,6+len(H)-.5],[f["hosts"]]*2,color=BL,lw=2,ls=(0,(4,3)),zorder=3); bx.axvline(5,color="#3A4668",lw=1); bx.set_xlim(-.7,len(H)+5.7); bx.set_ylim(-4.15,-1.95); bx.set_yticks([-4,-3,-2],["\u22124","\u22123","\u22122"]); bx.set_xticks([2,6+(len(H)-1)/2],["Nearby","Galaxies with supernovae, near \u2192 far"]); bx.tick_params(axis="x",length=0,labelcolor=FG,labelsize=13); bx.set_ylabel("Slope in\neach galaxy"); bx.grid(axis="y",color="#26304F",lw=.7); bx.set_axisbelow(True)
    F=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); F(.957,"3,130 Cepheids, one law?",27,fontweight="bold"); F(.906,"The pulse of a Cepheid tells how bright it is. One line fits all 41 galaxies, with a hint of a shallower slope far away.",14.5,"#D5DBEC")
    F(.033,"SH0ES 2022, light in the near infrared corrected for dust. Slopes with errors above 0.6 are not drawn. Dashed: far galaxies together.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: arXiv:2112.04510, 2412.07840. IHD-CAL-056.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); J=a[1]; print(json.dumps({k:v for k,v in J.items() if k!="samples"},indent=1))
