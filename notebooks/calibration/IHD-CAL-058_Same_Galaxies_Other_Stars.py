"""IHD-CAL-058: the same galaxies measured with other stars.  Is the gap a problem of Cepheids?

Four kinds of star (Cepheids, red giants at their brightest, carbon-rich JAGB giants, Miras) and two telescopes give distances to the same supernova galaxies, all set on NGC 4258 at mu = 29.40.  If Cepheids from Hubble alone carried the gap, the others would place these galaxies farther by the whole gap of IHD-CAL-055 (0.159 mag).
Data: host_data_wJWST.dat of the Pantheon+SH0ES release (github.com/PantheonPlusSH0ES/DataRelease, folder SH0ES_Data), which lists the published values of Riess et al. (arXiv:2112.04510, 2408.11770), Li et al., Freedman et al. (arXiv:2408.06153) and Huang et al.
Each comparison is a weighted mean over galaxies of (other star - Hubble Cepheid).  The error of each method's own zero point in NGC 4258 is shared by all its galaxies and is added once.  Where one team lists a galaxy twice, the two are averaged.
Set HOSTS to the folder with that file.  Run beside IHD-CAL-055 and its results.  Writes IHD-CAL-058_results.json and IHD-CAL-058_fig1.png.
"""
import importlib.util,sys,os,json,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
SETS=[("Cepheids, Webb",[("ceph_jwst","SH0ES")],"#8FC2FF","s"),("Red giants, Webb (CCHP)",[("trgb_jwst","CCHP")],"#FF8FA3","o"),("Red giants, Webb (SH0ES)",[("trgb_jwst","SH0ES")],"#FF8FA3","D"),("Red giants, Hubble",[("trgb_hst","CCHP")],"#FF8FA3","v"),("JAGB stars, Webb (CCHP)",[("jagb_jwst","CCHP")],"#C3A6FF","o"),("JAGB stars, Webb (SH0ES)",[("jagb_jwst","SH0ES")],"#C3A6FF","D"),("Miras, Hubble",[("miras","H24")],"#7FE0B0","^")]
def compute():
    T={}
    for l in open(os.environ["HOSTS"]+"/host_data_wJWST.dat"):
        t=l.split()
        if len(t)>=6 and not l.lstrip().startswith("#") and t[0]!="Host" and t[4]=="N4258": T.setdefault((t[3],t[5]),{}).setdefault(t[0],[]).append((float(t[1]),float(t[2])))
    A={k:{h:tuple(np.mean(v,0)) for h,v in d.items()} for k,d in T.items()}; H=A[("ceph_hst","R22")]; gap=json.load(open("IHD-CAL-055_results.json"))["gap"]; J=dict(expected_if_cepheids=gap,hubble_cepheid_zero_point_error=H["N4258"][1],sets=[]); z0=H["N4258"][1]
    for name,keys,_,_ in SETS:
        d=A[keys[0]]; z=d["N4258"][1]; g=sorted((h for h in d if h in H and h!="N4258"),key=lambda h:H[h][0]); v=np.array([d[h][0]-H[h][0] for h in g]); e=np.array([(d[h][1]**2+H[h][1]**2)**.5 for h in g]); w=e**-2; m=(v*w).sum()/w.sum(); er=(1/w.sum()+z**2+z0**2)**.5
        J["sets"].append(dict(name=name,mean=m,error=er,error_scatter_only=w.sum()**-.5,chi2=float((w*(v-m)**2).sum()),from_zero=m/er,from_gap=(m-gap[0])/er,galaxies=[dict(galaxy=h,mu=H[h][0],mu_error=H[h][1],other=d[h][0],other_error=d[h][1],difference=a,error=b) for h,a,b in zip(g,v,e)]))
    # all stars other than Cepheids together: one value per galaxy, then the mean
    P={}
    for q in J["sets"][1:]:
        for g in q["galaxies"]: P.setdefault(g["galaxy"],[]).append((g["other"],g["other_error"],g["mu"],g["mu_error"]))
    G=[]
    for h,L in P.items(): L=np.array(L); w=L[:,1]**-2; o=(L[:,0]*w).sum()/w.sum(); e=max(w.sum()**-.5,L[:,1].min()/1.5); G.append((o-L[0,2],(e**2+L[0,3]**2)**.5))
    G=np.array(G); w=G[:,1]**-2; m=(G[:,0]*w).sum()/w.sum(); z=.035; er=(1/w.sum()+z**2+z0**2)**.5; J["other_stars_together"]=dict(galaxies=len(G),mean=m,error=er,from_gap=(m-gap[0])/(er**2+gap[1]**2)**.5,zero_point_error_used=z,supernova_galaxies=sorted(P))
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-058_results.json","w"),indent=1); return {},J
def draw(R,J,name="IHD-CAL-058_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN,BL,RO,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3","#C3A6FF"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.105,.50,.865,.36]); bx=fig.add_axes([.355,.135,.615,.265]); g=J["expected_if_cepheids"]
    seen={}; [seen.setdefault(c["galaxy"],c["mu"]) for q in J["sets"] for c in q["galaxies"]]; order=sorted(seen,key=seen.get); pos={h:i for i,h in enumerate(order)}; n=lambda h:h if h[0]=="M" else "NGC\n"+h[1:]
    ax.axhline(0,color=FG,lw=2.2,zorder=2); ax.axhspan(g[0]-g[1],g[0]+g[1],color=OR,alpha=.3,lw=0); ax.axhline(g[0],color=OR,lw=2.6,zorder=2)
    for i in range(0,len(order),2): ax.axvspan(i-.5,i+.5,color="#1A2340",lw=0,zorder=0)
    for h in order:
        L=[(q,c,s) for (q,s) in zip(J["sets"],SETS) for c in q["galaxies"] if c["galaxy"]==h]; o=np.linspace(-.32,.32,len(L)) if len(L)>1 else [0]
        for (q,c,s),d in zip(L,o): ax.errorbar(pos[h]+d,c["difference"],yerr=c["error"],fmt=s[3],color=s[2],ms=7.5,mec=BG,mew=.6,lw=1.5,zorder=4)
    ax.set_xlim(-.5,len(order)-.5); ax.set_xticks(range(len(order)),[n(h) for h in order]); ax.tick_params(axis="x",length=0,labelsize=10.5,labelcolor=MU); ax.set_ylim(-.47,.52); ax.set_yticks([-.4,-.2,0,.2,.4],["\u22120.4","\u22120.2","0","0.2","0.4"]); ax.set_ylabel("Farther than Cepheids\nsay (magnitudes)"); ax.grid(axis="y",color="#26304F",lw=.7); ax.set_axisbelow(True)
    ax.text(len(order)-.62,.455,"Expected if Hubble Cepheids alone cause the gap",color=OR,fontweight="bold",fontsize=14,ha="right",va="center"); ax.text(-.38,.455,"Galaxies with supernovae, near \u2192 far",color=MU,fontsize=13,va="center")
    bx.axvline(0,color=FG,lw=2.2,zorder=2); bx.axvspan(g[0]-g[1],g[0]+g[1],color=OR,alpha=.3,lw=0); bx.axvline(g[0],color=OR,lw=2.6)
    for i,(q,s) in enumerate(zip(J["sets"],SETS)): bx.errorbar(q["mean"],-i,xerr=q["error"],fmt=s[3],color=s[2],ms=10,mec=BG,mew=.7,lw=2.4,zorder=4); bx.text(-.022,-i,"%s, %d"%(s[0],len(q["galaxies"])),color=s[2],fontsize=13,ha="right",va="center",transform=bx.get_yaxis_transform()); bx.text(.335,-i,("%+.3f \u00b1 %.3f"%(q["mean"],q["error"])).replace("-","\u2212"),color=s[2],fontsize=13,ha="right",va="center")
    bx.set_ylim(-len(SETS)+.4,.95); bx.set_xlim(-.2,.34); bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xticks([-.1,0,.1,.2],["\u22120.1","0","0.1","0.2"]); bx.set_xlabel("Average difference from Hubble Cepheids (magnitudes)"); bx.text(-.006,.72,"Same distance",color=FG,fontsize=13,ha="right",va="center",fontweight="bold")
    F=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); F(.957,"Do other stars tell the same distance?",27,fontweight="bold"); F(.906,"Red giants, JAGB stars and Miras in the same galaxies agree with the Cepheids. None shows the gap.",14.5,"#D5DBEC")
    F(.033,"All distances rest on NGC 4258. Numbers after each name count galaxies. Averages include the error of each zero point.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: SH0ES and CCHP, arXiv:2112.04510, 2408.11770, 2408.06153. IHD-CAL-058.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); J=a[1]; print(json.dumps({k:([{a:b for a,b in q.items() if a!="galaxies"} for q in v] if k=="sets" else v) for k,v in J.items()},indent=0))
