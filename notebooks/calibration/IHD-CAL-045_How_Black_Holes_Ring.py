"""IHD-CAL-045: how a new black hole rings, against Revision 16.

Revision 16, decision D16-10: the waveform of a merger is that of general relativity.  The newborn hole's main tone (l = m = 2, n = 0) then has exactly the frequency and the damping time that its mass and spin give, so both fractional shifts are zero.
The collaboration's pSEOBNR analysis lets the two shifts float for each event.  This script reads those samples and plots them against (0, 0).
Revisions 14.7 and 14.8 worked out how a horizon with memory would move this point.  Revision 16 (D16-12) retired that shift as an observable, so it is not used here.
Data: GWTC-5.0 tests of general relativity, Zenodo 21454847, pSEOB.tar.gz: 31 events used by the collaboration, their combined posteriors, and the GWTC-4.0 combination for comparison.  Set GW_DATA to the folder that holds tgr/pSEOB/.
Run beside IHD-CAL-022_Supernovae.py (for the plot style).  Writes IHD-CAL-045_results.json and IHD-CAL-045_fig1.png.
"""
import importlib.util,sys,os,json,glob,numpy as np
from scipy.stats import gaussian_kde,norm
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
D=os.environ.get("GW_DATA","gw")+"/tgr/pSEOB"; SKIP=("GW191109_010717","GW200208_130117"); TOP="GW250114_082203"; Q=[5,15.865,50,84.135,95]
def compute():
    import h5py
    E={}
    for f in sorted(glob.glob(D+"/metafiles/pSEOB_*_Prod0.h5")):
        n=os.path.basename(f)[6:-9]
        if n in SKIP: continue
        h=h5py.File(f); k=next(k for k in ("pSEOBNRv5PHM-reweighted","pseob-rd","pSEOBNRv5PHM") if k in h); p=h[k]["posterior_samples"][:]; E[n]=(np.asarray(p["domega220"],float),np.asarray(p["dtau220"],float))
    q=lambda a:[float(v) for v in np.percentile(a,Q)]
    def one(a): u=float(np.mean(a>0)); return dict(percentiles=q(a),share_above_zero=u,sigma_from_zero=float(norm.isf(min(u,1-u))))
    C={}
    for l,g in (("GWTC-5.0",""),("GWTC-4.0","_GWTC4")): C[l]={k:np.loadtxt(f"{D}/joint/joint_posterior_results{g}/{p}_220_comb{g}.dat.gz") for k,p in (("frequency","domega"),("damping_time","dtau"))}
    H={l:np.load(f"{D}/hierarchical/pSEOB{g}/pseob_hier_pop{g}.npz") for l,g in (("GWTC-5.0",""),("GWTC-4.0","_GWTC4"))}
    J=dict(prediction=dict(frequency=0,damping_time=0),percentiles=Q,events=len(E),per_event={n:dict(frequency=q(a),damping_time=q(b)) for n,(a,b) in E.items()},clearest={"event":TOP,"frequency":one(E[TOP][0]),"damping_time":one(E[TOP][1])},combined={l:{k:one(v) for k,v in d.items()} for l,d in C.items()},events_allowed_to_differ={l:dict(frequency=one(h["pop_domega_220"]),damping_time=one(h["pop_dtau_220"])) for l,h in H.items()})
    json.dump(J,open("IHD-CAL-045_results.json","w"),indent=1); return dict(E=E,C=C),J
def ring(x,y,X,Y,p=.9,n=4000):
    g=np.random.default_rng(45); i=g.choice(len(x),min(n,len(x)),replace=False); k=gaussian_kde(np.vstack([x[i],y[i]])); Z=k(np.vstack([X.ravel(),Y.ravel()])).reshape(X.shape); v=np.sort(k(np.vstack([x[i],y[i]]))); return Z,v[int((1-p)*len(v))]
def draw(R,J,name="IHD-CAL-045_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.10,.135,.585,.725]); bx=fig.add_axes([.775,.555,.20,.255]); cx=fig.add_axes([.775,.20,.20,.255]); X,Y=np.meshgrid(np.linspace(-.36,.42,150),np.linspace(-.55,1.15,150))
    for n,(a,b) in R["E"].items():
        Z,l=ring(a,b,X,Y,n=9000 if n==TOP else 3000)
        if n==TOP: ax.contourf(X,Y,Z,levels=[l,Z.max()*1.01],colors=[BL],alpha=.55,zorder=4); ax.contour(X,Y,Z,levels=[l],colors=[BL],linewidths=2.6,zorder=5)
        else: ax.contour(X,Y,Z,levels=[l],colors=["#6F7FAF"],linewidths=1,alpha=.6,zorder=1)
    c=J["combined"]["GWTC-5.0"]; f,t=c["frequency"]["percentiles"],c["damping_time"]["percentiles"]; ax.errorbar(f[2],t[2],xerr=[[f[2]-f[1]],[f[3]-f[2]]],yerr=[[t[2]-t[1]],[t[3]-t[2]]],fmt="s",color=RO,ms=9,mec=BG,lw=3,zorder=7); ax.axhline(0,color=OR,lw=1.2,alpha=.55,zorder=2); ax.axvline(0,color=OR,lw=1.2,alpha=.55,zorder=2); ax.plot(0,0,"P",color=OR,ms=17,mec=BG,mew=1.2,zorder=6)
    ax.set_xlim(-.36,.42); ax.set_ylim(-.55,1.15); ax.set_xticks([-.2,0,.2,.4],["\u221220%","0","+20%","+40%"]); ax.set_yticks([-.4,0,.4,.8],["\u221240%","0","+40%","+80%"]); ax.set_xlabel("Frequency of the ring, minus the prediction"); ax.set_ylabel("Damping time of the ring, minus the prediction"); an=lambda s,xy,to,c,**w:ax.annotate(s,xy,xytext=to,color=c,fontsize=13.5,fontweight="bold",va="center",linespacing=1.3,zorder=9,arrowprops=dict(arrowstyle="-",color=c,lw=1.3,shrinkB=7),**w)
    an("Revision 16: rings exactly\nas its mass and spin say",(0,0),(-.335,-.44),OR); an("GW250114, the\nclearest signal",(.03,-.075),(.20,-.44),BL); an("All %d together"%J["events"],(f[2],t[2]),(.20,1.03),RO); ax.text(-.335,1.03,"Each outline is one\nblack hole, 90% range",color="#93A2CF",fontsize=13,va="center",linespacing=1.3)
    for u,k,tt,L in ((bx,"frequency","Frequency",.075),(cx,"damping_time","Damping time",.42)):
        g=np.linspace(-L,L,400)
        for l,cc,a in (("GWTC-4.0",MU,.0),("GWTC-5.0",RO,.35)): d=R["C"][l][k]; p=gaussian_kde(d,bw_method=.35)(g); p/=gaussian_kde(R["C"]["GWTC-5.0"][k],bw_method=.35)(g).max(); u.plot(g,p,color=cc,lw=2.4 if a else 1.6,ls="-" if a else (0,(4,3))); u.fill_between(g,0,p,color=cc,alpha=a,lw=0)
        u.axvline(0,color=OR,lw=2.6); u.set_xlim(-L,L); u.set_ylim(0,1.12); u.set_yticks([]); u.spines["left"].set_visible(False); z=.05 if k=="frequency" else .3; u.set_xticks([-z,0,z],["\u2212%d%%"%round(100*z),"0","+%d%%"%round(100*z)]); u.set_title(tt,color=FG,fontsize=14.5,loc="left",pad=26,fontweight="bold"); p=J["combined"]["GWTC-5.0"][k]["percentiles"]; u.text(0,1.045,"%+.1f%% \u00b1 %.1f%%"%(100*p[2],50*(p[3]-p[1])),transform=u.transAxes,color=RO,fontsize=13)
    cx.text(0,-.34,"All events together. Dashed:\nthe same, one catalogue earlier",transform=cx.transAxes,color=MU,fontsize=11.5,va="top",linespacing=1.35)
    T=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); T(.957,"Newborn black holes ring in tune",27,fontweight="bold"); T(.906,"A bell's pitch and fade give away its shape. %d black holes, heard just after they formed."%J["events"],14.5,"#D5DBEC"); T(.033,"The pitch agrees to about 1%%. The fade runs %.0f%% long at %.1f\u03c3, down from %.0f%% at %.1f\u03c3 one catalogue earlier, and GW250114 alone shows no excess.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: LIGO, Virgo and KAGRA, GWTC-5.0. IHD-CAL-045."%(100*t[2],c["damping_time"]["sigma_from_zero"],100*J["combined"]["GWTC-4.0"]["damping_time"]["percentiles"][2],J["combined"]["GWTC-4.0"]["damping_time"]["sigma_from_zero"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps({k:v for k,v in a[1].items() if k!="per_event"},indent=1))
