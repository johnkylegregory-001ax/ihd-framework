"""IHD-CAL-034: does an accessibility depth D in the nearby light close the H0 gap?

IHD-CAL-033 left one candidate open: D = 0.159 +- 0.022 (0.172 mag) in nearby light alone.  If all nearby light is dimmed, two things follow:
(1) supernovae at z < 0.0233 look fainter than distant ones by 0.172 mag when distances come from redshift;
(2) Cepheid distances against redshift, without supernova brightness, give the IHD value of H0.
Data: Pantheon+SH0ES (arXiv:2202.04077), with its 77 calibrator light curves and Cepheid distances.  Curve: IHD-CAL-021 best fit to Planck 2018, c = pi^2/4.  Only shape matters for (1), since the distant supernovae set the zero point.
Velocity noise of 250 km/s is shared by light curves of the same supernova.  Where the published covariance already holds it, it is taken out first.
Set PANTHEON to the folder with Pantheon+SH0ES.dat and Pantheon+SH0ES_STAT+SYS.cov.  Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-034_results.json and IHD-CAL-034_fig1.png.
"""
import importlib.util,sys,os,json,collections,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
CK=S22.CK; K5=5/np.log(10); NEAR=(73.50,.81); CEPH=(71.1,1.4)   # Cepheids and host redshifts only, arXiv:2509.09665 (January 2026 version)
ZL,ZH=.005,.0233
def volume(z,sv,H):
    """Mean of 5 log10(r/r_z) for galaxies spread evenly in space, given the velocity noise sv."""
    q=CK*z/H; r=np.linspace(q*.02,q*2.5,4000); w=r**2*np.exp(-.5*((CK*z-H*r)/sv)**2); return (w*5*np.log10(r/q)).sum()/w.sum()
def compute():
    b=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]; h=100*b["x"][2]; D=S22.distance("ihd",b["x"]); P=os.environ["PANTHEON"]; L=[l.split() for l in open(P+"/Pantheon+SH0ES.dat")]; H,R=L[0],L[1:]; c=lambda k:np.array([float(r[H.index(k)]) for r in R]); cid=np.array([r[0] for r in R]); z,m,cep,cal,hf,vp,raw=c("zHD"),c("m_b_corr"),c("CEPH_DIST"),c("IS_CALIBRATOR")==1,c("USED_IN_SH0ES_HF")==1,c("m_b_corr_err_VPEC"),c("m_b_corr_err_RAW")
    n=len(m); C=np.loadtxt(P+"/Pantheon+SH0ES_STAT+SYS.cov")[1:].reshape(n,n); mu=5*np.log10((1+c("zHEL"))*np.interp(z,S22.Z,D))+25; r=m-mu; i=np.arange(n); C0=C.copy(); held=(~cal)&(C[i,i]-raw**2>.8*vp**2); C0[i,i]-=np.where(held,vp**2,0)
    def fit(masks,y,k,V): X=np.array([q[k] for q in masks]).T.astype(float); I=np.linalg.inv(V); A=np.linalg.inv(X.T@I@X); return A@(X.T@(I@y[k])),A
    def withv(k,sv): s=K5*sv/(CK*z[k]); return C0[np.ix_(k,k)]+(cid[k][:,None]==cid[k][None])*np.outer(s,s)
    # the gap itself: calibrators at their Cepheid distances, distant ones at IHD distances (published covariance)
    y=np.where(cal,m-cep,r); g=[cal,hf&~cal]; k=np.where(g[0]|g[1])[0]; p,A=fit(g,y,k,C[np.ix_(k,k)]); J=dict(H0_ihd=h,predicted_mag=5*np.log10(NEAR[0]/h),predicted_error=K5*NEAR[1]/NEAR[0],gap_from_pantheon=dict(step=p[0]-p[1],error=(A[0,0]+A[1,1]-2*A[0,1])**.5,H0=h*10**((p[0]-p[1])/5),calibrator_supernovae=len(set(cid[cal]))),step=[])
    far=(z>=ZH)&(z<.15)
    def step(lo,hi,sv=250,vol=False):
        a=(z>=lo)&(z<hi); k=np.where(a|far)[0]; y=r-(np.array([volume(v,sv,h) if v<.0233 else 0 for v in z]) if vol else 0); p,A=fit([a,far],y,k,withv(k,sv)); return dict(z=[lo,hi],velocity=sv,volume_correction=vol,supernovae=len(set(cid[a])),step=float(p[0]-p[1]),error=float((A[0,0]+A[1,1]-2*A[0,1])**.5))
    J["step"]=[step(ZL,ZH),step(ZL,ZH,vol=True),step(ZL,ZH,150),step(ZL,ZH,400),step(ZL,.01),step(.01,ZH),step(ZL,.01,vol=True)]; q=J["step"][0]; J["sigma_against_prediction"]=(J["predicted_mag"]-q["step"])/(q["error"]**2+J["predicted_error"]**2)**.5; J["sigma_against_prediction_first_bin"]=(J["predicted_mag"]-J["step"][4]["step"])/(J["step"][4]["error"]**2+J["predicted_error"]**2)**.5
    # Cepheid distances against redshift: published result, and a simple average as a check
    J["cepheids_against_redshift"]=dict(published_H0=CEPH,offset=5*np.log10(CEPH[0]/h),error=K5*CEPH[1]/CEPH[0]); u=collections.OrderedDict(); [u.setdefault(round(cep[j],3),j) for j in np.where(cal)[0]]; j=np.array(list(u.values())); J["cepheids_simple_check"]=[]
    for vol in (False,True): d=mu[j]+(np.array([volume(v,250,h) for v in z[j]]) if vol else 0)-cep[j]; w=((K5*250/(CK*z[j]))**2+.06**2)**-1; o=(w*d).sum()/w.sum(); e=w.sum()**-.5; J["cepheids_simple_check"].append(dict(hosts=len(j),volume_correction=vol,offset=float(o),error=float(e),H0=float(h*10**(o/5)),H0_error=float(h*e/K5)))
    ed=np.array([.005,.01,.015,ZH,.03,.04,.06,.1,.15]); M=[(z>=a)&(z<b) for a,b in zip(ed[:-1],ed[1:])]; k=np.where((z>=.005)&(z<.15))[0]; p,A=fit(M,r,k,withv(k,250)); w=np.array([(far&q).sum() for q in M],float); p0=(np.linalg.inv(A[3:,3:]).sum(0)@p[3:])/np.linalg.inv(A[3:,3:]).sum(); J["bins"]=[dict(z=float(z[q].mean()),offset=float(v-p0),error=float(e),supernovae=len(set(cid[q]))) for q,v,e in zip(M,p,np.sqrt(np.diag(A)))]
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-034_results.json","w"),indent=1); return dict(),J
def draw(R,J,name="IHD-CAL-034_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN,BL,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.092,.475,.878,.375]); bx=fig.add_axes([.36,.135,.61,.21]); g,e=J["predicted_mag"],J["predicted_error"]
    ax.axhline(0,color=OR,lw=3.2,zorder=2); ax.fill_between([.0043,ZH],g-e,g+e,color=GN,alpha=.35,lw=0); ax.plot([.0043,ZH,ZH],[g,g,0],color=GN,lw=2.4,ls=(0,(4,3)),zorder=2); near=[b for b in J["bins"] if b["z"]<ZH]; far=[b for b in J["bins"] if b["z"]>=ZH]
    for B,c,m,l in ((near,RO,"o","Nearby supernovae"),(far,BL,"s","Distant supernovae")): ax.errorbar([b["z"] for b in B],[b["offset"] for b in B],yerr=[b["error"] for b in B],fmt=m,color=c,ms=10.5,lw=2.4,mec=BG,mew=.8,zorder=5,label=l)
    ax.set_xscale("log"); ax.set_xlim(.0043,.16); ax.set_xticks([.005,.01,.02,.05,.1],["0.005","0.01","0.02","0.05","0.1"]); ax.minorticks_off(); ax.set_ylim(-.15,.27); ax.set_yticks([-.1,0,.1,.2],["\u22120.1","0","0.1","0.2"]); ax.set_ylabel("Fainter than the IHD curve\n(magnitudes)"); ax.set_xlabel("Redshift z   (nearby \u2192 far)"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True)
    ax.text(.0046,g+e+.018,"Expected if all nearby light is dimmed by D",color=GN,fontweight="bold",va="center"); ax.text(.0062,-.115,"Nearby supernovae",color=RO,fontweight="bold",va="center"); ax.text(.052,-.085,"Distant supernovae",color=BL,fontweight="bold",va="center"); ax.text(.155,.022,"IHD curve",color=OR,fontweight="bold",va="center",ha="right")
    q,a,c=J["step"][0],J["gap_from_pantheon"],J["cepheids_against_redshift"]; bx.axvline(0,color=OR,lw=3,zorder=1); bx.axvspan(g-e,g+e,color=GN,alpha=.35,lw=0)
    for y,(v,s,col,m) in enumerate(((a["step"],a["error"],FG,"D"),(q["step"],q["error"],RO,"o"),(c["offset"],c["error"],"#C3A6FF","s"))): bx.errorbar(v,-y,xerr=s,fmt=m,color=col,ms=10.5,lw=2.8,zorder=4); bx.text(.318,-y,("%.3f \u00b1 %.3f"%(v,s)).replace("-","\u2212"),color=col,ha="right",va="center")
    bx.set_yticks([0,-1,-2],["Supernovae against\nCepheid distances (the gap)","Supernovae\nagainst redshift","Cepheid distances\nagainst redshift"]); bx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=12.5); bx.spines["left"].set_visible(False); bx.set_xlim(-.08,.32); bx.set_ylim(-2.55,.55); bx.set_xticks([0,.1,.2],["0","0.1","0.2"]); bx.set_xlabel("Offset between nearby and distant (magnitudes)"); bx.text(0,.6,"No offset",color=OR,ha="center",va="bottom",fontweight="bold",fontsize=12.5); bx.text(g,.6,"D closes the gap",color=GN,ha="center",va="bottom",fontweight="bold",fontsize=12.5)
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"Is nearby light dimmer?",27,fontweight="bold"); T(.906,"If a loss of light explains the nearby expansion rate, nearby supernovae should look too faint. They do not.",14.5,"#D5DBEC")
    T(.033,"Pantheon+ supernovae, averaged in redshift. Errors include 250 km/s of galaxy motion.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-034.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
