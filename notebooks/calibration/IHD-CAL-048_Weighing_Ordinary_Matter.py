"""IHD-CAL-048: weighing the ordinary matter between galaxies with fast radio bursts.

Free electrons delay the low notes of a radio burst.  The delay, the dispersion measure, counts every free electron on the way.  On the IHD curve set by Planck (IHD-CAL-021) the amount of ordinary matter is fixed, Omega_b h^2 = 0.02249, so the average delay at each redshift is fixed too:
  <DM>(z) = f_d c n_e0 int_0^z (1 + z') dz' / H(z'),  n_e0 = (rho_b / m_p)(1 - Y/2),  Y = 0.2453.
f_d is the share of ordinary matter that is spread out as gas.  Stars and cold gas should hold a few to ten percent, so f_d near 0.9 to 1 is expected and above 1 is impossible.
Fit (Macquart et al. 2020, Nature 581, 391): the cosmic part scatters about the mean with p(D) ~ D^-3 exp[-(D^-3 - C0)^2 / (18 sigma^2)], sigma = F z^(-1/2), the host adds a log-normal part divided by 1 + z.  The Milky Way disc is NE2001 as listed, with a 20% error, and its halo is left open between 30 and 70 pc/cm3 (flat) with a scatter of 10 from one direction to another.  Free: f_d, F, host median, host scatter, halo.  Flat priors; the host median is flat in its logarithm.
Data: github.com/FRBs/FRB, commit 95501a2 (2 December 2026): bursts with a host galaxy and a measured redshift above 0.03.  FRB 20220319D is left out because its delay is smaller than the Milky Way's own.
Set FRB_DATA to frb/data in that repository.  Run beside the IHD-CAL-021, 022 and 044 scripts and results.  Writes IHD-CAL-048_results.json and IHD-CAL-048_fig1.png.
"""
import importlib.util,sys,os,json,glob,numpy as np
from scipy.integrate import cumulative_trapezoid; from scipy.optimize import brentq,minimize
def load(k,f): s=importlib.util.spec_from_file_location(k,f); m=importlib.util.module_from_spec(s); sys.modules[k]=m; s.loader.exec_module(m); return m
S44=load("cal044","IHD-CAL-044_Do_Waves_Fade_Like_Light.py"); S22=S44.S22; D=os.environ.get("FRB_DATA","FRB/frb/data"); Q=[2.5,15.865,50,84.135,97.5]
bg=S44.curve(); Z=np.linspace(0,1.3,1301); H=np.array([bg.hubble_parameter(v) for v in Z]); MPC=3.0856775814913673e22
NE=bg.Params.ombh2*3*(1e5/MPC)**2/(8*np.pi*6.67430e-11)/1.67262192e-27*(1-.2453/2); MEAN=NE*299792458/(1e3/MPC)*np.r_[0,cumulative_trapezoid((1+Z)/H,Z)]/(MPC/1e6*1e6)
DG=np.geomspace(.03,60,1600); SG=np.linspace(.03,5,220); XH=np.geomspace(1,3000,160); GH,GW=np.polynomial.hermite_e.hermegauss(5); GW=GW/GW.sum()
def shape(s):    # C0 is set so that the average of D is 1
    def m(c): x=-(DG**-3-c)**2/(18*s*s)-3*np.log(DG); p=np.exp(x-x.max()); n=np.trapezoid(p,DG); return np.trapezoid(p*DG,DG)/n-1,p/n
    a,b=-10.,2.
    while m(a)[0]<0 and a>-1e7: a*=3
    while m(b)[0]>0 and b<1e7: b*=2
    return m(brentq(lambda c:m(c)[0],a,b))[1]
TAB=np.array([shape(s) for s in SG])
def bursts():
    R=[]
    for f in glob.glob(D+"/Galaxies/*/FRB*_host.json"):
        n=os.path.basename(f)[3:-10]; g=f"{D}/FRBs/FRB{n}.json"
        if not os.path.exists(g): continue
        r=json.load(open(f)).get("redshift",{}); z=r.get("z_FRB",r.get("z")); F=json.load(open(g))
        if z is not None and np.isfinite(z) and z>.03 and n!="20220319D": R.append((n,float(z),float(F["DM"]["value"]),float(F["DMISM"]["value"])))
    return sorted(R,key=lambda r:r[1])
def mix(s): k=np.interp(s,SG,np.arange(len(SG))); a=int(k); b=min(a+1,len(SG)-1); return TAB[a]*(1-k+a)+TAB[b]*(k-a)
host=lambda l,s:np.exp(-(np.log(XH)-l)**2/(2*s*s))/(XH*s*np.sqrt(2*np.pi))
def lnL(p,z,dm,mw,fixed=None):
    f,F,l,s=p[:4]; h=p[4] if fixed is None else fixed
    if not (.1<f<2 and .03<F<1 and 1<l<7 and .15<s<2.5 and (fixed is not None or 30<h<70)): return -np.inf
    m=f*np.interp(z,Z,MEAN); ph=host(l,s); t=[]; dx=np.gradient(XH)*ph
    for i in range(len(z)):
        q=(dm[i]-mw[i]-h+GH[:,None]*np.hypot(10,.2*mw[i])-XH/(1+z[i]))/m[i]; t.append((GW[:,None]*np.interp(q,DG,mix(np.clip(F/np.sqrt(z[i]),SG[0],SG[-1])),left=0,right=0)*dx).sum()/m[i])
    return float(np.log(np.maximum(t,1e-30)).sum())
def chain(z,dm,mw,n=30000,seed=48,fixed=None):
    x=minimize(lambda p:-lnL(p,z,dm,mw,fixed),[.9,.4,4.6,1.,50.][:5 if fixed is None else 4],method="Nelder-Mead",options=dict(maxiter=1500)).x; g=np.random.default_rng(seed); l=lnL(x,z,dm,mw,fixed); k=len(x); S=np.diag([.05,.07,.15,.1,6.][:k]); C=[]
    for i in range(n):
        y=x+S@g.normal(size=k); m=lnL(y,z,dm,mw,fixed)
        if np.log(g.random())<m-l: x,l=y,m
        C.append(x)
        if i in (2000,5000): S=np.linalg.cholesky(np.cov(np.array(C)[i//3:].T)*2.38**2/k*.6+1e-9*np.eye(k))
    return np.array(C)[6000:]
def compute():
    R=bursts(); z,dm,mw=[np.array([r[k] for r in R]) for k in (1,2,3)]; C=chain(z,dm,mw); C2=chain(z,dm,mw,seed=49); q=lambda a:[float(v) for v in np.percentile(a,Q)]; f,F,l,s,hal=np.median(C,axis=0); zz=np.linspace(.03,1.1,60); G=np.random.default_rng(1); assert abs(np.trapezoid(TAB*DG,DG,axis=1)-1).max()<1e-3; B=[]
    for v in zz: p=mix(np.clip(F/np.sqrt(v),SG[0],SG[-1])); c=np.cumsum(p*np.gradient(DG)); d=np.interp(G.random(200000),c/c[-1],DG); B.append(np.percentile(f*np.interp(v,Z,MEAN)*d+np.exp(l+s*G.normal(size=200000))/(1+v),[5,16,50,84,95]))
    J=dict(bursts=len(R),omega_b_h2=float(bg.Params.ombh2),percentiles=Q,mean_delay_all_matter={"z=%g"%v:float(np.interp(v,Z,MEAN)) for v in (.1,.5,1)},halo=float(hal),halo_range=q(C[:,4]),second_chain=q(C2[:,0]),spread_out_share=q(C[:,0]),above_one=float(np.mean(C[:,0]>1)),scatter_F=q(C[:,1]),host_median=q(np.exp(C[:,2])),host_scatter=q(C[:,3]),halo_fixed={str(v):q(chain(z,dm,mw,14000,fixed=v)[:,0]) for v in (30,50,70)},nearer_half=q(chain(z[z<.25],dm[z<.25],mw[z<.25],14000)[:,0]),farther_half=q(chain(z[z>=.25],dm[z>=.25],mw[z>=.25],14000)[:,0]),share_samples=[round(float(v),3) for v in C[::8,0]],band=dict(z=zz.tolist(),percentiles=[5,16,50,84,95],delay=np.array(B).T.tolist()),data=[dict(burst=r[0],z=r[1],dm=r[2],milky_way=r[3]) for r in R])
    json.dump(J,open("IHD-CAL-048_results.json","w"),indent=1); return dict(C=C),J
def draw(R,J,name="IHD-CAL-048_fig1.png"):
    from scipy.stats import gaussian_kde
    plt=S22.style(); OR,MU,BG,FG,BL,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.085,.135,.60,.725]); bx=fig.add_axes([.755,.235,.215,.46]); z=np.array([d["z"] for d in J["data"]]); y=np.array([d["dm"]-d["milky_way"]-J["halo"] for d in J["data"]]); zz=np.array(J["band"]["z"]); B=np.array(J["band"]["delay"])
    ax.fill_between(zz,B[0],B[4],color=BL,alpha=.13,lw=0); ax.fill_between(zz,B[1],B[3],color=BL,alpha=.22,lw=0); k=Z<1.1; h=J["host_median"][2]; ax.plot(Z[k],MEAN[k],color=OR,lw=4,zorder=4); ax.plot(z,y,"o",color=BL,ms=7.5,mec=BG,mew=.7,alpha=.95,zorder=5); ax.set_xlim(0,1.1); ax.set_ylim(0,1620); ax.set_ylabel("Delay of the burst outside the Milky Way\n(dispersion measure, parsecs per cm\u00b3)"); ax.set_xlabel("Redshift z   (farther \u2192)"); ax.axhline(0,color=MU,lw=1)
    ax.text(.035,1545,"%d radio bursts with known galaxies"%J["bursts"],color=BL,fontweight="bold",va="center"); ax.text(.035,1465,"Shaded: expected scatter, 68% and 90%",color="#93A2CF",va="center",fontsize=12.5); ax.text(1.075,745,"All the ordinary matter\non the IHD curve",color=OR,fontweight="bold",fontsize=15,ha="right",va="center",linespacing=1.3)
    far=[d for d in J["data"] if d["z"]>.9]; ax.annotate("Light from about\n8 billion years ago",(far[-1]["z"],far[-1]["dm"]-far[-1]["milky_way"]-J["halo"]),xytext=(.80,1490),color=FG,fontsize=12.5,ha="center",va="center",linespacing=1.3,arrowprops=dict(arrowstyle="-",color=FG,lw=1.1,shrinkB=7))
    g=np.linspace(.45,1.6,400); p=gaussian_kde(J["share_samples"],bw_method=.25)(g); bx.fill_between(g,0,p,color=BL,alpha=.4,lw=0); bx.plot(g,p,color=BL,lw=2.6); bx.axvspan(1,1.6,color="#1A2444",zorder=0); bx.axvline(1,color=OR,lw=3.4); bx.set_xlim(.6,1.52); bx.set_ylim(0,p.max()*1.12); bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xticks([.8,1,1.2,1.4],["80%","100%","120%","140%"]); s=J["spread_out_share"]; bx.set_title("Ordinary matter found",loc="left",fontsize=15,fontweight="bold",pad=34,color=FG); bx.text(0,1.045,"%.0f%% (+%.0f \u2212%.0f)"%(100*s[2],100*(s[3]-s[2]),100*(s[2]-s[1])),transform=bx.transAxes,color=BL,fontsize=15,fontweight="bold"); bx.text(0,-.15,"100% is every atom Planck\ncounts on the IHD curve. Stars\nand cold gas hold a few percent.",transform=bx.transAxes,color=MU,fontsize=12,va="top",linespacing=1.4)
    T=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); T(.957,"Radio flashes weigh the matter between galaxies",27,fontweight="bold"); T(.906,"Every free electron on the way slows a burst's low notes a little. The delay counts them all.",14.5,"#D5DBEC"); T(.033,"The line is the average delay if all ordinary matter is spread out. Bursts scatter upward because their own galaxies add delay.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: the FRBs/FRB collection. IHD-CAL-048.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps({k:v for k,v in a[1].items() if k not in ("data","band","share_samples")},indent=1))
