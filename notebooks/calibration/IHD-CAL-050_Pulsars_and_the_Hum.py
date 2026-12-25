"""IHD-CAL-050: the low hum of gravitational waves in 67 pulsars.

Waves with periods of years stretch and squeeze space around the Earth, so all pulsars seem to tick early or late together.  If gravitational waves travel at the speed of light and stretch space only sideways, as in general relativity and in Revision 16 (D16-14: tensor speed 1, no friction, no running tensor mass), the match between two pulsars depends only on the angle between them:
  Gamma(xi) = 3/2 x ln x - x/4 + 1/2,  x = (1 - cos xi)/2    (Hellings and Downs 1983, ApJ 265, L39).
Upper plot: the match at seven angles, left entirely free in NANOGrav's own fit (their "spline" model, public samples), against that curve.  Nothing is adjusted.
Other patterns are tried with their height free: the same match at every angle (a clock error) and a dipole (an error in the Earth's position).
Lower plot: how often chance alone gives a signal as strong.  NANOGrav shifted the pulsars against each other at random 400,000 times.
Data: NANOGrav 15-year release (arXiv:2306.16213), github.com/nanograv/15yr_stochastic_analysis, commit 48abe0c.  Its public samples for the free fit use a reduced data set, so they can differ slightly from the paper.  Set NG15 to a clone of it.
Run beside IHD-CAL-022_Supernovae.py (for the plot style).  Writes IHD-CAL-050_results.json and IHD-CAL-050_fig1.png.
"""
import importlib.util,sys,os,json,numpy as np
from scipy.stats import chi2,norm,gaussian_kde
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
D=os.environ.get("NG15","15yr_stochastic_analysis"); A=np.array([1e-3,25.,49.3,82.5,121.8,150.,180.]); SNR=4.983383592865897
def curve(d): x=.5*(1-np.cos(np.radians(np.maximum(d,1e-6)))); return 1.5*x*np.log(x)-.25*x+.5
def compute():
    import h5py
    h=h5py.File(D+"/tutorials/presampled_cores/spline_orf_vg.core"); P=[p.decode() if isinstance(p,bytes) else p for p in h["params"][:]]; X=h["chain"][int(h["metadata/burn"][()]):][:,[P.index("gw_orf_spline_%d"%i) for i in range(7)]]; C=np.cov(X.T); W=np.linalg.inv(C); m=X.mean(0); c=lambda v:float(v@W@v)
    def scaled(t): a=float(t@W@m/(t@W@t)); return dict(height=a,chi2=c(m-a*t),p=float(chi2.sf(c(m-a*t),6)))
    b=np.load(D+"/data_release/figure_3/pshift_optstat.npy").ravel(); t=curve(A); k=float(np.mean(b>=SNR)); J=dict(pulsars=67,angles=A.tolist(),percentiles=[5,16,50,84,95],match=np.percentile(X,[5,16,50,84,95],axis=0).tolist(),predicted=t.tolist(),chi2_prediction=c(m-t),p_prediction=float(chi2.sf(c(m-t),7)),same_height=dict(prediction=scaled(t),same_at_every_angle=scaled(np.ones(7)),dipole=scaled(np.cos(np.radians(A)))),chance=dict(random_shifts=len(b),signal=SNR,as_strong=int((b>=SNR).sum()),share=k,sigma=float(norm.isf(k)) if k else None))
    json.dump(J,open("IHD-CAL-050_results.json","w"),indent=1); return dict(X=X,b=b),J
def draw(R,J,name="IHD-CAL-050_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.085,.42,.885,.44]); bx=fig.add_axes([.085,.135,.885,.18]); d=np.linspace(0,180,400); w=6.2
    for i,a in enumerate(A):
        g=np.linspace(-.65,1.05,300); p=gaussian_kde(R["X"][::4,i])(g); p=p/p.max()*w; ax.fill_betweenx(g,a-p,a+p,color=BL,alpha=.30,lw=0,zorder=2); q=np.percentile(R["X"][:,i],[16,50,84]); ax.errorbar(a,q[1],yerr=[[q[1]-q[0]],[q[2]-q[1]]],fmt="o",color=BL,ms=10,mec=BG,lw=3,zorder=5)
    ax.plot(d,curve(d),color=OR,lw=4,zorder=4); ax.axhline(0,color=MU,lw=1.4,ls=(0,(5,4)),zorder=1); ax.set_xlim(-9,189); ax.set_ylim(-.62,1.08); ax.set_xticks([0,30,60,90,120,150,180],["0\u00b0","30\u00b0","60\u00b0","90\u00b0","120\u00b0","150\u00b0","180\u00b0"]); ax.set_yticks([-.5,0,.5,1],["\u22120.5","0","0.5","1"]); ax.set_ylabel("How well two pulsars agree"); ax.set_xlabel("Angle between the two pulsars on the sky"); ax.text(66,.70,"Revision 16 and general relativity,\nwith nothing adjusted",color=OR,fontweight="bold",fontsize=15,va="center",linespacing=1.3); ax.text(66,.975,"NANOGrav, 67 pulsars, 15 years",color=BL,fontweight="bold",va="center"); ax.text(66,.03,"No agreement",color=MU,ha="center",va="bottom",fontsize=12.5)
    b=R["b"]; e=np.linspace(-4,7,111); n,_=np.histogram(b,e); bx.stairs(np.maximum(n,.3),e,color="#6F7FAF",fill=True,alpha=.75,baseline=.3); bx.set_yscale("log"); bx.axvline(SNR,color=BL,lw=4); bx.set_xlim(-4,6.4); bx.set_ylim(.5,6e4); bx.set_yticks([1,100,10000],["1","100","10,000"]); bx.minorticks_off(); bx.set_ylabel("Trials"); bx.set_xlabel("Strength of the signal"); c=J["chance"]; bx.text(SNR-.12,9e3,"The real pulsars",color=BL,fontweight="bold",ha="right",va="center"); bx.text(-3.85,1.7e4,"Chance alone, %s tries"%format(c["random_shifts"],","),color="#93A2CF",fontweight="bold",va="center")
    T=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); T(.957,"Pulsars hear the hum of space",27,fontweight="bold"); T(.906,"Slow gravitational waves make pulsars across the sky tick early and late together, in a pattern set by angle.",14.5,"#D5DBEC"); T(.033,"\u03c7\u00b2 = %.1f for 7 angles. Only %d of %s random trials look as strong (%.1f\u03c3). This is evidence, not yet a discovery at 5\u03c3.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: NANOGrav, 15 years. IHD-CAL-050."%(J["chi2_prediction"],c["as_strong"],format(c["random_shifts"],","),c["sigma"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
