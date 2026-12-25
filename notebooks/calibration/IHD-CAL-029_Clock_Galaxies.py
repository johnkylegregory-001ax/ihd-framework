"""IHD-CAL-029: the expansion rate from the ages of old galaxies (cosmic chronometers), against the Planck-only IHD curve.

Old galaxies that no longer form stars act as clocks: H(z) = -(1/(1+z)) dz/dt.  The method uses neither a distance ladder nor the sound horizon r_d.
The curve is the IHD-CAL-021 best fit to Planck 2018 alone with c = pi^2/4.  The first test leaves it alone; the second keeps its shape E(z) and lets the data set H0.
Data: the 32-value compilation of arXiv:2609.04746, Table 1.  The 15 D4000 values use the covariance of Moresco et al. (arXiv:2003.07362), in the file cov_cc_MM_BC03.txt of github.com/ja-vazquez/SimpleMC; the other 17 are taken as independent.
Usage: set CC_COV to the path of that file; run beside the IHD-CAL-021 scripts and results.  Writes IHD-CAL-029_results.json and IHD-CAL-029_fig1.png.
"""
import importlib.util,sys,os,json,numpy as np
from scipy.stats import chi2
s=importlib.util.spec_from_file_location("cal021model","IHD-CAL-021_Model.py"); M=importlib.util.module_from_spec(s); sys.modules["cal021model"]=M; s.loader.exec_module(M); camb=M.camb
# 15 values that share the Moresco et al. covariance: z, H
A=((.1791,74.91),(.1993,74.96),(.3519,82.78),(.3802,83),(.4004,76.97),(.4247,87.08),(.4497,92.78),(.4783,80.91),(.5929,103.8),(.6797,91.6),(.7812,104.5),(.8754,125.1),(1.037,153.7),(1.363,160),(1.965,186.5))
# 17 others: z, H, lower error, upper error
B=((.07,69,19.6,19.6),(.09,72,13,13),(.12,68.6,26.2,26.2),(.20,72.9,29.6,29.6),(.28,88.8,36.6,36.6),(.47,89,49.6,49.6),(.48,97,62,62),(.88,90,40,40),(1.26,135,65,65),(.12,71.33,4.20,4.20),(.46,88.48,12.33,12.33),(.5,72.1,34.7,34.7),(.542,66,32,82),(.65,93.68,30.22,30.22),(.67,119.45,17.82,17.82),(.75,105,10.8,10.8),(.83,108.28,18.13,18.13))
NEAR=(73.50,.81)
def curve(m,x):
    p=M.base(*x[:6])
    if m=="ihd": d=camb.dark_energy.DarkEnergyPPF(); d.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=d
    return camb.get_background(p)
def compute():
    a=np.array(A); b=np.array(B); C=np.loadtxt(os.environ["CC_COV"]); assert C.shape==(15,15); best={q["branch"]:q["x"] for q in json.load(open("IHD-CAL-021_results.json"))["best"] if q["bao"] is None}; R={}; J=dict(fits=[]); rI=curve("ihd",best["theory"]); hb=rI.hubble_parameter(b[:,0]); sb=np.where(b[:,1]>hb,b[:,2],b[:,3])
    z=np.r_[a[:,0],b[:,0]]; H=np.r_[a[:,1],b[:,1]]; V=np.zeros((32,32)); V[:15,:15]=C; V[15:,15:]=np.diag(sb**2)
    for n,m,k in (("theory","ihd","IHD, c = pi^2/4"),("lcdm","lcdm","LCDM")):
        r=curve(m,best[n]); h=r.hubble_parameter(z); h0=float(r.hubble_parameter(0))
        for lab,w in (("all 32",slice(0,32)),("15 with shared covariance",slice(0,15)),("17 others",slice(15,32))):
            I=np.linalg.inv(V[w,w]); d,t=H[w],h[w]; N=len(d); q=float((d-t)@I@(d-t)); g=t@I@t; v=float(t@I@d/g); u=t*NEAR[0]/h0; J["fits"].append(dict(model=k,data=lab,values=N,chi2=q,p=float(chi2.sf(q,N)),H0_curve=h0,H0_from_clocks=h0*v,H0_error=float(h0/g**.5),chi2_same_shape_at_73p5=float((d-u)@I@(d-u)),chi2_best_H0=float((d-v*t)@I@(d-v*t))))
        if n=="theory": J["age_Gyr"]=float(r.physical_time(0)); g=np.linspace(0,2.1,300); R.update(z=g,H=r.hubble_parameter(g),h0=h0)
        else: J["age_Gyr_lcdm"]=float(r.physical_time(0))
    R.update(a=(a[:,0],a[:,1],np.diag(C)**.5),b=(b[:,0],b[:,1],b[:,2],b[:,3])); json.dump(J,open("IHD-CAL-029_results.json","w"),indent=1); return R,J
def draw(R,J,name="IHD-CAL-029_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,RO,MU,BG,FG,GN="#FFB547","#8FC2FF","#FF8FA3","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.43,.888,.42]); bx=fig.add_axes([.27,.135,.70,.185]); z,h,lo,hi=R["b"]; o=np.where(np.isclose(z,.12)&(lo>20),-.006,0)
    ax.errorbar(z+o,h,yerr=[lo,hi],fmt="s",color=BL,ms=7,lw=1.6,mec=BG,mew=.6,alpha=.95,zorder=3,label="Other clock galaxies (17)"); z,h,e=R["a"]; ax.errorbar(z,h,yerr=e,fmt="o",color=RO,ms=9,lw=2,mec=BG,mew=.7,zorder=4,label="With shared errors (15)"); ax.plot(R["z"],R["H"],color=OR,lw=3.6,zorder=5,label="IHD, set by Planck alone")
    q,l=ax.get_legend_handles_labels(); ax.legend(q[::-1][-1:]+q[::-1][:-1] if 0 else [q[0],q[2],q[1]],[l[0],l[2],l[1]],frameon=False,loc="upper left",fontsize=13.5); ax.set_xlim(0,2.08); ax.set_xticks([0,.5,1,1.5,2]); ax.set_ylim(25,250); ax.set_ylabel("Expansion rate H(z)  (km/s/Mpc)"); ax.set_xlabel("Redshift z   (today \u2192 long ago)"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True)
    F=[f for f in J["fits"] if f["model"].startswith("IHD")]; bx.axvline(F[0]["H0_curve"],color=OR,lw=3,zorder=1); bx.axvspan(NEAR[0]-NEAR[1],NEAR[0]+NEAR[1],color=GN,alpha=.4,lw=0)
    for i,(f,c,m,L) in enumerate(zip(F,(FG,RO,BL),("D","o","s"),("All 32 clocks","With shared errors (15)","Other clock galaxies (17)"))): bx.errorbar(f["H0_from_clocks"],-i,xerr=f["H0_error"],fmt=m,color=c,ms=10,lw=2.8,zorder=4); bx.text(80.9,-i,"%.1f \u00b1 %.1f"%(f["H0_from_clocks"],f["H0_error"]),color=c,ha="right",va="center")
    bx.set_yticks([0,-1,-2],["All 32 clocks","With shared errors (15)","Other clock galaxies (17)"]); bx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=13); bx.spines["left"].set_visible(False); bx.set_ylim(-2.6,.6); bx.set_xlim(58,81); bx.set_xlabel("Expansion rate today, H\u2080, from the clocks (km/s/Mpc)"); bx.text(F[0]["H0_curve"]-.25,.62,"IHD 67.9",color=OR,ha="right",va="bottom",fontweight="bold",fontsize=12.5); bx.text(NEAR[0],.62,"Nearby 73.5",color=GN,ha="center",va="bottom",fontweight="bold",fontsize=12.5)
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"Old galaxies as clocks",27,fontweight="bold"); T(.906,"Stars in old galaxies age at a known rate. Comparing them across time gives the expansion rate with no distance ladder.",14.5,"#D5DBEC")
    T(.033,"The curve was fitted to Planck only. The lower panel keeps its shape and lets the clocks set the rate today.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-029.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
