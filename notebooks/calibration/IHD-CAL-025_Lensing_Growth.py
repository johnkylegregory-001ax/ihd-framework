"""IHD-CAL-025: matter bending the oldest light, and structure growing since, on the Planck-only IHD theory branch.

Lensing: the nine Planck 2018 lensing bands, which are part of the IHD-CAL-021 fit.  Growth: f sigma_8 from SDSS and DESI DR1, which are not.  Smooth information sector (mu = Sigma = 1).
Reads IHD-CAL-021_results.json.  Run beside the IHD-CAL-021 scripts.  Writes IHD-CAL-025_results.json and IHD-CAL-025_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from scipy.stats import chi2
s=importlib.util.spec_from_file_location("cal021fit","IHD-CAL-021_Fit.py"); F=importlib.util.module_from_spec(s); sys.modules["cal021fit"]=F; s.loader.exec_module(F); M,K=F.M,F.K
BANDS="/data/planck_supp_data_and_covmats/lensing/2018/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_consext8_bandpowers.dat"
DESI=((.07,.440,.096,.080,"arXiv:2512.03231"),(.70,.444,.047,.050,"arXiv:2610.21235"))     # DR1: z, f sigma_8, minus, plus
ZZ=np.concatenate([[0.],np.linspace(.05,2.,40)])
def sdss():
    """(z, value, minus, plus) for the plot, and chi^2 of a curve with each release's own covariance; MGS is the quoted Gaussian, ELG its likelihood grid."""
    rd=lambda f:[l.split() for l in open(K.DD/f) if l.strip()]; rows=[(.15,.53,.16,.16)]; G=[]
    for t in ("LRG","QSO"):
        q=rd("sdss_DR16_BAOplus_%s_FSBAO_DMDHfs8.dat"%t); c=np.loadtxt(K.DD/("sdss_DR16_BAOplus_%s_FSBAO_DMDHfs8_covtot.txt"%t)); i=[k for k,x in enumerate(q) if x[2].startswith("f")]; z,v=np.array([[float(q[k][0]),float(q[k][1])] for k in i]).T; c=c[np.ix_(i,i)]; G.append((z,v,np.linalg.inv(c))); rows+=[(a,b,e,e) for a,b,e in zip(z,v,np.sqrt(np.diag(c)))]
    t=np.loadtxt(K.DD/"sdss_DR16_ELG_FSBAO_DMDHfs8gridlikelihood.txt"); f=np.unique(t[:,2]); w=np.array([t[t[:,2]==a,3].sum() for a in f]); lo,md,hi=np.interp([.1587,.5,.8413],w.cumsum()/w.sum(),f); rows.append((.845,md,md-lo,hi-md))
    def x2(g): return ((.53-g(.15))/.16)**2+sum((v-g(z))@c@(v-g(z)) for z,v,c in G)-2*np.log(np.interp(g(.845),f,w)/w.max())
    return sorted(rows),x2,1+sum(len(a[0]) for a in G)+1
def compute():
    B={b["branch"]:b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None}; P=F.LK.Planck(); T=np.loadtxt(F.LK.PK+BANDS); rows,x2,n=sdss(); R=dict(bands=T,rows=rows); J=dict(lensing={},growth={},desi_dr1=[])
    for b,m in (("theory","ihd"),("lcdm","lcdm")):
        S=F.run(m,B[b]["x"],4,1.)[0]; R[b+"_pp"]=S["pp"]; J["lensing"][b]=dict(chi2=float(P.parts(S,B[b]["A"])["lensing"]),bands=len(T))
        p=M.params(m,*B[b]["x"]); p.set_matter_power(redshifts=sorted(ZZ)[::-1],kmax=5.); r=M.camb.get_results(p); y=np.array(r.get_fsigma8())[::-1]; R[b+"_fs8"]=y; g=lambda z,y=y:np.interp(z,ZZ,y); c=float(x2(g)); J["growth"][b]=dict(sigma8=float(r.get_sigma8_0()),sdss_chi2=c,values=n,p=float(chi2.sf(c,n)))
    g=lambda z:float(np.interp(z,ZZ,R["theory_fs8"])); J["sdss"]=[dict(z=float(a[0]),fsigma8=float(a[1]),minus=float(a[2]),plus=float(a[3]),ihd=g(a[0]),pull=float((a[1]-g(a[0]))/(a[3] if g(a[0])>a[1] else a[2]))) for a in rows]
    J["desi_dr1"]=[dict(z=z,fsigma8=v,minus=lo,plus=hi,source=q,ihd=g(z),pull=(v-g(z))/(hi if g(z)>v else lo)) for z,v,lo,hi,q in DESI]; json.dump(J,open("IHD-CAL-025_results.json","w"),indent=1); return R,J
def draw(R,J,name="IHD-CAL-025_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,RO,MU,BG,FG,PT,LC="#FFB547","#8FC2FF","#FF8FA3","#B4BEDA","#0B1124","#F4F0E6","#DCE4F7","#8290C4"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.545,.888,.30]); bx=fig.add_axes([.082,.135,.888,.30]); L=np.arange(8,1001); b=R["bands"]
    ax.plot(L,R["lcdm_pp"][L]*1e7,color=LC,lw=2.2,ls=(0,(5,3))); ax.plot(L,R["theory_pp"][L]*1e7,color=OR,lw=3.4); ax.errorbar(b[:,3],b[:,4]*1e7,xerr=[b[:,3]-b[:,1],b[:,2]-b[:,3]],yerr=b[:,5]*1e7,fmt="o",color=PT,ms=9,lw=2,zorder=4)
    ax.set_xscale("log"); ax.set_xlim(8,1000); ax.set_ylim(0,1.75); ax.set_xticks([10,30,100,300,1000],["10","30","100","300","1000"]); ax.minorticks_off(); ax.set_ylabel("Bending of the light (\u00d710\u207b\u2077)"); ax.set_xlabel("Multipole L   (large patches of sky \u2192 small patches)"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True)
    ax.text(330,1.05,"IHD",color=OR,fontsize=17,fontweight="bold"); ax.text(330,.87,"\u039bCDM (dashed)",color="#A9B5E0"); ax.text(8.6,.36,"Planck: how matter along\nthe way bent the oldest light",color=PT,va="center")
    bx.plot(ZZ,R["lcdm_fs8"],color=LC,lw=2.2,ls=(0,(5,3))); bx.plot(ZZ,R["theory_fs8"],color=OR,lw=3.4); q=np.array(R["rows"]); d=np.array([x[:4] for x in DESI])
    for v,c,m,sg in ((q,RO,"s",0),(d,BL,"o",.012)): bx.errorbar(v[:,0]+sg*(v[:,0]==.7),v[:,1],yerr=[v[:,2],v[:,3]],fmt=m,color=c,ms=10,lw=2,zorder=4,mec=BG,mew=.8)
    bx.set_xlim(0,1.6); bx.set_ylim(.18,.74); bx.set_ylabel("Growth rate, f\u03c3\u2088"); bx.set_xlabel("Redshift z   (today \u2192 long ago)"); bx.grid(axis="y",color="#26304F"); bx.set_axisbelow(True); bx.text(.40,.68,"Galaxies: how fast matter is clumping",color=FG,va="center"); bx.text(.40,.625,"SDSS",color=RO,va="center",fontweight="bold"); bx.text(.50,.625,"DESI DR1",color=BL,va="center",fontweight="bold")
    T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.957,"Matter bends the oldest light, and keeps clumping",27,fontweight="bold"); T(.906,"One IHD curve set by Planck gives both. The galaxy points below were not part of the fit.",14.5,"#D5DBEC"); g,l=J["growth"]["theory"],J["lensing"]["theory"]
    T(.033,"\u03c7\u00b2: %.1f for %d lensing bands (these are in the fit) and %.1f for %d SDSS growth values (these are not).\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-025."%(l["chi2"],l["bands"],g["sdss_chi2"],g["values"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
