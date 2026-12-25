"""IHD-CAL-021 (expansion history): the Planck-only IHD theory branch carried forward to the SDSS and DESI DR2 measurements.

The curve is the best fit to Planck 2018 alone with c = pi^2/4 held.  The LCDM range comes from its Planck-only chains.
Draws IHD-CAL-021_fig3.png and writes IHD-CAL-021_expansion_history.json.  Run after IHD-CAL-021_Fit.py train and fit (it reads their chains).
"""
import importlib.util,sys,json,numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
s=importlib.util.spec_from_file_location("cal021fit","IHD-CAL-021_Fit.py"); F=importlib.util.module_from_spec(s); sys.modules["cal021fit"]=F; s.loader.exec_module(F)
M,K=F.M,F.K; CK=K.CK
def bg(m,x):
    p=M.base(*x[:6])
    if m=="ihd": de=M.camb.dark_energy.DarkEnergyPPF(); de.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=de
    return M.camb.get_background(p)
def bao(r,n): return F.bao(np.concatenate([[0,r.get_derived_params()["rdrag"],0,0],r.comoving_radial_distance(F.ZB),r.hubble_parameter(F.ZB)]),n)
def measurements():
    """(survey, z, quantity, value, lower error, upper error), all over r_d; the two SDSS Lyman-alpha grids are combined."""
    rows=[]
    for sv in ("SDSS","DESI DR2"):
        S=K.Survey(sv)
        for k in S.g:
            C=np.linalg.inv(k["ic"]); rows+=[(sv,z,q,d,C[i,i]**.5,C[i,i]**.5) for i,(z,d,q) in enumerate(zip(k["z"],k["d"],k["q"]))]
        for z,q,f in S.grids:
            if q=="DV":
                g=np.linspace(3.5,5.6,4000) if z<.5 else np.linspace(15,22,4000); p=np.exp(-.5*np.array([float(f(v)) for v in g])); lo,md,hi=np.interp([.1587,.5,.8413],(p/p.sum()).cumsum(),g); rows.append((sv,z,"DV",md,md-lo,hi-md))
    G=[g for g in K.Survey("SDSS").grids if g[1]=="2D"]; a=np.linspace(28,48,401); b=np.linspace(7,11.5,361); A,B=np.meshgrid(a,b,indexing="ij"); p=np.exp(-.5*sum(np.asarray(g[2](A,B)) for g in G))
    for ax,q,v in ((1,"DM",a),(0,"DH",b)): w=p.sum(ax); w/=w.sum(); mu=(w*v).sum(); sd=((w*(v-mu)**2).sum())**.5; rows.append(("SDSS",2.334,q,mu,sd,sd))
    return rows
def compute(n=400):
    best={b["branch"]:b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None}; r=bg("ihd",best["theory"]["x"]); rd=r.get_derived_params()["rdrag"]; H=lambda v:float(r.hubble_parameter(v)); t0=r.physical_time(0)
    o=minimize_scalar(lambda v:H(v)/(1+v),bounds=(.3,1.1),method="bounded",options=dict(xatol=1e-8)); z=np.linspace(0,2.6,131); R=dict(z=z,rd=rd,curve=r.hubble_parameter(z)/(1+z),look=np.array([t0-r.physical_time(v) for v in z]),turn=(o.x,o.fun,t0-r.physical_time(o.x)))
    J=dict(r_d=rd,turnaround_z=o.x,turnaround_Gyr_ago=R["turn"][2],best_fit_chi2={v:dict(chi2=bao(r,v),values=F.SV[v].n,p=float(chi2.sf(bao(r,v),F.SV[v].n))) for v in F.SV}); rng=np.random.default_rng(11)
    for br,m in (("theory","ihd"),("lcdm","lcdm")):
        X=np.load(F.CH%("chain_%s_None"%br))["X"]; Q=[]; c={v:[] for v in F.SV}
        for x in X[rng.choice(len(X),n,replace=False)]:
            b=bg(m,x); Q.append(b.hubble_parameter(z)/(1+z)*b.get_derived_params()["rdrag"]/rd); [c[v].append(bao(b,v)) for v in F.SV]
        R[br]=np.percentile(Q,[15.865,84.135],axis=0); J[br+"_planck_only"]=dict(half_width_today=float((R[br][1]-R[br][0])[0]/2),chi2_95={v:np.percentile(c[v],[2.5,97.5]).tolist() for v in c})
    rows=measurements(); P=[]
    for sv,zz,q,d,lo,hi in rows: DM=float(r.comoving_radial_distance(zz)); DH=CK/H(zz); th=dict(DM=DM,DH=DH,DV=(zz*DM**2*DH)**(1/3))[q]/rd; P.append((d-th)/(hi if th>d else lo))
    J["measurements"]=[dict(survey=a[0],z=float(a[1]),quantity=a[2],value=float(a[3]),minus=float(a[4]),plus=float(a[5]),pull=float(p)) for a,p in zip(rows,P)]; json.dump(J,open("IHD-CAL-021_expansion_history.json","w"),indent=1); return R,rows,np.array(P),J
def draw(R,rows,P,J,name="IHD-CAL-021_fig3.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    BG,FG,MU,GR,OR,BL,RO="#0B1124","#F4F0E6","#B4BEDA","#26304F","#FFB547","#8FC2FF","#FF8FA3"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    z,rd=R["z"],R["rd"]; sv=np.array([r[0] for r in rows]); q=np.array([r[2] for r in rows]); v=np.array([[r[1],*r[3:]] for r in rows]); fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.385,.888,.435]); bx=fig.add_axes([.082,.135,.888,.175],sharex=ax)
    ax.fill_between(z,*R["lcdm"],color="#6C7DB2",alpha=.6,lw=0,zorder=1); ax.fill_between(z,*R["theory"],color=OR,alpha=.6,lw=0,zorder=2); ax.plot(z,R["curve"],color=OR,lw=3,zorder=3)
    for n,c,m,sg in (("SDSS",RO,"s",-1),("DESI DR2",BL,"o",1)):                 # points at the same z are drawn slightly apart
        k=(q=="DH")&(sv==n); zz=v[k,0]; h=CK/v[k,1]/rd/(1+zz); lo=h-CK/(v[k,1]+v[k,3])/rd/(1+zz); hi=CK/(v[k,1]-v[k,2])/rd/(1+zz)-h
        ax.errorbar(zz+sg*.014*np.isin(np.round(zz,2),(.51,1.48,2.33)),h,yerr=[lo,hi],fmt=m,color=c,ms=9.5,lw=2,zorder=4,mec=BG,mew=.8); k=sv==n; bx.errorbar(v[k,0]+sg*.009,P[k],yerr=1,fmt=m,color=c,ms=7,lw=1.4,zorder=4,mec=BG,mew=.6)
    tz,th,tl=R["turn"]; ax.set_ylim(54.5,75); ax.set_yticks([55,60,65,70,75]); ax.set_xlim(0,2.5); ax.set_ylabel("Expansion rate, H / (1 + z)  (km/s/Mpc)"); ax.tick_params(labelbottom=False)
    ax.annotate("The turnaround: slowing down becomes\nspeeding up, %.1f billion years ago"%tl,xy=(tz,th-.12),xytext=(.80,56.8),ha="left",va="center",fontsize=12.5,color=FG,arrowprops=dict(arrowstyle="-",color=MU,lw=1.2,shrinkB=3))
    ax.text(1.66,62.9,"IHD, floor held at \u03c0\u00b2/4",color=OR,fontsize=15,fontweight="bold",va="center"); ax.annotate("\u039bCDM: the range that\nPlanck allows (68%)",xy=(.035,67.0),xytext=(.17,71.6),ha="left",va="center",fontsize=12.5,color="#C3CDEB",arrowprops=dict(arrowstyle="-",color="#8E9ABD",lw=1.2,shrinkB=2))
    for xx,c,m,n in ((1.0,RO,"s","SDSS"),(1.24,BL,"o","DESI DR2")): ax.errorbar([xx],[73.1],yerr=.6,fmt=m,color=c,ms=9.5,lw=2); ax.text(xx+.03,73.1,n,color=c,va="center")
    ax.grid(axis="y",color=GR,lw=1); ax.set_axisbelow(True); tx=ax.secondary_xaxis("top"); g=np.array([0,2,4,6,8,10,11]); tx.set_xticks(np.interp(g,R["look"],z),["today" if a==0 else str(a) for a in g]); tx.set_xlabel("Billions of years ago"); tx.spines["top"].set_color("#6B779C")
    bx.axhspan(-1,1,color="#6C7DB2",alpha=.32,lw=0,zorder=0); bx.axhline(0,color=OR,lw=2.4,zorder=1); bx.set_ylim(-3.3,3.3); bx.set_yticks([-2,0,2],["\u22122","0","+2"]); bx.set_ylabel("Minus IHD (\u03c3)"); bx.set_xlabel("Redshift z"); bx.set_xticks(np.arange(0,2.6,.5))
    B=J["best_fit_chi2"]; T=lambda x,y,t,s,c=FG,**k:fig.text(x,y,t,fontsize=s,color=c,va="center",**k)
    T(.082,.331,"All %d distance and expansion measurements, minus the IHD prediction, in units of their own error"%len(P),12.5); T(.022,.957,"The oldest light sets the curve. The galaxies land on it.",27,fontweight="bold"); T(.022,.906,"The orange line is fitted to Planck\u2019s view of the early universe only. The galaxies were not part of the fit.",14.5,"#D5DBEC")
    T(.022,.036,"Agreement: \u03c7\u00b2 = %.1f for %d SDSS values and %.1f for %d DESI values. \u03c0\u00b2/4 is a working approximation, chosen after earlier Planck and DESI results were known.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-021."%(B["SDSS"]["chi2"],B["SDSS"]["values"],B["DESI DR2"]["chi2"],B["DESI DR2"]["values"]),11.5,MU,linespacing=1.5)
    fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__":
    a=compute(); draw(*a); print(json.dumps({k:v for k,v in a[3].items() if k!="measurements"},indent=1))
