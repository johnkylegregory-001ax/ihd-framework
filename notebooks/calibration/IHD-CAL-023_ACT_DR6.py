"""IHD-CAL-023: the Planck-only IHD theory branch against ACT DR6, and the floor coefficient that ACT DR6 gives.

Data: the 135 foreground-marginalised ACT DR6 bandpowers (TT, TE, EE; arXiv:2503.14452) as distributed in github.com/Lbalkenhol/candl_data.
      The file inside github.com/ACTCollaboration/DR6-ACT-lite is a simulated test set and is not used.
Step 0 reproduces two published check values of the likelihood.
Step 1 compares the two IHD-CAL-021 best fits to Planck with ACT.  Only ACT's calibration (1 +- 0.003) and polarization efficiency are adjusted.
Step 2 fits ACT itself by Gauss-Newton with tau from Planck, every best fit being recomputed with CAMB.  "P-ACT" adds Planck TT below l = 1000 and TE, EE below 600.
    export CANDL_DATA=/path/to/candl_data/candl_data
    python IHD-CAL-023_ACT_DR6.py          about 10 min on two cores
Run beside the IHD-CAL-021 scripts.  Writes IHD-CAL-023_results.json and IHD-CAL-023_fig1.png.
"""
import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ.setdefault(_v,"1")
import importlib.util,sys,json,numpy as np,multiprocessing as mp
from scipy.stats import chi2
s=importlib.util.spec_from_file_location("cal021fit","IHD-CAL-021_Fit.py"); F=importlib.util.module_from_spec(s); sys.modules["cal021fit"]=F; s.loader.exec_module(F); M=F.M
CD=os.environ.get("CANDL_DATA","candl_data/candl_data"); LTH=8700; TAU=(.0544,.0073); AACT=.003; APL=.0025; PC=dict(tt=1000,te=600,ee=600)
STEP=np.array([1.5e-4,1.5e-3,6e-3,.02,6e-3,.012]); BR=(("theory","ihd"),("free","ihd"),("lcdm","lcdm"))
class ACT:
    """Bandpowers, covariance and windows; model spectra are D_l in muK^2 from l = 0."""
    def __init__(s):
        d=CD+"/ACT_DR6_CMB_only_v0/"; s.d=np.loadtxt(d+"ACT_DR6_CMB_only_bdp.txt").ravel(); s.cov=np.loadtxt(d+"ACT_DR6_CMB_only_cov.txt"); s.ic=np.linalg.inv(s.cov); s.w=[]; s.ell=[]; s.pol=[]
        for p in ("tt","te","ee"): w=np.loadtxt(d+"windows/%s_lxl_window_functions.txt"%p.upper()); s.w.append((p,w[:,0].astype(int),w[:,1:].T)); s.ell.append(w[:,1:].T@w[:,0]/w[:,1:].sum(0)); s.pol+=[p]*(w.shape[1]-1)
        s.ell=np.concatenate(s.ell); s.pol=np.array(s.pol); s.npol=np.array([p.count("e") for p in s.pol])
    def model(s,D): return np.concatenate([w@D[p][v] for p,v,w in s.w])
    def chi2(s,m,A,P): r=s.d-m/A**2/P**s.npol; return float(r@s.ic@r)
    def fitcal(s,m,A=1.,P=1.):
        for _ in range(8): t=m/A**2/P**s.npol; J=np.stack([-2*t/A,-s.npol*t/P],1); H=J.T@s.ic@J+np.diag([1/AACT**2,0]); q=np.linalg.solve(H,J.T@s.ic@(s.d-t)+np.array([(1-A)/AACT**2,0])); A+=q[0]; P+=q[1]
        return s.chi2(m,A,P),float(((A-1)/AACT)**2),float(A),float(P)
class PlanckCut:
    """Planck 2018 plik-lite bins below the ACT range."""
    def __init__(s):
        h=F.LK.Planck().hi; n=[len(u) for u in h.used_bins]; ty=np.repeat([0,1,2],n); bi=np.concatenate(h.used_bins); s.lo=np.asarray(h.blmin)[bi]; s.hi=np.asarray(h.blmax)[bi]; k=np.array([s.hi[i]<=PC[("tt","te","ee")[t]] for i,t in enumerate(ty)]); s.ty=ty[k]; s.lo=s.lo[k]; s.hi=s.hi[k]; s.wt=np.asarray(h.weights); s.d=np.asarray(h.X_data)[k]; s.ic=np.linalg.inv(np.asarray(h.cov)[np.ix_(k,k)])
    def model(s,D): return np.array([D[("tt","te","ee")[t]][a:b+1]@s.wt[a:b+1] for t,a,b in zip(s.ty,s.lo,s.hi)])
def spectra(a):
    m,x=a; p=M.params(m,*x,lmax=LTH,lens_acc=8); p.min_l_logl_sampling=6000; r=M.camb.get_results(p); t=r.get_lensed_scalar_cls(LTH,CMB_unit="muK"); return dict(tt=t[:,0],te=t[:,3],ee=t[:,1])
def validate(A):
    """(1) candl's test spectrum, chi^2 = 695.587; (2) the ACT team's own test, -chi^2/2 = -395.48.  CAMB 2.0.5 gives -392.9; its newer helium table and small-scale model move this by 1.3, at a test point far from the data."""
    t=np.loadtxt(CD+"/tests/ACT_DR6_TTTEEE_test_spec.txt"); D={p:np.concatenate([[0,0],t[:,i]]) for p,i in (("tt",1),("te",2),("ee",3))}; a=A.chi2(A.model(D),1.01,.95)
    p=M.camb.set_params(ombh2=.022,omch2=.117,ns=.96,As=2e-9,tau=.065,cosmomc_theta=104.09e-4,lmax=9000,lens_potential_accuracy=8,min_l_logl_sampling=6000); D=M.camb.get_results(p).get_lensed_scalar_cls(9000,CMB_unit="muK"); b=A.chi2(A.model(dict(tt=D[:,0],te=D[:,3],ee=D[:,1])),1.,1.)
    return dict(candl_test=a,candl_expected=695.5870410399649,act_team_test=-.5*b,act_team_expected=-395.48)
def fit(br,mod,use,A,P,Jx,x0,pool,n=4):
    """Gauss-Newton with a fixed Jacobian of the spectra; use = 'ACT' or 'P-ACT'."""
    x=np.array(x0,float); cal=np.array([1.,1.,1.]); joint=use=="P-ACT"; hist=[]
    if br=="theory": x[1]=F.wc_c(M.CINF,x[0],x[2])
    for it in range(n+1):
        D=spectra((mod,x)); ma=A.model(D); mp_=P.model(D); fa=cal[0]**-2*cal[1]**-A.npol.astype(float); ra=A.d-ma*fa; rp=P.d-mp_/cal[2]**2; pr=np.array([(TAU[0]-x[5])/TAU[1],(1-cal[0])/AACT]+([(1-cal[2])/APL] if joint else [])); c=dict(act=float(ra@A.ic@ra),planck=float(rp@P.ic@rp) if joint else None,priors=float(pr@pr)); c["total"]=c["act"]+(c["planck"] or 0)+c["priors"]; hist.append(c["total"])
        JA=np.concatenate([Jx[0]*fa[:,None],np.stack([-2*ma*fa/cal[0],-A.npol*ma*fa/cal[1],0*ma],1)],1); JP=np.concatenate([Jx[1]/cal[2]**2,np.stack([0*mp_,0*mp_,-2*mp_/cal[2]**3],1)],1); H=JA.T@A.ic@JA; g=JA.T@A.ic@ra
        if joint: H=H+JP.T@P.ic@JP; g=g+JP.T@P.ic@rp
        for i,sd,v in ((5,TAU[1],TAU[0]-x[5]),(6,AACT,1-cal[0]),(8,APL,1-cal[2])): H[i,i]+=1/sd**2; g[i]+=v/sd**2
        T=np.eye(9)
        if br=="theory":                                   # omega_c follows omega_b and h
            T=np.delete(T,1,1); T[1,0]=(F.wc_c(M.CINF,x[0]+1e-5,x[2])-F.wc_c(M.CINF,x[0]-1e-5,x[2]))/2e-5; T[1,1]=(F.wc_c(M.CINF,x[0],x[2]+1e-4)-F.wc_c(M.CINF,x[0],x[2]-1e-4))/2e-4
        C=np.linalg.inv(T.T@H@T); dy=T@(C@(T.T@g)); V=T@C@T.T
        if it==n or (it and abs(hist[-1]-hist[-2])<.005): break
        x=x+dy[:6]; cal=cal+dy[6:]
        if br=="theory": x[1]=F.wc_c(M.CINF,x[0],x[2])
    e=np.sqrt(np.diag(V)); G=np.array([(F.cval(*(x[:3]+h))-F.cval(*(x[:3]-h)))/2/abs(h).max() for h in np.diag(STEP[:3]/10)]); om=lambda q:(q[0]+q[1]+.06/93.14)/q[2]**2; Go=np.array([(om(x[:3]+h)-om(x[:3]-h))/2/abs(h).max() for h in np.diag(STEP[:3]/10)])
    return dict(branch=br,data=use,chi2=c,values=len(A.d)+(len(P.d) if joint else 0),omega_b=[x[0],e[0]],omega_c=[x[1],e[1]],H0=[100*x[2],100*e[2]],lnAs=[x[3],e[3]],ns=[x[4],e[4]],tau=[x[5],e[5]],Omega_m0=[float(om(x)),float(np.sqrt(Go@V[:3,:3]@Go))],c=[float(F.cval(*x[:3])),float(np.sqrt(G@V[:3,:3]@G)) if br!="theory" else 0.] if mod=="ihd" else None,calibration=cal.tolist(),steps=hist),D
def compute():
    F.setK(); A=ACT(); P=PlanckCut(); J=dict(validation=validate(A)); print(J,flush=True); assert abs(J["validation"]["candl_test"]-695.587)<.01 and abs(J["validation"]["act_team_test"]+395.48)<3
    B={b["branch"]:b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None}; X={b:np.array(B[b]["x"]) for b,_ in BR}; S={}; J["planck_curves_against_act"]={}; J["fits"]=[]; U={}
    with mp.get_context("fork").Pool(2) as pool:
        for (b,m),D in zip(BR,pool.map(spectra,[(m,X[b]) for b,m in BR])):
            t=A.model(D); q=A.fitcal(t); r=A.d-t/q[2]**2/q[3]**A.npol; S[b]=D; U[b]=q
            J["planck_curves_against_act"][b]=dict(chi2=q[0],values=len(A.d),p=float(chi2.sf(q[0],len(A.d)-1)),calibration_prior=q[1],A_act=q[2],P_act=q[3],by_spectrum={p:float(r[A.pol==p]@np.linalg.solve(A.cov[np.ix_(A.pol==p,A.pol==p)],r[A.pol==p])) for p in ("tt","te","ee")})
        print(json.dumps(J["planck_curves_against_act"],indent=1),flush=True); JX={}
        for b,m in (("free","ihd"),("lcdm","lcdm")):
            R=pool.map(spectra,[(m,X[b]+sg*np.diag(STEP)[i]) for i in range(6) for sg in (1,-1)],chunksize=1); JX[m]=[np.stack([(Q.model(R[2*i])-Q.model(R[2*i+1]))/2/STEP[i] for i in range(6)],1) for Q in (A,P)]
    for use in ("ACT","P-ACT"):
        for b,m in BR: f,D=fit(b,m,use,A,P,JX[m],X[b],None); J["fits"].append(f); S[use+b]=D; print(use,b,json.dumps(f),flush=True)
    json.dump(J,open("IHD-CAL-023_results.json","w"),indent=1); np.savez(".cache/IHD-CAL-023_spectra.npz",**{"%s_%s"%(k,p):v for k,D in S.items() for p,v in D.items()}); return J
def points():
    """Planck and ACT points as D_l at their mean multipole, placed on the Planck-only IHD curve by measured / predicted; Planck averaged in groups."""
    F.setK(); A=ACT(); J=json.load(open("IHD-CAL-023_results.json")); q=J["planck_curves_against_act"]["theory"]; S=np.load(".cache/IHD-CAL-023_spectra.npz"); D={p:S["theory_"+p] for p in ("tt","te","ee")}; m=A.model(D)/q["A_act"]**2/q["P_act"]**A.npol; O={"curve":D}
    for p in ("tt","ee"): k=A.pol==p; c=np.interp(A.ell[k],np.arange(len(D[p])),D[p]); O["act_"+p]=np.stack([A.ell[k],c*A.d[k]/m[k],c*np.sqrt(np.diag(A.cov))[k]/abs(m[k]),A.d[k]/m[k]])
    pc=PC.copy(); PC.update(tt=2600,te=2600,ee=2600); P=PlanckCut(); PC.update(pc); cov=np.linalg.inv(P.ic); m=P.model(D)
    for p,i,n in (("tt",0,5),("ee",2,5)):
        k=np.where(P.ty==i)[0]; k=k[:len(k)//n*n]; W=1/np.diag(cov)[k]*m[k]**2; G=np.zeros((len(k)//n,len(k)))
        for a in range(len(G)): s_=slice(a*n,a*n+n); G[a,s_]=W[s_]/W[s_].sum()
        l=G@((P.lo+P.hi)/2)[k]; r=G@(P.d[k]/m[k]); e=np.sqrt(np.diag(G@(cov[np.ix_(k,k)]/np.outer(m[k],m[k]))@G.T)); c=np.interp(l,np.arange(len(D[p])),D[p]); O["planck_"+p]=np.stack([l,c*r,c*e,r])
    return O,J
def draw(O,J,name="IHD-CAL-023_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,PT,MU,BG,FG="#FFB547","#6FE3D6","#A9B5E0","#B4BEDA","#0B1124","#F4F0E6"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.50,.888,.35]); bx=fig.add_axes([.082,.315,.888,.15],sharex=ax); cx=fig.add_axes([.30,.125,.60,.115]); l=np.arange(30,4300); D=O["curve"]
    for a,p in ((ax,"tt"),(bx,"ee")):
        a.plot(l,D[p][l],color=OR,lw=2.8,zorder=2); q=O["planck_"+p]; a.errorbar(q[0],q[1],yerr=q[2],fmt="o",color=PT,ms=4.5,lw=1.2,zorder=3,mec=BG,mew=.4); q=O["act_"+p]; k=q[0]<4250; a.errorbar(q[0][k],q[1][k],yerr=q[2][k],fmt="o",color=BL,ms=6.5,lw=1.8,zorder=4,mec=BG,mew=.6); a.grid(axis="y",color="#26304F"); a.set_axisbelow(True)
    ax.set_yscale("log"); ax.set_ylim(3,9000); ax.set_yticks([10,100,1000],["10","100","1,000"]); ax.minorticks_off(); ax.set_xlim(0,4300); ax.tick_params(labelbottom=False); ax.set_ylabel("Temperature (\u00b5K\u00b2)"); bx.set_ylabel("Polarization\n(\u00b5K\u00b2)"); bx.set_xlabel("Multipole \u2113   (finer detail \u2192)"); bx.set_ylim(-3,48)
    ax.text(2350,3900,"IHD, set by Planck alone",color=OR,fontsize=15,fontweight="bold",va="center"); ax.plot([2370],[1750],"o",color=BL,ms=8); ax.text(2440,1750,"ACT DR6, from the Atacama Desert",color=BL,va="center"); ax.plot([2370],[820],"o",color=PT,ms=6); ax.text(2440,820,"Planck, from space",color=PT,va="center")
    pl=[c for c in json.load(open("IHD-CAL-021_results.json"))["chains"] if c["branch"]=="free" and c["bao"] is None][0]["c"][:2]; f={(q["data"],q["branch"]):q for q in J["fits"]}; R=[("Planck",pl,PT),("ACT DR6",f["ACT","free"]["c"],BL),("ACT + Planck",f["P-ACT","free"]["c"],FG)]; cx.axvline(np.pi**2/4,color=OR,lw=3)
    for i,(n,(v,e),c) in enumerate(R): cx.errorbar(v,-i,xerr=e,fmt="o",color=c,ms=9,lw=2.4); cx.text(1.01,-i,"%.2f \u00b1 %.2f"%(v,e),transform=cx.get_yaxis_transform(),va="center",color=c)
    cx.set_yticks([0,-1,-2],[r[0] for r in R]); cx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=13); cx.set_ylim(-2.6,.6); w=max(abs(v-np.pi**2/4)+1.5*e for _,(v,e),_ in R); cx.set_xlim(np.pi**2/4-w,np.pi**2/4+w*.6); cx.spines["left"].set_visible(False); cx.set_xlabel("Energy floor c when left free   (orange: \u03c0\u00b2/4)")
    T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.957,"A second telescope sees the same curve",27,fontweight="bold"); T(.906,"The IHD line is fitted to Planck only. The Atacama Cosmology Telescope measured the same light from the ground, in finer detail.",14.5,"#D5DBEC"); q=J["planck_curves_against_act"]
    T(.030,"ACT against the Planck-only curves: \u03c7\u00b2 = %.1f for IHD and %.1f for \u039bCDM, for %d values.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-023."%(q["theory"]["chi2"],q["lcdm"]["chi2"],q["theory"]["values"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__":
    if sys.argv[1:]!=["draw"]: compute()
    draw(*points())
