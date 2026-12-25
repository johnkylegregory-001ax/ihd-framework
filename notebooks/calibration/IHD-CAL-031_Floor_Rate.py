"""IHD-CAL-031: today's expansion rate from the energy floor, with no distance ladder, no sound horizon and no CMB fit.

The floor alone sets a rate, H_eps = sqrt(8 pi G eps_I / 3 c^2), with eps_I = (pi^2/4) L_hbar^2 u_gamma (Revisions 15.3 and 15.5, IHD-CAL-018).
A survey that measures only the shape of the expansion gives Omega_m0.  Flatness then gives alpha_I(Omega_m0), and H0 = H_eps / sqrt(alpha_I).
BAO: the product H0 r_d is left free.  Supernovae: the absolute magnitude is left free.  So neither uses a length or brightness calibration.
Second test: the floor coefficient c is freed and measured from DESI DR2 with a rate that owes nothing to the floor (clock galaxies, IHD-CAL-029, or the nearby value).
Run beside IHD-CAL-017_BAO.py, the IHD-CAL-021 and IHD-CAL-022 scripts and results, and IHD-CAL-029_Clock_Galaxies.py.  Needs BAO_DATA, CC_COV and the supernova files.
Writes IHD-CAL-031_results.json and IHD-CAL-031_fig1.png.
"""
import importlib.util,sys,os,json,numpy as np
def load(n,f): s=importlib.util.spec_from_file_location(n,f); m=importlib.util.module_from_spec(s); sys.modules[n]=m; s.loader.exec_module(m); return m
K=load("cal017","IHD-CAL-017_BAO.py"); S22=load("cal022","IHD-CAL-022_Supernovae.py"); C29=load("cal029","IHD-CAL-029_Clock_Galaxies.py"); DE=S22.DE
CINF=np.pi**2/4; EPS=CINF*K.L_HBAR**2*K.U_GAMMA; HEPS=100*np.sqrt(EPS/K.RHO100); NEAR=(73.50,.81)
OM=np.linspace(.20,.48,281); AL=np.array([K.alpha_of(o,K.L_HBAR) for o in OM]); H0=HEPS/np.sqrt(AL)
def bao(s,E):
    """chi2(Omega_m) with H0 r_d profiled out."""
    hr=np.linspace(85,118,1321); return np.array([s.chi2(E,o,K.CK/100/hr).min() for o in OM])
def sn(S,E):
    """chi2(Omega_m) with the absolute magnitude profiled out."""
    z=np.concatenate([[0],np.geomspace(1e-3,2.6,400)]); w=S.icov.sum(0); W=w.sum(); out=[]
    for o in OM: r=S.mag-5*np.log10((1+S.zhel)*np.interp(S.zcmb,z,K.dist(E,o,z)[0])); out.append(r@S.icov@r-(w@r)**2/W)
    return np.array(out)
def interval(x,c):
    """Best value and the two points where chi2 rises by 1."""
    f=np.linspace(x[0],x[-1],60001); q=np.interp(f,x,c-c.min()) if len(x)>2000 else __import__("scipy.interpolate",fromlist=["x"]).CubicSpline(x,c-c.min())(f); i=q.argmin(); q=q-q[i]; k=np.where(q<=1)[0]; return float(f[i]),float(f[i]-f[k[0]]),float(f[k[-1]]-f[i])
def compute():
    near=((H0-NEAR[0])/NEAR[1])**2; ref=json.load(open("IHD-CAL-027_results.json"))["prediction"]["H0"]; Q={n:K.Survey(n) for n in ("SDSS","DESI DR2")}; X={}; J=dict(c=CINF,eps_I=EPS,H_eps=HEPS,H0_at_planck_only=ref,Omega_m_for_nearby_H0=float(np.interp(NEAR[0],H0,OM)),probes=[]); X["SDSS"]=(bao(Q["SDSS"],K.E_ihd),Q["SDSS"].n); X["DESI DR2"]=(bao(Q["DESI DR2"],K.E_ihd),Q["DESI DR2"].n)
    for k,n in S22.SETS: S=DE.supernovae(k); X[n]=(sn(S,K.E_ihd),len(S.mag))
    X["DESI DR2 + Pantheon+"]=(X["DESI DR2"][0]+X["Pantheon+"][0],X["DESI DR2"][1]+X["Pantheon+"][1])
    for n,(c,N) in X.items():
        o,h=interval(OM,c),interval(H0,c); at=lambda v:float(np.interp(v,H0,c)-c.min()); J["probes"].append(dict(data=n,values=N,Omega_m=o,H0=h,chi2=float(c.min()),sigma_from_ihd=float(np.sqrt(max(at(ref),0))),sigma_from_nearby=float(np.sqrt(max((c+near).min()-c.min(),0)))))
    # floor coefficient left free: c = alpha_I(Omega_m) rho_crit(H0) / (L^2 u_gamma), so c = CINF (H0/H_floor)^2
    a=np.array(C29.A); b=np.array(C29.B); z=np.r_[a[:,0],b[:,0]]; H=np.r_[a[:,1],b[:,1]]; V=np.zeros((32,32)); V[:15,:15]=np.loadtxt(os.environ["CC_COV"]); h=67.9*K.E_ihd(.3075,b[:,0]); V[15:,15:]=np.diag(np.where(b[:,1]>h,b[:,2],b[:,3])**2); I=np.linalg.inv(V); hs=np.linspace(55,85,601); E=np.array([K.E_ihd(o,z) for o in OM]); cc=np.array([[(H-v*e)@I@(H-v*e) for v in hs] for e in E]); G=CINF*(hs[None]/H0[:,None])**2; J["free_floor"]=[]
    for lab,t in (("DESI DR2 + clock galaxies",cc),("DESI DR2 + nearby value",np.broadcast_to(((hs-NEAR[0])/NEAR[1])**2,cc.shape))):
        T=X["DESI DR2"][0][:,None]+t; g=np.linspace(1.7,3.6,381); e=np.array([T[(G>=u-.005)&(G<u+.005)].min(initial=1e9) for u in g]); m=e<1e8; w=np.exp(-.5*(T-T.min())); mu=(w*G).sum()/w.sum(); sd=(((G-mu)**2*w).sum()/w.sum())**.5; J["free_floor"].append(dict(data=lab,c=float(mu),error=float(sd),sigma_from_pi2_4=float(np.sqrt(max(np.interp(CINF,g[m],e[m])-T.min(),0)))))
    json.dump(J,open("IHD-CAL-031_results.json","w"),indent=1); return dict(X=X),J
def draw(R,J,name="IHD-CAL-031_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN,BL,RO,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3","#C3A6FF"; sty={"SDSS":(RO,"s"),"DESI DR2":(BL,"o"),"Pantheon+":("#DCE4F7","D"),"Union3":(VI,"D"),"DES-SN5YR":(VI,"^"),"DES, recalibrated":(VI,"v"),"DESI DR2 + Pantheon+":(FG,"*")}
    P={p["data"]:p for p in J["probes"]}; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.545,.888,.265]); bx=fig.add_axes([.27,.135,.70,.315]); ax.axhspan(NEAR[0]-NEAR[1],NEAR[0]+NEAR[1],color=GN,alpha=.35,lw=0); ax.plot(OM,H0,color=OR,lw=3.4,zorder=2)
    for n,dy in (("SDSS",0),("DESI DR2",0),("Pantheon+",0)):
        c,m=sty[n]; o,h=P[n]["Omega_m"],P[n]["H0"]; ax.errorbar(o[0],h[0],xerr=[[o[1]],[o[2]]],yerr=[[h[1]],[h[2]]],fmt=m,color=c,ms=11,lw=2.2,mec=BG,mew=.8,zorder=5); ax.text(o[0]+(.004 if n!="DESI DR2" else -.004),h[0]-(1.75 if n!="DESI DR2" else -1.4),n,color=c,ha="left" if n!="DESI DR2" else "right",va="center",fontweight="bold")
    v=J["Omega_m_for_nearby_H0"]; ax.plot([v,v],[62,NEAR[0]],color=GN,lw=1.8,ls=(0,(4,3)),zorder=1); ax.text(v-.004,64.2,"The nearby rate would need %.2f"%v,color=GN,ha="right",va="center",fontweight="bold"); ax.text(.243,73.5,"Measured nearby: 73.5",color=GN,va="center",fontweight="bold"); ax.text(.359,68.6,"Rate set by the IHD floor",color=OR,va="center",ha="left",fontweight="bold")
    ax.set_xlim(.24,.45); ax.set_xticks([.25,.3,.35,.4,.45]); ax.set_ylim(63,76); ax.set_yticks([65,70,75]); ax.set_ylabel("Expansion rate today, H\u2080\n(km/s/Mpc)"); ax.set_xlabel("Total matter fraction today, \u03a9\u2098  (from the shape of the expansion alone)"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True)
    q=ax.twiny(); q.set_xlim(ax.get_xlim()); t=[.75,.7,.65,.6,.55]; q.set_xticks([1-9e-5-v for v in t],["%.2f"%v for v in t]); q.set_xlabel("Information fraction today, $\\Omega_{\\mathrm{I}0}=1-\\Omega_{\\mathrm{m}0}-\\Omega_{\\mathrm{r}0}$",labelpad=8); q.spines["top"].set_visible(True); q.spines["top"].set_color("#6B779C"); [q.spines[k].set_visible(False) for k in ("left","right","bottom")]; plt.rcParams["mathtext.fontset"]="dejavusans"
    bx.axvspan(NEAR[0]-NEAR[1],NEAR[0]+NEAR[1],color=GN,alpha=.35,lw=0); bx.axvline(J["H0_at_planck_only"],color=OR,lw=3,zorder=1); L=[]; y=0
    for p in J["probes"]:
        c,m=sty[p["data"]]; y-=.35 if p["data"] in("Pantheon+","DESI DR2 + Pantheon+") else 0; bx.errorbar(p["H0"][0],y,xerr=[[p["H0"][1]],[p["H0"][2]]],fmt=m,color=c,ms=14 if m=="*" else 9.5,lw=2.6,zorder=4); L.append((y,p["data"])); bx.text(78.9,y,"%.1f  +%.1f \u2212%.1f"%(p["H0"][0],p["H0"][2],p["H0"][1]),color=c,ha="right",va="center"); y-=1
    bx.set_yticks([a for a,_ in L],[b for _,b in L]); bx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=13); bx.spines["left"].set_visible(False); bx.set_ylim(y+.45,.6); bx.set_xlim(63,79); bx.set_xlabel("H\u2080 from the floor and each survey\u2019s shape (km/s/Mpc)"); bx.text(J["H0_at_planck_only"],.66,"IHD from Planck: 67.9",color=OR,ha="center",va="bottom",fontweight="bold",fontsize=12.5); bx.text(NEAR[0],.66,"Nearby: 73.5",color=GN,ha="center",va="bottom",fontweight="bold",fontsize=12.5)
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"The floor sets the rate",27,fontweight="bold"); T(.906,"The energy floor and the shape of the expansion give today\u2019s rate, with no distance ladder and no fit to the oldest light.",14.5,"#D5DBEC")
    T(.033,"Floor held at \u03c0\u00b2/4, a value chosen after earlier Planck and DESI results.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-031.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
