"""IHD-CAL-036: the information fraction, measured.

Revision 17.3, sections 26 to 28:  Omega_I(Delta) = kappa_I F_I,  kappa_I = Delta^2/(1-Delta^2) = alpha_I/E^2,  F_I = 1 - (artanh Delta + Delta)/L_log,  and its exact complement 1 - Omega_I = Omega_m + Omega_r.
Revision 9.2, section 8:  the Gamma Energy Floor eps_I is stationary.  The IHD density is rho_I = eps_I F_I(Delta), so evolution enters only through F_I.
(1) Measured fraction: Omega_I = 1 - (omega_m (1+z)^3 + radiation) / h(z)^2, with h(z) from BAO along the line of sight or from clock galaxies.  Nothing about the information sector goes in.
(2) Measured density over the floor: rho_I/eps_I, with eps_I = (pi^2/4) L_hbar^2 u_gamma.  IHD requires rho_I/eps_I = F_I at every epoch.
(3) Joint fit: the level of the floor is freed in four redshift ranges, with DESI DR2, early-universe values and one supernova set.
Data: DESI DR2 (arXiv:2503.14738) and its early-universe prior (Appendix A), SDSS (arXiv:2007.08991), clock galaxies (IHD-CAL-029), Pantheon+, DES-Dovekie, Union3.  Survey curves: de_results.json from run_de_fit.py.
Run beside the IHD-CAL-021, 022 and 029 scripts and results, IHD-CAL-021_expansion_history.json and de_results.json.  Needs CC_COV and the supernova files.  Writes IHD-CAL-036_results.json, IHD-CAL-036_floor_by_epoch.csv (the numbers behind figure 2), IHD-CAL-036_fig1.png and IHD-CAL-036_fig2.png.
"""
import importlib.util,sys,os,json,numpy as np
from scipy.optimize import brentq,least_squares
from scipy.stats import chi2,norm
def load(n,f): s=importlib.util.spec_from_file_location(n,f); m=importlib.util.module_from_spec(s); sys.modules[n]=m; s.loader.exec_module(m); return m
S22=load("cal022","IHD-CAL-022_Supernovae.py"); C29=load("cal029","IHD-CAL-029_Clock_Galaxies.py"); M=C29.M; DE=S22.DE; camb=M.camb
EPS=M.CINF*M.LU/M.RHO100; HEPS=100*EPS**.5; L=M.L_HBAR; CK=299792.458   # floor in units of the critical density at 100 km/s/Mpc
F_I=lambda k:1-(lambda d:np.arctanh(d)+d)(np.sqrt(k/(1+k)))/L   # dressing, from kappa_I = Delta^2/(1-Delta^2)
SETS=(("Pantheon+","pantheonplus","#C3A6FF"),("DES-Dovekie","dovekie","#8FC2FF"),("Union3","union3","#FF8FA3")); EDGE=(0,.4,.8,1.5)
MEAN,ICOV=DE.CMB_MEAN,DE.CMB_ICOV; COV=np.linalg.inv(ICOV)
# matter + radiation (photons, neutrinos) from CAMB, h^2 units; matter shifts linearly with omega_bc
ZG=np.concatenate([[0],np.geomspace(1e-3,1100,3000)]); W0=(MEAN[1],MEAN[2]-MEAN[1]); _r=camb.get_background(M.base(*W0,.68)); _de=_r.get_Omega("de")*.68**2; NON=(_r.hubble_parameter(ZG)/100)**2-_de; non=lambda z,wbc:np.interp(z,ZG,NON)+(wbc-MEAN[2])*(1+np.asarray(z))**3
def early(wb,wbc): d=camb.get_background(M.base(wb,wbc-wb,.68)).get_derived_params(); return np.array([d["rdrag"],d["rstar"],d["zstar"]])
E0=early(MEAN[1],MEAN[2]); DB=(early(MEAN[1]+2e-4,MEAN[2])-early(MEAN[1]-2e-4,MEAN[2]))/4e-4; DC=(early(MEAN[1],MEAN[2]+2e-3)-early(MEAN[1],MEAN[2]-2e-3))/4e-3; horizon=lambda wb,wbc:E0+DB*(wb-MEAN[1])+DC*(wbc-MEAN[2])
def h2(z,wbc,level=1.):
    n=non(z,wbc); e=n+level*EPS
    for _ in range(40): e=n+level*EPS*F_I(EPS/e)
    return e
def landmarks():
    """The theory branch (IHD-CAL-021 best fit to Planck): master coordinate, fraction and named surfaces, past and future."""
    x=[b["x"] for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]; r=camb.get_background(M.base(*x[:3])); f=lambda z:(r.hubble_parameter(z)/100)**2-r.get_Omega("de")*x[2]**2; a=np.geomspace(1/12,60,6000); z=1/a-1; o=np.where(z>0,f(np.clip(z,0,None)),f(0)*a**-3.); e=o+EPS
    for _ in range(80): e=o+EPS*F_I(EPS/e)
    k=EPS/e; D=np.sqrt(k/(1+k)); W=k*F_I(k); q=-1-.5*np.gradient(np.log(e),np.log(a)); at=lambda y,v:float(np.interp(v,y,a)); inf=brentq(lambda d:d*d/(1-d*d)*F_I(d*d/(1-d*d))-1,.6,.8); t=np.concatenate([[0],np.cumsum(.5*(1/e[1:]**.5+1/e[:-1]**.5)*np.diff(np.log(a)))])*977.7922/100; now=np.interp(1,a,t)
    P=dict(speeds_up=at(-q,0),accessibility_inflection=at(D,3**-.5),equality=at(W,.5),balance=at(D,2**-.5)); return a,W,D,dict(today=dict(Omega_I=float(np.interp(1,a,W)),Delta=float(np.interp(1,a,D)),F_I=float(F_I(np.interp(1,a,k)))),fixed_point=dict(Delta=inf,F_I=float(F_I(inf**2/(1-inf**2)))),surfaces={n:dict(a=v,z=1/v-1,Omega_I=float(np.interp(v,a,W)),Delta=float(np.interp(v,a,D)),Gyr_from_now=float(np.interp(v,a,t)-now)) for n,v in P.items()})
def points():
    """Fraction and density over the floor from each direct measurement of h(z)."""
    out=[]; wb,wbc=MEAN[1],MEAN[2]; rd=E0[0]; sm=COV[2,2]**.5; srd=(np.array([DB[0],DC[0]])@COV[1:,1:]@np.array([DB[0],DC[0]]))**.5
    def add(src,z,h,s,rs=None):
        n=float(non(z,wbc)); H=lambda w,r:h*(rd/r if rs else 1); d=lambda v:np.array([1-n/v**2,(v**2-n)/EPS]); c=d(h); e=[(d(h+s)-d(h-s))/2]
        g=np.array([(np.array([1-(n+t*(1+z)**3)/(h*(1-(DC[0]*t/rd if rs else 0)))**2,((h*(1-(DC[0]*t/rd if rs else 0)))**2-n-t*(1+z)**3)/EPS])-c) for t in (sm,)])[0]; e=np.sqrt(e[0]**2+g**2); out.append(dict(source=src,z=float(z),h=float(h),fraction=float(c[0]),fraction_error=float(e[0]),density=float(c[1]),density_error=float(e[1]),predicted_fraction=float(1-n/h2(z,wbc)),predicted_density=float(F_I(EPS/h2(z,wbc)))))
    for m in json.load(open("IHD-CAL-021_expansion_history.json"))["measurements"]:
        if m["quantity"]=="DH": h=CK/(m["value"]*rd)/100; add(m["survey"],m["z"],h,h*.5*(m["minus"]+m["plus"])/m["value"],True)
    a,b=np.array(C29.A),np.array(C29.B); z=np.r_[a[:,0],b[:,0]]; H=np.r_[a[:,1],b[:,1]]/100; V=np.zeros((32,32)); V[:15,:15]=np.loadtxt(os.environ["CC_COV"])/1e4; V[15:,15:]=np.diag((.5*(b[:,2]+b[:,3])/100)**2)
    for lo,hi in ((0,.3),(.3,.5),(.5,.8),(.8,1.2),(1.2,2)): i=np.where((z>=lo)&(z<hi))[0]; t=np.sqrt(h2(z[i],wbc)); I=np.linalg.inv(V[np.ix_(i,i)]); g=t@I@t; v=t@I@H[i]/g; zz=float(np.average(z[i],weights=1/np.diag(V)[i])); q=float(np.sqrt(h2(zz,wbc))); add("Clock galaxies",zz,v*q,q/g**.5)
    return out
def joint(sn,free=True,same=False):
    z=np.concatenate([[0],np.geomspace(1e-3,2.6,500),np.geomspace(2.62,1100,1200)]); CB=np.linalg.cholesky(DE.BAO_ICOV).T; CC=np.linalg.cholesky(ICOV).T; S=DE.supernovae(sn) if sn else None
    if S is not None: CS=np.linalg.cholesky(S.icov).T; u=CS@np.ones(len(S.mag)); u/=np.linalg.norm(u)
    lev=lambda p:np.array([p[2]]*4 if same else p[2:6]) if free else np.ones(4)
    def res(p):
        wb,wbc=MEAN[1]+p[0]*1e-4,MEAN[2]+p[1]*1e-3; l=lev(p); H=100*np.sqrt(h2(z,wbc,l[np.searchsorted(EDGE,z,side="right")-1])); D=np.concatenate([[0],np.cumsum(.5*(1/H[1:]+1/H[:-1])*np.diff(z))])*CK; rd,rs,zs=horizon(wb,wbc); dm=np.interp(DE.BAO_Z,z,D); dh=CK/np.interp(DE.BAO_Z,z,H); th=np.where(DE.BAO_Q=="DM",dm,np.where(DE.BAO_Q=="DH",dh,(DE.BAO_Z*dm**2*dh)**(1/3)))/rd
        r=[CB@(DE.BAO_D-th),CC@(np.array([rs/np.interp(zs,z,D),wb,wbc])-MEAN)]
        if S is not None: d=CS@(S.mag-5*np.log10((1+S.zhel)*np.interp(S.zcmb,z,D))); r.append(d-u*(u@d))
        return np.concatenate(r)
    o=least_squares(res,np.r_[0,0,np.ones((1 if same else 4) if free else 0)],x_scale=1.,diff_step=1e-4); C=np.linalg.inv(o.jac.T@o.jac); k=slice(2,None); return dict(chi2=float(2*o.cost),level=o.x[k].tolist(),error=np.sqrt(np.diag(C))[k].tolist(),corr=(C[k,k]/np.sqrt(np.outer(np.diag(C)[k],np.diag(C)[k]))).tolist())
def table(J,name="IHD-CAL-036_floor_by_epoch.csv"):
    """Everything drawn in figure 2, as one table: rho_I/eps_I with one standard error, and the IHD value F_I(Delta) at the same redshift."""
    R=["kind,data,z_low,z_high,density_over_floor,error,ihd_F_I,corr_z<0.4,corr_0.4-0.8,corr_0.8-1.5,corr_z>1.5"]
    for p in J["points"]: R.append("measured point,%s,%.4f,%.4f,%.4f,%.4f,%.4f,,,,"%(p["source"],p["z"],p["z"],p["density"],p["density_error"],p["predicted_density"]))
    E=list(EDGE)+[2.6]
    for n,j in J["joint"].items():
        f=j["one_level"]; q=j["four_levels"]; R.append("one level (times F_I),DESI DR2 + %s,0,2.6,%.4f,%.4f,1,,,,"%(n,f["level"][0],f["error"][0]))
        for i in range(4): R.append("four levels (times F_I),DESI DR2 + %s,%.1f,%.1f,%.4f,%.4f,1,%s"%(n,E[i],E[i+1],q["level"][i],q["error"][i],",".join("%.3f"%v for v in q["corr"][i])))
    open(name,"w").write("\n".join(R)+"\n")
def compute():
    a,W,D,Lm=landmarks(); P=points(); J=dict(eps_I=EPS*M.RHO100,H_eps=HEPS,range_of_F_I=[Lm["fixed_point"]["F_I"],1.0],**Lm,points=P,summary=[])
    for s in ("DESI DR2","SDSS","Clock galaxies"): q=[p for p in P if p["source"]==s]; x=np.array([(p["fraction"]-p["predicted_fraction"])/p["fraction_error"] for p in q]); w=np.array([p["density_error"]**-2 for p in q]); v=np.array([p["density"]/p["predicted_density"] for p in q]); J["summary"].append(dict(source=s,values=len(q),chi2=float(x@x),p=float(chi2.sf(x@x,len(q))),mean_density_over_prediction=float((w*v).sum()/w.sum()),error=float(w.sum()**-.5)))
    J["joint"]={}; R=json.load(open("de_results.json"))["combinations"]
    for n,k,_ in (("No supernovae",None,""),)+SETS:
        f=[joint(k,False),joint(k,True,True),joint(k)]; d,e=f[0]["chi2"]-f[2]["chi2"],f[1]["chi2"]-f[2]["chi2"]; sig=lambda x,m:float(max(0,norm.isf(chi2.sf(x,m)/2))); J["joint"][n]=dict(floor=f[0],one_level=f[1],four_levels=f[2],sigma_four_levels_over_floor=sig(d,4),sigma_four_levels_over_one=sig(e,3))
    z=np.linspace(0,2.6,131); s=1/(1+z); J["survey_fits"]=dict(z=z.tolist())
    for n,_,_ in SETS: q=R["DESI + CMB + "+n]; w=q["w0wa"]; J["survey_fits"][n]=dict(density=((1-w["omega_m"]-9e-5)*(w["H0"]/HEPS)**2*s**(-3*(1+w["w0"]+w["wa"]))*np.exp(-3*w["wa"]*(1-s))).tolist(),w0=w["w0"],wa=w["wa"],sigma_over_ihd=q["sigma_w0wa_over_IHD"],sigma_over_lcdm=q["sigma_w0wa_over_LCDM"])
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-036_results.json","w"),indent=1); table(J); return dict(a=a,W=W,D=D),J
OR,MU,BG,FG,GN,BL,RO,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0","#8FC2FF","#FF8FA3","#C3A6FF"; STY={"DESI DR2":(BL,"o"),"SDSS":(RO,"s"),"Clock galaxies":(GN,"D")}
def head(plt,t,s,f): plt.rcParams["mathtext.fontset"]="dejavusans"; fig=plt.figure(figsize=(12,9.4)); T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.957,t,27,fontweight="bold"); T(.906,s,14.5,"#D5DBEC"); T(.033,f+"\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-036.",11.5,MU,linespacing=1.5); return fig
def draw_fraction(R,J,name="IHD-CAL-036_fig1.png"):
    plt=S22.style(); fig=head(plt,"The information fraction, measured","How much of the universe\u2019s energy budget is information, and how much is its complement, matter and radiation.","Points: 1 \u2212 $\\Omega_{\\mathrm{m}}$ \u2212 $\\Omega_{\\mathrm{r}}$ from the measured expansion rate, with early-universe values for matter and the sound horizon. Definitions: Revision 17.3."); ax=fig.add_axes([.092,.135,.878,.68]); a,W=R["a"],R["W"]; k=(a>.27)&(a<8)
    ax.fill_between(a[k],0,W[k],color=OR,alpha=.10,lw=0); ax.plot(a[k],W[k],color=OR,lw=4,zorder=3); ax.plot(a[k],1-W[k],color=MU,lw=2.2,ls=(0,(4,3)),zorder=2); ax.axvline(1,color="#4A5578",lw=1.4,zorder=0)
    for p in J["points"]: c,m=STY[p["source"]]; ax.errorbar(1/(1+p["z"])*{"SDSS":1.008,"DESI DR2":.992}.get(p["source"],1),p["fraction"],yerr=p["fraction_error"],fmt=m,color=c,ms=9.5 if m!="D" else 8,lw=2.2,mec=BG,mew=.8,zorder=5 if m!="D" else 4)
    N=J["surfaces"]; z=lambda n:"z = %.2f"%N[n]["z"]
    for n,t,y,ha,dx,top in (("speeds_up","Expansion speeds up\n"+z("speeds_up"),.575,"right",.985,.62),("equality","Half information, half matter\n"+z("equality"),.945,"left",1.03,.99),("balance","Information\u2013Geometry Balance\n$\\kappa_{\\mathrm{I}}$ = 1, %.0f billion years ahead"%N["balance"]["Gyr_from_now"],.60,"left",1.03,N["balance"]["Omega_I"])):
        v=N[n]; ax.plot([v["a"]]*2,[0,top],color="#6B779C",lw=1.2,ls=(0,(2,3)),zorder=1); ax.plot(v["a"],v["Omega_I"],"o",ms=9,mfc=BG,mec=OR,mew=2.4,zorder=6); ax.text(v["a"]*dx,y,t,color=FG,fontsize=12.5,ha=ha,va="center",linespacing=1.35,zorder=4,**({} if n=="balance" else dict(bbox=dict(fc=BG,ec="none",pad=1.5))))
    T=J["today"]; ax.plot(1,T["Omega_I"],"*",ms=26,color=OR,mec=BG,mew=1.2,zorder=7); ax.text(1.05,T["Omega_I"]-.045,"Today: $\\Omega_{\\mathrm{I}}$ = %.3f, $\\Delta$ = %.3f"%(T["Omega_I"],T["Delta"]),color=OR,fontweight="bold",va="center"); ax.text(4.0,.915,"Information, $\\Omega_{\\mathrm{I}}=\\kappa_{\\mathrm{I}}\\,F_{\\mathrm{I}}(\\Delta)$",color=OR,fontweight="bold",ha="center",va="center"); ax.text(4.0,.105,"Complement, $\\Omega_{\\mathrm{m}}+\\Omega_{\\mathrm{r}}$",color=MU,fontweight="bold",ha="center",va="center")
    for i,(s,(c,m)) in enumerate(STY.items()): ax.plot(3.05,.44-.065*i,m,color=c,ms=10); ax.text(3.2,.44-.065*i,s,color=c,fontweight="bold",va="center")
    ax.set_xscale("log"); ax.set_xlim(.285,7.2); ax.axhline(0,color="#6B779C",lw=1); ax.set_ylim(-.085,1.02); ax.set_xticks([1/3,.5,1,2,4],["a third","half","today","twice","4 times"]); ax.minorticks_off(); ax.set_yticks([0,.25,.5,.75,1],["0","0.25","0.5","0.75","1"]); ax.set_xlabel("Size of the universe"); ax.set_ylabel("Fraction of the total energy density"); q=ax.twiny(); q.set_xscale("log"); q.set_xlim(ax.get_xlim()); q.minorticks_off(); d=[.4,.5,.6,.7]; q.set_xticks([float(np.interp(v,R["D"],a)) for v in d],["%.1f"%v for v in d]); q.set_xlabel("Master coordinate \u0394 (ends at %.3f)"%J["fixed_point"]["Delta"],labelpad=8); q.spines["top"].set_visible(True); q.spines["top"].set_color("#6B779C"); [q.spines[s].set_visible(False) for s in ("left","right","bottom")]; fig.savefig(name,dpi=250); plt.close(fig)
def draw_floor(R,J,name="IHD-CAL-036_fig2.png"):
    plt=S22.style(); fig=head(plt,"Does the floor hold at every epoch?","The information density divided by the Gamma Energy Floor. IHD keeps it between %.3f and 1 for all time."%J["range_of_F_I"][0],"Boxes: floor level freed in four ranges, DESI DR2 + early-universe values + Pantheon+. Dashed: the surveys\u2019 own two-parameter fits (w\u2080, w\u2090)."); ax=fig.add_axes([.092,.135,.878,.72]); z=np.linspace(0,2.6,200)
    ax.axhspan(J["range_of_F_I"][0],1,color=OR,alpha=.35,lw=0); ax.plot(z,F_I(EPS/h2(z,MEAN[2])),color=OR,lw=3.6,zorder=4)
    f=J["joint"]["Pantheon+"]["four_levels"]; E=list(EDGE)+[2.6]
    for i in range(4): m=.5*(E[i]+E[i+1]); g=float(F_I(EPS/h2(m,MEAN[2]))); ax.fill_between(E[i:i+2],(f["level"][i]-f["error"][i])*g,(f["level"][i]+f["error"][i])*g,color=FG,alpha=.17,lw=0,zorder=1); ax.plot(E[i:i+2],[f["level"][i]*g]*2,color=FG,lw=1.8,alpha=.75,zorder=2)
    for n,_,c in SETS: ax.plot(J["survey_fits"]["z"],J["survey_fits"][n]["density"],color=c,lw=2.2,ls=(0,(4,3)),zorder=3)
    for p in J["points"]:
        if p["source"]!="Clock galaxies": c,m=STY[p["source"]]; ax.errorbar(p["z"]+(.012 if m=="s" else -.012),p["density"],yerr=p["density_error"],fmt=m,color=c,ms=10.5,lw=2.4,mec=BG,mew=.8,zorder=6)
    ax.set_xlim(0,2.6); ax.axhline(0,color="#4A5578",lw=1,zorder=0); ax.set_ylim(-.75,2.05); ax.set_yticks([-.5,0,.5,1,1.5,2],["\u22120.5","0","0.5","1","1.5","2"]); ax.set_xticks([0,.5,1,1.5,2,2.5]); ax.set_xlabel("Redshift z   (today \u2192 past)"); ax.set_ylabel("Information density / Gamma Energy Floor"); return fig,ax,name,plt
def draw(R,J):
    draw_fraction(R,J); fig,ax,name,plt=draw_floor(R,J); ax.text(1.62,1.085,"IHD: $\\rho_{\\mathrm{I}}\\,/\\,\\epsilon_{\\mathrm{I}}=F_{\\mathrm{I}}(\\Delta)$",color=OR,fontweight="bold",fontsize=16,va="center",bbox=dict(fc=BG,ec="none",pad=2),zorder=8)
    for i,(s,c,m) in enumerate((("DESI DR2",BL,"o"),("SDSS",RO,"s"))): ax.plot(.07,1.93-.10*i,m,color=c,ms=10.5); ax.text(.12,1.93-.10*i,s,color=c,fontweight="bold",va="center")
    for i,(n,_,c) in enumerate(SETS): ax.plot([.52,.62],[1.93-.10*i]*2,color=c,lw=2.4,ls=(0,(3,2))); ax.text(.65,1.93-.10*i,"DESI + "+n,color=c,va="center")
    fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps({k:v for k,v in a[1].items() if k!="survey_fits"}))
