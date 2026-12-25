"""IHD-CAL-054: what the Euclid space telescope should see, written down before its cosmology results.

Euclid opened its first data release on 12 November 2026.  The maps needed for cosmology are announced for 16 June 2027.  Euclid's galaxies lie between redshift 0.9 and 1.8, where IHD-CAL-036 found the floor least well measured.
Three numbers per redshift bin, from the IHD curve that Planck alone sets (IHD-CAL-021), nothing adjusted:
  - D_M / r_d, the distance across the sky in units of the sound horizon;
  - D_H / r_d = c / (H r_d), the distance along the line of sight in the same unit;
  - f sigma_8, how fast structure grows.
Expected errors: a Fisher forecast made here, with the galaxy densities, biases and four bins of Euclid Collaboration: Blanchard et al. 2020 (arXiv:1910.09273, Table 3), for 1,900 square degrees (first release) and 14,000 (full survey).
  - distances: only the ripples left by sound count, smoothed by large-scale motions, half of which reconstruction removes; redshift errors 0.001 (1 + z);
  - growth: the shape of the power spectrum up to k = 0.2 h/Mpc, with distances, bias and random motions left open.
Real errors can be larger, since the measured density of usable galaxies is not yet public.
Floor column: the error on rho_I / eps_I that D_H / r_d alone allows, 2 sigma_H / (H Omega_I(z)).
Dashed line: the changing two-number fit to DESI DR2, early-universe values and Pantheon+ from IHD-CAL-036, carried to the same bins.  It stands for a floor that does not hold.
Run beside the IHD-CAL-021, 022, 025, 036 and 044 scripts and results.  Writes IHD-CAL-054_results.json and IHD-CAL-054_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from scipy.ndimage import gaussian_filter1d
def load(k,f): s=importlib.util.spec_from_file_location(k,f); m=importlib.util.module_from_spec(s); sys.modules[k]=m; s.loader.exec_module(m); return m
S44=load("cal044","IHD-CAL-044_Do_Waves_Fade_Like_Light.py"); S22=S44.S22; M=S22.M; C=299792.458
BINS=((.9,1.1,6.86e-4,1.46),(1.1,1.3,5.58e-4,1.61),(1.3,1.5,4.21e-4,1.75),(1.5,1.8,2.61e-4,1.90)); AREA=dict(first_release=1900.,full_survey=14000.)
ZZ=np.concatenate([[0.],np.linspace(.05,2.2,44)])
def ihd(x):
    p=M.params("ihd",*x); p.set_matter_power(redshifts=sorted(ZZ)[::-1],kmax=5.); p.NonLinear=M.camb.model.NonLinear_none; return M.camb.get_results(p)
def forecast(r,z0,z1,n,b,area):
    h=r.Params.H0/100; z=(z0+z1)/2; k=np.geomspace(1e-3,1.,3000); PK=r.get_matter_power_interpolator(nonlinear=False); p=lambda q:PK.P(z,q); lin=p(k); H=float(r.hubble_parameter(z)); f=float(np.interp(z,ZZ,np.array(r.get_fsigma8())[::-1])/np.interp(z,ZZ,np.array(r.get_sigma8())[::-1])); s8=float(np.interp(z,ZZ,np.array(r.get_sigma8())[::-1]))
    d=lambda q:float(r.comoving_radial_distance(q))*h; V=area*(np.pi/180)**2/3*(d(z1)**3-d(z0)**3); mu,w=np.polynomial.legendre.leggauss(24); mu,w=(mu+1)/2,w/2; K,MU=np.meshgrid(k,mu,indexing="ij")
    # smooth part: Eisenstein and Hu 1998 without wiggles, times a slowly varying correction
    om=r.Params.omegam*h*h; ob=r.Params.ombh2; T=2.7255/2.7; s=44.5*np.log(9.83/om)/np.sqrt(1+10*ob**.75); a=1-.328*np.log(431*om)*ob/om+.38*np.log(22.3*om)*(ob/om)**2; G=om/h*(a+(1-a)/(1+(.43*k*h*s)**4)); q=k*T**2/G; L0=np.log(2*np.e+1.8*q); t=L0/(L0+(14.2+731/(1+62.5*q))*q*q); nw=k**r.Params.InitPower.ns*t*t; R=np.log(lin/nw); sm=nw*np.exp(gaussian_filter1d(R,.25/np.log(k[1]/k[0]),mode="nearest")); osc=lambda q:np.interp(q,k,lin/sm-1)
    S=np.sqrt(np.trapezoid(lin,k)/(3*np.pi**2)); sz=C*.001*(1+z)/H*h; rec=.5; dv=k**2*np.gradient(k); dv=dv[:,None]*w[None,:]
    kais=(b+f*MU**2)**2*np.exp(-(K*MU*sz)**2); P=sm[:,None]*kais; eff=(n*P/(1+n*P))**2; damp=np.exp(-.5*K**2*((1-MU**2)*(rec*S)**2+MU**2*(rec*(1+f)*S)**2)); o=lambda ap,al:osc(K*np.sqrt(MU**2/al**2+(1-MU**2)/ap**2)); e=1e-3; use=(k<.5)[:,None]
    D=[(o(1+e,1)-o(1-e,1))/(2*e)*damp,(o(1,1+e)-o(1,1-e))/(2*e)*damp]; F=np.array([[(V/(4*np.pi**2)*eff*dv*use*x*y).sum() for y in D] for x in D]); cov=np.linalg.inv(F)
    # growth: full shape, five free numbers
    def full(t):
        ap,al,B,g,sp=t; q=K*np.sqrt(MU**2/al**2+(1-MU**2)/ap**2); m=MU/al/np.sqrt(MU**2/al**2+(1-MU**2)/ap**2); return np.log(np.interp(q,k,lin)*(B+g*m**2)**2/(ap**2*al)/(1+(q*m*sp)**2))
    t0=np.array([1,1,b,f,4.]); J=[]
    for i in range(5): u=np.zeros(5); u[i]=2e-3*t0[i]; J.append((full(t0+u)-full(t0-u))/(4e-3*t0[i]))
    use=(k<.2)[:,None]; F=np.array([[(V/(4*np.pi**2)*eff*dv*use*x*y).sum() for y in J] for x in J]); g=float(np.sqrt(np.linalg.inv(F)[3,3]))/f
    return dict(volume_Gpc3_h3=V/1e9,across=float(cov[0,0]**.5),along=float(cov[1,1]**.5),correlation=float(cov[0,1]/np.sqrt(cov[0,0]*cov[1,1])),growth=g)
def compute():
    x=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]["x"][:6]; r=ihd(x); rd=float(r.get_derived_params()["rdrag"]); fs=np.array(r.get_fsigma8())[::-1]; dm=lambda q,z:float(q.comoving_radial_distance(z)); W0=float(1-r.Params.omegam); J=dict(written="2026-12-25",r_d=rd,H0=float(r.Params.H0),areas=AREA,bins=[])
    var=[]
    for i,dx in ((0,1.1e-4),(1,.0006*.6789**2),(2,3e-4)): y=list(x); y[i]+=dx; q=ihd(y); var.append((q,float(q.get_derived_params()["rdrag"])))
    w=json.load(open("de_results.json"))["combinations"]["DESI + CMB + Pantheon+"]["w0wa"]; p=M.base(w["x"][0],w["x"][1],w["x"][2],*x[3:5]); p.set_dark_energy(w=w["w0"],wa=w["wa"],dark_energy_model="ppf"); p.set_matter_power(redshifts=sorted(ZZ)[::-1],kmax=5.); p.NonLinear=M.camb.model.NonLinear_none; v2=M.camb.get_results(p); d2=float(v2.get_derived_params()["rdrag"]); f2=np.array(v2.get_fsigma8())[::-1]; J["moving_floor"]=dict(w0=w["w0"],wa=w["wa"],H0=w["H0"],omega_m=w["omega_m"])
    for z0,z1,n,b in BINS:
        z=(z0+z1)/2; H=float(r.hubble_parameter(z)); v=dict(D_M=dm(r,z)/rd,D_H=C/H/rd,f_sigma8=float(np.interp(z,ZZ,fs))); s=lambda f:float(np.sqrt(sum(f(q,d)**2 for q,d in var))); u=dict(D_M=s(lambda q,d:dm(q,z)/d-v["D_M"]),D_H=s(lambda q,d:C/float(q.hubble_parameter(z))/d-v["D_H"]),f_sigma8=s(lambda q,d:float(np.interp(z,ZZ,np.array(q.get_fsigma8())[::-1]))-v["f_sigma8"])); wi=1-r.Params.omegam*(1+z)**3*(J["H0"]/H)**2-(r.get_Omega("photon")*(1+z)**4*(J["H0"]/H)**2); E={k:forecast(r,z0,z1,n,b,a) for k,a in AREA.items()}
        alt=dict(D_M=dm(v2,z)/d2/v["D_M"]-1,D_H=C/float(v2.hubble_parameter(z))/d2/v["D_H"]-1,f_sigma8=float(np.interp(z,ZZ,f2))/v["f_sigma8"]-1)
        J["bins"].append(dict(low=z0,high=z1,z=z,predicted=v,uncertainty_from_planck=u,information_fraction=float(wi),expected_error=E,moving_floor_shift=alt,floor_error={k:2*e["along"]/float(wi) for k,e in E.items()}))
    # how clearly each survey would tell the moving floor from the IHD curve, distances and growth together
    J["separation_sigma"]={}
    for k in AREA:
        q=0
        for b in J["bins"]: e=b["expected_error"][k]; s=b["moving_floor_shift"]; c=np.array([[e["across"]**2,e["correlation"]*e["across"]*e["along"]],[e["correlation"]*e["across"]*e["along"],e["along"]**2]]); u=np.array([s["D_M"],s["D_H"]]); q+=u@np.linalg.solve(c,u)+(s["f_sigma8"]/e["growth"])**2
        J["separation_sigma"][k]=float(np.sqrt(q))
    DE=S22.DE; T=[]
    e=np.sqrt(np.diag(np.linalg.inv(DE.BAO_ICOV)))
    for z,d,k,s in zip(DE.BAO_Z,DE.BAO_D,DE.BAO_Q,e):
        if k in ("DM","DH"): y=dm(r,z)/rd if k=="DM" else C/float(r.hubble_parameter(z))/rd; T.append(dict(z=float(z),quantity="D_M" if k=="DM" else "D_H",shift=float(d/y-1),error=float(s/y)))
    G=json.load(open("IHD-CAL-025_results.json")); T+=[dict(z=g["z"],quantity="f_sigma8",shift=g["fsigma8"]/g["ihd"]-1,error=(g["minus"]+g["plus"])/2/g["ihd"]) for g in G["sdss"]+G["desi_dr1"]]; J["measured_so_far"]=T
    json.dump(J,open("IHD-CAL-054_results.json","w"),indent=1); z=np.linspace(.6,2.1,80); g=lambda a,b:a/b-1; return dict(z=z,D_M=np.array([g(dm(v2,q)/d2,dm(r,q)/rd) for q in z]),D_H=np.array([g(float(r.hubble_parameter(q))*rd,float(v2.hubble_parameter(q))*d2) for q in z]),f_sigma8=g(np.interp(z,ZZ,f2),np.interp(z,ZZ,fs))),J
def draw(R,J,name="IHD-CAL-054_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL,GN,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#7FE0B0","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); row=(("D_M","across","Distance across the sky","D$_M$ / r$_d$",.075,.619,"%.2f"),("D_H","along","Distance along the line of sight","D$_H$ / r$_d$",.11,.377,"%.2f"),("f_sigma8","growth","Growth of structure","f $\\sigma_8$",.36,.135,"%.3f"))
    for q,e,t,sy,lim,y0,fm in row:
        ax=fig.add_axes([.085,y0,.885,.212]); ax.axhline(0,color=OR,lw=4,zorder=3); ax.plot(R["z"],100*R[q],color=RO,lw=2.6,ls=(0,(5,3)),zorder=4)
        for p in J["measured_so_far"]:
            if p["quantity"]==q and .62<p["z"]<2.08: ax.errorbar(p["z"],100*p["shift"],yerr=100*p["error"],fmt="o",color=BL,ms=8,mec=BG,lw=2.2,zorder=5)
        for b in J["bins"]:
            a=b["expected_error"]; x0,x1=b["low"]+.006,b["high"]-.006
            for k,c,al in (("first_release",MU,.20),("full_survey",OR,.55)): s=100*a[k][e]; ax.fill_between([x0,x1],-s,s,color=c,alpha=al,lw=0,zorder=2)
            ax.text(b["z"],-86*lim,fm%b["predicted"][q],color=FG,fontweight="bold",ha="center",va="center",fontsize=14,zorder=6)
        ax.set_xlim(.62,2.05); ax.set_ylim(-100*lim,100*lim); ax.set_yticks([-5,0,5] if lim<.09 else [-10,0,10] if lim<.2 else [-20,0,20],["\u2212%d%%"%(5 if lim<.09 else 10 if lim<.2 else 20),"IHD","+%d%%"%(5 if lim<.09 else 10 if lim<.2 else 20)]); ax.text(2.04,80*lim,t,color=FG,fontweight="bold",ha="right",va="center",fontsize=14.5); ax.text(.635,-86*lim,sy+" predicted:",color=MU,va="center",fontsize=12.5); ax.set_xticks([.8,1,1.2,1.4,1.6,1.8,2]); 
        if q!="f_sigma8": ax.set_xticklabels([])
        else: ax.set_xlabel("Redshift z   (farther \u2192)")
        if q=="D_M":
            u=79*lim; ax.fill_between([.635,.665],u-.9,u+.9,color=OR,alpha=.6,lw=0); ax.text(.675,u,"Euclid, full survey",color=OR,va="center",fontweight="bold",fontsize=12.5); ax.fill_between([.905,.935],u-.9,u+.9,color=MU,alpha=.35,lw=0); ax.text(.945,u,"First release",color=MU,va="center",fontweight="bold",fontsize=12.5); ax.plot(1.135,u,"o",color=BL,ms=8); ax.text(1.155,u,"Measured so far",color=BL,va="center",fontweight="bold",fontsize=12.5); ax.plot([1.375,1.425],[u,u],color=RO,lw=2.6,ls=(0,(5,3))); ax.text(1.435,u,"If the floor moves",color=RO,va="center",fontweight="bold",fontsize=12.5)
    s=J["separation_sigma"]; T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"What Euclid should see",27,fontweight="bold"); T(.906,"Twelve numbers from the IHD curve, written down on 25 December 2026. Euclid\u2019s cosmology results are due in June 2027.",14.5,"#D5DBEC"); T(.033,"Boxes: the error we expect in each bin. If the floor moves as the dashed line does, the first release would show it at about %.0f\u03c3, the full survey at %.0f\u03c3.\nJohn Kyle Gregory, Information Horizon Dynamics. Forecast errors after Euclid Collaboration 2020. Points: DESI DR2, SDSS, DESI DR1. IHD-CAL-054."%(s["first_release"],s["full_survey"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
