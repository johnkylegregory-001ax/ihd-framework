"""IHD-CAL-042: one ruler across the sky, from the oldest light to nearby galaxies.

Sound waves in the young universe left one length, the sound horizon r_d.  It is seen as an angle on the sky, theta(z) = r_d / D_M(z), in the oldest light and in galaxy maps.
The IHD curve is the best fit to Planck 2018 with c = pi^2/4 (IHD-CAL-021), so the oldest light sets it.  The galaxy maps are the comparison.
Data: Planck 2018, 100 theta* = 1.04110 +- 0.00031 (arXiv:1807.06209); DESI DR2 (arXiv:2503.14738); SDSS (arXiv:2007.08991); DES Y6 imaging, D_M/r_d = 19.51 +- 0.41 at z = 0.851 (arXiv:2402.10696).
The oldest light shows the sound horizon at last scattering, r*, 1.8 percent shorter than r_d; its angle is scaled by r_d/r* to compare the same length.
Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results and IHD-CAL-021_expansion_history.json.  Writes IHD-CAL-042_results.json and IHD-CAL-042_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from scipy.stats import chi2
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
M=S22.M; DEG=180/np.pi; PLANCK=(1.04110e-2,.00031e-2); MOON=.52
def compute():
    x=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]["x"]; p=M.base(*x[:6]); d=M.camb.dark_energy.DarkEnergyPPF(); d.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=d; r=M.camb.get_background(p); q=r.get_derived_params(); rd,rs,zs=q["rdrag"],q["rstar"],q["zstar"]; th=lambda z:DEG*rd/r.comoving_radial_distance(z); P=[]
    def add(sv,z,v,e): P.append(dict(survey=sv,z=float(z),D_M_over_r_d=float(v),error=float(e),angle=float(DEG/v),angle_error=float(DEG*e/v**2),ihd_angle=float(th(z)),pull=float((DEG/v-th(z))/(DEG*e/v**2))))
    for m in json.load(open("IHD-CAL-021_expansion_history.json"))["measurements"]:
        if m["quantity"]=="DM": add(m["survey"],m["z"],m["value"],.5*(m["minus"]+m["plus"]))
    add("DES Y6",.851,19.51,.41); a=PLANCK[0]*DEG; J=dict(r_d=rd,r_star=rs,z_star=zs,oldest_light=dict(angle=a,error=PLANCK[1]*DEG,ihd_angle=float(q["thetastar"]/100*DEG),scaled_angle=a*rd/rs,scaled_error=PLANCK[1]*DEG*rd/rs,ihd_scaled=float(th(zs))),points=P,summary=[]); z=np.geomspace(.2,1500,500)
    for n in ("DESI DR2","SDSS","DES Y6"): v=np.array([p["pull"] for p in P if p["survey"]==n]); w=np.array([(p["error"]/p["D_M_over_r_d"])**-2 for p in P if p["survey"]==n]); g=np.array([p["angle"]/p["ihd_angle"] for p in P if p["survey"]==n]); J["summary"].append(dict(survey=n,values=len(v),chi2=float(v@v),p=float(chi2.sf(v@v,len(v))),mean_ratio=float((w*g).sum()/w.sum()),error=float(w.sum()**-.5)))
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-042_results.json","w"),indent=1); return dict(z=z,th=np.array([th(v) for v in z])),J
def draw(R,J,name="IHD-CAL-042_fig1.png"):
    plt=S22.style(); from matplotlib.patches import Circle; OR,MU,BG,FG,BL,RO,GN,VI="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#FF8FA3","#7FE0B0","#C3A6FF"; STY={"DESI DR2":(BL,"o"),"SDSS":(RO,"s"),"DES Y6":(GN,"^")}; fig=plt.figure(figsize=(12,9.4)); cx=fig.add_axes([.022,.655,.956,.215]); ax=fig.add_axes([.092,.345,.878,.285]); bx=fig.add_axes([.092,.135,.878,.145]); O=J["oldest_light"]; at=lambda z:float(np.exp(np.interp(np.log(z),np.log(R["z"]),np.log(R["th"]))))
    C=[("Full Moon",MOON,MU,"")]+[("Oldest light",O["angle"],OR,"z = 1090")]+[("",at(z),BL,"z = %g"%z) for z in (2.33,1.32,.93,.71,.51)]; X=0.; gap=.45; cx.set_aspect("equal"); y=1.0
    for i,(n,t,c,l) in enumerate(C):
        X+=max(t,2.35)/2; cx.add_patch(Circle((X,2.55),t/2,fc=c,ec="none",alpha=.85 if i<2 else .30)); cx.add_patch(Circle((X,2.55),t/2,fc="none",ec=c,lw=2)) ; cx.text(X,.28,(n+"\n" if n else "")+(l+"\n" if l else "")+"%.1f\u00b0"%t,color=c,ha="center",va="top",fontsize=12,linespacing=1.25,fontweight="bold" if i<2 else None); X+=max(t,2.35)/2+gap
    cx.set_xlim(-.2,X-gap+.2); cx.set_ylim(-1.35,4.8); cx.axis("off")
    ax.plot(1+R["z"],R["th"],color=OR,lw=4,zorder=2); q=dict(mec=BG,mew=.8,zorder=5)
    ax.errorbar(1+J["z_star"],O["scaled_angle"],yerr=O["scaled_error"],fmt="*",color=FG,ms=22,**q); bx.errorbar(1+J["z_star"],100*(O["scaled_angle"]/O["ihd_scaled"]-1),yerr=100*O["scaled_error"]/O["ihd_scaled"],fmt="*",color=FG,ms=18,**q); off={"SDSS":1.012,"DESI DR2":.988,"DES Y6":1.03}
    for p in J["points"]: c,m=STY[p["survey"]]; k=dict(fmt=m,color=c,ms=10,lw=2.3,**q); ax.errorbar((1+p["z"])*off[p["survey"]],p["angle"],yerr=p["angle_error"],**k); bx.errorbar((1+p["z"])*off[p["survey"]],100*(p["angle"]/p["ihd_angle"]-1),yerr=100*p["angle_error"]/p["ihd_angle"],**k)
    for u in (ax,bx): u.set_xscale("log"); u.set_xlim(1.35,1600); u.minorticks_off()
    ax.set_yscale("log"); ax.minorticks_off(); ax.set_yticks([.5,1,2,4],["0.5\u00b0","1\u00b0","2\u00b0","4\u00b0"]); ax.set_ylim(.5,6.6); ax.set_ylabel("Angle on the sky"); T_=[1.5,2,3.33,11,101,1091]; ax.set_xticks(T_,[]); bx.set_xticks(T_,["0.5","1","2.3","10","100","1090"]); bx.set_xlabel("Redshift z   (nearby \u2192 oldest light)"); bx.axhline(0,color=OR,lw=3.2,zorder=2); bx.set_ylim(-7,7); bx.set_yticks([-5,0,5],["\u22125%","0","5%"]); bx.set_ylabel("Minus the\nIHD curve")
    for i,(s,(c,m)) in enumerate(STY.items()): ax.plot(9,4.3/1.42**i,m,color=c,ms=10); ax.text(10.3,4.3/1.42**i,s if s!="DES Y6" else "DES Y6, imaging only",color=c,fontweight="bold",va="center")
    ax.plot(9,4.3/1.42**3,"*",color=FG,ms=17); ax.text(10.3,4.3/1.42**3,"Planck, sets the curve",color=FG,fontweight="bold",va="center"); ax.text(60,.83,"IHD",color=OR,fontweight="bold",fontsize=16,va="center")
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"One ruler across the sky",27,fontweight="bold"); T(.906,"One length, left by sound in the young universe, seen at every distance. Circles are to scale with the full Moon.",14.5,"#D5DBEC"); T(.033,"The length is the sound horizon, %.0f million parsecs. The oldest light is scaled by 1.8%% to the same length in the lower plots.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-042."%J["r_d"],11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1]))
