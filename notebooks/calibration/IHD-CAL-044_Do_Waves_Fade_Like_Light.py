"""IHD-CAL-044: do gravitational waves fade with distance the way light does?

Revision 16, decision D16-14, retires the tensor friction term and the running tensor mass and sets the tensor speed to 1.  A gravitational wave then fades exactly as light does, so the distance it reports equals the distance light reports: D_GW / D_EM = 1 at every redshift.
The collaboration measures that ratio as Xi(z) = Xi0 + (1 - Xi0) / (1 + z)^n from 302 mergers without a seen counterpart, with the expansion rate free.  This script reads their samples twice:
  free:  the expansion rate left open;
  IHD:   only the samples within 4 km/s/Mpc of the IHD curve's rate, 67.89 (IHD-CAL-021, set by Planck).
GW170817 is a single direct check: 43.8 +2.9 -6.9 Mpc from the wave (Abbott et al. 2017, Nature 551, 85) and 40.7 +- 2.4 Mpc from the light of its galaxy (arXiv:1801.06080).
Data: GWTC-6.0 cosmology release, Zenodo 24369472 (arXiv:2612.23218), run Xi0n_fp_spectral_wide_log and event_stats_gwtc6.csv.  Set GW_DATA to the folder that holds cosmo/results/ and that table.
Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-044_results.json and IHD-CAL-044_fig1.png.
"""
import importlib.util,sys,os,json,csv,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
M=S22.M; D=os.environ.get("GW_DATA","gw"); HALF=4.; Q=[5,15.865,50,84.135,95]
def curve():
    x=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]["x"]; p=M.base(*x[:6]); d=M.camb.dark_energy.DarkEnergyPPF(); d.set_w_a_table(*M.w_table(*x[:3])); p.DarkEnergy=d; return M.camb.get_background(p)
def post(n):
    P=json.load(open(f"{D}/cosmo/results/result_GWTC6_20260921_{n}.json"))["posterior"]; P=P.get("content",P); return {k:np.asarray(P[k],float) for k in ("H0","Om0","Xi0","n","cM","mu_g_low","mu_g_high","sigma_g_low","sigma_g_high") if k in P}
ratio=lambda z,X,n:X[:,None]+(1-X[:,None])/(1+z[None,:])**n[:,None]
def compute():
    r=curve(); H0=float(r.hubble_parameter(0)); z=np.geomspace(.005,2,240); out={}; B={}
    for k,n in (("main","icarogw_Xi0n_fp_spectral_wide_log"),("three_peaks","icarogw_Xi0n_fp3p_spectral_wide_log"),("spline","icarogw_Xi0n_Bspline_spectral_wide_log"),("uniform_prior","icarogw_Xi0n_fp_spectral")):
        d=post(n)
        for l,u in (("free",np.ones(len(d["H0"]),bool)),("ihd_rate",abs(d["H0"]-H0)<HALF)): R=ratio(z,d["Xi0"][u],d["n"][u]); b=np.percentile(R,Q,axis=0); B[k,l]=b; out.setdefault(k,{})[l]=dict(samples=int(u.sum()),Xi0=[float(v) for v in np.percentile(d["Xi0"][u],Q)],**{"z=%g"%a:[float(np.interp(a,z,v)) for v in b] for a in (.2,.5,1.)})
    g=np.random.default_rng(44); B["prior"]=np.percentile(ratio(z,10**g.uniform(-1,1,20000),g.uniform(.1,10,20000)),Q,axis=0); zg=np.linspace(0,6,3000); DL=r.luminosity_distance(zg); ev=np.array([float(e["distmean"]) for e in csv.DictReader(open(D+"/event_stats_gwtc6.csv"))]); ze=np.interp(ev,DL,zg)
    a,b=43.8,40.7; J=dict(ihd_H0=H0,window=HALF,prediction=1.,percentiles=Q,runs=out,GW170817=dict(z=.0098,wave=[43.8,2.9,6.9],light=[40.7,2.4],ratio=a/b,plus=a/b*float(np.hypot(2.9/a,2.4/b)),minus=a/b*float(np.hypot(6.9/a,2.4/b))),events=len(ze),event_z=[float(v) for v in np.percentile(ze,[0,50,100])]); json.dump(J,open("IHD-CAL-044_results.json","w"),indent=1); return dict(z=z,B=B,ze=ze),J
def draw(R,J,name="IHD-CAL-044_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF"; z,B=R["z"],R["B"]; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.09,.27,.88,.59]); bx=fig.add_axes([.09,.135,.88,.10])
    P=B["prior"]; ax.fill_between(z,P[0],P[4],color="#1A2444",lw=0,zorder=0); F=B["main","free"]; I=B["main","ihd_rate"]; ax.fill_between(z,F[0],F[4],color=BL,alpha=.27,lw=0,zorder=1); ax.fill_between(z,I[0],I[4],color=OR,alpha=.27,lw=0,zorder=2); ax.fill_between(z,I[1],I[3],color=OR,alpha=.38,lw=0,zorder=2); ax.plot(z,I[2],color=OR,lw=2.2,ls=(0,(2,2)),zorder=3); ax.axhline(1,color=FG,lw=3.2,zorder=4)
    g=J["GW170817"]; ax.errorbar(g["z"],g["ratio"],yerr=[[g["minus"]],[g["plus"]]],fmt="*",color=FG,ms=22,mec=BG,lw=2.6,zorder=6); ax.text(g["z"],1.36,"GW170817\nwave and light from\nthe same collision",color=FG,ha="center",va="bottom",fontsize=12.5,linespacing=1.3)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(.42,2.4); ax.set_yticks([.5,.7,1,1.4,2],["0.5","0.7","1","1.4","2"]); ax.minorticks_off(); ax.set_ylabel("Distance from the wave \u00f7 distance from light"); ax.text(.021,1.025,"Revision 16: exactly 1, at every distance",color=FG,fontweight="bold",fontsize=15,va="bottom")
    for y,c,t,a in ((.665,BL,"302 mergers, expansion rate left open",.45),(.595,OR,"The same mergers, on the IHD expansion curve",.75),(.532,"#2A3866","What was allowed before the data",1)): ax.plot([.0058,.0070],[y,y],color=c,lw=11,alpha=a,solid_capstyle="butt"); ax.text(.0076,y,t,color={"#2A3866":MU}.get(c,c),va="center",fontweight="bold",fontsize=13)
    h=np.geomspace(.005,2,49); bx.hist(R["ze"],h,color=BL,alpha=.75); bx.set_xscale("log"); bx.set_ylabel("Mergers"); bx.set_yticks([0,20,40])
    for u in (ax,bx): u.set_xlim(.005,2); u.set_xticks([.01,.02,.05,.1,.2,.5,1,2],["0.01","0.02","0.05","0.1","0.2","0.5","1","2"]); u.minorticks_off()
    ax.tick_params(labelbottom=False); bx.set_xlabel("Redshift z   (farther \u2192)"); T=lambda y,t,s,c=FG,**w:fig.text(.022,y,t,fontsize=s,color=c,va="center",**w); T(.957,"Gravitational waves fade the way light does",27,fontweight="bold"); T(.906,"A friction on the waves would bend this line away from 1. Revision 16 has none, and none is seen.",14.5,"#D5DBEC"); q=J["runs"]["main"]["ihd_rate"]["z=0.5"]; T(.036,"On the IHD curve the ratio is %.2f (+%.2f \u2212%.2f) at z = 0.5. Wide bands hold 90%%, the inner orange band 68%%.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: LIGO, Virgo and KAGRA, GWTC-6.0. IHD-CAL-044."%(q[2],q[3]-q[2],q[2]-q[1]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
