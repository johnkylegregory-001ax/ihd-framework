"""IHD-CAL-036: is dark energy changing?  IHD on the w0-wa map of DESI DR2 + CMB + supernovae.

w(a) = w0 + wa (1 - a).  IHD has no free dark-energy parameter here: its w0 and wa follow from alpha_I and L_hbar.  chi2 profiles over the map come from run_de_fit.py (notebooks/revision-analysis/desi), written to de_results.json.
Data: DESI DR2 BAO (arXiv:2503.14738), a compressed Planck prior, and Pantheon+, Union3 or DES-Dovekie supernovae.  The supernova sets share many stars, so the three results are not independent.
Run beside de_results.json and the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-036_results.json and IHD-CAL-036_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
L=73.028468; SETS=(("Pantheon+","#C3A6FF"),("DES-Dovekie","#8FC2FF"),("Union3","#FF8FA3"))
def compute():
    D=json.load(open("de_results.json")); C=D["combinations"]; w0,wa=np.array(D["grid"]["w0"]),np.array(D["grid"]["wa"]); J=dict(grid=D["grid"],sets={})
    for n,_ in SETS+(("DES-SN5YR",""),):
        r=C["DESI + CMB + "+n]; best=r["w0wa"]; J["sets"][n]=dict(w0=best["w0"],wa=best["wa"],omega_m=best["omega_m"],H0=best["H0"],chi2=dict(ihd=r["IHD"]["chi2"],lcdm=r["LCDM"]["chi2"],w0wa=best["chi2"]),sigma_over_ihd=r["sigma_w0wa_over_IHD"],sigma_over_lcdm=r["sigma_w0wa_over_LCDM"],ihd_point=r["IHD"]["cpl_equivalent"],ihd_omega_m=r["IHD"]["omega_m"],alpha_I=r["IHD"]["alpha_I"],profile=(np.array(r["profile_chi2"],float)-best["chi2"]).tolist())
    r=C["DESI + CMB"]; J["without_supernovae"]=dict(w0=r["w0wa"]["w0"],wa=r["w0wa"]["wa"],sigma_over_ihd=r["sigma_w0wa_over_IHD"],sigma_over_lcdm=r["sigma_w0wa_over_LCDM"])
    # dark-energy density against redshift
    z=np.linspace(0,2.5,126); a=1/(1+z); J["z"]=z.tolist(); J["density"]={}; q=J["sets"]["Pantheon+"]; al,om=q["alpha_I"],q["ihd_omega_m"]
    for n in ("Pantheon+","DES-Dovekie","Union3"): u,v=J["sets"][n]["w0"],J["sets"][n]["wa"]; J["density"][n]=(a**(-3*(1+u+v))*np.exp(-3*v*(1-a))).tolist()
    F=np.ones_like(z)
    for _ in range(60): E2=om*(1+z)**3+(1-om)*F; d=np.sqrt(al/(al+E2)); f=1-(np.arctanh(d)+d)/L; F=f/f[0]
    J["density"]["IHD"]=F.tolist(); J["ihd_density_change_z2"]=float(np.interp(2,z,F)-1); J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-036_results.json","w"),indent=1); return dict(),J
def draw(R,J,name="IHD-CAL-036_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG="#FFB547","#B4BEDA","#0B1124","#F4F0E6"; M=lambda v:v.replace("-","\u2212"); fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.092,.135,.50,.72]); bx=fig.add_axes([.69,.135,.28,.72]); w0,wa=np.array(J["grid"]["w0"]),np.array(J["grid"]["wa"])
    X,Y=np.linspace(-1.2,-.3,400),np.linspace(-2.4,.6,400)
    for n,c in SETS:
        # smooth the map with a fourth-order polynomial fitted to the points within chi2 = 30 of the best fit
        P=np.array(J["sets"][n]["profile"],float); u,v=J["sets"][n]["w0"],J["sets"][n]["wa"]; G,H=np.meshgrid(w0,wa); k=np.isfinite(P)&(P<30); B=lambda a,b:np.stack([((a-u)/.2)**i*((b-v)/.8)**j for i in range(5) for j in range(5-i)],-1); q=np.linalg.lstsq(B(G[k],H[k]),P[k],rcond=None)[0]; XX,YY=np.meshgrid(X,Y); Z=B(XX,YY)@q; Z=np.where((abs((YY-v)/.8+(XX-u)/.2*1.0)>1.6)|(abs(YY-v)>1.5),99,Z); Z=Z-Z.min(); print(n,"scatter about the smooth map",np.std(P[k]-B(G[k],H[k])@q).round(3))
        ax.contourf(X,Y,Z,[-1,2.30],colors=[c],alpha=.55); ax.contourf(X,Y,Z,[2.30,6.18],colors=[c],alpha=.22); ax.contour(X,Y,Z,[2.30,6.18],colors=[c],linewidths=[2.2,1.4])
    ax.axvline(-1,color="#4A5578",lw=1.4,zorder=0); ax.axhline(0,color="#4A5578",lw=1.4,zorder=0); x,y=J["sets"]["Pantheon+"]["ihd_point"]; ax.plot(x,y,"*",ms=30,color=OR,mec=BG,mew=1.2,zorder=9); ax.text(-1.03,.14,"IHD",color=OR,fontweight="bold",fontsize=16,ha="right"); ax.text(-1.03,-.17,"\u039bCDM at\n(\u22121, 0)",color=MU,ha="right",va="center",linespacing=1.3); ax.plot(-1,0,"o",ms=5,color=BG,zorder=10)
    ax.set_xlim(-1.15,-.35); ax.set_ylim(-2.3,.55); ax.set_xticks([-1,-.8,-.6,-.4],[M("%g"%v) for v in (-1,-.8,-.6,-.4)]); ax.set_yticks([-2,-1,0],[M(v) for v in ("-2","-1","0")]); ax.set_xlabel("Dark energy today, w\u2080"); ax.set_ylabel("Change over time, w\u2090"); y=.42
    for n,c in SETS: ax.text(-.735,y,n,color=c,fontweight="bold"); ax.text(-.355,y,"%.1f\u03c3 from IHD"%J["sets"][n]["sigma_over_ihd"],color=c,ha="right"); y-=.16
    z=np.array(J["z"])
    for n,c in SETS: bx.plot(z,J["density"][n],color=c,lw=2.8)
    bx.plot(z,J["density"]["IHD"],color=OR,lw=4); bx.set_xlim(0,2.5); bx.set_ylim(.3,1.25); bx.set_xticks([0,1,2]); bx.set_yticks([.5,.75,1.],["0.5","0.75","1"]); bx.set_xlabel("Redshift z"); bx.set_ylabel("Dark energy density, today = 1"); bx.text(1.55,1.025,"IHD",color=OR,fontweight="bold",fontsize=16); bx.text(.1,.42,"Best fits of the\nchanging model",color=MU,linespacing=1.4)
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"Is dark energy changing?",27,fontweight="bold"); T(.906,"IHD fixes dark energy to a nearly constant value. DESI with supernovae leans toward one that has begun to fade.",14.5,"#D5DBEC")
    T(.033,"DESI DR2 + CMB prior + one supernova set each. Regions hold 68% and 95%. The sets share many supernovae.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-036.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps({k:({n:{q:v for q,v in d.items() if q!="profile"} for n,d in a[1]["sets"].items()} if k=="sets" else a[1][k]) for k in ("sets","without_supernovae","ihd_density_change_z2")},indent=1))
