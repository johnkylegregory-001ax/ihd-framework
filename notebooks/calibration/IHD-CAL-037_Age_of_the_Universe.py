"""IHD-CAL-037: is the universe older than its oldest stars?  The age test of the two expansion rates.

Age = integral dz / [(1+z) H(z)].  The IHD curve from Planck 2018 (IHD-CAL-021, c = pi^2/4) gives one age.  The nearby rate H0 = 73.50, with the same curve shape, gives a shorter one.
Stars: globular clusters with Gaia distances (arXiv:2503.19481) and with two stellar populations (arXiv:2603.04872), the same clusters analysed twice; the oldest single stars in the Milky Way (A&A 707, A111, 2026).
Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-037_results.json and IHD-CAL-037_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
L=73.028468; GYR=977.7922; NEAR=(73.50,.81)
STARS=[dict(name="Oldest star clusters,\nGaia distances",age=13.39,error=(.10**2+.23**2)**.5,universe=13.57,low=(.14**2+.23**2)**.5,source="arXiv:2503.19481"),dict(name="Oldest star clusters,\ntwo populations",age=13.61,error=(.25**2+.23**2)**.5,universe=13.81,low=(.25**2+.23**2)**.5,source="arXiv:2603.04872"),dict(name="Oldest single stars\nin the Milky Way",age=13.6,error=(1.0**2+1.3**2)**.5,universe=13.8,low=(1.0**2+1.4**2)**.5,source="A&A 707, A111")]
EVENTS=(("A galaxy seen\nat z = 14.4",14.44),("Galaxies form\nstars fastest",2.0),("Expansion\nspeeds up",None),("Earth\nforms",-4.57),("Half\ninformation","half"))
def compute():
    b=[b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None and b["branch"]=="theory"][0]; wb,wc,h=b["x"][:3]; om=(wb+wc+.06/93.14)/h**2; r=4.184e-5/h**2
    x=np.linspace(0,np.log(1e6),200001); z=np.expm1(x); al=None
    from scipy.optimize import brentq
    g=lambda d:np.arctanh(d)+d; al=brentq(lambda a:a*(1-g(np.sqrt(a/(1+a)))/L)-(1-om-r),.01,3); F=np.ones_like(z)
    for _ in range(80): E2=om*(1+z)**3+r*(1+z)**4+al*F; F=1-g(np.sqrt(al/(al+E2)))/L
    E=np.sqrt(om*(1+z)**3+r*(1+z)**4+al*F); c=np.concatenate([[0],np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(x))]); back=lambda q,H:float(np.interp(q,z,c)*GYR/H); H=100*h; q=np.gradient(np.log(E),x)-1; za=float(np.interp(0,q[z<3],z[z<3])); J=dict(H0_ihd=H,omega_m=om,age_ihd=float(c[-1]*GYR/H),age_near=float(c[-1]*GYR/NEAR[0]),age_near_error=float(c[-1]*GYR/NEAR[0]*NEAR[1]/NEAR[0]),acceleration_z=za,events=[],stars=[])
    W=al*F/E**2; zh=float(np.interp(-.5,-W[z<3],z[z<3])); J["half_information_z"]=zh; J["information_fraction"]=dict(gyr_ago=[back(v,H) for v in np.linspace(0,14,281)**2/14],value=[float(np.interp(v,z,W)) for v in np.linspace(0,14,281)**2/14]); J["omega_I0"]=float(W[0])
    for n,q in EVENTS: v=za if q is None else zh if q=="half" else q; J["events"].append(dict(name=n,z=v if v>0 else None,ihd=back(v,H) if v>0 else -v,near=back(v,NEAR[0]) if v>0 else -v))
    for s in STARS: J["stars"].append(dict(s,sigma_ihd=(s["universe"]-J["age_ihd"])/s["low"],sigma_near=(s["universe"]-J["age_near"])/(s["low"]**2+J["age_near_error"]**2)**.5))
    u=STARS[0]; J["H0_from_clusters"]=[float(c[-1]*GYR/u["universe"]),float(c[-1]*GYR/u["universe"]**2*u["low"])]; J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-037_results.json","w"),indent=1); return dict(),J
def draw(R,J,name="IHD-CAL-037_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,RO,BL="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#FF8FA3","#8FC2FF"; from matplotlib.patches import FancyBboxPatch
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.022,.115,.956,.75]); A,B=J["age_ihd"],J["age_near"]; ax.set_xlim(16.1,-.35); ax.set_ylim(-4.45,3.5); ax.set_yticks([]); [ax.spines[k].set_visible(False) for k in ("left",)]
    for y,T,c,n,H in ((2.1,A,OR,"IHD","%.1f"%J["H0_ihd"]),(.35,B,RO,"Nearby rate","73.5")):
        f=J["information_fraction"]; x=np.linspace(0,T,400); w=np.interp(x*A/T,f["gyr_ago"],f["value"],right=0.); from matplotlib.colors import to_rgb; C=np.zeros((1,400,4)); C[0,:,:3]=to_rgb(c); C[0,:,3]=.06+.80*w; ax.imshow(C,extent=[0,T,y-.3,y+.3],aspect="auto",origin="lower",zorder=1); ax.plot([T,T],[y-.3,y+.3],color=c,lw=5,solid_capstyle="butt"); ax.text(T-.18,y+.50,"%s, H\u2080 = %s:  %.2f billion years"%(n,H,T),color=c,fontweight="bold",fontsize=16,va="center",zorder=6,bbox=dict(fc=BG,ec="none",pad=2))
        for e in J["events"]: v=e["ihd" if c==OR else "near"]; ax.plot([v,v],[y-.3,y+.3],color=FG,lw=1.6)
    for e in J["events"]: ax.plot([e["ihd"],e["near"]],[1.8,.65],color="#4A5578",lw=1.2,zorder=0); v=e["ihd"]; ax.text(v-.12 if v>13 else v-.12,2.1,e["name"],color=FG,fontsize=11.5,va="center",ha="left",linespacing=1.15)
    ax.plot([A,A],[1.8,-3.75],color=OR,lw=2.2,ls=(0,(4,3)),zorder=1); ax.plot([B,B],[.05,-3.75],color=RO,lw=2.2,ls=(0,(4,3)),zorder=1); ax.axvspan(A,16.1,ymin=0,ymax=.02,color=BG)
    for k,s in enumerate(J["stars"]):
        y=-1.0-1.05*k; ax.plot([s["age"],0],[y,y],color=BL,lw=1.2,alpha=.35,zorder=1); ax.errorbar(s["age"],y,xerr=s["error"],fmt="o",color=BL,ms=12,lw=3,mec=BG,mew=.8,zorder=5); ax.text(11.15,y,s["name"].replace("\n"," ")+("  %.1f \u00b1 %.1f"%(s["age"],s["error"])),color=BL,fontweight="bold",va="center",bbox=dict(fc=BG,ec="none",pad=4))
    ax.text(A+.15,-.42,"Big Bang,\nIHD",color=OR,fontweight="bold",ha="right",va="center",fontsize=13); ax.text(B-.15,-.42,"Big Bang, nearby rate",color=RO,fontweight="bold",ha="left",va="center",fontsize=13)
    ax.set_xticks([15,10,5,0],["15","10","5","today"]); ax.set_xlabel("Billions of years ago",labelpad=-4); T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"The oldest stars favour the older universe",27,fontweight="bold"); T(.906,"Two expansion rates, two ages. The colour of each bar deepens as the information fraction grows, to 0.69 today.",14.5,"#D5DBEC")
    T(.033,"Both histories use the IHD curve shape set by Planck. Star ages: arXiv:2503.19481, arXiv:2603.04872 (same clusters), A&A 707, A111.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-037.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
