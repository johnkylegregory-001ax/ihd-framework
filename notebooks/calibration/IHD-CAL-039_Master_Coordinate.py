"""IHD-CAL-039: the master coordinate Delta, read from the sky.

Revision 17.3, section 26:  E^2 = alpha_I (1 - Delta^2)/Delta^2.  With alpha_I = (H_eps/H0)^2 (Revision 15.5) this is  Delta = [1 + (H/H_eps)^2]^(-1/2):
one measured expansion rate and the Gamma Energy Floor give Delta.  No matter fraction goes in.
Named values: 1/sqrt(3), accessibility inflection A = 0;  1/sqrt(2), Information-Geometry Balance;  0.711, fixed point.
Data: BAO along the line of sight from DESI DR2 and SDSS (with the sound horizon of the early-universe prior), clock galaxies (IHD-CAL-029), and today's rate from nearby distances and from gravitational waves (IHD-CAL-033).
Run beside IHD-CAL-036 and the scripts and results it needs, and IHD-CAL-033_results.json.  Writes IHD-CAL-039_results.json and IHD-CAL-039_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from scipy.stats import chi2
s=importlib.util.spec_from_file_location("cal036","IHD-CAL-036_Information_Fraction.py"); F=importlib.util.module_from_spec(s); sys.modules["cal036"]=F; s.loader.exec_module(F); S22=F.S22
HE=F.HEPS; D_of=lambda H:(1+(H/HE)**2)**-.5
def compute():
    a,W,D,Lm=F.landmarks(); P=[]; srd=(np.array([F.DB[0],F.DC[0]])@F.COV[1:,1:]@np.array([F.DB[0],F.DC[0]]))**.5/F.E0[0]
    def add(src,z,H,lo,hi,rd=False): d=D_of(H); g=d*(1-d*d)/H; c=float(np.interp(1/(1+z),a,D)); e=lambda s:(s**2+(H*srd*rd)**2)**.5*g; P.append(dict(source=src,z=float(z),H=float(H),delta=float(d),minus=float(e(hi)),plus=float(e(lo)),curve=c,pull=float((d-c)/(e(lo) if c>d else e(hi)))))
    for m in json.load(open("IHD-CAL-021_expansion_history.json"))["measurements"]:
        if m["quantity"]=="DH": H=F.CK/(m["value"]*F.E0[0]); add(m["survey"],m["z"],H,H*m["plus"]/m["value"],H*m["minus"]/m["value"],True)
    [add("Clock galaxies",p["z"],100*p["h"],*[100*e]*2) for p in F.points() if p["source"]=="Clock galaxies" for e in [p["fraction_error"]*p["h"]/(2*(1-p["fraction"]))]]
    N=json.load(open("IHD-CAL-033_results.json"))["no_brightness"]; g=[n for n in N if n["label"]=="Gravitational waves"][0]; add("Nearby distances",0,73.50,.81,.81); add("Gravitational waves",0,g["H0"],g["minus"],g["plus"])
    J=dict(H_eps=HE,rule="Delta = [1 + (H/H_eps)^2]^(-1/2)",points=P,**Lm,summary=[]); 
    for n in ("DESI DR2","SDSS","Clock galaxies"): x=np.array([p["pull"] for p in P if p["source"]==n]); J["summary"].append(dict(source=n,values=len(x),chi2=float(x@x),p=float(chi2.sf(x@x,len(x)))))
    J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-039_results.json","w"),indent=1); return dict(a=a,D=D),J
def draw(R,J,name="IHD-CAL-039_fig1.png"):
    plt=S22.style(); plt.rcParams["mathtext.fontset"]="dejavusans"; OR,MU,BG,FG,GN,BL,RO,VI=F.OR,F.MU,F.BG,F.FG,F.GN,F.BL,F.RO,F.VI; STY=dict(F.STY,**{"Nearby distances":("#F4F0E6","v"),"Gravitational waves":(VI,"^")}); fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.092,.40,.878,.455]); bx=fig.add_axes([.092,.135,.878,.205]); a,D=R["a"],R["D"]; k=(a>.27)&(a<8)
    for v,t in ((3**-.5,"Accessibility inflection, $\\Delta=1/\\sqrt{3}$"),(2**-.5,"Information\u2013Geometry Balance, $\\Delta=1/\\sqrt{2}$")): ax.axhline(v,color="#6B779C",lw=1.3,ls=(0,(2,3)),zorder=1); ax.text(.292,v+.012,t,color=FG,fontsize=12.5,va="bottom")
    e=J["fixed_point"]["Delta"]; ax.axhline(e,color=OR,lw=1.2,alpha=.6,zorder=1); ax.text(7,e+.012,"The coordinate ends at %.3f"%e,color=OR,fontsize=12.5,ha="right",va="bottom"); ax.plot(a[k],D[k],color=OR,lw=4,zorder=3); ax.text(2.3,.655,"IHD, set by Planck alone",color=OR,fontweight="bold",va="center"); bx.axhline(0,color=OR,lw=3.2,zorder=2)
    off={"SDSS":1.010,"DESI DR2":.990,"Nearby distances":.985,"Gravitational waves":1.015}
    for p in J["points"]:
        c,m=STY[p["source"]]; x=off.get(p["source"],1)/(1+p["z"]); q=dict(fmt=m,color=c,ms=10 if m!="D" else 8,lw=2.3,mec=BG,mew=.8,zorder=5 if m!="D" else 4); ax.errorbar(x,p["delta"],yerr=[[p["minus"]],[p["plus"]]],**q); bx.errorbar(x,p["delta"]-p["curve"],yerr=[[p["minus"]],[p["plus"]]],**q)
    for i,(s,(c,m)) in enumerate(STY.items()): ax.plot(1.75,.50-.055*i,m,color=c,ms=10); ax.text(1.86,.50-.055*i,{"Nearby distances":"Nearby distances, H\u2080 = 73.5","Gravitational waves":"Gravitational waves"}.get(s,s),color=c,fontweight="bold",va="center")
    for q in (ax,bx): q.set_xscale("log"); q.set_xlim(.285,7.2); q.minorticks_off(); q.axvline(1,color="#4A5578",lw=1.4,zorder=0)
    ax.set_xticks([1/3,.5,1,2,4],[]); bx.set_xticks([1/3,.5,1,2,4],["a third","half","today","twice","4 times"]); ax.set_ylim(.2,.78); ax.set_yticks([.2,.3,.4,.5,.6,.7]); ax.set_ylabel("Master coordinate \u0394"); bx.set_ylim(-.075,.075); bx.set_yticks([-.05,0,.05],["\u22120.05","0","0.05"]); bx.set_ylabel("Minus the\nIHD curve"); bx.set_xlabel("Size of the universe")
    T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.957,"One coordinate, read from the sky",27,fontweight="bold"); T(.906,"Each measured expansion rate and the Gamma Energy Floor give one value of \u0394. No matter fraction goes in.",14.5,"#D5DBEC"); T(.033,"$\\Delta=[1+(H/H_\\epsilon)^2]^{-1/2}$ with $H_\\epsilon$ = %.2f km/s/Mpc. DESI and SDSS points use the early-universe sound horizon. Definitions: Revisions 15.5 and 17.3.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-039."%HE,11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1]))
