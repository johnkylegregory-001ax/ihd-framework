"""IHD-CAL-052: the information fraction from cosmic voids and hydrogen clouds.

Voids are the great empty regions between galaxies.  They have no preferred direction, so on average they are round.  They look squashed or stretched if the wrong expansion curve turns angles and redshifts into distances.  The same holds for the pattern of hydrogen clouds seen in the light of distant quasars.
The test gives D_M / D_H, the distance across the sky over the distance along the line of sight.  No ruler, no clock and no brightness enters (Alcock and Paczynski 1979).  On a flat curve only today's information fraction is left:
  E^2 = (1 - Omega_I0)(1 + z)^3 + Omega_I0,   D_M / D_H = E(z) int_0^z dz' / E(z').
The IHD curve is the full one of IHD-CAL-021.  Its dressing F_I changes D_M / D_H by less than these data can see.
IHD-CAL-040 made this test with the ripples left by sound.  The voids use other information in the maps of SDSS, and the broadband hydrogen value leaves the ripples out.
Data: voids from Woodfinden et al. 2022, MNRAS 516, 4307, Table 5 (arXiv:2205.06258; the point at 0.69 is from Nadathur et al. 2020).  Hydrogen: DESI DR2 Lyman-alpha forest, broadband value (arXiv:2607.27410).
Run beside the IHD-CAL-021, 022, 040 and 044 scripts and results.  Writes IHD-CAL-052_results.json and IHD-CAL-052_fig1.png.
"""
import importlib.util,sys,json,numpy as np
from scipy.stats import chi2
def load(k,f): s=importlib.util.spec_from_file_location(k,f); m=importlib.util.module_from_spec(s); sys.modules[k]=m; s.loader.exec_module(m); return m
S44=load("cal044","IHD-CAL-044_Do_Waves_Fade_Like_Light.py"); S22=S44.S22; Q=[2.5,15.865,50,84.135,97.5]; O=np.linspace(-.6,1,1601)
VOIDS=((.15,.156,.008,.007,"SDSS main sample"),(.26,.273,.008,.008,"BOSS"),(.35,.397,.009,.009,"BOSS"),(.47,.556,.011,.011,"BOSS"),(.54,.642,.012,.012,"BOSS"),(.69,.868,.017,.017,"eBOSS")); GAS=((2.33,4.578,.052,.052,"DESI DR2"),)
X=np.linspace(0,3,6001)
def F(o,z): E=np.sqrt((1-o)*(1+X)**3+o); c=np.concatenate([[0],np.cumsum(.5*(1/E[1:]+1/E[:-1])*np.diff(X))]); return np.interp(z,X,c*E)
def fit(P):
    z,f,lo,hi=np.array([p[:4] for p in P]).T; M=np.array([F(o,z) for o in O]); l=-.5*(np.where(M<f,(f-M)/lo,(M-f)/hi)**2).sum(1); p=np.exp(l-l.max()); c=np.cumsum(p)/p.sum(); s=lambda v:float(np.sqrt(2*(l.max()-np.interp(v,O,l)))); return p,dict(information_fraction=[float(v) for v in np.interp(np.array(Q)/100,c,O)],sigma_from_ihd=s(W),sigma_from_none=s(0.))
def compute():
    global W
    r=S44.curve(); W=float(1-r.Params.omegam-r.Params.omk-r.get_Omega("photon")-r.get_Omega("neutrino")); ihd=lambda z:float(r.comoving_radial_distance(z)*r.hubble_parameter(z)/299792.458); T=[dict(kind=k,z=a[0],value=a[1],minus=a[2],plus=a[3],survey=a[4],ihd=ihd(a[0]),matter_only=float(F(0,a[0]))) for k,P in (("voids",VOIDS),("hydrogen",GAS)) for a in P]
    for t in T: t["pull"]=(t["value"]-t["ihd"])/(t["minus"] if t["value"]>t["ihd"] else t["plus"])
    pv,v=fit(VOIDS); pg,g=fit(GAS); pb,b=fit(VOIDS+GAS); c=sum(t["pull"]**2 for t in T if t["kind"]=="voids"); K=json.load(open("IHD-CAL-040_results.json")); z=np.linspace(.02,2.6,130)
    J=dict(ihd_information_fraction=W,percentiles=Q,points=T,voids=dict(v,chi2_ihd=c,values=len(VOIDS),p=float(chi2.sf(c,len(VOIDS)))),hydrogen=g,together=b,sound_ripples=dict(DESI_DR2=[.702,.0175],SDSS=[.716,.037]),clusters=json.load(open("IHD-CAL-049_results.json"))["information_fraction"],curve=dict(z=z.tolist(),ihd=[ihd(q) for q in z],matter_only=F(0,z).tolist()))
    json.dump(J,open("IHD-CAL-052_results.json","w"),indent=1); return dict(pv=pv,pg=pg),J
def draw(R,J,name="IHD-CAL-052_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,BL,GN,VI,RO="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#8FC2FF","#7FE0B0","#C3A6FF","#FF8FA3"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.085,.47,.885,.39]); bx=fig.add_axes([.085,.135,.885,.225]); z=np.array(J["curve"]["z"]); i=np.array(J["curve"]["ihd"]); m=np.array(J["curve"]["matter_only"])
    ax.plot(z,i/i,color=OR,lw=4,zorder=3); ax.plot(z,m/i,color=MU,lw=2,ls=(0,(5,4)))
    for k,c,mk in (("voids",BL,"o"),("hydrogen",GN,"D")):
        P=[p for p in J["points"] if p["kind"]==k]; x=[p["z"] for p in P]; q=np.array([p["ihd"] for p in P]); ax.errorbar(x,[p["value"] for p in P]/q,yerr=[[p["minus"] for p in P]/q,[p["plus"] for p in P]/q],fmt=mk,color=c,ms=11,mec=BG,mew=1.2,lw=2.8,zorder=5)
    ax.set_xlim(0,2.6); ax.set_ylim(.90,1.275); ax.set_yticks([.9,1,1.1,1.2],["\u221210%","Round","+10%","+20%"]); ax.set_xlabel("Redshift z   (farther \u2192)"); ax.set_ylabel("Shape on the sky"); ax.text(1.35,1.013,"IHD curve",color=OR,fontweight="bold",fontsize=15,va="bottom",ha="center"); ax.text(1.35,1.245,"If matter were everything",color=MU,ha="center",va="center",fontsize=13.5); ax.text(.75,.925,"Voids in the galaxy maps",color=BL,fontweight="bold",va="center"); ax.text(2.33,.95,"Hydrogen clouds",color=GN,fontweight="bold",va="center",ha="center")
    for p,c in ((R["pv"],BL),(R["pg"],GN)): bx.fill_between(O,0,p,color=c,alpha=.32,lw=0); bx.plot(O,p,color=c,lw=2.6)
    w=J["ihd_information_fraction"]; bx.axvline(w,color=OR,lw=3.6); bx.axvline(0,color=MU,lw=2,ls=(0,(5,4))); bx.set_xlim(-.06,1); bx.set_ylim(0,1.62); bx.set_yticks([]); bx.spines["left"].set_visible(False); bx.set_xticks([0,.2,.4,.6,.8,1]); bx.set_xlabel("Information fraction today, $\\Omega_{\\mathrm{I}0}$"); e=lambda k:"%.2f \u00b1 %.2f"%(lambda q:(q[2],(q[3]-q[1])/2))(J[k]["information_fraction"]); bx.text(w-.012,1.47,"IHD, set by Planck  %.3f"%w,color=OR,ha="right",va="center",fontweight="bold"); bx.text(.50,1.02,"Voids  "+e("voids"),color=BL,ha="right",va="center",fontweight="bold"); bx.text(.50,.72,"Hydrogen  "+e("hydrogen"),color=GN,ha="right",va="center",fontweight="bold"); bx.text(.012,1.47,"No information",color=MU,va="center",fontsize=13)
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"Empty space is round on the IHD curve",27,fontweight="bold"); T(.906,"The great voids between galaxies have no favourite direction. They look round only if the expansion curve is right.",14.5,"#D5DBEC"); T(.033,"Voids: \u03c7\u00b2 = %.1f for 6 values on the IHD curve. Their fraction sits %.1f\u03c3 below IHD, hydrogen %.1f\u03c3 below. Matter alone is ruled out at %.0f\u03c3.\nJohn Kyle Gregory, Information Horizon Dynamics. Data: SDSS voids, DESI DR2. IHD-CAL-052."%(J["voids"]["chi2_ihd"],J["voids"]["sigma_from_ihd"],J["hydrogen"]["sigma_from_ihd"],J["together"]["sigma_from_none"]),11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps({k:v for k,v in a[1].items() if k!="curve"},indent=1))
