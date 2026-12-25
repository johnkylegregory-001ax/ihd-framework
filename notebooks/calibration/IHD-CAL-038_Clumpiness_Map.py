"""IHD-CAL-038: how clumpy is matter?  IHD, set by Planck alone, against galaxy lensing, CMB lensing and galaxy clusters.

S8 = sigma8 sqrt(Omega_m / 0.3).  Omega_m is the total matter fraction; its complement is the information fraction, Omega_I0 = 1 - Omega_m0 - Omega_r0 (Revision 17.3, section 28).  IHD values: IHD-CAL-021 (Planck 2018, c = pi^2/4).  Each survey value below is the published flat LCDM result; the IHD background differs from LCDM by less than 0.3 percent, so the comparison is direct at this precision.
Run beside the IHD-CAL-021 and IHD-CAL-022 scripts and results.  Writes IHD-CAL-038_results.json and IHD-CAL-038_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22)
IHD=dict(omega_m=(.3075,.0006),sigma8=(.808,.006))
# S8, +, -, Omega_m, +, -, colour, source
DATA=(("DES Y6, galaxies and lensing",.789,.012,.012,.333,.023,.028,"#8FC2FF","arXiv:2601.14559"),("DES Y6, lensing only",.783,.019,.015,.321,.036,.047,"#5E93D6","arXiv:2601.14559"),("KiDS-Legacy, lensing",.815,.016,.021,None,None,None,"#7FE0B0","arXiv:2503.19441"),("CMB lensing with DESI",.829,.0132,.0132,.300,.007,.007,"#C3A6FF","arXiv:2504.20038"),("Galaxy clusters, eRASS1",.86,.01,.01,.29,.01,.02,"#FF8FA3","arXiv:2402.08458"))
def compute():
    o,s=IHD["omega_m"],IHD["sigma8"]; S=s[0]*(o[0]/.3)**.5; e=S*((s[1]/s[0])**2+(.5*o[1]/o[0])**2)**.5; J=dict(ihd=dict(S8=S,error=e,omega_m=o[0],omega_m_error=o[1]),surveys=[])
    for n,v,p,m,om,op,om_,c,a in DATA: d=S-v; q=(p if d>0 else m); J["surveys"].append(dict(name=n,S8=v,plus=p,minus=m,omega_m=om,omega_plus=op,omega_minus=om_,colour=c,source=a,sigma=d/(q*q+e*e)**.5,percent=100*(v/S-1)))
    k=[1,2,3,4]; w=np.array([1/(.5*(DATA[i][2]+DATA[i][3]))**2 for i in k]); v=np.array([DATA[i][1] for i in k]); m=(w*v).sum()/w.sum(); x=(w*(v-m)**2).sum(); J["average"]=dict(S8=float(m),error=float(w.sum()**-.5),chi2=float(x),values=len(k),scaled_error=float(w.sum()**-.5*max(1,(x/(len(k)-1))**.5)),note="lensing-only DES value, KiDS, CMB lensing with DESI, eRASS1; treated as independent"); J=json.loads(json.dumps(J,default=float)); json.dump(J,open("IHD-CAL-038_results.json","w"),indent=1); return dict(),J
def draw(R,J,name="IHD-CAL-038_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG="#FFB547","#B4BEDA","#0B1124","#F4F0E6"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.092,.135,.878,.68]); I=J["ihd"]; ax.axhspan(I["S8"]-I["error"],I["S8"]+I["error"],color=OR,alpha=.22,lw=0); ax.axhline(I["S8"],color=OR,lw=1.6,alpha=.8)
    from matplotlib.patches import Ellipse
    place={"DES Y6, galaxies and lensing":(.326,.7625,"left"),"DES Y6, lensing only":(.2755,.7625,"left"),"KiDS-Legacy, lensing":(.3705,.838,"right"),"CMB lensing with DESI":(.3085,.8435,"left"),"Galaxy clusters, eRASS1":(.302,.8655,"left")}
    for s in J["surveys"]:
        c=s["colour"]
        if s["omega_m"] is None: x=.366; ax.errorbar(x,s["S8"],yerr=[[s["minus"]],[s["plus"]]],fmt="o",color=c,ms=13,lw=3,mec=BG,mew=.8,zorder=5)
        else:
            x=s["omega_m"]; cx,cy=x+.5*(s["omega_plus"]-s["omega_minus"]),s["S8"]+.5*(s["plus"]-s["minus"]); ax.add_patch(Ellipse((cx,cy),s["omega_plus"]+s["omega_minus"],s["plus"]+s["minus"],fc=c,ec="none",alpha=.16)); ax.errorbar(x,s["S8"],xerr=[[s["omega_minus"]],[s["omega_plus"]]],yerr=[[s["minus"]],[s["plus"]]],fmt="o",color=c,ms=13,lw=3,mec=BG,mew=.8,zorder=5)
        X,Y,h=place[s["name"]]; ax.text(X,Y,s["name"]+("\n(S\u2088 only)" if s["omega_m"] is None else ""),color=c,fontweight="bold",ha=h,va="center",linespacing=1.3)
    ax.plot(I["omega_m"],I["S8"],"*",ms=34,color=OR,mec=BG,mew=1.2,zorder=9); ax.text(.3115,.8095,"IHD, set by Planck alone",color=OR,fontweight="bold",fontsize=16,va="center"); ax.set_xlim(.262,.374); ax.set_ylim(.755,.885); ax.set_xticks([.28,.3,.32,.34,.36],["0.28","0.30","0.32","0.34","0.36"]); ax.set_yticks([.76,.78,.8,.82,.84,.86,.88],["0.76","0.78","0.80","0.82","0.84","0.86","0.88"]); ax.set_xlabel("Total matter fraction, \u03a9\u2098"); ax.set_ylabel("Clumpiness of matter, S\u2088"); ax.grid(color="#1B2442"); ax.set_axisbelow(True)
    q=ax.twiny(); q.set_xlim(ax.get_xlim()); t=[.72,.7,.68,.66,.64]; q.set_xticks([1-9e-5-v for v in t],["%.2f"%v for v in t]); q.set_xlabel("Information fraction today, $\\Omega_{\\mathrm{I}0}=1-\\Omega_{\\mathrm{m}0}-\\Omega_{\\mathrm{r}0}$",labelpad=8); q.spines["top"].set_visible(True); q.spines["top"].set_color("#6B779C"); [q.spines[k].set_visible(False) for k in ("left","right","bottom")]; plt.rcParams["mathtext.fontset"]="dejavusans"
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"Surveys of matter land on both sides of IHD",27,fontweight="bold"); T(.906,"The clumpiness IHD expects from the oldest light, against five measurements of the later universe.",14.5,"#D5DBEC")
    T(.033,"Published flat \u039bCDM results; bars hold 68%. Ovals ignore how the two axes are linked. The two DES results share data.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-038.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
