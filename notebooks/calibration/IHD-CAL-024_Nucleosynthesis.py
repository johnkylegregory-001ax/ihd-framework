"""IHD-CAL-024: deuterium and helium from the first minutes, at the baryon density that Planck gives on the IHD theory branch.

The information sector is below 1e-29 of the total energy at that time, so IHD enters only through omega_b = Omega_b h^2.  The abundances come from the PRIMAT and PArthENoPE tables that ship with CAMB.
Reads IHD-CAL-021_results.json.  Writes IHD-CAL-024_results.json and IHD-CAL-024_fig1.png.
"""
import json,os,numpy as np,camb
from camb import bbn
from scipy.optimize import brentq
DH_OBS,DH_ERR=2.513,.028      # 10^5 D/H, 12 absorbers, as adopted in arXiv:2601.22239
YP_OBS,YP_ERR=.2458,.0013     # LBT Y_p Project, arXiv:2601.22238
TABLES=(("PRIMAT 2024","PRIMAT_Yp_DH_ErrorMC_2024.dat"),("PRIMAT 2021","PRIMAT_Yp_DH_ErrorMC_2021.dat"),("PArthENoPE 2017","PArthENoPE_880.2_standard.dat"),("PArthENoPE 2017, Marcucci rate","PArthENoPE_880.2_marcucci.dat"))
one=lambda v:float(np.ravel(v)[0])
def compute():
    C={c["branch"]:c for c in json.load(open("IHD-CAL-021_results.json"))["chains"] if c["bao"] is None}
    J=dict(observed=dict(DH_1e5=[DH_OBS,DH_ERR],Yp=[YP_OBS,YP_ERR]),omega_b={b:C[b]["omega_b"][:2] for b in ("theory","lcdm")},predictions=[],omega_b_from_deuterium=[])
    for n,t in TABLES:
        P=bbn.BBN_table_interpolator(t); err="sig(D/H)" in P.interpolators; dh=lambda x:one(P.DH(x))*1e5
        for b in ("theory","lcdm"):
            w,s=C[b]["omega_b"][:2]; nuc=one(P.get("sig(D/H)",w))*1e5 if err else None; prop=abs(dh(w+s)-dh(w-s))/2; y=one(P.Y_p(w)); ye=one(P.get("sig(Yp^BBN)",w)) if err else 0.
            J["predictions"].append(dict(table=n,branch=b,DH_1e5=dh(w),error_from_omega_b=prop,error_nuclear=nuc,DH_sigma=(dh(w)-DH_OBS)/(DH_ERR**2+prop**2+(nuc or 0)**2)**.5,Yp=y,Yp_sigma=(y-YP_OBS)/(YP_ERR**2+ye**2)**.5))
        w=brentq(lambda x:dh(x)-DH_OBS,.018,.026); sl=abs(dh(w+1e-4)-dh(w-1e-4))/2e-4; J["omega_b_from_deuterium"].append(dict(table=n,omega_b=w,error=(DH_ERR**2+(one(P.get("sig(D/H)",w))*1e5 if err else 0)**2)**.5/sl,nuclear_error_included=err))
    json.dump(J,open("IHD-CAL-024_results.json","w"),indent=1); return J
def draw(J,name="IHD-CAL-024_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,RO,MU,BG,FG="#FFB547","#8FC2FF","#FF8FA3","#B4BEDA","#0B1124","#F4F0E6"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    P=bbn.BBN_table_interpolator(TABLES[0][1]); w=np.geomspace(.006,.04,300); y=np.array([one(P.Y_p(v)) for v in w]); d=np.array([one(P.DH(v)) for v in w]); wb,s=J["omega_b"]["theory"]
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.10,.635,.87,.215]); bx=fig.add_axes([.10,.385,.87,.225],sharex=ax); cx=fig.add_axes([.265,.125,.705,.155])
    for a,v,o,e,c in ((ax,y,YP_OBS,YP_ERR,RO),(bx,d*1e5,DH_OBS,DH_ERR,BL)): a.axhspan(o-e,o+e,color=c,alpha=.75,lw=0); a.axvspan(wb-3*s,wb+3*s,color=OR,alpha=.9,lw=0,zorder=1); a.plot(w,v,color="#DCE4F7",lw=3.2,zorder=3); a.plot([wb],[np.interp(wb,w,v)],"o",ms=13,color=OR,mec=BG,mew=2,zorder=5)
    ax.set_xscale("log"); bx.set_yscale("log"); ax.set_xlim(.006,.04); ax.set_ylim(.228,.256); bx.set_ylim(.8,20); ax.set_yticks([.23,.24,.25],["23%","24%","25%"]); bx.set_yticks([1,2,5,10],["1","2","5","10"]); bx.set_xticks([.006,.01,.02,.03,.04],["0.006","0.01","0.02","0.03","0.04"]); ax.minorticks_off(); bx.minorticks_off(); ax.tick_params(labelbottom=False)
    ax.set_ylabel("Helium\n(share of mass)"); bx.set_ylabel("Deuterium\n(per 100,000 H)"); bx.set_xlabel("Density of ordinary matter, \u03a9_b h\u00b2".replace("\u03a9_b","$\\Omega_b$"))
    ax.text(.0062,YP_OBS+.0021,"Measured in nearby gas-rich galaxies",color=RO,va="bottom"); bx.text(.0062,DH_OBS*.93,"Measured in ancient gas clouds",color=BL,va="top"); ax.text(wb*1.03,.2345,"IHD, from the\noldest light",color=OR,fontweight="bold",fontsize=15,va="center"); bx.text(.0102,11.6,"What nuclear physics makes",color="#DCE4F7",va="center")
    cx.axvspan(DH_OBS-DH_ERR,DH_OBS+DH_ERR,color=BL,alpha=.45,lw=0); cx.axvline(DH_OBS,color=BL,lw=2); Q=[p for p in J["predictions"] if p["branch"]=="theory"]; L=["PRIMAT 2024","PRIMAT 2021","PArthENoPE 2017*","PArthENoPE 2017, other rate*"]
    for i,p in enumerate(Q): cx.errorbar(p["DH_1e5"],-i,xerr=(p["error_from_omega_b"]**2+(p["error_nuclear"] or 0)**2)**.5,fmt="o",ms=9,color=OR,lw=2.2); cx.text(2.655,-i,("%+.1f\u03c3"%p["DH_sigma"]).replace("-","\u2212"),va="center",ha="right",color=FG)
    cx.set_yticks([0,-1,-2,-3],L); cx.set_ylim(-3.6,.6); cx.set_xlim(2.36,2.66); cx.spines["left"].set_visible(False); cx.tick_params(axis="y",length=0,labelcolor=FG); cx.set_xlabel("Deuterium, close up: orange is the IHD value for each set of nuclear rates")
    T=lambda yy,t,z,c=FG,**k:fig.text(.022,yy,t,fontsize=z,color=c,va="center",**k); T(.957,"The first minutes: helium agrees, deuterium is close",27,fontweight="bold"); T(.906,"The oldest light fixes the density of ordinary matter. Nuclear physics then says how much helium and deuterium came out.",14.5,"#D5DBEC")
    T(.033,"* These two tables give no nuclear error, so their gaps are overstated. The orange band is three times the Planck error.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-024.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": J=compute(); draw(J); print(json.dumps(J,indent=1))
