"""IHD-CAL-030: the temperature of the oldest light through time, against the law IHD uses.

IHD takes radiation to dilute as (1+z)^4 with the number of photons conserved, so T(z) = T0 (1+z).  The energy floor eps_I = (pi^2/4) L_hbar^2 u_gamma is tied to today's photon energy density u_gamma, so T0 sets it.
Test: fit T = T0 (1+z)^(1-beta) with T0 fixed at the COBE/FIRAS value.  IHD (and LCDM) give beta = 0.
Data: 18 Planck cluster values (arXiv:1311.4694, Tables 3 and 4), 12 South Pole Telescope cluster values (arXiv:1312.2462, as listed in arXiv:2505.02909), 14 absorption values as listed in arXiv:2404.05037,
and the newer ALMA values at z = 0.68 (arXiv:2602.22399) and z = 0.89 (arXiv:2509.20760, which replaces 5.08 +- 0.10 K for the same source).  Writes IHD-CAL-030_results.json and IHD-CAL-030_fig1.png.
"""
import json,numpy as np
from scipy.optimize import minimize_scalar,brentq
from scipy.stats import chi2
T0=2.72548; ET0=.00057; SYS=.013
PL=((.036,2.888,.039),(.076,2.931,.017),(.126,3.059,.032),(.172,3.197,.030),(.221,3.288,.032),(.273,3.416,.038),(.323,3.562,.050),(.375,3.717,.063),(.424,3.971,.071),(.471,3.943,.112),(.525,4.380,.119),(.565,4.075,.156),(.619,4.404,.194),(.676,4.779,.278),(.718,4.933,.371),(.783,4.515,.621),(.870,5.356,.617),(.972,5.813,1.025))
SP=((.129,3.01,.11,.14),(.265,3.44,.13,.16),(.371,3.53,.14,.18),(.416,3.82,.15,.19),(.447,4.09,.19,.25),(.499,4.16,.20,.27),(.590,4.62,.26,.36),(.628,4.45,.23,.31),(.681,4.72,.27,.39),(.742,5.01,.33,.49),(.887,4.97,.19,.24),(1.022,5.37,.18,.22))
AB=((.68,4.50,.17,.17),(.89,5.13,.06,.06),(1.73,7.9,1.4,1.7),(1.77,6.6,1.1,1.2),(1.78,7.2,.8,.8),(1.97,7.9,1.0,1.0),(2.04,8.6,1.4,1.9),(2.34,10,4,4),(2.42,9.0,.7,.9),(2.53,9.8,.6,.7),(2.63,10.8,3.3,1.4),(2.69,10.4,.7,.8),(3.02,12.1,3.2,1.7),(3.09,12.9,4.5,3.3),(3.29,15.2,4.2,1.0),(6.34,23.1,6.7,7.1))
P=[(z,t,e,e) for z,t,e in PL]; SETS=(("Planck clusters",P),("South Pole clusters",list(SP)),("Gas in front of quasars",list(AB)))
def chi(b,D,planck):
    """Two-sided errors: the side facing the curve.  The Planck systematic error is one shift shared by its bins, profiled out."""
    q=0
    for i,(n,d) in enumerate(SETS):
        if not D[i]: continue
        d=np.array(d); m=T0*(1+d[:,0])**(1-b); r=d[:,1]-m; e=np.where(r>0,d[:,2],d[:,3]); w=e**-2
        if i==0: r=r-(r*w).sum()/(w.sum()+SYS**-2); q+=((d[:,1]-m-r)[0]/SYS)**2
        q+=(r*r*w).sum()
    return float(q)
def compute():
    J=dict(T0=[T0,ET0],fits=[])
    for lab,D in (("all",(1,1,1)),("Planck clusters",(1,0,0)),("South Pole clusters",(0,1,0)),("absorption",(0,0,1))):
        f=lambda b:chi(b,D,1); o=minimize_scalar(f,bounds=(-.3,.3),method="bounded",options=dict(xatol=1e-9)); g=lambda b:f(b)-o.fun-1; lo=o.x-brentq(g,o.x-.4,o.x); hi=brentq(g,o.x,o.x+.4)-o.x; n=sum(len(s[1]) for s,k in zip(SETS,D) if k); J["fits"].append(dict(data=lab,values=n,beta=o.x,minus=lo,plus=hi,sigma=o.x/(lo if o.x>0 else hi),chi2_at_ihd=f(0),p=float(chi2.sf(f(0),n)),chi2_best=o.fun))
    J["photon_energy_density_eV_cm3"]=float(np.pi**2/15*(8.617333262e-5*T0)**4/(1.973269804e-5)**3); json.dump(J,open("IHD-CAL-030_results.json","w"),indent=1); return J
def draw(J,name="IHD-CAL-030_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,BL,RO,MU,BG,FG,GN="#FFB547","#8FC2FF","#FF8FA3","#B4BEDA","#0B1124","#F4F0E6","#7FE0B0"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.445,.888,.405]); bx=fig.add_axes([.082,.135,.888,.205]); X=np.log1p; g=np.linspace(0,7,300); ax.plot(X(g),T0*(1+g),color=OR,lw=3.4,zorder=2); bx.axhline(1,color=OR,lw=3,zorder=1); ax.plot(0,T0,"*",color=OR,ms=24,mec=BG,mew=1,zorder=6)
    for (n,d),c,m,k in zip(SETS,(RO,BL,GN),("o","s","D"),(8,7,8.5)):
        d=np.array(d); ax.errorbar(X(d[:,0]),d[:,1],yerr=d[:,2:4].T,fmt=m,color=c,ms=k,lw=2,mec=BG,mew=.7,label="%s (%d)"%(n,len(d)),zorder=4); t=T0*(1+d[:,0]); bx.errorbar(X(d[:,0]),d[:,1]/t,yerr=d[:,2:4].T/t,fmt=m,color=c,ms=k-1,lw=1.8,mec=BG,mew=.6,zorder=4)
    zt=[0,.2,.5,1,2,3,4,5,6]
    for a in (ax,bx): a.set_xlim(-.02,X(6.9)); a.set_xticks(X(zt),[str(v) for v in zt]); a.grid(axis="y",color="#26304F"); a.set_axisbelow(True)
    ax.set_yscale("log"); ax.set_ylim(2.3,34); ax.set_yticks([3,5,10,20,30],["3","5","10","20","30"]); ax.minorticks_off(); ax.set_ylabel("Temperature (K)"); ax.legend(frameon=False,loc="upper left",fontsize=13.5); ax.text(.055,2.60,"Today: 2.725 K",color=OR,va="center",fontweight="bold"); ax.text(X(4.1),11.3,"T = 2.725 (1 + z)",color=OR,va="center",fontweight="bold"); bx.set_ylim(.6,1.4); bx.set_yticks([.75,1,1.25]); bx.set_ylabel("Measured / IHD"); bx.set_xlabel("Redshift z   (today \u2192 long ago)")
    T=lambda y,t,s,c=FG,**k:fig.text(.022,y,t,fontsize=s,color=c,va="center",**k); T(.957,"The universe was hotter, exactly on schedule",27,fontweight="bold"); T(.906,"The oldest light cools as space expands. Its temperature has been taken all the way back to redshift 6.3.",14.5,"#D5DBEC")
    T(.033,"The line has no adjustable part. \u039bCDM uses the same law.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-030.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": J=compute(); draw(J); print(json.dumps(J,indent=1))
