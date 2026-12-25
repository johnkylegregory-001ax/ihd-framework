"""IHD-CAL-028: does supernova light gain accessibility depth on its way?  A test of the differential accessibility X_A of Revisions 11 and 13.

Revision 13: A_u(1->2) = exp[-int X_A dZ], Z = ln(1+z), X_A = dD_I/dZ, for a named channel (D12).
Assumption made here, not in the revisions: in the supernova channel the accessible fraction is the received fraction of the light, so Delta mu = (2.5/ln 10) D.
Fit: D = X_A ln(1+z) with constant X_A (accessibility elasticity) on the IHD-CAL-021 best fit to Planck.  Each set's absolute magnitude is marginalised.
It then asks whether the same effect could explain the nearby H0 value (IHD-CAL-027).  Supernova brightness is set by calibrators at z of about 0.005 and used at z of about 0.05.
Loss D between the two makes the far supernovae look farther and lowers the inferred H0: H0_inferred = H0 exp(-D/2).  Raising it to the nearby value needs D = -2 ln(H0_near/H0_IHD), a gain.
Needs the IHD-CAL-021 and IHD-CAL-022 scripts beside it.  Writes IHD-CAL-028_results.json and IHD-CAL-028_fig1.png.
"""
import importlib.util,sys,json,numpy as np
s=importlib.util.spec_from_file_location("cal022","IHD-CAL-022_Supernovae.py"); S22=importlib.util.module_from_spec(s); sys.modules["cal022"]=S22; s.loader.exec_module(S22); DE=S22.DE
K=2.5/np.log(10); NEAR=(73.50,.81); ZC,ZF=.005,.05; COL=dict(pantheonplus=("#DCE4F7","o"),union3=("#FF8FA3","s"),desy5=("#8FC2FF","^"),dovekie=("#7FE0B0","D"))
def fit(S,D):
    """Generalised least squares for (offset, X_A)."""
    mu=5*np.log10((1+S.zhel)*np.interp(S.zcmb,S22.Z,D))+25; r=S.mag-mu; A=np.stack([np.ones(len(r)),K*np.log1p(S.zcmb)],1); H=A.T@S.icov@A; C=np.linalg.inv(H); p=C@(A.T@(S.icov@r)); q=r-A@p; o=(S.icov@r).sum()/S.icov.sum(); return p,np.sqrt(np.diag(C)),float(q@S.icov@q),float((r-o)@S.icov@(r-o))
def compute():
    B={b["branch"]:b for b in json.load(open("IHD-CAL-021_results.json"))["best"] if b["bao"] is None}; D={b:S22.distance(m,B[b]["x"]) for b,m in (("theory","ihd"),("lcdm","lcdm"))}; H=json.load(open("IHD-CAL-027_results.json"))["early"][0]; R={}; J=dict(sets=[])
    for k,n in S22.SETS:
        S=DE.supernovae(k); p,e,c,c0=fit(S,D["theory"]); pl,el,_,_=fit(S,D["lcdm"]); r,zb,rb,eb=S22.residual(S,D["theory"]); R[k]=(zb,rb,eb,p,e); J["sets"].append(dict(set=n,values=len(S.mag),X_A=float(p[1]),error=float(e[1]),sigma=float(p[1]/e[1]),delta_chi2=c-c0,X_A_on_lcdm=float(pl[1]),depth_at_z1=float(p[1]*np.log(2)),depth_error_at_z1=float(e[1]*np.log(2)),H0_shift=float(-H['H0']*p[1]*np.log((1+ZF)/(1+ZC))/2),H0_shift_error=float(H['H0']*e[1]*np.log((1+ZF)/(1+ZC))/2)))
    d=-2*np.log(NEAR[0]/H["H0"]); L=np.log((1+ZF)/(1+ZC)); J["h0_gap"]=dict(H0_near=NEAR,H0_ihd=[H["H0"],H["error"]],z_calibrators=ZC,z_used=ZF,depth_needed=float(d),error=float(2*NEAR[1]/NEAR[0]),magnitudes=float(K*d),X_A_needed=float(d/L),X_A_needed_error=float(2*NEAR[1]/NEAR[0]/L)); json.dump(J,open("IHD-CAL-028_results.json","w"),indent=1); return R,J
def draw(R,J,name="IHD-CAL-028_fig1.png"):
    plt=S22.style(); OR,MU,BG,FG,GN="#FFB547","#B4BEDA","#0B1124","#F4F0E6","#C3A6FF"; fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.515,.888,.335]); bx=fig.add_axes([.27,.135,.70,.29]); x=np.linspace(0,np.log(3.4),100); ax.axhline(0,color=OR,lw=3)
    for (k,n) in S22.SETS:
        c,m=COL[k]; zb,rb,eb,p,e=R[k]; ax.errorbar(np.log1p(zb),(rb-p[0]*0)/K,yerr=eb/K,fmt=m,color=c,ms=7.5,lw=1.5,mec=BG,mew=.5,label=n,zorder=4)
    g=J["h0_gap"]; xs=np.linspace(np.log(1+ZC),.2,50); ax.plot(xs,g["X_A_needed"]*(xs-xs[0]),color=GN,lw=3,zorder=3); ax.text(.095,-.215,"Slope needed to explain the nearby H\u2080",color=GN,ha="left",va="center",fontweight="bold",fontsize=13)
    ax.text(1.068,.022,"Nothing lost",color=OR,ha="center",va="bottom",fontweight="bold",fontsize=13); ax.set_xlim(0,1.22); ax.set_ylim(-.27,.29); ax.set_yticks([-.2,-.1,0,.1,.2],["\u22120.2","\u22120.1","0","0.1","0.2"]); ax.set_ylabel("Depth D, relative\nto the IHD curve"); zt=[0,.1,.2,.5,1,2]; ax.set_xticks(np.log1p(zt),[str(v) for v in zt]); ax.set_xlabel("Redshift z  (evenly spaced in ln(1+z))"); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True); ax.legend(frameon=False,ncol=4,loc="upper left",fontsize=12.5,handletextpad=.3,columnspacing=1.4)
    bx.axvline(0,color=OR,lw=3); bx.set_ylim(-3.6,.6); L=[]
    for i,q in enumerate(J["sets"]): k=S22.SETS[i][0]; c,m=COL[k]; bx.errorbar(q["X_A"],-i,xerr=q["error"],fmt=m,color=c,ms=10,lw=2.6); L.append(q["set"]); bx.text(1.0,-i,("%+.3f \u00b1 %.3f"%(q["X_A"],q["error"])).replace("-","\u2212"),transform=bx.get_yaxis_transform(),ha="right",va="center",color=c)
    w=max(abs(q["X_A"])+1.6*q["error"] for q in J["sets"]); bx.set_xlim(-w,w*1.25); bx.text(.006,.47,"light lost \u2192",color=MU,va="center",fontsize=12.5); bx.text(-.006,.47,"\u2190 light gained",color=MU,ha="right",va="center",fontsize=12.5); bx.set_yticks([0,-1,-2,-3],L); bx.tick_params(axis="y",length=0,labelcolor=FG,labelsize=13); bx.spines["left"].set_visible(False); bx.set_xlabel("Differential accessibility X_A = dD / d ln(1+z)".replace("X_A","$X_A$"))
    T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.957,"Is any light lost on its way to us?",27,fontweight="bold"); T(.906,"Revisions 11 and 13 let each kind of probe lose accessibility with redshift. Supernovae show how much.",14.5,"#D5DBEC")
    T(.033,"Assumes the accessible fraction is the received fraction of the light. Curve fitted to Planck only.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-028.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__": a=compute(); draw(*a); print(json.dumps(a[1],indent=1))
