"""IHD-CAL-026: the matter power spectrum today, from the largest scales to the Lyman-alpha forest, on the Planck-only IHD theory branch.

Method of Tegmark & Zaldarriaga (astro-ph/0207047) as coded by Chabanier et al. 2019 (arXiv:1905.08103, github.com/marius311/mpk_compilation), rewritten in Python with the IHD background.
Each measurement is placed at the median wavenumber it responds to, at the height curve x (measured / predicted).  The points therefore depend on the curve and show consistency, not a model-free map.
Planck TT, EE and lensing are part of the IHD-CAL-021 fit.  DES Y1 cosmic shear and the eBOSS DR14 Lyman-alpha points are not.
    export MPK=/path/to/mpk_compilation
Run beside the IHD-CAL-021 scripts.  Writes IHD-CAL-026_results.json and IHD-CAL-026_fig1.png.
"""
import os,importlib.util,sys,json,numpy as np
from scipy.special import jv
from scipy.integrate import trapezoid as tz
s=importlib.util.spec_from_file_location("cal021model","IHD-CAL-021_Model.py"); M=importlib.util.module_from_spec(s); sys.modules["cal021model"]=M; s.loader.exec_module(M); camb=M.camb
D=os.environ.get("MPK","mpk_compilation")+"/dat/"; T0=2.7255; LM=2508; CK=299792.458
def quant(x,p,d):
    """20, 50 and 80 per cent points of |p| over x."""
    c=np.cumsum(abs(p)*d); c/=c[-1]; k=(c>0)&(c<1); return np.interp([.2,.5,.8],c[k],x[k])
def planck():
    e=D+"plik_lite_v22_TTTEEE.clik/clik/lkl_0/_external/"; lo=np.loadtxt(e+"blmin.dat").astype(int)[:215]; hi=np.loadtxt(e+"blmax.dat").astype(int)[:215]; w=np.loadtxt(e+"bweight.dat"); d=np.loadtxt(e+"cl_cmb_plik_v22.dat")[:,1]
    B=np.zeros((215,LM+1)); [B[i].__setitem__(slice(30+a,31+b),w[a:b+1]) for i,(a,b) in enumerate(zip(lo,hi))]
    c=np.fromfile(e+"c_matrix_plik_v22.dat",dtype=np.float64,offset=4,count=613*613).reshape(613,613); c=c+c.T-np.diag(np.diag(c)); L=np.loadtxt(D+"cls_commander_2018_rc_TT.dat")[:28]; l=np.arange(2,30); f=l*(l+1)/2/np.pi
    BT=np.zeros((243,LM+1)); BT[np.arange(28),l]=1; BT[28:]=B; CT=np.zeros((243,243)); CT[:28,:28]=np.diag((L[:,4]/f)**2); CT[28:,28:]=c[:215,:215]
    q=np.loadtxt(D+"planck_lensing_2018/smicadx12_Dec5_ftl_mv2_ndclpp_p_teb_agr2_bandpowers.dat"); BP=np.zeros((len(q),LM+1)); [BP[i].__setitem__(slice(int(a[1]),int(a[2])+1),1/(a[2]-a[1]+1)) for i,a in enumerate(q)]
    return dict(TT=(np.concatenate([L[:,3]/f,d[:215]]),CT,BT,[1,3,5,19]+[5]*2+[10]*5+[20]*7+[15]),EE=(d[414:],c[414:,414:],B[:199],[5,5]+[10]*5+[20]*6+[19]),PP=(q[:,4],np.diag(q[:,5]**2),BP,[1,1,2,2,2,3,3]))
def cmb(x,A,mod):
    p=M.params(mod,*x,lmax=2600,lens_acc=1); p.set_accuracy(AccuracyBoost=1.,lSampleBoost=4); r=camb.get_results(p); t=r.get_cmb_transfer_data(); l=np.arange(LM+1); u=l*(l+1.); g=np.zeros(LM+1); g[1:]=2*np.pi/u[1:]
    C=r.get_lensed_scalar_cls(LM,CMB_unit="muK"); C=dict(TT=C[:,0]*g/A**2,EE=C[:,1]*g/A**2,PP=r.get_lens_potential_cls(LM)[:,0]); W={}
    j=np.abs(np.asarray(t.L)[:,None]-l[None]).argmin(0)              # response to k at the nearest computed multipole
    for k,i in (("TT",0),("EE",1),("PP",2)): w=np.asarray(t.delta_p_l_k[i],np.float32)[j]**2; w[:2]=0; W[k]=w if k=="TT" else w*(u**2)[:,None].astype(np.float32)
    return t.q,C,W
def des(x,mod,Pl,Pn,r,h):
    """DES Y1 xi_minus in five redshift-averaged bins: measured, predicted, error and k range.  Nuisance values are the DES best fit shipped with the compilation."""
    R=lambda f:np.loadtxt(D+"des/DES_1YR_final_"+f); N={}
    for a in open(D+"des/base_DES_DESpriors.minimum"):
        v=a.split()
        if len(v)>2 and v[2].startswith("DES"): N[v[2]]=float(v[1])
    n=R("nz_source.dat"); th=np.radians(R("theta_bins.dat").ravel()/60); z=np.geomspace(1e-4,3.5,600); k=np.geomspace(1e-3,10,600); kp=np.geomspace(1e-3,100,600); om=(x[0]+x[1]+.06/94)/h**2; chi=r.comoving_radial_distance(z); Hz=r.h_of_z(z)
    G=np.sqrt(Pl.P(z,1.).ravel()/Pl.P(0.,1.)); nc=np.stack([Hz*np.interp(z-N["DES_DzS%d"%(i+1)],n[:,1],n[:,3+i],left=0,right=0) for i in range(4)],1)
    al=N["DES_AIA"]*((1+z)/1.62)**N["DES_alphaIA"]*.0134*om/G; pre=1.5*om*(100*h/CK)**2; wa=al[:,None]*nc/(chi*(1+z)*pre)[:,None]
    w=np.stack([[tz(nc[i:,j]*(1-chi[i]/chi[i:]),chi[i:]) for i in range(len(z))] for j in range(4)],1); q=pre*(chi*(1+z))[:,None]*(w-wa); IJ=[(i,j) for i in range(4) for j in range(i,4)]; sh=np.array([1+N["DES_m%d"%(i+1)] for i in range(4)])
    P=Pn.P(z,k); ell=np.outer(chi,k)-.5; Jn=[jv(4,t*ell) for t in th]; base=ell*(ell+.5)*P/chi[:,None]**2
    X=np.array([[.85/2/np.pi*tz(tz(base*J*(q[:,i]*q[:,j])[:,None],chi,axis=0),np.log(k))*sh[i]*sh[j] for J in Jn] for i,j in IJ])
    d=R("xim.dat")[:,3].reshape(10,20); cov=R("cov.dat")[200:400,200:400]; B=np.zeros((5,200)); [B[i].__setitem__([20*a+4*i+b for a in range(10) for b in range(4)],1) for i in range(5)]
    # non-linear mapping of k (Peacock & Dodds 1996), as in Tegmark & Zaldarriaga
    ns=x[4]; a,b,al2,be,V=.482*(1+ns/3)**-.947,.226*(1+ns/3)**-1.778,3.31*(1+ns/3)**-.244,.862*(1+ns/3)**-.287,11.55*(1+ns/3)**-.423; ol=1-om; g=2.5*om/(om**(4/7)-ol+(1+om/2)*(1+ol/70))
    fn=lambda y:y*((1+b*be*y+(a*y)**(al2*be))/(1+((a*y)**al2*g**3/(V*np.sqrt(y)))**be))**(1/be); kl=k[None]*(1+fn(k**3*Pl.P(z,k)/2/np.pi**2))**(-1/3)
    KN=np.empty((len(z),len(kp)))
    for i in range(len(z)): sl=np.gradient(np.log(k),np.log(kl[i])); KN[i]=np.exp(np.interp(np.log(kp),np.log(kl[i]),np.log(k))); o=kp>kl[i,-1]; KN[i,o]=k[-1]*(kp[o]/kl[i,-1])**sl[-1]
    e2=np.maximum(0,KN*chi[:,None]-.5); jac=np.gradient(np.log(KN),np.log(kp),axis=1); gr=Pl.P(z,np.minimum(kp,40))/Pl.P(0.,np.minimum(kp,40)); S=np.array([tz(jac*e2*(e2+1)*jv(4,t*e2)*gr*sum(q[:,i]*q[:,j] for i,j in IJ)[:,None]/chi[:,None]**2,chi,axis=0) for t in th]); K=[]
    for i in range(5):
        v=S[4*i:4*i+4].sum(0); f=np.argmax(v<0) if (v<0).any() else len(v); v=v.copy(); v[max(f-10,1):]=0; v[-10:]=0; K.append(quant(kp,v,np.gradient(np.log(kp))))
    return B@d.ravel(),B@X.ravel(),np.sqrt(np.diag(B@cov@B.T)),np.array(K)
def compute(br="theory",mod="ihd"):
    b=[a for a in json.load(open("IHD-CAL-021_results.json"))["best"] if a["bao"] is None and a["branch"]==br][0]; x=b["x"]; h=x[2]; p=M.params(mod,*x,lens_acc=1); r=camb.get_results(p)
    Pl=camb.get_matter_power_interpolator(p,nonlinear=False,hubble_units=False,k_hunit=False,kmax=50,zmax=3.5); Pn=camb.get_matter_power_interpolator(p,nonlinear=True,hubble_units=False,k_hunit=False,kmax=50,zmax=3.5); lin=lambda k:h**3*Pl.P(0.,np.asarray(k)*h)      # k in h/Mpc, P in (Mpc/h)^3
    k,C,W=cmb(x,b["A"],mod); dl=np.gradient(np.log(k)); tr=Pl.P(0.,np.clip(k,1e-5,40))/(np.exp(x[3])*1e-10*(k/.05)**(x[4]-1)); O={}
    for n,(d,c,B,nb) in planck().items():
        i=np.concatenate([[0],np.cumsum(nb)]); assert i[-1]==len(d),(n,i[-1],len(d)); R=np.zeros((len(nb),len(d))); [R[a].__setitem__(slice(i[a],i[a+1]),1) for a in range(len(nb))]; Q=R@B; th=Q@C[n]; w=Q@W[n]/tr; K=np.array([quant(k,v,dl) for v in w])/h; O[n]=dict(k=K,ratio=R@d/th,err=np.sqrt(np.diag(R@c@R.T))/th)
    d,t,e,K=des(x,mod,Pl,Pn,r,h); O["DES"]=dict(k=K/h,ratio=d/t,err=e/t); a=np.loadtxt(D+"lya/DR14_pm3d_19kbins.txt"); a[:,0]/=h; O["Lya"]=dict(k=np.stack([a[:,0]]*3,1),ratio=a[:,1]/lin(a[:,0]),err=a[:,2]/lin(a[:,0]))
    kk=np.geomspace(1e-4,12,400); J={n:dict(points=len(v["ratio"]),chi2_no_correlations=float((((v["ratio"]-1)/v["err"])**2).sum()),k_h_Mpc=v["k"][:,1].tolist(),ratio=v["ratio"].tolist(),error=v["err"].tolist()) for n,v in O.items()}; return dict(k=kk,P=lin(kk),lin=lin,O=O),J
NAMES=dict(TT=("Planck, temperature","#DCE4F7","o"),EE=("Planck, polarization","#8FC2FF","o"),PP=("Planck, lensing","#C3A6FF","D"),DES=("DES Y1, galaxy shapes","#7FE0B0","s"),Lya=("eBOSS, hydrogen clouds","#FF8FA3","s"))
def draw(R,J,name="IHD-CAL-026_fig1.png"):
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    OR,MU,BG,FG="#FFB547","#B4BEDA","#0B1124","#F4F0E6"
    plt.rcParams.update({"font.family":["Lato","Liberation Sans","DejaVu Sans"],"font.size":14,"axes.labelsize":14,"xtick.labelsize":12,"ytick.labelsize":12,"axes.spines.top":False,"axes.spines.right":False,"figure.facecolor":BG,"axes.facecolor":BG,"savefig.facecolor":BG,"text.color":FG,"axes.labelcolor":FG,"axes.edgecolor":"#6B779C","xtick.color":MU,"ytick.color":MU})
    fig=plt.figure(figsize=(12,9.4)); ax=fig.add_axes([.082,.375,.888,.455]); bx=fig.add_axes([.082,.135,.888,.17],sharex=ax); ax.plot(R["k"],R["P"],color=OR,lw=3.4,zorder=3)
    for n,v in R["O"].items():
        k=v["k"]; P=R["lin"](k[:,1]); xe=[k[:,1]-k[:,0],k[:,2]-k[:,1]] if n!="Lya" else None; _,c,m=NAMES[n]; ax.errorbar(k[:,1],P*v["ratio"],yerr=P*v["err"],xerr=xe,fmt=m,color=c,ms=6.5,lw=1.4,zorder=4,mec=BG,mew=.6); bx.errorbar(k[:,1],v["ratio"],yerr=v["err"],fmt=m,color=c,ms=6,lw=1.4,zorder=4,mec=BG,mew=.5)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(1.2e-4,9); ax.set_ylim(1,6e4); ax.set_ylabel("Clumpiness of matter, P(k)  [(Mpc/h)\u00b3]"); ax.tick_params(labelbottom=False); ax.minorticks_off(); ax.set_yticks([1,10,100,1e3,1e4],["1","10","100","1,000","10,000"]); ax.grid(axis="y",color="#26304F"); ax.set_axisbelow(True)
    ax.text(1.75e-3,420,"IHD, set by Planck alone",color=OR,fontsize=15,fontweight="bold")
    for i,(n,(t,c,m)) in enumerate(NAMES.items()): y=175*.45**i; ax.plot([1.95e-3],[y],m,color=c,ms=8); ax.text(2.4e-3,y,t,color=c,va="center")
    tx=ax.secondary_xaxis("top"); h=.679; u=[1e4,1e3,100,10,1]; tx.set_xticks([2*np.pi/(a*3.2616/3.2616)/h for a in [v/3.2616e0 for v in u]],["%s"%format(int(a),",") for a in u]); tx.minorticks_off(); tx.set_xlabel("Size of the clump, in millions of light years"); tx.spines["top"].set_color("#6B779C")
    bx.axhline(1,color=OR,lw=2.6,zorder=1); bx.set_ylim(.35,1.65); bx.set_yticks([.5,1,1.5],["0.5","1","1.5"]); bx.set_ylabel("Measured / IHD"); bx.set_xlabel("Wavenumber k  (h/Mpc)   large scales \u2192 small scales"); bx.set_xticks([1e-3,.01,.1,1],["0.001","0.01","0.1","1"]); bx.minorticks_off()
    T=lambda y,t,z,c=FG,**k:fig.text(.022,y,t,fontsize=z,color=c,va="center",**k); T(.964,"One curve for every scale we can measure",27,fontweight="bold"); T(.918,"How unevenly matter is spread, from clouds of hydrogen to the whole visible universe. The line is IHD, fitted to Planck only.",14.5,"#D5DBEC")
    T(.036,"Each point is placed using the curve itself, so this shows consistency. The galaxy shapes and hydrogen clouds were not in the fit.\nJohn Kyle Gregory, Information Horizon Dynamics. IHD-CAL-026.",11.5,MU,linespacing=1.5); fig.savefig(name,dpi=250); plt.close(fig)
if __name__=="__main__":
    R,J=compute(); L=compute("lcdm","lcdm")[1]; json.dump(dict(ihd_theory=J,lcdm=L),open("IHD-CAL-026_results.json","w"),indent=1); draw(R,J)
    for n in J: print(n,J[n]["points"],"IHD %.2f LCDM %.2f"%(J[n]["chi2_no_correlations"],L[n]["chi2_no_correlations"]),np.round(J[n]["k_h_Mpc"],4)[:20],np.round(J[n]["ratio"],3)[:20],np.round(J[n]["error"],3)[:20])
