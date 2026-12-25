"""IHD-CAL-021 (fit): the full Planck 2018 likelihood on the IHD background, against flat LCDM.

Branches  free    : omega_b, omega_c, h (c = eps_I/(L^2 u_gamma) follows)
          theory  : c = pi^2/4 held, omega_c follows (one parameter fewer), D17.3A-7
          frozen  : c and H0 held at the frozen values (two parameters fewer), D17.3A-6
Every branch also frees ln(10^10 A_s), n_s, tau and the Planck calibration.
CAMB is run on a design of points; cubic polynomials in (omega_b, omega_c, theta_*, ln A_s, n_s, tau) carry it between them,
and every best fit plus a set of posterior points is recomputed with CAMB itself.
    python IHD-CAL-021_Fit.py train        about 6 min on three cores
    python IHD-CAL-021_Fit.py fit 30000    about 10 min
    python IHD-CAL-021_Fit.py check        about 1 min
Run it from this folder.  Needs camb, cobaya, numpy, scipy, IHD-CAL-017_BAO.py and github.com/CobayaSampler/bao_data in .cache/bao_data.
"""
import os
for _v in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS"): os.environ.setdefault(_v,"1")
import importlib.util,sys,json,time,itertools,numpy as np,multiprocessing as mp
def load(n,f):
    s=importlib.util.spec_from_file_location(n,f); m=importlib.util.module_from_spec(s); sys.modules[n]=m; s.loader.exec_module(m); return m
LK=load("cal021lk","IHD-CAL-021_Likelihood.py"); M=LK.M
os.environ.setdefault("BAO_DATA",os.path.abspath(".cache/bao_data")); K=load("cal017",os.environ.get("CAL017","IHD-CAL-017_BAO.py"))
SV={n:K.Survey(n) for n in ("SDSS","DESI DR2")}; ZB=np.concatenate([SV[n].zall for n in SV]); NS=len(SV["SDSS"].zall)
MID=np.array([.02237,.1200,.6736,3.044,.9649,.0544]); HW=np.array([.0009,.0078,.0,.085,.026,.036]); CH=".cache/IHD-CAL-021_%s.npz"
def run(model,x,la=2,acc=1.):
    p=M.params(model,*x,lmax=LK.LMAX+200,lens_acc=la,acc=acc,lacc=acc); p.WantTransfer=True; p.Transfer.PK_num_redshifts=1; p.Transfer.PK_redshifts=[0.]
    d,r=LK.spectra(p); q=r.get_derived_params(); D=r.comoving_radial_distance(ZB); H=r.hubble_parameter(ZB)
    return d,np.concatenate([[q["thetastar"],q["rdrag"],q["rstar"],r.get_sigma8_0()],D,H])
def job(a):
    m,x=a; d,e=run(m,x); return np.concatenate([d["tt"],d["te"],d["ee"],d["bb"],d["pp"]]).astype(np.float64),e
def design(n,seed):
    from scipy.stats import qmc
    u=2*qmc.Sobol(6,seed=seed).random(n)-1; X=np.empty((n,6))
    for i in (0,1,3,4,5): X[:,i]=MID[i]+HW[i]*u[:,i]
    X[:,2]=MID[2]-4.4*(X[:,1]-MID[1])+3.*(X[:,0]-MID[0])+.012*u[:,2]           # follows the acoustic-angle degeneracy
    return X
def terms(U,deg=3):
    U=np.atleast_2d(U); n=U.shape[1]; return np.stack([np.prod(U[:,list(c)],1) if c else np.ones(len(U)) for d in range(deg+1) for c in itertools.combinations_with_replacement(range(n),d)],1)
class Emu:
    def __init__(s,model,hold=40):
        f=np.load(CH%model); X,Y,E=f["X"],f["Y"],f["E"]; n=len(X)-hold; s.model=model; s.X=X; s.Y=Y; s.E=E; s.n=n
        s.a=X[:,:3].mean(0); s.b=X[:,:3].std(0)*2; s.G=np.linalg.lstsq(terms((X[:n,:3]-s.a)/s.b),E[:n],rcond=None)[0]
        V=np.column_stack([X[:,0],X[:,1],E[:,0],X[:,3:]]); s.va=V.mean(0); s.vb=V.std(0)*2; s.W=np.linalg.lstsq(terms((V[:n]-s.va)/s.vb),Y[:n],rcond=None)[0]
        s.s8=np.linalg.lstsq(terms((V[:n]-s.va)/s.vb),E[:n,3],rcond=None)[0]; s.nl=LK.LMAX+1
    def geo(s,x): return (terms((np.asarray(x[:3])-s.a)/s.b)@s.G)[0]
    def cls(s,x):
        e=s.geo(x); v=np.array([x[0],x[1],e[0],*x[3:6]]); t=terms((v-s.va)/s.vb); y=(t@s.W)[0].reshape(5,s.nl); return dict(zip(("tt","te","ee","bb","pp"),y)),e,float((t@s.s8)[0])
def bao(e,name):
    s=SV[name]; o=0 if name=="SDSS" else NS; n=len(s.zall); D=e[4:4+len(ZB)][o:o+n]; H=e[4+len(ZB):][o:o+n]; z=s.zall; rd=e[1]
    T=dict(DM=D/rd,DH=K.CK/H/rd); T["DV"]=(z*T["DM"]**2*T["DH"])**(1/3); c=0; i=0
    for k in s.g: v=k["d"]-np.array([T[q][i+j] for j,q in enumerate(k["q"])]); c+=v@k["ic"]@v; i+=len(v)
    for zz,q,f in s.grids: c+=float(f(T["DV"][i])) if q=="DV" else float(f(T["DM"][i],T["DH"][i])); i+=1
    return float(c)
KNR=None
def setK():
    """Radiation plus neutrinos today, h^2 Omega, as CAMB counts them."""
    global KNR; r=M.camb.get_background(M.base(*MID[:3]),no_thermo=True); KNR=(1-r.get_Omega("de"))*MID[2]**2-MID[0]-MID[1]
def cval(wb,wc,h): ode=1-(wb+wc+KNR)/h**2; return M.alpha_from(ode)*M.RHO100*h*h/M.LU
def wc_c(c,wb,h): al=c*M.LU/(M.RHO100*h*h); return h*h*(1-al*(1-M.g(np.sqrt(al/(1+al)))/M.L_HBAR))-KNR-wb
C0=M.AL0*M.RHO100*(M.H00/100)**2/M.LU
FREE={"free":(0,1,2,3,4,5),"lcdm":(0,1,2,3,4,5),"theory":(0,2,3,4,5),"frozen":(0,3,4,5)}
def full(br,v):
    """Sampled vector (last entry A_planck) to (omega_b, omega_c, h, lnAs, ns, tau), A."""
    v=np.asarray(v,float)
    if br in("free","lcdm"): return v[:6],v[6]
    if br=="theory": return np.array([v[0],wc_c(M.CINF,v[0],v[1]),*v[1:5]]),v[5]
    h=M.H00/100; return np.array([v[0],wc_c(C0,v[0],h),h,*v[1:4]]),v[4]
def start(br):
    m=dict(free=[.02237,.12,.672,3.044,.965,.0544,1.],lcdm=[.02237,.12,.6736,3.044,.965,.0544,1.],theory=[.0224,.6786,3.05,.967,.057,1.],frozen=[.0224,3.05,.967,.057,1.])[br]
    s=dict(free=[1.5e-4,1.2e-3,5.4e-3,.014,.0042,.007,.0025],lcdm=[1.5e-4,1.2e-3,5.4e-3,.014,.0042,.007,.0025],theory=[1.4e-4,3.5e-4,.014,.004,.007,.0025],frozen=[1.4e-4,.014,.004,.007,.0025])[br]; return np.array(m),np.array(s)
P=E=None
def init(models):
    global P,E; setK(); P=LK.Planck(); E={m:Emu(m) for m in models}
def total(br,v,sv=None,parts=False,direct=False):
    x,A=full(br,v); m="lcdm" if br=="lcdm" else "ihd"
    if not direct:
        if np.any(np.abs(x[[0,1,3,4,5]]-MID[[0,1,3,4,5]])>HW[[0,1,3,4,5]]*1.02) or not .9<A<1.1: return 1e30
        d,e,s8=E[m].cls(x)
    else: d,e=run(m,x,*direct) if isinstance(direct,tuple) else run(m,x); s8=e[3]
    q=P.parts(d,A)
    if sv: q["bao"]=bao(e,sv)
    return (q,e,s8) if parts else (lambda t:t if np.isfinite(t) else 1e30)(sum(q.values()))
def best(br,sv):
    from scipy.optimize import minimize
    m,s=start(br); f=lambda u:total(br,m+s*u,sv); u=np.zeros(len(m)); b=None
    for k in range(6):
        r=minimize(f,u,method="Powell",options=dict(xtol=1e-4,ftol=1e-9,maxiter=4000)) if k%2==0 else minimize(f,u,method="Nelder-Mead",options=dict(xatol=1e-4,fatol=1e-6,maxiter=4000,adaptive=True)); u=r.x
        if b is not None and b-r.fun<1e-4: break
        b=r.fun
    return m+s*u,float(r.fun)
def chain(a):
    br,sv,seed,N=a; rng=np.random.default_rng(seed); x,_=best(br,sv); m,s=start(br); n=len(m); C=np.diag((.5*s)**2); c=total(br,x,sv); H=[]; O=[]; W=max(1500,N//5)
    for i in range(N):
        if i in(500,W//2,W): C=np.cov(np.array(H[len(H)//3:]).T)
        y=rng.multivariate_normal(x,C*2.38**2/n); cy=total(br,y,sv)
        if np.log(rng.random())<(c-cy)/2: x,c=y,cy
        H.append(x)
        if i>W and i%10==0:
            z,A=full(br,x); e=E["lcdm" if br=="lcdm" else "ihd"].cls(z); om=(z[0]+z[1]+.0006451439)/z[2]**2; O.append([*z,A,c,cval(*z[:3]),om,e[2],e[1][0],e[1][1]])
    return br,sv,seed,np.array(O)
COL=["omega_b","omega_c","h","lnAs","ns","tau","A_planck","chi2","c","Omega_m","sigma8","100theta","r_drag"]

def train(model,n=512):
    os.makedirs('.cache',exist_ok=True); X=design(n,3); t=time.time()
    with mp.get_context("spawn").Pool(3) as p: R=p.map(job,[(model,x) for x in X],chunksize=4)
    np.savez(CH%model,X=X,Y=np.array([r[0] for r in R]),E=np.array([r[1] for r in R])); print(model,"trained %d in %.0f s"%(n,time.time()-t),flush=True)
CASES=[(b,v) for v in (None,"DESI DR2","SDSS") for b in ("lcdm","free","theory","frozen")]
CHAINS=[("lcdm",None),("free",None),("theory",None),("frozen",None),("free","DESI DR2"),("free","SDSS"),("theory","DESI DR2"),("theory","SDSS")]
def bjob(a):
    br,sv=a; v,f=best(br,sv); q,e,s8=total(br,v,sv,parts=True); d,ed,sd=total(br,v,sv,parts=True,direct=True); z,A=full(br,v)
    return dict(branch=br,bao=sv,v=v.tolist(),x=z.tolist(),A=float(A),chi2_emulator=f,parts=d,chi2=float(sum(d.values())),c=float(cval(*z[:3])),H0=100*float(z[2]),Omega_m=float((z[0]+z[1]+.0006451439)/z[2]**2),sigma8=float(sd),theta100=float(ed[0]),n_free=len(v))
def holdout(model,n=40):
    """Emulated against direct chi^2 on design points that were left out of the polynomial fit (they span the whole box)."""
    e=E[model]; o=[]
    for x,y in zip(e.X[-n:],e.Y[-n:]):
        d=dict(zip(("tt","te","ee","bb","pp"),y.reshape(5,e.nl))); o.append((sum(P.parts(d).values()),sum(P.parts(e.cls(x)[0]).values())))
    return np.array(o)
def rhat(c):
    n=min(map(len,c)); c=np.array([x[:n] for x in c]); W=c.var(1,ddof=1).mean(0); B=c.mean(1).var(0,ddof=1); return np.sqrt((n-1)/n+B/W)
if __name__=="__main__":
    if sys.argv[1]=="train": [train(m) for m in sys.argv[2:] or ("ihd","lcdm")]
    elif sys.argv[1]=="check":
        init(("ihd","lcdm")); rng=np.random.default_rng(5); out={}
        for br,n in (("free","ihd"),("lcdm","lcdm")):
            X=np.load(CH%("chain_%s_None"%br))["X"]; d=np.array([sum(P.parts(E[n].cls(x[:6])[0],x[6]).values())-sum(P.parts(run(n,x[:6],4,1.)[0],x[6]).values()) for x in X[rng.choice(len(X),30,replace=False)]])
            out[br]=dict(mean=float(d.mean()),sd=float(d.std()),max_abs=float(abs(d).max())); print(br,out[br])
        r=json.load(open("IHD-CAL-021_results.json")); r["posterior_check"]=out; json.dump(r,open("IHD-CAL-021_results.json","w"),indent=1)
    else:
        os.makedirs(".cache",exist_ok=True); N=int(sys.argv[2]); t=time.time(); out={}
        with mp.get_context("spawn").Pool(3,initializer=init,initargs=(("ihd","lcdm"),)) as p:
            for m,h in zip(("ihd","lcdm"),p.map(holdout,("ihd","lcdm"))): d=h[:,1]-h[:,0]; out["holdout_"+m]=dict(chi2_span=[float(h[:,0].min()),float(h[:,0].max())],median_abs=float(np.median(abs(d))),max_abs=float(abs(d).max())); print(m,out["holdout_"+m],flush=True)
            out["best"]=p.map(bjob,CASES,chunksize=1)
            for b in out["best"]: print("%-7s %-9s chi2 %.2f (emulator %.2f) c %.4f H0 %.3f Om %.4f s8 %.4f"%(b["branch"],b["bao"],b["chi2"],b["chi2_emulator"],b["c"],b["H0"],b["Omega_m"],b["sigma8"]),{k:round(v,2) for k,v in b["parts"].items()},flush=True)
            print("best fits done %.0f s"%(time.time()-t),flush=True)
            R=p.map(chain,[(b,v,sd,N) for b,v in CHAINS for sd in (1,2,3)],chunksize=1)
            out["chains"]=[]
            for b,v in CHAINS:
                c=[r[3] for r in R if r[0]==b and r[1]==v]; X=np.vstack(c); iv=[k for k in range(len(COL)) if X[:,k].std()>1e-9]; rh=rhat([x[:,iv] for x in c]).max()
                np.savez(CH%("chain_%s_%s"%(b,str(v).replace(" ",""))),X=X,col=COL); q=np.percentile(X,[15.865,50,84.135],axis=0)
                out["chains"].append(dict(branch=b,bao=v,samples=len(X),rhat=float(rh),**{k:[float(X[:,i].mean()),float(X[:,i].std()),*map(float,q[:,i])] for i,k in enumerate(COL)}))
                print("%-7s %-9s R-1 %.4f"%(b,v,rh-1)," ".join("%s %.4f+-%.4f"%(k,X[:,i].mean(),X[:,i].std()) for i,k in enumerate(COL) if k not in("A_planck","chi2")),flush=True)
        out["seconds"]=time.time()-t; out["c_theory"]=M.CINF; out["c_frozen"]=C0; json.dump(out,open("IHD-CAL-021_results.json","w"),indent=1); print("all %.0f s"%(time.time()-t))
