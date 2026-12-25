import numpy as np
np.seterr(all='ignore')
M=10
Q=np.array([(i,j,k,l) for i in range(M) for j in range(M) for k in range(M) for l in range(M)
            if i+j==k+l and (i,j)<(k,l)])
I,J,K,L=Q[:,0],Q[:,1],Q[:,2],Q[:,3]; EPSL=np.arange(M,dtype=float)
def a_of(n,g): return (1.0-g*n)**g*(1.0+(1.0-g)*n)**(1.0-g)
def ds_dn(n,g): return np.log(a_of(n,g)/n)
def ds_dg(n,g): return n*np.log((1.0-g*n)/(1.0+(1.0-g)*n))
def ndot(n,g):
    a=a_of(n,g); net=n[K]*n[L]*a[I]*a[J]-n[I]*n[J]*a[K]*a[L]
    dn=np.zeros(M)
    np.add.at(dn,I,net); np.add.at(dn,J,net); np.add.at(dn,K,-net); np.add.at(dn,L,-net)
    return dn
def relax(gfun,n,steps=250000,dt=4e-4):
    for _ in range(steps):
        g=gfun(n); d=ndot(n,g)
        if np.max(np.abs(d))<1e-15: break
        n=np.clip(n+dt*d,1e-13,None)
        gg=gfun(n); cap=np.where(gg>0,1.0/np.maximum(gg,1e-12),np.inf)
        n=np.minimum(n,0.9999999*cap)
    return n
def Sdot(n,gfun,gpfun):
    g=gfun(n); d=ndot(n,g)
    return float(np.sum((ds_dn(n,g)+ds_dg(n,g)*gpfun(n))*d))
def Sdot_classical(n,gfun):
    g=gfun(n); return float(np.sum(ds_dn(n,g)*ndot(n,g)))
rng=np.random.default_rng(1); n0=0.15+0.5*rng.random(M)
B=np.vstack([np.ones(M),EPSL]); P=np.eye(M)-B.T@np.linalg.solve(B@B.T,B)

CASES=[("constant g = 0.6", lambda n: np.full_like(n,0.6), lambda n: np.zeros_like(n)),
       ("g = 1-exp(-1.5 n)", lambda n: 1.0-np.exp(-1.5*n), lambda n: 1.5*np.exp(-1.5*n))]
for label,gf,gp in CASES:
    ns=relax(gf,n0.copy()); print(f"\n=== {label} ===   |ndot| at n* = {np.max(np.abs(ndot(ns,gf(ns)))):.1e}")
    r2=np.random.default_rng(11); neg=0; worst=None; wv=0.0
    for _ in range(600):
        d=P@r2.standard_normal(M); d/=np.linalg.norm(d)
        v=Sdot(ns+1e-4*d,gf,gp)
        if v<0:
            neg+=1
            if v<wv: wv, worst = v, d.copy()
    print(f"  directions with Sdot < 0 : {neg} of 600")
    print(f"  classical (partial_n only) Sdot at those points is always >= 0: "
          f"{all(Sdot_classical(ns+1e-4*(P@r2.standard_normal(M))/np.linalg.norm(P@r2.standard_normal(M)),gf)>=0 for _ in range(50))}")
    if worst is None:
        print("  no negative direction found -> H-theorem intact"); continue
    print(f"  scaling of Sdot along the worst direction (expect slope 1 if LINEAR):")
    es=np.array([1e-6,3e-6,1e-5,3e-5,1e-4,3e-4])
    vs=np.array([Sdot(ns+e*worst,gf,gp) for e in es])
    vc=np.array([Sdot_classical(ns+e*worst,gf) for e in es])
    sl=np.polyfit(np.log(es),np.log(np.abs(vs)),1)[0]
    slc=np.polyfit(np.log(es),np.log(np.abs(vc)),1)[0]
    print(f"     {'eps':>9} {'Sdot_total':>13} {'Sdot_classical':>15}")
    for e,v,c in zip(es,vs,vc): print(f"     {e:>9.0e} {v:>13.3e} {c:>15.3e}")
    print(f"     log-log slope: total {sl:.3f} (LINEAR => no H-theorem), "
          f"classical {slc:.3f} (quadratic => collision operator is fine)")
