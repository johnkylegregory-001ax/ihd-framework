import numpy as np
from scipy.integrate import quad
np.seterr(all='ignore')
M=10
Q=np.array([(i,j,k,l) for i in range(M) for j in range(M) for k in range(M) for l in range(M)
            if i+j==k+l and (i,j)<(k,l)])
I,J,K,L=Q[:,0],Q[:,1],Q[:,2],Q[:,3]; EPSL=np.arange(M,dtype=float)
def a_of(n,g): return (1.0-g*n)**g*(1.0+(1.0-g)*n)**(1.0-g)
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
GF=lambda n: 1.0-np.exp(-1.5*n); GP=lambda n: 1.5*np.exp(-1.5*n)
def dsdn_frozen(n):                       # d s~ / dn  =  ln[a_{g(n)}(n)/n]
    g=1.0-np.exp(-1.5*n); return np.log(a_of(n,g)/n)
def s_tilde(x):                           # s~(n) = INT_0^n ln[a_{g(m)}(m)/m] dm
    return quad(lambda m: float(dsdn_frozen(np.array([m]))[0]),0.0,x,limit=200)[0]

rng=np.random.default_rng(1); n0=0.15+0.5*rng.random(M)
ns=relax(GF,n0.copy())
B=np.vstack([np.ones(M),EPSL]); P=np.eye(M)-B.T@np.linalg.solve(B@B.T,B)
print("THE REPAIR.  Two candidate entropies when g is a functional of the occupations:\n")
print("  (a) S  = SUM_i s_{g(n_i)}(n_i)      -- plug g(n) into Wu's entropy   [what fails]")
print("  (b) S~ = SUM_i INT_0^{n_i} ln[a_{g(m)}(m)/m] dm                       [the repair]\n")
print("  (b) is built so that dS~/dn_i = ln[a/n] EXACTLY, with no chain-rule term,")
print("  which is precisely the collision invariant the H-theorem needs.\n")
r2=np.random.default_rng(11); negA=negB=0; wa=wb=0.0
for _ in range(600):
    d=P@r2.standard_normal(M); d/=np.linalg.norm(d)
    n=ns+1e-4*d; g=GF(n); dn=ndot(n,g)
    sA=float(np.sum((np.log(a_of(n,g)/n)+n*np.log((1-g*n)/(1+(1-g)*n))*GP(n))*dn))
    sB=float(np.sum(dsdn_frozen(n)*dn))
    if sA<0: negA+=1; wa=min(wa,sA)
    if sB<0: negB+=1; wb=min(wb,sB)
print(f"  (a) Sdot < 0 in {negA:>3} of 600 directions   worst {wa:+.3e}")
print(f"  (b) Sdot < 0 in {negB:>3} of 600 directions   worst {wb:+.3e}")
print(f"\n  Verify (b) really is the derivative of a state function (quadrature vs closed form):")
for x in (0.1,0.4,0.9):
    h=1e-6; num=(s_tilde(x+h)-s_tilde(x-h))/(2*h); cf=float(dsdn_frozen(np.array([x]))[0])
    print(f"    n={x}:  d/dn INT = {num:.10f}   ln[a/n] = {cf:.10f}   diff {abs(num-cf):.1e}")
print(f"\n  Equilibrium is unchanged: dS~/dn = ln[a/n] = (eps-mu)/T is the same stationarity")
print(f"  condition, so f_eq is still Wu with g evaluated self-consistently.")
xs=np.linspace(0.02,0.95,300); d1=dsdn_frozen(xs)
print(f"  Concavity of s~ (need ln[a/n] decreasing in n): "
      f"{'CONCAVE' if np.all(np.diff(d1)<0) else 'NOT concave everywhere'}")
