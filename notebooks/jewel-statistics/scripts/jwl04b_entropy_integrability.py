import numpy as np
np.seterr(all='ignore')
M=6; EPS=np.arange(M,dtype=float)
def a_g(n,g): return (1.0-g*n)**g*(1.0+(1.0-g)*n)**(1.0-g)
def F(n,g):   return np.log(a_g(n,g)/n)          # the collision invariant, per state
def dF_dg(n,g):
    return (np.log((1-g*n)/(1+(1-g)*n)) - g*n/(1-g*n) - (1-g)*n/(1+(1-g)*n))

print("Does an entropy functional S~ EXIST when g couples different states?\n")
print("  S~ exists  <=>  the 1-form  omega = SUM_i F(n_i, g_i) dn_i  is EXACT")
print("  <=>  curl_ij = d/dn_j [F_i] - d/dn_i [F_j] = 0  for all i,j.\n")

def curl(nvec, gfun, dg):
    g=gfun(nvec); C=np.zeros((M,M))
    for i in range(M):
        for j in range(M):
            if i==j: continue
            C[i,j]=dF_dg(nvec[i],g[i])*dg(nvec,i,j) - dF_dg(nvec[j],g[j])*dg(nvec,j,i)
    return C

rng=np.random.default_rng(4)
n0=0.25+0.4*rng.random(M)

# --- case 1: DIAGONAL,  g_i = g(n_i)   [what rev5 5e.5 actually tested] -------
g1  = lambda n: 1.0-np.exp(-1.5*n)
dg1 = lambda n,i,j: (1.5*np.exp(-1.5*n[i]) if i==j else 0.0)
# --- case 2: NON-DIAGONAL, g_i = g(SUM_j w_ij n_j)  [IHD's g_I = 1-e^{-D[rho]}]
W=np.exp(-0.5*np.abs(EPS[:,None]-EPS[None,:])); W=(W+W.T)/2      # symmetric coupling
g2  = lambda n: 1.0-np.exp(-1.5*(W@n))
dg2 = lambda n,i,j: 1.5*W[i,j]*np.exp(-1.5*float(W[i]@n))

for label,gf,dg in [("g_i = g(n_i)          (diagonal)",g1,dg1),
                    ("g_i = g(SUM_j w_ij n_j)  (coupled)",g2,dg2)]:
    C=curl(n0,gf,dg)
    print(f"  {label}:  max |curl_ij| = {np.max(np.abs(C)):.3e}"
          f"   {'EXACT -> S~ exists' if np.max(np.abs(C))<1e-12 else '*** NOT EXACT -> no S~ ***'}")

# --- loop integral inside the N- and E-conserving manifold --------------------
print("\n  Path dependence, on a closed loop INSIDE the N- and E-conserving manifold")
print("  (the only directions the collision operator can move along):")
B=np.vstack([np.ones(M),EPS]); P=np.eye(M)-B.T@np.linalg.solve(B@B.T,B)
u1=P@rng.standard_normal(M); u1/=np.linalg.norm(u1)
u2=P@rng.standard_normal(M); u2-=u2@u1*u1; u2/=np.linalg.norm(u2)
def loop(gf,r=0.05,K=20000):
    t=np.linspace(0,2*np.pi,K); tot=0.0
    for k in range(K-1):
        nA=n0+r*(np.cos(t[k])*u1+np.sin(t[k])*u2)
        nB=n0+r*(np.cos(t[k+1])*u1+np.sin(t[k+1])*u2)
        mid=0.5*(nA+nB); tot+=float(F(mid,gf(mid))@(nB-nA))
    return tot
for label,gf in [("diagonal g(n_i)",g1),("coupled g(W n)",g2)]:
    v=loop(gf)
    print(f"    {label:>20}:  closed-loop integral = {v:+.4e}   "
          f"{'path-independent' if abs(v)<1e-9 else '*** PATH DEPENDENT ***'}")
print("""
  A nonzero closed-loop integral means there is no function whose gradient is the
  collision invariant. Not "the entropy is the wrong one" -- there is NO entropy.
  The repair of 5e.5 is verified only for the diagonal case.""")

print("\n"+"="*74)
print("WHEN IS THE COUPLED CASE INTEGRABLE?  The exact condition.")
print("="*74)
print("  g_i = g(y_i), y_i = SUM_j w_ij n_j, w symmetric.  Then")
print("     curl_ij = Phi(n_i,g_i) g'(y_i) w_ij  -  Phi(n_j,g_j) g'(y_j) w_ji")
print("  so with w symmetric, EXACTNESS <=>  Phi(n_i,g_i) g'(y_i) = const over i.\n")
def Phi(n,g): return dF_dg(n,g)
y=W@n0; gv=1.0-np.exp(-1.5*y); gp=1.5*np.exp(-1.5*y)
prod=np.array([Phi(n0[i],gv[i])*gp[i] for i in range(M)])
print(f"  Phi_i * g'(y_i) across the {M} states:")
print("    "+"  ".join(f"{v:+.5f}" for v in prod))
print(f"    spread (max-min) = {prod.max()-prod.min():.4e}")
C=curl(n0,g2,dg2)
pred=np.array([[ (prod[i]-prod[j])*W[i,j] for j in range(M)] for i in range(M)])
print(f"\n  predicted curl_ij = (Phi_i g'_i - Phi_j g'_j) w_ij")
print(f"    max |curl_measured - curl_predicted| = {np.max(np.abs(C-pred)):.2e}   "
      f"{'condition confirmed' if np.max(np.abs(C-pred))<1e-12 else 'MISMATCH'}")
print("""
  So exactness needs Phi_i g'(y_i) uniform across every coupled pair. Phi depends
  on n_i, so this is fine-tuning, not a generic property. Three ways out:
    (a) g' = 0            -- g external and constant
    (b) w_ij = delta_ij   -- g_i depends only on its own occupation (rev5 5e.5)
    (c) g = g(eps) only   -- D_I an external field, not a functional of the gas
  (c) is the one IHD may actually want: if D_I is set by the horizon/geometry
  rather than by the occupations, g is external, S = k_B ln Omega_J is correct,
  and the whole anomaly never arises.""")
