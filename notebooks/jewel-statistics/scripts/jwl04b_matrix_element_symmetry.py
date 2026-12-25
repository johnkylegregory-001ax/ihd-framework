import numpy as np
np.seterr(all='ignore')
rng=np.random.default_rng(5)

print("="*78)
print("1. MICROREVERSIBILITY FROM HERMITICITY  -- |<p|V|h>|^2 = |<h|V|p>|^2")
print("="*78)
D=40
A=rng.standard_normal((D,D))+1j*rng.standard_normal((D,D))
V=(A+A.conj().T)/2                       # Hermitian
M2_fwd=np.abs(V)**2; M2_rev=np.abs(V.T)**2
print(f"   V Hermitian:            max|V - V^dag| = {np.max(np.abs(V-V.conj().T)):.2e}")
print(f"   |M_hp|^2 vs |M_ph|^2:   max diff       = {np.max(np.abs(M2_fwd-M2_rev)):.2e}")
print("   => symmetry under h<->p is AUTOMATIC for any Hermitian coupling.")
B=rng.standard_normal((D,D))+1j*rng.standard_normal((D,D))   # NON-Hermitian control
print(f"   non-Hermitian control:  max diff       = {np.max(np.abs(np.abs(B)**2-np.abs(B.T)**2)):.2e}"
      "   (fails, as it must)")

print("\n"+"="*78)
print("2. DOES THE KMS RELATION SURVIVE |M|^2 WEIGHTING?")
print("="*78)
print("   Omega~(u) = SUM_{ij} |M_ij|^2 theta_i (1-theta_j) delta(eps_j-eps_i-u)")
M=30; eps=np.arange(M,dtype=float); mu=M/2.0     # beta = 1, so eps is in units of k_B T
th=1.0/(np.exp(eps-mu)+1)
def omega_weighted(W2):
    out={}
    for i in range(M):
        for j in range(M):
            u=eps[j]-eps[i]
            out[u]=out.get(u,0.0)+W2[i,j]*th[i]*(1-th[j])
    return out
for label,W2 in [("unweighted |M|^2 = 1", np.ones((M,M))),
                 ("random Hermitian |M|^2", np.abs((lambda a:(a+a.conj().T)/2)(
                      rng.standard_normal((M,M))+1j*rng.standard_normal((M,M))))**2),
                 ("|M|^2 = exp(0.7*(eps_i+eps_j)/2)  [symmetric, strongly growing]",
                  np.exp(0.7*(eps[:,None]+eps[None,:])/2))]:
    O=omega_weighted(W2)
    print(f"\n   {label}")
    print(f"      {'u':>5} {'Omega(+u)':>13} {'Omega(-u)':>13} {'ratio':>11} {'e^-u':>11} {'rel err':>9}")
    for u in (1.0,2.0,4.0,8.0):
        p,m=O.get(u,0.0),O.get(-u,0.0); r=m/p
        print(f"      {u:>5.0f} {p:>13.5e} {m:>13.5e} {r:>11.3e} {np.exp(-u):>11.3e} "
              f"{abs(r-np.exp(-u))/np.exp(-u):>9.1e}")
print("\n   => Omega_J(-u) = e^{-u} Omega_J(u) holds for ANY Hermitian |M|^2 weighting,")
print("      including one that grows by e^{0.7} per k_B T. The KMS relation is NOT")
print("      an extra assumption about the probe.")
