import numpy as np
from math import lgamma
np.seterr(all='ignore')

def lnW(G,N,g):
    """Haldane count, log."""
    a=G+(N-1)*(1.0-g); b=G-g*(N-1)
    if b<=0 or a+1<=0: return -np.inf
    return lgamma(a+1)-lgamma(N+1)-lgamma(b)
def a_g(n,g): return (1.0-g*n)**g*(1.0+(1.0-g)*n)**(1.0-g)
def s_g(n,g):
    def xlx(x): return x*np.log(x) if x>1e-300 else 0.0
    return xlx(1+(1-g)*n)-xlx(n)-xlx(1-g*n)

print("="*76)
print("IS THE LINK  W_g(N,m)  ->  a_g(n)  DERIVED, OR ONLY FITTED?")
print("="*76)
print("  Claim:  d lnW_g/dN  ->  ln[a_g(n)/n]   as G -> inf at fixed n = N/G.")
print("  If true, a_g is the marginal entropy cost of adding one particle,")
print("  computed from the combinatorics -- not a factor reverse-engineered")
print("  from the requirement that the fixed point be Wu.\n")
print(f"  {'g':>5} {'n':>5} {'G':>8} {'dlnW/dN':>12} {'ln[a_g(n)/n]':>14} {'diff':>10}")
print("  "+"-"*60)
for g in (1.0,0.6,0.3,0.0):
    for n in (0.3,0.8):
        if g>0 and n>=1/g: continue
        for G in (2000,20000):
            N=n*G; h=1.0
            d=(lnW(G,N+h,g)-lnW(G,N-h,g))/(2*h)
            t=np.log(a_g(n,g)/n)
            print(f"  {g:>5.2f} {n:>5.2f} {G:>8} {d:>12.6f} {t:>14.6f} {abs(d-t):>10.1e}")
print("\n"+"="*76)
print("AND IS  s_g(n)  THE SAME OBJECT AS  (1/G) lnW_g(G, nG)  ?")
print("="*76)
print(f"  {'g':>5} {'n':>5} {'G':>8} {'(1/G)lnW':>12} {'s_g(n)':>12} {'diff':>10}")
print("  "+"-"*56)
for g in (1.0,0.6,0.3,0.0):
    for n in (0.3,0.8):
        if g>0 and n>=1/g: continue
        for G in (5000,50000):
            print(f"  {g:>5.2f} {n:>5.2f} {G:>8} {lnW(G,n*G,g)/G:>12.6f} {s_g(n,g):>12.6f} "
                  f"{abs(lnW(G,n*G,g)/G-s_g(n,g)):>10.1e}")
print("""
  => For FIXED g the two 'levels of entropy' are the SAME object in the Stirling
     limit: k_B ln Omega_J and k_B SUM_i s_g(n_i) agree. They come apart only when
     g moves with the state -- which is exactly where the anomaly lives.""")
