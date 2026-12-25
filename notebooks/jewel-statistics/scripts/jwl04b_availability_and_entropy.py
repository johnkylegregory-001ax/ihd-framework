import numpy as np
from scipy.optimize import brentq
np.seterr(all='ignore')

# ---------- the availability factor forced by the counting -------------------
def a_g(n, g):
    """Generalized blocking/enhancement factor.
       Derived by requiring  n / a_g(n) = 1/xi  reproduce Wu's occupancy."""
    return (1.0 - g*n)**g * (1.0 + (1.0-g)*n)**(1.0-g)

def s_g(n, g):
    """Per-state entropy with s'(n) = ln[a_g(n)/n]."""
    def xlx(x): return np.where(x > 1e-300, x*np.log(np.maximum(x,1e-300)), 0.0)
    return xlx(1.0+(1.0-g)*n) - xlx(n) - xlx(1.0-g*n)

def wu_n(xi, g):
    """Wu 1994: n = 1/(w+g),  w^g (1+w)^{1-g} = xi."""
    f = lambda w: g*np.log(w) + (1-g)*np.log1p(w) - np.log(xi)
    w = brentq(f, 1e-14, 1e14, xtol=1e-15, rtol=1e-15)
    return 1.0/(w+g)

print("1. a_g(n) = (1-gn)^g (1+(1-g)n)^{1-g}   endpoints")
for g,name,ref in [(1.0,'Fermi','1-n'),(0.0,'Bose','1+n')]:
    n=np.array([0.05,0.3,0.7]); got=a_g(n,g); exp=(1-n) if g==1 else (1+n)
    print(f"   g={g}: {name:6} max|a_g-({ref})| = {np.max(abs(got-exp)):.2e}")

print("\n2. s_g'(n) = ln[a_g(n)/n]   (numerical derivative vs closed form)")
for g in (1.0,0.75,0.5,0.25,0.0):
    n=np.linspace(0.05,min(0.9,(0.9/g if g>0 else 0.9)),400); h=1e-6
    num=(s_g(n+h,g)-s_g(n-h,g))/(2*h); cf=np.log(a_g(n,g)/n)
    print(f"   g={g:4.2f}:  max|numeric - ln(a_g/n)| = {np.nanmax(abs(num-cf)):.2e}")

print("\n3. Stationarity condition  n/a_g(n) = 1/xi  reproduces Wu's occupancy")
print(f"   {'g':>6} {'xi':>8} {'n from n/a=1/xi':>17} {'Wu n':>12} {'diff':>10}")
for g in (1.0,0.75,0.5,0.25,0.0):
    for xi in (1.5,4.0,20.0):
        nmax = (1.0/g if g>0 else 50.0)
        root = brentq(lambda n: n/a_g(n,g) - 1.0/xi, 1e-12, nmax*(1-1e-9),
                      xtol=1e-15, rtol=8.9e-16)
        nw = wu_n(xi,g)
        print(f"   {g:>6.2f} {xi:>8.2f} {root:>17.12f} {nw:>12.9f} {abs(root-nw):>10.1e}")
print("\n   => a_g is the unique availability factor consistent with Haldane-Wu.")
print("      Domain 1-gn>0 is the FES ceiling n<1/g -- the same bound as J3 and")
print("      as the degree of the per-orbital generating polynomial.")
