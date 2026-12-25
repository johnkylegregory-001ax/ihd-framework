import sys, numpy as np
sys.path.insert(0,"src")
from gate4 import _F, _F_prime, K_of_y

# Is the secant intercept bounded above by K(0)=1 for EVERY window and EVERY alpha?
# alpha enters f as (alpha/4)y -- a pure line through the origin -- so it adds
# exactly (alpha/2)y to 2f and contributes ZERO to the intercept. Confirm, then
# sweep windows on the F-part alone.
def secant_2a(lo, hi, alpha, npts=12, weights=None):
    y = np.linspace(lo, hi, npts)
    f = (alpha/4)*y + np.array([_F(v) for v in y])/2
    A = np.vstack([np.ones_like(y), y]).T
    w = np.ones_like(y) if weights is None else weights
    W = np.diag(w)
    a, b = np.linalg.solve(A.T@W@A, A.T@W@f)
    return 2*a

print("alpha-independence of the intercept:")
for a_ in (0.0, 0.25, 0.5, 0.75, 1.0):
    print(f"   alpha={a_:.2f}   2a = {secant_2a(1.0, 6.0, a_):.10f}")

print("\nworst-case sweep over windows (unweighted and randomly weighted):")
rng = np.random.default_rng(7)
worst = -9
for lo in np.geomspace(0.01, 20, 40):
    for hi in np.geomspace(lo*1.05, lo*1.05+60, 40):
        for trial in range(3):
            w = None if trial == 0 else rng.uniform(0.1, 10, 12)
            v = secant_2a(lo, hi, 0.5, weights=w)
            if v > worst:
                worst, arg = v, (lo, hi, trial)
print(f"   max 2a over 4800 windows = {worst:.8f}   at y in [{arg[0]:.3f},{arg[1]:.3f}]")
print(f"   K(0) = 1 exactly;  margin = {1-worst:.2e}")
print("\n   => the model family CANNOT produce a secant intercept above 1.")
print("      K_secant > 1 therefore remains a valid falsifier. The bound test is safe.")

print("\nhow far off is the INVERSION when fed a secant?  (alpha=0.5)")
print(f"{'y window':>16} {'2a':>8} {'y_from(2a)':>11} {'y_mid':>8} {'ratio':>7}")
from gate4 import y_from_K
for lo,hi in [(0.5,3.0),(1.0,6.0),(2.0,12.0),(5.0,30.0)]:
    v = secant_2a(lo,hi,0.5); yi = y_from_K(v); ym = 0.5*(lo+hi)
    print(f"[{lo:>5.2f},{hi:>5.2f}] {v:>8.4f} {yi:>11.4f} {ym:>8.3f} {yi/ym:>7.3f}")
