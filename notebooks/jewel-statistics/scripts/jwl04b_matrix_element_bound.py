import numpy as np
from scipy.integrate import quad
np.seterr(all='ignore')
th=lambda x: 1.0/(np.exp(x)+1)
def maxslope(cp, umax=15.0, nu=1200):
    """|M(eps_h,eps_p)|^2 = exp(cp*(eps_h+eps_p)/2T), flat DOS."""
    U=np.linspace(1e-3,umax,nu)
    om=np.array([quad(lambda x,u=u: np.exp(cp*(x+u/2))*th(x)*(1-th(x+u)),
                      -60,60,limit=300)[0] for u in U])
    return float(np.nanmax(np.gradient(np.log(om),U)))
print("Can a DYNAMIC weight restore the saddle?  (falsifier G4)")
print("  Omega~(u) = INT dx |M|^2 theta(x)[1-theta(x+u)],  |M|^2 = exp(cp*(eps_h+eps_p)/2T)\n")
print(f"  {'cp':>6} {'|M|^2 growth per k_BT':>22} {'max dlnOmega~/du':>18} {'saddle':>8}")
print('  '+'-'*58)
for cp in (0.0,0.5,1.0,1.5,2.0,2.5):
    m=maxslope(cp)
    print(f"  {cp:>6.2f} {np.exp(cp):>22.3f} {m:>18.4f} {('YES' if m>=1.0 else 'no'):>8}")
print("""
  Threshold at cp = 2: the matrix element must grow by e^2 = 7.39 per k_B T of
  MEAN pair energy. Equivalent to a DOS growth rate c = cp/2 = 1, i.e. exactly the
  same Hagedorn condition as sec 5b -- |M|^2 and the DOS enter the bound identically,
  because both multiply the admissibility factor and neither touches it.

  So G4 is sharpened, not weakened: a dynamic weight CAN restore the saddle, but only
  by growing exponentially at the Boltzmann rate, and then the saddle is a property of
  the probe. It is a measurable threshold, not a loophole.""")
