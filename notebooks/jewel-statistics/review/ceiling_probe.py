import numpy as np
from haldane_wu import haldane_wu_occupation
from distributions import bose_einstein_occupation
beta, mu = 1.0, 0.0
E = np.linspace(0.05, 8.0, 500)
be = bose_einstein_occupation(E, beta, mu)
print("Exclusion ceiling n <= 1/g at the low-energy end (E=0.05, n_BE=%.4f)" % be[0])
print(f"{'g':>8} {'1/g':>10} {'n_HW(E=0.05)':>14} {'g*n_max':>10}  ceiling respected")
print("-"*62)
for g in (0.1, 0.05, 0.01, 0.001):
    n = haldane_wu_occupation(E, beta, mu, g=g)
    print(f"{g:>8} {1/g:>10.1f} {n[0]:>14.6f} {g*np.max(n):>10.6f}  {bool(np.all(n<=1/g+1e-12))}")
