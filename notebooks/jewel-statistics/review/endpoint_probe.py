import numpy as np
from haldane_wu import haldane_wu_occupation
from distributions import bose_einstein_occupation, fermi_dirac_occupation

beta, mu = 1.0, 0.0
E = np.linspace(0.05, 8.0, 500)
be = bose_einstein_occupation(E, beta, mu)
fd = fermi_dirac_occupation(E, beta, mu)

print("Is the endpoint recovery DERIVED by the solver, or IMPOSED by a branch?")
print("g -> 0+   max|n_solver - n_BE|        g -> 1-   max|n_solver - n_FD|")
print("-"*72)
for e in range(1,8):
    gl, gh = 10.0**-e, 1.0 - 10.0**-e
    nl = haldane_wu_occupation(E, beta, mu, g=gl)
    nh = haldane_wu_occupation(E, beta, mu, g=gh)
    print(f"  g={gl:<9.0e} {np.max(np.abs(nl-be)):>14.6e}      "
          f"g=1-{10.0**-e:<7.0e} {np.max(np.abs(nh-fd)):>14.6e}")

print()
print("Exactly at the endpoints (what JWL_03 reports):")
n0 = haldane_wu_occupation(E, beta, mu, g=0.0)
n1 = haldane_wu_occupation(E, beta, mu, g=1.0)
print(f"  g=0.0  max|n-n_BE| = {np.max(np.abs(n0-be)):.6e}")
print(f"  g=1.0  max|n-n_FD| = {np.max(np.abs(n1-fd)):.6e}")
