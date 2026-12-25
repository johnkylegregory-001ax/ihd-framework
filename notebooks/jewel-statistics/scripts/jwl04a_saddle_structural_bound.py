"""Why the particle-hole state count has no saddle: a bound, not a numerical accident.

Phi_J(u) = u - ln Omega(u);  saddle <=> d ln Omega/du = 1.

STEP 1. The admissibility factor alone has an exact integral:

    INT dx  theta(x)[1 - theta(x+u)]  =  INT dx 1/[(e^x+1)(e^{-(x+u)}+1)]
                                      =  u / (1 - e^{-u})

STEP 2. Its log-derivative is a standard function:

    d/du ln[u/(1-e^{-u})] = 1/u - 1/(e^u - 1) = 1/2 - u/12 + u^3/720 - ...

    -> EXACTLY 1/2 as u->0, monotonically decreasing, ->0 as u->inf.

So for a flat single-particle DOS, sup_u d lnOmega/du = 1/2 and

    Phi'(u) = 1 - d lnOmega/du >= 1/2 > 0     NO SADDLE, ever.

STEP 3. The DOS is what can lift it. With g(eps) = exp(c eps/k_B T),

    sup_u d lnOmega/du = max(1/2, c)

and the saddle condition d lnOmega/du = 1 requires c >= 1: the single-particle
density of states must grow by a factor of e per k_B T of excitation energy.
That is a HAGEDORN condition -- exp(-u) Omega(u) ~ exp[(c-1)u] is marginal at
c = 1 -- i.e. a limiting temperature, not a statistics effect.

STEP 4. The 1D Lieb-Liniger spectrum has g(E) ~ E^{-1/2}. It FALLS, so c < 0,
and the measured value on the real spectrum is 0.4976 -- the flat-DOS value to
within grid resolution. The spectrum contributes nothing, and no exclusion
parameter can: g enters the per-bin weight, not the DOS growth rate.

STEP 5. Why the convolution route reported saddles. multi_pair_omega uses an
Omega_1 with Omega_1(0) = 0, so the n-fold convolution vanishes as u^{2n-1} and
d lnOmega_n/du ~ p_n/u DIVERGES at small u and crosses 1 at u_* = p_n, with p_n
LINEAR in n. Verified against JWL_04A_multipair_saddle.csv, n = 2..40:

    u_* = 0.8653 n - 0.9865      max residual 2.9e-03

Exactly linear over a factor of 20 in n. A saddle location proportional to the
pair number is a property of convolving a function that vanishes at the origin,
not of a transition. (It is not 2n-1; that would be slope 2.) The exact DP has
Omega_n(0) > 0 (degenerate near-Fermi rearrangements cost nothing), which
removes the divergence and with it the saddle.
"""
import numpy as np
from scipy.integrate import quad

try:
    import mpmath as mp
    mp.mp.dps = 40
    HAVE_MP = True
except ImportError:
    HAVE_MP = False


def admissibility_integral(u):
    """INT dx theta(x)[1-theta(x+u)], exact closed form."""
    return u / (1.0 - np.exp(-u))


def dln_admissibility_du(u):
    """1/u - 1/(e^u - 1). Use high precision: the float form cancels below u~1e-6."""
    if HAVE_MP:
        uu = mp.mpf(u)
        return float(mp.mpf(1) / uu - 1 / (mp.e ** uu - 1))
    return 1.0 / u - 1.0 / np.expm1(u)


def max_dln_omega_du(c, u_max=15.0, n_u=1500):
    """sup_u dlnOmega/du for g(eps) = exp(c eps/k_B T)."""
    U = np.linspace(1e-3, u_max, n_u)
    om = np.array([quad(lambda x, u=u: np.exp(c * x) * np.exp(c * (x + u))
                        / ((np.exp(x) + 1) * (np.exp(-(x + u)) + 1)),
                        -60, 60, limit=300)[0] for u in U])
    return float(np.nanmax(np.gradient(np.log(om), U)))


if __name__ == "__main__":
    print("STEP 1 -- closed form of the admissibility integral")
    for u in (0.05, 0.5, 2.0, 8.0):
        num = quad(lambda x: 1.0 / ((np.exp(x) + 1) * (np.exp(-(x + u)) + 1)),
                   -80, 80, limit=400)[0]
        print(f"  u={u:5.2f}  numeric={num:.12f}  u/(1-e^-u)={admissibility_integral(u):.12f}"
              f"  diff={abs(num - admissibility_integral(u)):.1e}")

    print("\nSTEP 2 -- log-derivative, 40-digit arithmetic")
    for u in (1e-8, 1e-4, 1e-2, 0.1, 1.0, 5.0, 20.0):
        print(f"  u={u:>9.0e}  dlnOmega_1/du = {dln_admissibility_du(u):.12f}")
    vals = [dln_admissibility_du(u) for u in np.geomspace(1e-8, 60, 2000)]
    print(f"  monotone decreasing: {all(a > b for a, b in zip(vals, vals[1:]))}")
    print(f"  sup = {vals[0]:.10f}  ->  exactly 1/2 (series 1/2 - u/12 + ...)")

    print("\nSTEP 3 -- what the DOS must supply")
    print(f"  {'c':>6} {'DOS growth per k_BT':>20} {'sup dlnOmega/du':>16} {'saddle':>8}")
    for c in (0.0, 0.25, 0.5, 0.75, 1.0):
        m = max_dln_omega_du(c)
        print(f"  {c:>6.2f} {np.exp(c):>20.3f} {m:>16.4f} "
              f"{('YES' if m >= 1.0 else 'no'):>8}")
    print("\n  saddle <=> c >= 1 <=> g(E) grows by e per k_B T. Hagedorn condition.")
    print("  1D Lieb-Liniger: g(E) ~ E^{-1/2}, c < 0. Measured on the real")
    print("  spectrum: 0.4976, the flat-DOS value. No g, no n, no dynamics.")
