"""Yang-Yang thermodynamics of the Lieb-Liniger gas, and its LDA trap extension.

This is the layer the JWL_04 pre-flight found missing. Wei et al. do not match
the exclusion-statistics model to the measured slope; they match it to the exact
interacting-gas prediction:

    f(xi_gamma, xi_T)  =  g(xi_gamma * xi_T, alpha)

where f is Yang-Yang thermodynamics extended to the trap by the local density
approximation. Matching the ideal model straight to the data puts alpha above 1,
because gamma ~ 20 is strongly interacting but not infinitely so and beyond-Tonks
corrections lift the energy above the free-fermion ceiling.

UNITS. Lengths in 1/c, energies in hbar^2 c^2 / 2m, where c = m g_1D/hbar^2 =
-2/a_1D. In these units the model has no free coupling: the thermodynamics is a
function of the reduced chemical potential and temperature alone, and gamma
enters only through the resulting density, gamma = c/n.

    dressed energy   e(k) = k^2 - mu - (T/2pi) INT K(k-k') L(k') dk'
    kernel           K(k) = 2 / (1 + k^2)
    L(k)             = ln(1 + exp(-e(k)/T))
    pressure         P    = (T/2pi) INT L(k) dk

Thermodynamics follows from P(mu, T):

    n = dP/dmu ,   s = dP/dT ,   e_density = -P + T s + mu n

TRAP (LDA). With V(x) = m omega^2 x^2 / 2, the reduced trap curvature is
lambda = m omega / (hbar c^2) and V = lambda^2 X^2. Substituting mu = mu0 - u^2
removes the square-root edge singularity:

    N   = (2/lambda) INT_0^inf n(mu0 - u^2) du
    E   = (2/lambda) INT_0^inf e_density(mu0 - u^2) du      (internal energy)
"""

from __future__ import annotations

import math

import numpy as np

from toeplitz_kernel import LiebLinigerKernel

HBAR = 1.054571817e-34
K_B = 1.380649e-23
ATOMIC_MASS_UNIT = 1.66053906660e-27
BOHR_RADIUS = 5.29177210903e-11

DIMER_MASS = 2 * 6.0151228 * ATOMIC_MASS_UNIT
ONE_D_SCATTERING_LENGTH = 2831.6 * BOHR_RADIUS

COUPLING_C = 2.0 / ONE_D_SCATTERING_LENGTH          # c = -2/a_1D, a_1D < 0
ENERGY_SCALE = HBAR**2 * COUPLING_C**2 / (2 * DIMER_MASS)
ENERGY_SCALE_NK = ENERGY_SCALE / K_B * 1e9


def reduced_temperature_ll(temperature_nk: float) -> float:
    """T / (hbar^2 c^2 / 2m)."""
    return temperature_nk / ENERGY_SCALE_NK


def trap_curvature(frequency_hz: float) -> float:
    """lambda = m omega / (hbar c^2), so that V = lambda^2 X^2 in reduced units."""
    return DIMER_MASS * 2 * math.pi * frequency_hz / (HBAR * COUPLING_C**2)


def _softplus(z):
    """ln(1 + exp(z)) without overflow."""
    z = np.asarray(z, dtype=float)
    out = np.empty_like(z)
    positive = z > 0
    out[positive] = z[positive] + np.log1p(np.exp(-z[positive]))
    out[~positive] = np.log1p(np.exp(z[~positive]))
    return out


def _momentum_grid(mu: float, temperature: float, points: int = 1201):
    """Symmetric grid wide enough that L(k) is numerically dead at the edges."""
    reach = math.sqrt(max(mu, 0.0) + 40.0 * temperature + 10.0) + 12.0
    return np.linspace(-reach, reach, points)


def dressed_energy(mu: float, temperature: float, grid=None,
                   tolerance: float = 1e-12, max_iterations: int = 500,
                   damping: float = 0.5):
    """Solve the Yang-Yang integral equation for the dressed energy."""
    if temperature <= 0.0:
        raise ValueError("temperature must be positive")
    k = _momentum_grid(mu, temperature) if grid is None else np.asarray(grid, float)
    dk = k[1] - k[0]
    # K(k - k') is symmetric Toeplitz on a uniform grid, so it is applied by FFT
    # rather than materialised: O(M log M) time and O(M) memory instead of O(M^2).
    # The dense form is retained in toeplitz_kernel.dense_kernel and the two agree
    # to ~1e-13 (toeplitz_kernel.verify_against_dense). This is what lets the
    # momentum grid be refined alongside the energy bins; see src/toeplitz_kernel.py.
    kernel = LiebLinigerKernel(k)

    epsilon = k * k - mu
    for _ in range(max_iterations):
        occupation_log = temperature * _softplus(-epsilon / temperature)   # T*ln(1+e^{-e/T})
        update = k * k - mu - (kernel @ occupation_log) * dk / (2.0 * math.pi)
        change = np.max(np.abs(update - epsilon))
        epsilon = (1.0 - damping) * epsilon + damping * update
        if change < tolerance:
            break
    else:
        raise RuntimeError(f"Yang-Yang iteration did not converge (last change {change:.2e})")
    return k, epsilon


def pressure(mu: float, temperature: float) -> float:
    """P = (T/2pi) INT ln(1 + exp(-e(k)/T)) dk, in units hbar^2 c^3 / 2m."""
    k, epsilon = dressed_energy(mu, temperature)
    return float(temperature * np.trapezoid(_softplus(-epsilon / temperature), k) / (2.0 * math.pi))


def thermodynamics(mu: float, temperature: float, d_mu: float = 1e-4, d_t: float = 1e-4):
    """Return (pressure, density, entropy_density, energy_density) at (mu, T)."""
    step_mu = d_mu * max(1.0, abs(mu))
    step_t = d_t * temperature
    p0 = pressure(mu, temperature)
    density = (pressure(mu + step_mu, temperature) - pressure(mu - step_mu, temperature)) / (2 * step_mu)
    entropy = (pressure(mu, temperature + step_t) - pressure(mu, temperature - step_t)) / (2 * step_t)
    energy = -p0 + temperature * entropy + mu * density
    return p0, density, entropy, energy


def free_fermion_pressure(mu: float, temperature: float) -> float:
    """Tonks limit: the kernel drops out and e(k) = k^2 - mu."""
    k = _momentum_grid(mu, temperature)
    return float(temperature * np.trapezoid(_softplus(-(k * k - mu) / temperature), k) / (2.0 * math.pi))


# ---------------------------------------------------------------------------
# LDA trap extension
# ---------------------------------------------------------------------------

class UniformThermodynamics:
    """Tabulated Yang-Yang thermodynamics at fixed T, on a shared momentum grid.

    A shared grid lets the kernel be built once instead of per chemical
    potential, which is the difference between seconds and minutes.
    """

    def __init__(self, temperature: float, mu_max: float, mu_min: float | None = None,
                 mu_points: int = 90, momentum_points: int = 801):
        self.temperature = temperature
        if mu_min is None:
            mu_min = min(-1.0, mu_max) - 30.0 * temperature - 2.0
        self.mu_grid = np.linspace(mu_min, mu_max, mu_points)

        reach = math.sqrt(max(mu_max, 0.0) + 40.0 * temperature + 10.0) + 12.0
        self.k = np.linspace(-reach, reach, momentum_points)
        self.dk = self.k[1] - self.k[0]
        self.kernel = 2.0 / (1.0 + (self.k[:, None] - self.k[None, :]) ** 2)

        # Derivatives are taken PER GRID POINT with a step small against T.
        # Differentiating a table whose spacing is comparable to T (the first
        # version of this) under-resolves n and s badly: it gave an internal
        # energy per particle of 0.175 kB T in the dilute limit, where the
        # classical answer is exactly 0.5.
        step_mu = 1e-4 * max(1.0, temperature)
        step_t = 1e-3 * temperature

        self._p = np.empty_like(self.mu_grid)
        self._n = np.empty_like(self.mu_grid)
        self._s = np.empty_like(self.mu_grid)
        for i, m in enumerate(self.mu_grid):
            self._p[i] = self._pressure(m, temperature)
            self._n[i] = (self._pressure(m + step_mu, temperature)
                          - self._pressure(m - step_mu, temperature)) / (2 * step_mu)
            self._s[i] = (self._pressure(m, temperature + step_t)
                          - self._pressure(m, temperature - step_t)) / (2 * step_t)
        self._e = -self._p + temperature * self._s + self.mu_grid * self._n
        self._n = np.clip(self._n, 0.0, None)
        self._e = np.clip(self._e, 0.0, None)

    def _pressure(self, mu: float, temperature: float) -> float:
        epsilon = self.k * self.k - mu
        for _ in range(600):
            log_term = temperature * _softplus(-epsilon / temperature)
            update = self.k * self.k - mu - (self.kernel @ log_term) * self.dk / (2.0 * math.pi)
            change = np.max(np.abs(update - epsilon))
            epsilon = 0.5 * epsilon + 0.5 * update
            if change < 1e-12:
                break
        return float(temperature * np.trapezoid(_softplus(-epsilon / temperature), self.k)
                     / (2.0 * math.pi))

    def density(self, mu):
        return np.interp(mu, self.mu_grid, self._n, left=0.0)

    def energy_density(self, mu):
        return np.interp(mu, self.mu_grid, self._e, left=0.0)


def trap_state_full(mu_0: float, table: UniformThermodynamics, curvature: float,
                    points: int = 900):
    """LDA over the trap, returning internal AND trap-potential energy separately.

    With mu = mu_0 - u^2 the local trap potential is exactly V = u^2, so

        N     = (2/lambda) INT_0^inf n(mu_0 - u^2) du
        E_int = (2/lambda) INT_0^inf e(mu_0 - u^2) du
        E_V   = (2/lambda) INT_0^inf u^2 n(mu_0 - u^2) du

    eps_total = eps_internal + eps_V. For an IDEAL gas in a harmonic trap the
    virial gives eps_V = eps_internal and the total is exactly twice the
    internal. With contact interactions the virial picks up the interaction
    term, 2<T> = 2<V> + <W>, so the factor is NOT 2 and must be computed.
    """
    u_max = math.sqrt(max(mu_0 - table.mu_grid[0], 1e-12))
    u = np.linspace(0.0, u_max, points)
    mu = mu_0 - u * u
    density = table.density(mu)
    n_total = 2.0 / curvature * np.trapezoid(density, u)
    internal = 2.0 / curvature * np.trapezoid(table.energy_density(mu), u)
    potential = 2.0 / curvature * np.trapezoid(u * u * density, u)
    if n_total <= 0:
        return 0.0, float("nan"), float("nan")
    return (float(n_total),
            float(internal / n_total / table.temperature),
            float(potential / n_total / table.temperature))


def trap_state(mu_0: float, table: UniformThermodynamics, curvature: float,
               points: int = 900):
    """LDA over a harmonic trap. Returns (N_1D, internal energy per particle / kB T).

    mu = mu_0 - u^2 removes the square-root edge singularity:
        N = (2/lambda) INT_0^inf n(mu_0 - u^2) du
        E = (2/lambda) INT_0^inf e(mu_0 - u^2) du
    """
    u_max = math.sqrt(max(mu_0 - table.mu_grid[0], 1e-12))
    u = np.linspace(0.0, u_max, points)
    mu = mu_0 - u * u
    n_total = 2.0 / curvature * np.trapezoid(table.density(mu), u)
    energy = 2.0 / curvature * np.trapezoid(table.energy_density(mu), u)
    if n_total <= 0:
        return 0.0, float("nan")
    return float(n_total), float(energy / n_total / table.temperature)


def trap_at_number(n_target: float, table: UniformThermodynamics, curvature: float,
                   iterations: int = 60):
    """Solve for mu_0 at fixed particle number; return (N, eps/(kB T), mu_0)."""
    lower, upper = table.mu_grid[0] + 1e-9, table.mu_grid[-1]
    for _ in range(iterations):
        mid = 0.5 * (lower + upper)
        if trap_state(mid, table, curvature)[0] < n_target:
            lower = mid
        else:
            upper = mid
    mu_0 = 0.5 * (lower + upper)
    n_total, epsilon = trap_state(mu_0, table, curvature)
    return n_total, epsilon, mu_0


def trap_slope(n_1d: float, table: UniformThermodynamics, curvature: float,
               fraction: float = 0.05) -> float:
    """d[eps/(kB T)] / d(N_1D/t), the observable Fig2d reports.

    y = N_1D/t and t = kB T/(hbar omega), so dy = dN_1D * hbar omega/(kB T);
    the caller supplies t through the curvature it built the table with.
    """
    step = fraction * n_1d
    _, hot, _ = trap_at_number(n_1d + step, table, curvature)
    _, cold, _ = trap_at_number(n_1d - step, table, curvature)
    return (hot - cold) / (2 * step)
