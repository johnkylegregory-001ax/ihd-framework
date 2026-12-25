"""IHD observation extensions v1: geometry-to-data tools, not new field equations.

Conventions: T is the real symmetric optical tidal matrix, D'' = T D,
D(0)=0 and D'(0)=I. The independent coordinate is an affine parameter;
its normalization and units must be supplied by the caller. For FLRW helpers
v=H0*lambda/c and d=H0*D_A/c are dimensionless. No H0 is fitted here.

Sources and derivations: IHD_Framework_Additions_2026-11-21.md in this bundle.
"""
from dataclasses import dataclass
import math
import warnings

import numpy as np
from scipy.integrate import IntegrationWarning, quad, solve_ivp
from scipy.optimize import brentq
from scipy.special import gammaln, zeta

__version__ = "1.1.0"


def _grid(values):
    values = np.asarray(values, dtype=float)
    if (values.ndim != 1 or len(values) < 2 or not np.all(np.isfinite(values))
            or values[0] != 0.0 or np.any(np.diff(values) <= 0)):
        raise ValueError("Grid must be finite, strictly increasing and start at zero.")
    return values


def _matrix(value, size, symmetric=True):
    result = np.asarray(value, dtype=float)
    if result.shape != (size, size) or not np.all(np.isfinite(result)):
        raise ValueError(f"Expected a finite {size} by {size} matrix.")
    if symmetric and not np.allclose(result, result.T, rtol=1e-12, atol=1e-14):
        raise ValueError("The supplied tidal matrix must be symmetric.")
    return result


def _solve(rhs, initial, grid, rtol, atol):
    if not (np.isfinite(rtol) and np.isfinite(atol) and rtol > 0 and atol > 0):
        raise ValueError("Tolerances must be positive and finite.")
    result = solve_ivp(rhs, (grid[0], grid[-1]), initial, t_eval=grid,
                       method="DOP853", rtol=rtol, atol=atol)
    if not result.success or not np.all(np.isfinite(result.y)):
        raise RuntimeError(f"Integration failed: {result.message}")
    return result.y.T


@dataclass
class JacobiSolution:
    affine: np.ndarray
    D: np.ndarray
    P: np.ndarray

    @property
    def determinant(self):
        return np.linalg.det(self.D)

    @property
    def area_distance(self):
        return np.sqrt(np.abs(self.determinant))

    @property
    def wronskian(self):
        """Conserved zero for point-observer bundles with symmetric T."""
        return (np.swapaxes(self.D, -1, -2) @ self.P
                - np.swapaxes(self.P, -1, -2) @ self.D)


def jacobi_bundle(tidal, affine_grid, *, rtol=2e-10, atol=2e-12):
    """Integrate a prescribed optical tidal matrix along a prescribed ray.

    This does not construct a metric, trace a ray, or infer curvature from data.
    It can continue D through a caustic, but does not locate all caustics.
    """
    grid = _grid(affine_grid)
    initial = np.r_[np.zeros(4), np.eye(2).ravel()]

    def rhs(v, y):
        D, P = y[:4].reshape(2, 2), y[4:].reshape(2, 2)
        return np.r_[P.ravel(), (_matrix(tidal(v), 2) @ D).ravel()]

    y = _solve(rhs, initial, grid, rtol, atol)
    return JacobiSolution(grid, y[:, :4].reshape(-1, 2, 2),
                          y[:, 4:].reshape(-1, 2, 2))


def jacobi_response(tidal0, delta_tidal, affine_grid, *, rtol=2e-10, atol=2e-12):
    """First derivative of D for T=T0+epsilon*delta_T on the SAME affine path.

    Returns (baseline, dD/d_epsilon). It excludes changes to the ray, screen,
    endpoint redshift and observer unless those have been included in the input.
    A chosen delta_T is a sensitivity test, not an IHD-predicted amplitude.
    """
    grid = _grid(affine_grid)
    initial = np.r_[np.zeros(4), np.eye(2).ravel(), np.zeros(8)]

    def rhs(v, y):
        D, P, U, V = y.reshape(4, 2, 2)
        T, dT = _matrix(tidal0(v), 2), _matrix(delta_tidal(v), 2)
        return np.r_[P.ravel(), (T @ D).ravel(), V.ravel(),
                     (T @ U + dT @ D).ravel()]

    y = _solve(rhs, initial, grid, rtol, atol)
    baseline = JacobiSolution(grid, y[:, :4].reshape(-1, 2, 2),
                               y[:, 4:8].reshape(-1, 2, 2))
    return baseline, y[:, 8:12].reshape(-1, 2, 2)


def lens_observables(D, reference_distance, *, singular_tol=1e-12):
    """Decompose A=D/D_ref in a declared common screen basis.

    D_ref must be the positive angular distance of the chosen isotropic reference.
    Signed magnification retains parity; absolute magnification gives the area
    ratio. Reduced shear uses a fixed screen convention. This is a prediction
    map, not a calibrated ellipticity estimator or strong-lens likelihood.
    """
    if not np.isfinite(reference_distance) or reference_distance <= 0:
        raise ValueError("The reference distance must be positive and finite.")
    if not 0 < singular_tol < 1:
        raise ValueError("singular_tol must lie between zero and one.")
    A = _matrix(D, 2, symmetric=False) / reference_distance
    singular = np.linalg.svd(A, compute_uv=False)
    if singular[-1] <= singular_tol * max(1.0, singular[0]):
        raise ValueError("Singular/near-critical map: magnification is not stable.")
    one_minus_kappa = np.trace(A) / 2
    if abs(one_minus_kappa) <= singular_tol:
        raise ValueError("Reduced-shear denominator is too small.")
    gamma1 = (A[1, 1] - A[0, 0]) / 2
    gamma2 = -(A[0, 1] + A[1, 0]) / 2
    det = np.linalg.det(A)
    return {"kappa": float(1 - one_minus_kappa),
            "gamma1": float(gamma1), "gamma2": float(gamma2),
            "rotation": float((A[0, 1] - A[1, 0]) / 2),
            "g1": float(gamma1 / one_minus_kappa),
            "g2": float(gamma2 / one_minus_kappa),
            "signed_magnification": float(1 / det),
            "absolute_magnification": float(1 / abs(det)),
            "determinant": float(det)}


def tidal_trajectory(electric_curvature, proper_time_grid, separation,
                     relative_velocity, *, rtol=2e-10, atol=2e-12):
    """Integrate xi''=-E xi in a specified parallel-transported free-fall frame.

    E has units inverse(proper_time_grid units)^2. With SI seconds and spatial
    Riemann components in m^-2, the caller supplies E=c^2 R[i,0,j,0]. No frame
    is inferred, and sampled finiteness does not prove horizon regularity.
    """
    grid = _grid(proper_time_grid)
    xi, vel = np.asarray(separation, float), np.asarray(relative_velocity, float)
    if xi.shape != (3,) or vel.shape != (3,) or not np.all(np.isfinite([xi, vel])):
        raise ValueError("Initial separation and velocity must be finite 3-vectors.")

    def rhs(t, y):
        return np.r_[y[3:], -_matrix(electric_curvature(t), 3) @ y[:3]]

    y = _solve(rhs, np.r_[xi, vel], grid, rtol, atol)
    return {"proper_time": grid, "separation": y[:, :3],
            "relative_velocity": y[:, 3:]}


def type_n_optical_block(B0, affine):
    """Exact B'= -B^2 benchmark for a verified aligned type-N special case.

    General beams have a curvature term. Normality is NOT assumed here.
    """
    B0 = _matrix(B0, 2, symmetric=False)
    affine = float(affine)
    if not np.isfinite(affine):
        raise ValueError("Affine coordinate must be finite.")
    denominator = np.eye(2) + affine * B0
    if np.linalg.cond(denominator) > 1e12:
        raise ValueError("Optical block is at or too near a pole.")
    return np.linalg.solve(denominator.T, B0.T).T


def normality_residual(B):
    B = _matrix(B, 2, symmetric=False)
    return B.T @ B - B @ B.T


@dataclass(frozen=True)
class IHDBackground:
    """Geometry adapter for the reviewed Rev.15.3 active-theory bridge.

    No DESI data are imported and no fit runs on import. This is not the frozen
    Redshift SOP branch. Caller must identify a validation or active-theory run.
    """
    omega_m: float
    calibration_namespace: str
    omega_r: float = 9e-5
    Llog: float = 73.94740646

    def __post_init__(self):
        if (not np.all(np.isfinite([self.omega_m, self.omega_r, self.Llog]))
                or self.omega_m <= 0 or self.omega_r < 0
                or self.omega_m + self.omega_r >= 1 or self.Llog < 10):
            raise ValueError("Parameters outside this adapter's validated domain.")
        if self.calibration_namespace not in ("validation_only", "active_theory"):
            raise ValueError("Use validation_only or active_theory; this is not the SOP adapter.")
        target = 1 - self.omega_m - self.omega_r
        alpha = brentq(lambda a: a * self.F(math.sqrt(a / (1 + a))) - target,
                        1e-10, 10.0, xtol=1e-14, rtol=1e-14)
        object.__setattr__(self, "alpha", alpha)

    def F(self, delta):
        return 1 - (np.arctanh(delta) + delta) / self.Llog

    def E_and_derivative(self, z):
        z = float(z)
        if not np.isfinite(z) or z < 0:
            raise ValueError("This adapter supports finite z >= 0.")
        a, s = self.alpha, 1 + z
        base = self.omega_m * s**3 + self.omega_r * s**4
        y = brentq(lambda q: q - base - a * self.F(math.sqrt(a / (a + q))),
                    max(base, 1e-14), base + a + 2, xtol=1e-13, rtol=1e-13)
        delta = math.sqrt(a / (a + y))
        F_y = (1 / (1 - delta**2) + 1) * delta / (2 * self.Llog * (a + y))
        implicit_denominator = 1 - a * F_y
        if implicit_denominator <= 1e-10:
            raise ValueError("Implicit background derivative is singular or outside the branch.")
        E = math.sqrt(y)
        Eprime = (3 * self.omega_m * s**2 + 4 * self.omega_r * s**3)
        Eprime /= 2 * E * implicit_denominator
        return E, Eprime

    def E(self, z):
        return self.E_and_derivative(z)[0]

    def angular_distance(self, z):
        """Dimensionless H0 D_A/c from the existing flat-background integral."""
        self.E(z)  # validate before integrating
        return quad(lambda x: 1 / self.E(x), 0, z,
                    epsabs=1e-11, epsrel=1e-11)[0] / (1 + z)


def flrw_bundle(background, redshift_grid, *, rtol=2e-10, atol=2e-12):
    """Independent optical integration for the spatially flat background.

    A=(1+z)^2 E=dz/dv; T=-(1+z)^3 E E' I. Integrates v,d,dd/dv
    with respect to z, giving the isotropic Jacobi map d I.
    """
    zgrid = _grid(redshift_grid)

    def rhs(z, y):
        E, Ep = background.E_and_derivative(z)
        A = (1 + z)**2 * E
        T = -(1 + z)**3 * E * Ep
        return [1 / A, y[2] / A, T * y[1] / A]

    y = _solve(rhs, [0, 0, 1], zgrid, rtol, atol)
    return {"z": zgrid, "affine": y[:, 0], "d_A": y[:, 1],
            "d_A_affine_derivative": y[:, 2],
            "calibration_namespace": background.calibration_namespace}


def _thermal_inputs(D, b):
    D, b = float(D), float(b)
    if not np.isfinite(D) or not np.isfinite(b) or D < 1 or b < 0:
        raise ValueError("This implementation requires finite D >= 1 and b >= 0.")
    return D, b


def bose_gaussian_integral(D, b, *, epsabs=1e-11, epsrel=1e-11):
    """Integral x^D exp(-b*x^2)/(exp(x)-1) over [0,infinity).

    Result is a mathematical benchmark; b is not calibrated as an IHD coupling.
    QUADPACK error is an estimator, not a rigorous total physical uncertainty.
    """
    D, b = _thermal_inputs(D, b)
    if not (np.isfinite(epsabs) and np.isfinite(epsrel)
            and epsabs > 0 and epsrel > 0):
        raise ValueError("Quadrature tolerances must be positive and finite.")

    def integrand(x):
        if x == 0:
            return 1.0 if D == 1 else 0.0
        log_value = D * math.log(x) - b * x*x - x - math.log(-math.expm1(-x))
        return math.exp(log_value)

    with warnings.catch_warnings():
        warnings.simplefilter("error", IntegrationWarning)
        value, error = quad(integrand, 0, np.inf, epsabs=epsabs,
                            epsrel=epsrel, limit=300)
    if not np.isfinite(value) or not np.isfinite(error):
        raise RuntimeError("Nonfinite quadrature output.")
    return {"value": float(value), "quadrature_error_estimate": float(error)}


def bose_gaussian_truncation(D, b, last_index):
    """Finite asymptotic sum with an analytic absolute remainder bound.

    For N=last_index, |I-S_N| <= b^(N+1)*Gamma(2N+D+3)*zeta(2N+D+3)/(N+1)!.
    The bound concerns exact arithmetic; quadrature/roundoff errors are separate.
    The infinite series diverges for EVERY b>0. No convergence is claimed.
    """
    D, b = _thermal_inputs(D, b)
    if not isinstance(last_index, (int, np.integer)) or not 0 <= last_index <= 512:
        raise ValueError("last_index must be an integer between 0 and 512.")

    def magnitude(n):
        if b == 0 and n > 0:
            return 0.0
        log_m = gammaln(2*n + D + 1) - gammaln(n + 1)
        log_m += math.log(float(zeta(2*n + D + 1, 1)))
        if n:
            log_m += n * math.log(b)
        return float(np.exp(log_m)) if log_m < 709 else float("inf")

    terms = [(-1)**n * magnitude(n) for n in range(last_index + 1)]
    if not np.all(np.isfinite(terms)):
        raise ValueError("Truncation overflows; use quadrature or a smaller order.")
    return {"value": math.fsum(terms), "last_index": int(last_index),
            "absolute_remainder_bound": magnitude(last_index + 1),
            "series_status": "asymptotic_for_b_positive"}
