"""Restored IHD core integrals, with explicit measures and input requirements.

Source reconciliation: Rev. 13.2 (core), Rev. 9 (spectral representation),
Rev. 15.4 (NETP definition), Jewel Rev. 7 (F1), Rev. 10.1 (response).
This module supplies operators, not microscopic spectra or a P-B1 closure.
See IHD_Core_Integral_Restoration_2026-11-22.md for conventions and provenance.
"""
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, quad_vec

__version__ = '1.2.0'
ARCSEC_TO_RAD = np.pi / (180 * 3600)
MPC_METRES = 3.085677581491367e22
C_SI = 299792458.0


def _finite(value, name):
    a = np.asarray(value)
    if not np.all(np.isfinite(a)):
        raise ValueError(f'{name} must be finite.')
    return a


def _grid(x, name):
    x = np.asarray(_finite(x, name), float)
    if x.ndim != 1 or len(x) < 2 or np.any(np.diff(x) <= 0):
        raise ValueError(f'{name} must be a strictly increasing 1D grid.')
    return x


def _positive(x, name):
    x = float(x)
    if not np.isfinite(x) or x <= 0:
        raise ValueError(f'{name} must be positive and finite.')
    return x


def measured_sum(values, weights):
    """Finite quadrature of a scalar against a supplied nonnegative measure.

    A quadrature approximates a measure integral; it does not identify the
    physical measure. Signed current flux belongs in values, not weights.
    """
    v = np.asarray(_finite(values, 'values'), float)
    w = np.asarray(_finite(weights, 'weights'), float)
    if v.shape != w.shape or np.any(w < 0) or w.size == 0:
        raise ValueError('Values and nonnegative weights must have equal nonempty shapes.')
    return float(np.sum(v * w))


def horizon_entropy(delta_sigma, area_weights, *, k_b, planck_length):
    """S_H = k_B/l_P^2 integral_H (1/4 + delta_sigma) dA.

    Horizon, area measure and IHD correction must be supplied independently.
    """
    return (_positive(k_b, 'k_b') / _positive(planck_length, 'planck_length')**2
            * measured_sum(.25 + np.asarray(delta_sigma), area_weights))


def volume_energy(energy_density, volume_weights):
    """E_H = integral rho_E dV on the specified physical slice."""
    return measured_sum(energy_density, volume_weights)


def hypersurface_charge(normal_current, surface_weights):
    """Q_I = integral J^mu n_mu dSigma; caller supplies oriented contraction.

    No phase/sign convention or conservation law is inferred from the samples.
    """
    return measured_sum(normal_current, surface_weights)


def accessibility_depth(f, f_initial=1.0):
    """-ln(f/f_initial); can decrease if accessibility increases."""
    f = np.asarray(_finite(f, 'f'), float)
    if np.any(f <= 0) or np.any(f > 1) or not 0 < f_initial <= 1:
        raise ValueError('Accessibility fractions must lie in (0,1].')
    return -np.log(f / f_initial)


def fixed_history_f1(N, f, gamma):
    """Jewel Rev. 7 fixed history, initial D_gamma=0; not a path ensemble.

    D_gamma=int gamma dN, C_gamma=exp(-D_gamma), FC=f*C_gamma,
    f1=f*(1-C_gamma), inaccessible=1-f. D_gamma is NOT assumed to equal D_I.
    """
    N = _grid(N, 'N')
    f, gamma = np.asarray(_finite(f, 'f'), float), np.asarray(_finite(gamma, 'gamma'), float)
    if f.shape != N.shape or gamma.shape != N.shape:
        raise ValueError('N, f and gamma must have equal shapes.')
    if np.any((f < 0) | (f > 1)) or np.any(gamma < 0):
        raise ValueError('Require 0 <= f <= 1 and gamma >= 0.')
    D = cumulative_trapezoid(gamma, N, initial=0)
    C = np.exp(-D)
    return {'D_gamma': D, 'C_gamma': C, 'F_C': f*C,
            'f1': f*(-np.expm1(-D)), 'g': 1-f}


def _hermitian_psd(matrix, name, strictly_positive=False):
    a = np.asarray(_finite(matrix, name), complex)
    if a.ndim < 2 or a.shape[-2] != a.shape[-1] or a.shape[-1] == 0:
        raise ValueError(f'{name} must contain square matrices.')
    scale = np.max(np.abs(a), axis=(-2, -1))
    tol = 1e-11 * np.maximum(scale, np.finfo(float).tiny)
    if np.any(np.max(np.abs(a-a.swapaxes(-1, -2).conj()), axis=(-2, -1)) > tol):
        raise ValueError(f'{name} must be Hermitian.')
    ev = np.linalg.eigvalsh(a)
    if np.any(ev[..., 0] < -tol) or (strictly_positive and np.any(ev[..., 0] <= 0)):
        raise ValueError(f'{name} must be positive {"definite" if strictly_positive else "semidefinite"}.')
    return a


def netp_moments(A, N, *, energy_scale, hbar):
    """NETP epsilon=Tr(E_A N); Z=hbar^2/E_* Tr(A^-1/2 N).

    A is dimensionless positive definite; E_A=E_* sqrt(A). N is the supplied
    occupation/covariance matrix, already density-normalized if energy density
    is intended. No extra volume factor or H0 calibration is inserted.
    """
    A, N = _hermitian_psd(A, 'A', True), _hermitian_psd(N, 'N')
    if A.ndim != 2 or N.shape != A.shape:
        raise ValueError('A and N must be equal-sized 2D matrices.')
    E, hb = _positive(energy_scale, 'energy_scale'), _positive(hbar, 'hbar')
    vals, vec = np.linalg.eigh(A)
    sqrtA = (vec * np.sqrt(vals)) @ vec.conj().T
    invsqrtA = (vec / np.sqrt(vals)) @ vec.conj().T
    power = float(np.trace(N).real)
    if power <= 0:
        raise ValueError('N must have positive trace for a frequency ratio.')
    epsilon = float(E * np.trace(sqrtA @ N).real)
    Z = float(hb**2/E * np.trace(invsqrtA @ N).real)
    return {'N': N, 'power': power, 'epsilon': epsilon, 'Z_phi': Z,
            'omega_map_squared': epsilon/Z, 'omega_map': np.sqrt(epsilon/Z)}


def spectral_moments(omega, psd, A, *, energy_scale, hbar):
    """Two-sided angular-frequency PSD: N=(1/2pi) integral S(omega) domega.

    Positive trapezoid weights preserve PSD. Caller must check frequency-tail
    coverage and sampling convergence; a finite grid is not an infinite integral.
    """
    omega = _grid(omega, 'omega')
    S = _hermitian_psd(psd, 'PSD')
    if S.ndim != 3 or len(S) != len(omega):
        raise ValueError('PSD must have shape (n_frequency, n_mode, n_mode).')
    N = np.trapezoid(S, omega, axis=0)/(2*np.pi)
    return netp_moments(A, N, energy_scale=energy_scale, hbar=hbar)


def discrete_spectral_entropy(power):
    """Shannon entropy of explicitly discrete bins; natural logarithms.

    Effective bin count exp(H) depends on basis and binning, not a universal
    number of microscopic degrees of freedom.
    """
    p = np.asarray(_finite(power, 'power'), float)
    if p.size == 0 or np.any(p < 0) or p.sum() <= 0:
        raise ValueError('Power must be nonnegative with positive total.')
    p = p / p.sum()
    positive = p > 0
    H = float(-np.sum(p[positive]*np.log(p[positive])))
    return {'probabilities': p, 'entropy': H, 'effective_bins': float(np.exp(H))}


def log_spectral_entropy(q, intensity):
    """Continuous density entropy in the explicit dln(q) measure.

    exp(h) is an effective logarithmic bandwidth, NOT a discrete mode count.
    The separate quadrature-bin entropy is reported with the grid held fixed.
    """
    q = _grid(q, 'q')
    I = np.asarray(_finite(intensity, 'intensity'), float)
    if q[0] <= 0 or I.shape != q.shape or np.any(I < 0):
        raise ValueError('Require positive q and matching nonnegative intensity.')
    u = np.log(q)
    weights = np.r_[np.diff(u)[0]/2, (u[2:]-u[:-2])/2, np.diff(u)[-1]/2]
    norm = measured_sum(I, weights)
    if norm <= 0:
        raise ValueError('Intensity integral must be positive.')
    p = I/norm
    integrand = np.zeros_like(p)
    nz = p > 0
    integrand[nz] = -p[nz]*np.log(p[nz])
    h = measured_sum(integrand, weights)
    discrete = discrete_spectral_entropy(p*weights)
    return {'density': p, 'dlogq_weights': weights, 'differential_entropy': h,
            'effective_log_bandwidth': float(np.exp(h)), 'bin_entropy': discrete['entropy']}


def offdiagonal_coherence(rho):
    """Sum_{i!=j}|rho_ij|^2 in the supplied orthonormal basis, trace(rho)=1."""
    rho = _hermitian_psd(rho, 'rho')
    if rho.ndim != 2 or not np.isclose(np.trace(rho).real, 1, rtol=0, atol=1e-10):
        raise ValueError('rho must be one normalized density matrix.')
    off = rho.copy()
    np.fill_diagonal(off, 0)
    return float(np.sum(np.abs(off)**2))


def spatial_power_spectrum(field, dx, dy):
    """Classical 2D map diagnostic: weighted demeaning, separable Hann window.

    Full complex FFT grid, both conjugate partners counted. Power sums to the
    mean square of the WINDOWED field (not a de-windowed sky variance). This is
    not a microscopic temporal PSD or a quantum density matrix.
    """
    field = np.asarray(_finite(field, 'field'), float)
    dx, dy = _positive(dx, 'dx'), _positive(dy, 'dy')
    if field.ndim != 2 or min(field.shape) < 4:
        raise ValueError('Require a 2D field with at least four pixels per side.')
    window = np.outer(np.hanning(field.shape[0]), np.hanning(field.shape[1]))
    mean = np.sum(field*window)/window.sum()
    prepared = (field-mean)*window
    transform = np.fft.fft2(prepared, norm='ortho')
    power = np.abs(transform)**2/field.size
    # Floating point residual DC is excluded explicitly from all comparisons.
    power[0, 0] = 0
    entropy = discrete_spectral_entropy(power)
    return {'power': power, 'kx': 2*np.pi*np.fft.fftfreq(field.shape[1], dx),
            'ky': 2*np.pi*np.fft.fftfreq(field.shape[0], dy),
            'windowed_variance': float(np.mean(prepared**2)),
            'entropy': entropy['entropy'], 'effective_bins': entropy['effective_bins']}


def weyl_deflection(transverse_gradient, ell_bounds, *, c):
    """alpha_hat = c^-2 integral grad_perp(Phi+Psi) dell.

    Callback and path use consistent physical units; returns radians. This is
    the weak-field straight-ray integral, not a strong-field geodesic solver.
    """
    c = _positive(c, 'c')
    lo, hi = ell_bounds
    if not lo < hi:
        raise ValueError('Require ordered line-of-sight bounds.')
    value, error = quad_vec(transverse_gradient, lo, hi, epsabs=1e-11, epsrel=1e-10)
    if not np.all(np.isfinite(value)):
        raise ValueError('Nonfinite Weyl integral.')
    return {'deflection': np.asarray(value)/c**2, 'quadrature_error': float(error)/c**2}


def born_lens_potential(theta, chi_source, weyl_sum, chi_bounds, *, c):
    """Flat Born projection of a supplied localized Weyl field.

    psi=c^-2 int (chi_s-chi)/(chi_s*chi) (Phi+Psi)(chi,chi*theta) dchi.
    Bounds must cover the supplied field's lens support and exclude chi=0;
    the caller is responsible for omitted support and time evolution. Angles
    are radians. Scale-dependent responses must already be inside the field.
    """
    theta = np.asarray(_finite(theta, 'theta'), float)
    chi_source, c = _positive(chi_source, 'chi_source'), _positive(c, 'c')
    lo, hi = chi_bounds
    if theta.shape != (2,) or not 0 < lo < hi <= chi_source:
        raise ValueError('Require a 2-vector and 0 < chi_min < chi_max <= chi_source.')
    value, error = quad(lambda chi: (chi_source-chi)/(chi_source*chi)
                        * float(weyl_sum(chi, chi*theta)), lo, hi,
                        epsabs=1e-11, epsrel=1e-10)
    return {'potential': value/c**2, 'quadrature_error': error/c**2}


def lens_potential_difference(alpha, vertices, samples_per_segment=2049):
    """int alpha dot dtheta along a piecewise straight angular path.

    Input/output angular unit: if alpha and theta are arcsec, result is arcsec^2.
    Potential interpretation requires a curl-free deflection field; compare
    paths and resolution. Returns cumulative values for an interpretable plot.
    """
    vertices = np.asarray(_finite(vertices, 'vertices'), float)
    if vertices.ndim != 2 or vertices.shape[1] != 2 or len(vertices) < 2:
        raise ValueError('At least two 2D path vertices are required.')
    if not isinstance(samples_per_segment, (int, np.integer)) or samples_per_segment < 3:
        raise ValueError('Require at least three samples per segment.')
    total, offset = 0., 0.
    distances, integrals = [], []
    t = np.linspace(0, 1, samples_per_segment)
    for start, end in zip(vertices[:-1], vertices[1:]):
        delta = end-start
        pts = start+t[:, None]*delta
        al = np.asarray(_finite(alpha(pts), 'alpha'), float)
        if al.shape != pts.shape:
            raise ValueError('Deflection callback must return (n,2).')
        cumulative = cumulative_trapezoid(al@delta, t, initial=0)+total
        distance = offset+t*np.linalg.norm(delta)
        cut = 0 if not distances else 1
        distances.extend(distance[cut:]); integrals.extend(cumulative[cut:])
        total, offset = float(cumulative[-1]), float(distance[-1])
    return {'difference': total, 'path_length': np.array(distances),
            'cumulative': np.array(integrals)}


def fermat_delays_days(theta_arcsec, beta_arcsec, psi_arcsec2, *, lens_z,
                       lens_distance_mpc, distance_factor):
    """Conditional single-plane model delays, relative to the FIRST image.

    Supplied theta must solve beta=theta-alpha. This function does not check
    stationarity or establish that a variable source or time delay was observed.
    """
    theta = np.asarray(_finite(theta_arcsec, 'theta'), float)
    beta = np.asarray(_finite(beta_arcsec, 'beta'), float)
    psi = np.asarray(_finite(psi_arcsec2, 'psi'), float)
    if theta.ndim != 2 or theta.shape[1] != 2 or beta.shape != (2,) or psi.shape != (len(theta),) or not len(theta):
        raise ValueError('Require theta (n,2), beta (2,), and psi (n,).')
    if not np.isfinite(lens_z) or lens_z < 0 or not 0 < distance_factor <= 1:
        raise ValueError('Require lens_z >= 0 and 0 < D_ls/D_s <= 1.')
    Ddt = (1+lens_z)*_positive(lens_distance_mpc, 'lens_distance_mpc')/distance_factor
    tau = .5*np.sum((theta-beta)**2, axis=1)-psi
    conversion = Ddt*MPC_METRES/C_SI/86400*ARCSEC_TO_RAD**2
    return {'fermat_arcsec2': tau-tau[0], 'delay_days': (tau-tau[0])*conversion,
            'days_per_arcsec2': conversion}


def quadratic_response(U, R):
    """K=U^T R U, in a real coefficient basis. R must be symmetric."""
    U, R = np.asarray(_finite(U, 'U'), float), np.asarray(_finite(R, 'R'), float)
    if U.ndim != 2 or R.shape != (U.shape[0], U.shape[0]) or not np.allclose(R, R.T):
        raise ValueError('Require compatible U and symmetric R.')
    return U.T @ R @ U


def distance_response_kernel(z, H, K_H):
    """K_DM(zmax)=-[int_0^z K_H/H dz]/[int_0^z 1/H dz], flat geometry.

    A first-order fractional response at fixed endpoint redshift, not a complete
    derived IHD amplitude. K_H must come from the appropriate response theory.
    """
    z, H = _grid(z, 'z'), np.asarray(_finite(H, 'H'), float)
    K = np.asarray(_finite(K_H, 'K_H'), float)
    if z[0] != 0 or H.shape != z.shape or np.any(H <= 0):
        raise ValueError('Require z starting at zero and matching positive H.')
    if K.ndim != 3 or K.shape[0] != len(z) or K.shape[1] != K.shape[2] or not np.allclose(K, K.swapaxes(-1,-2)):
        raise ValueError('K_H must have shape (n_z,n,n) and be symmetric.')
    return -np.trapezoid(K/H[:, None, None], z, axis=0)/np.trapezoid(1/H, z)


def limber_convergence_power(ell, chi, W_i, W_j, matter_power, sigma_response):
    """Conditional flat Limber C_ell, with supplied spectra and source kernels.

    W_i,j exclude Sigma; matter_power(k,chi) and sigma_response(k,chi) are
    evaluated INSIDE the integral, k=(ell+.5)/chi. No default P(k) or IHD
    stress response is invented. Length units of chi, W and P must agree.
    """
    chi = _grid(chi, 'chi')
    ell = np.asarray(_finite(ell, 'ell'), float)
    Wi, Wj = np.asarray(_finite(W_i, 'W_i'), float), np.asarray(_finite(W_j, 'W_j'), float)
    if ell.ndim != 1 or np.any(ell < 0) or chi[0] <= 0 or Wi.shape != chi.shape or Wj.shape != chi.shape:
        raise ValueError('Require ell>=0, chi>0 and matching kernel grids.')
    k = (ell[:, None]+.5)/chi
    P = np.asarray(_finite(matter_power(k, chi[None, :]), 'P'), float)
    Sigma = np.asarray(_finite(sigma_response(k, chi[None, :]), 'Sigma'), float)
    if np.any(P < 0):
        raise ValueError('Matter auto-power must be nonnegative.')
    return np.trapezoid(Wi*Wj/chi**2 * Sigma**2 * P, chi, axis=-1)
