"""Corrections frozen 6 Sep 2026, before JWL_04B opens.

Three contracts:
  A. the per-bin Haldane weight reproduces both endpoints EXACTLY;
  B. the g=1 branch reproduces the pre-correction 4A numbers bit for bit;
  C. D_eff is evaluated at the saddle, where D_eff(u_*) = 2(1+u_*) identically,
     and "alpha > 0 somewhere" is not sufficient for a saddle.
"""
import math
import sys
from pathlib import Path

import numpy as np
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from multipair_counting import (  # noqa: E402
    _bin_weight, _m_cap_for, _m_cap_legacy_floor, _choose_n_spectrum,
)
from spectral_saddle import saddle_exponent  # noqa: E402


def _falling_factorial_binom(N, m):
    num = 1.0
    for t in range(m):
        num *= (N - t)
    return max(num, 0.0) / math.factorial(m)


def _bose_binom(N, m):
    return math.exp(math.lgamma(N + m) - math.lgamma(m + 1) - math.lgamma(N))


# ---------------------------------------------------------------- A. endpoints
@pytest.mark.parametrize("N", [2.0, 3.0, 3.7, 8.0, 25.0, 120.5])
@pytest.mark.parametrize("m", [1, 2, 3, 4])
def test_bin_weight_g1_is_fermi_choose(N, m):
    """W_g(N,m) at g=1 is C(N,m)."""
    if N - (m - 1) <= 0:
        pytest.skip("bin saturated")
    assert _bin_weight(N, m, 1.0) == pytest.approx(_falling_factorial_binom(N, m), rel=1e-12)


@pytest.mark.parametrize("N", [2.0, 3.0, 3.7, 8.0, 25.0, 120.5])
@pytest.mark.parametrize("m", [1, 2, 3, 4])
def test_bin_weight_g0_is_bose_choose(N, m):
    """W_g(N,m) at g=0 is C(N+m-1,m) -- the TRUE Bose endpoint."""
    assert _bin_weight(N, m, 0.0) == pytest.approx(_bose_binom(N, m), rel=1e-12)


def test_mb_branch_is_not_the_bose_endpoint():
    """N^m/m! is Maxwell-Boltzmann, not g=0. Guards against relabelling it back."""
    for N, m in [(3.0, 3), (8.0, 3), (25.0, 2)]:
        mb = N ** m / math.factorial(m)
        assert mb < _bin_weight(N, m, 0.0)
    assert (3.0 ** 3 / 6) / _bin_weight(3.0, 3, 0.0) == pytest.approx(0.45, rel=1e-9)


def test_exclusion_monotone_in_g():
    """More exclusion, fewer states: sum A_n must fall monotonically in g."""
    rng = np.random.default_rng(11)
    orb = np.abs(rng.gamma(2.0, 4.0, size=120))
    tot = [_choose_n_spectrum(orb, 3, 120, g=g)[3].sum() for g in (0.0, 0.25, 0.5, 0.75, 1.0)]
    assert all(a > b for a, b in zip(tot, tot[1:])), tot


def test_m_cap_admits_single_pick_from_a_fractional_bin():
    """m=1 must always be admissible: C(N,1) = N is defined for N < 1."""
    for N in (0.004, 0.013, 0.4, 0.97):
        assert _m_cap_for(N, 1.0, 50) >= 1
        assert _m_cap_legacy_floor(N, 1.0, 50) == 0     # the legacy failure


@pytest.mark.parametrize("scale", [0.013, 0.4, 6.0])
def test_A1_sum_rule_is_exact(scale):
    """SUM_E A_1(E) == SUM_j occ_j exactly. A_1 is a plain linear sum of occ_j.

    This is the check the pre-correction cap failed by 62-85% on real spectra,
    which is what emptied the 260 nK sector.
    """
    rng = np.random.default_rng(3)
    orb = np.abs(rng.gamma(1.2, scale, size=400))
    A = _choose_n_spectrum(orb, 3, 400, g=1.0)
    assert A[1].sum() == pytest.approx(orb.sum(), rel=1e-12)


def test_legacy_floor_cap_violates_the_sum_rule():
    """Pins the legacy behaviour so it cannot silently become the default again."""
    rng = np.random.default_rng(3)
    orb = np.abs(rng.gamma(1.2, 0.4, size=400))
    A = _choose_n_spectrum(orb, 3, 400, g=1.0, legacy_floor_cap=True)
    assert A[1].sum() < 0.5 * orb.sum()


# ------------------------------------------------- B. frozen-4A reproducibility
def test_g1_reproduces_legacy_exclusion_branch():
    """Under legacy_floor_cap, g=1.0 reproduces the frozen 4A branch exactly."""
    rng = np.random.default_rng(0)
    for _ in range(4):
        orb = np.abs(rng.gamma(2.0, 4.0, size=140))
        legacy = _choose_n_spectrum(orb, 3, 140, True, legacy_floor_cap=True)
        keyword = _choose_n_spectrum(orb, 3, 140, g=1.0, legacy_floor_cap=True)
        assert np.max(np.abs(legacy - keyword)) <= 1e-12 * max(np.max(np.abs(legacy)), 1.0)


# ------------------------------------------------------------- C. saddle / D_eff
@pytest.mark.parametrize("build,label", [
    (lambda u: u ** 1.5 * np.exp(-u / 6), "u^1.5 e^{-u/6}"),
    (lambda u: u ** 0.4 * (1 + u) ** 2, "u^0.4 (1+u)^2"),
    (lambda u: np.exp(2 * np.sqrt(u)), "exp(2 sqrt u)"),
])
def test_D_eff_at_saddle_equals_2_1_plus_u_star(build, label):
    """alpha(u_*) = u_*, so D_eff(u_*) = 2(1+u_*). Holds for RUNNING exponents."""
    u = np.linspace(1e-3, 40.0, 200001)
    r = saddle_exponent(u, build(u))
    assert r["has_saddle"], label
    assert r["identity_abs_error"] < 1e-6, (label, r)


def test_positive_alpha_does_not_imply_a_saddle():
    """The falsified inference. alpha>0 somewhere, yet dlnOmega/du never hits 1."""
    u = np.linspace(0.05, 12.0, 4000)
    om = 1.0 + 0.15 * np.log1p(u)          # alpha > 0 everywhere, dlnOmega/du << 1
    r = saddle_exponent(u, om)
    assert r["alpha_max_envelope"] > 0.0
    assert r["max_dlnOmega_du"] < 1.0
    assert not r["has_saddle"]


def test_envelope_overstates_D_eff():
    """nanmax(alpha) is an upper envelope, never below the value at the saddle."""
    u = np.linspace(1e-3, 40.0, 200001)
    r = saddle_exponent(u, np.exp(2 * np.sqrt(u)))
    assert 2 * (1 + r["alpha_max_envelope"]) > r["D_eff_at_saddle"] + 1.0


def test_thin_support_is_reported_not_silently_nan():
    """A sector with almost no support must say so, not log NaN. (260 nK case.)"""
    u = np.linspace(0.05, 12.0, 400)
    om = np.zeros_like(u)
    om[5:7] = 1e-3
    r = saddle_exponent(u, om)
    assert r["enough_support"] is False
    assert r["support_points"] == 2
    assert r["has_saddle"] is False


def test_support_boundary_does_not_manufacture_a_zero_exponent():
    """The 840 nK n=1 artifact: a cliff at the edge of support read as alpha=0.

    Without edge trimming the last retained point's one-sided gradient gave
    alpha = -3e-10 (D_eff = 2.0000) while the interior exponent was -0.157.
    """
    u = np.arange(0.025, 26.0, 0.0125)
    om = 7000.0 * (u / 0.05) ** -0.35             # true exponent -0.35 throughout
    om[-6:-2] = om[-7] * np.array([1e-3, 1e-6, 1e-9, 1e-9])   # cliff, then a flat pair
    om[-2:] = 0.0
    untrimmed = saddle_exponent(u, om, edge_trim=0)
    trimmed = saddle_exponent(u, om, edge_trim=3)
    assert untrimmed["alpha_max_envelope"] == pytest.approx(0.0, abs=1e-9)   # the artifact
    assert trimmed["alpha_max_envelope"] == pytest.approx(-0.35, abs=1e-3)   # the truth
    assert not trimmed["has_saddle"]


# ------------------------------------------------ D. shared-library contract
def test_sector_partition_does_not_emit_an_envelope_as_alpha():
    """sector_partition must not return a bare 'alpha' that a caller turns into D_eff.

    The pre-correction version returned nanmax(alpha) under the key 'alpha',
    next to a u_star from the correct crossing. Any consumer forming
    D_eff = 2(1+alpha) from that field got an envelope. Fields are now named.
    """
    from multipair_counting import sector_partition  # noqa: E402

    u = np.linspace(0.05, 12.0, 400)
    om = np.zeros((4, u.size))
    for n in (1, 2, 3):
        om[n] = u ** (0.3 * n) * np.exp(-u / (2 * n))
    rows = sector_partition(u, om, 0)
    for r in rows:
        assert "alpha" not in r, "bare 'alpha' key is ambiguous and must not return"
        assert {"alpha_at_saddle", "alpha_max_envelope", "has_saddle",
                "max_dlnOmega_du", "D_eff_at_saddle"} <= set(r)
        if r["has_saddle"]:
            # the identity alpha(u_*) = u_*, to grid resolution
            assert abs(r["alpha_at_saddle"] - r["u_star"]) < 5e-3
            assert r["D_eff_at_saddle"] == pytest.approx(2 * (1 + r["u_star"]), abs=1e-2)
            # the envelope always overstates
            assert r["alpha_max_envelope"] >= r["alpha_at_saddle"]


def test_kms_relation_survives_hermitian_matrix_element_weighting():
    """|M|^2 symmetry is automatic for Hermitian coupling, so Omega(-u)=e^-u Omega(u)
    holds under arbitrary Hermitian weighting. This pins spec rev5 5e.1."""
    rng = np.random.default_rng(5)
    M = 30
    eps = np.arange(M, dtype=float)
    th = 1.0 / (np.exp(eps - M / 2.0) + 1)          # beta = 1
    A = rng.standard_normal((M, M)) + 1j * rng.standard_normal((M, M))
    W2 = np.abs((A + A.conj().T) / 2) ** 2          # Hermitian => |M_ij|^2 = |M_ji|^2
    assert np.max(np.abs(W2 - W2.T)) < 1e-12
    acc = {}
    for i in range(M):
        for j in range(M):
            u = eps[j] - eps[i]
            acc[u] = acc.get(u, 0.0) + W2[i, j] * th[i] * (1 - th[j])
    for u in (1.0, 2.0, 4.0, 8.0):
        assert acc[-u] / acc[u] == pytest.approx(np.exp(-u), rel=1e-10)


# --------------------------------------------- E. energy-dependent g (rev7 5h)
def test_per_bin_g_matches_scalar_g():
    """A constant per-bin array must reproduce the scalar path bit for bit."""
    rng = np.random.default_rng(2)
    orb = np.abs(rng.gamma(2.0, 4.0, size=120))
    for g0 in (0.0, 0.35, 1.0):
        a = _choose_n_spectrum(orb, 3, 120, g=g0)
        b = _choose_n_spectrum(orb, 3, 120, g=np.full(120, g0))
        assert np.max(np.abs(a - b)) == 0.0


def test_per_bin_g_rejects_out_of_range():
    """g(eps) outside [0,1] is not a Haldane parameter and must raise, not silently run."""
    orb = np.ones(50)
    for bad in (np.full(50, 1.4), np.full(50, -0.1)):
        with pytest.raises(ValueError):
            _choose_n_spectrum(orb, 3, 50, g=bad)


def test_energy_dependent_g_is_bracketed_by_the_endpoints():
    """g(eps) varying across the spectrum stays between the g=1 and g=0 counts.

    Pins rev7 5h: an external g(eps) reweights per bin; it cannot escape the
    Fermi/Bose bracket, which is why it cannot move the saddle bound of 5b.
    """
    rng = np.random.default_rng(2)
    orb = np.abs(rng.gamma(2.0, 4.0, size=120))
    fermi = _choose_n_spectrum(orb, 3, 120, g=1.0)[3].sum()
    bose = _choose_n_spectrum(orb, 3, 120, g=0.0)[3].sum()
    for prof in (1.0 - np.exp(-0.15 * np.arange(120)),
                 np.exp(-0.15 * np.arange(120)),
                 0.5 * (1 + np.tanh(np.arange(120) / 20.0 - 3.0))):
        tot = _choose_n_spectrum(orb, 3, 120, g=np.clip(prof, 0, 1))[3].sum()
        assert fermi <= tot <= bose
