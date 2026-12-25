"""Echo template for the GW250114 remnant in the detector frame, scanned over the film stack.

Model (LEAF_FILM_STACK.md): films at equal steps a in tortoise depth, strength y0 p^j fading with
depth, no memory per film, outermost film at d_1 = (L_log + c)/kappa.

Stand-in for the source: the wave entering the horizon is a copy of the dominant ringdown mode,
with the amplitude ratio the mode itself has between horizon and infinity.  Then, for each
frequency,
    echoes(omega) = T(omega) x ringdown(omega),
    T = rho first / (1 - R_bh rho),      rho = rho_E(k) sqrt(g) x (parity phase),
with `first`, R_bh, g and the parity phase from kerr_transfer.py, rho_E the stack's energy
reflectivity at k = omega - m Omega_H, and nothing transmitted below omega = m Omega_H.

Times and frequencies are in the detector frame: masses are multiplied by 1 + z.

Run with:  uv run python echo_template.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from film_depth import GM_SUN_OVER_C3, L_LOG, bit_depth, depth, stack_from_floor, surface_gravity
from film_stack import geometric, stack_reflectivity

HERE = Path(__file__).parent
MASS, SPIN, REDSHIFT = 62.7, 0.68, 0.09          # GW250114: remnant mass (solar, source frame), spin, redshift
UNIT = MASS * (1 + REDSHIFT) * GM_SUN_OVER_C3    # GM/c^3 in detector-frame seconds
DEPTH = depth(SPIN, L_LOG - np.log(1 + REDSHIFT))  # the background was hotter by 1 + z at the source
DT, N = 0.5, 2**15                                # time step and length, in GM/c^3
T_START = 60.0
T_RISE = 6.0                                      # the ringdown is switched on smoothly over this time (GM/c^3)

_k = json.loads((HERE / "kerr_transfer.json").read_text())["kernel"]
_w = np.array(_k["omega"])
_c = lambda key: CubicSpline(_w, np.array(_k[key]["re"]) + 1j * np.array(_k[key]["im"]))
FIRST, R_BH, PARITY = _c("first"), _c("r_bh"), _c("parity")
SQRT_G = CubicSpline(_w, _k["sqrt_g"])
W0 = complex(*_k["mode"])
M_OMEGA_H = _k["m_omega_h"]

T_AXIS = DT * np.arange(N)
OMEGA = -2 * np.pi * np.fft.fftfreq(N, DT)        # e^{-i omega t} convention
BAND = (OMEGA >= _w[0]) & (OMEGA <= _w[-1])
# An abrupt start would put power at frequencies where the stand-in means nothing and, once the
# band is cut at the top of the computed kernel, would leak ahead of the true onset.
_rise = np.clip((T_AXIS - T_START) / T_RISE, 0.0, 1.0)
RINGDOWN = np.sin(0.5 * np.pi * _rise) ** 2 * np.where(T_AXIS >= T_START, np.exp(-1j * W0 * (T_AXIS - T_START)), 0.0)
_RING_F = np.fft.fft(RINGDOWN)
_RING_NORM = np.sqrt(np.sum(np.abs(RINGDOWN) ** 2))


def films(spacing, ratio, y0, first=None):
    n = int(min(np.ceil(np.log(1e-3) / np.log(ratio)), 400))
    return geometric(DEPTH if first is None else first, spacing, n, y0, ratio)


def binary_stack(y0):
    """The author's stack: films at heights 2^j Planck lengths from the floor up to the end of the band,
    each half as strong as the one above it."""
    kappa = surface_gravity(SPIN)
    n_out, count, _ = stack_from_floor(SPIN, MASS, REDSHIFT)
    return geometric(bit_depth(SPIN, n_out), np.log(2.0) / kappa, count, y0, 0.5)


def echo(spacing, ratio, y0, phase=0.0, top=None, stack=None):
    """Complex echo signal on T_AXIS, in units of the ringdown's initial amplitude.

    The real part is one polarisation.  `phase` is the spin-dependent phase common to both
    parities, which is not yet derived.
    """
    band = BAND if top is None else BAND & (OMEGA <= top)
    w = OMEGA[band]
    layers = films(spacing, ratio, y0) if stack is None else stack
    rho = stack_reflectivity((w - M_OMEGA_H).astype(complex), layers) * SQRT_G(w) * PARITY(w) * np.exp(1j * phase)
    transfer = np.zeros(N, dtype=complex)
    transfer[band] = rho * FIRST(w) / (1.0 - R_BH(w) * rho)
    return np.fft.ifft(transfer * _RING_F)


def snr_ratio(e):
    """Echo over ringdown-mode signal-to-noise ratio, for noise flat across the band."""
    return float(np.sqrt(np.sum(np.abs(e) ** 2)) / _RING_NORM)


if __name__ == "__main__":
    ms = UNIT * 1e3
    out = {"event": {"remnant_mass_source": MASS, "spin": SPIN, "redshift": REDSHIFT, "gm_over_c3_ms": ms},
           "mode": {"frequency_hz": W0.real / (2 * np.pi * UNIT), "damping_time_ms": ms / abs(W0.imag)},
           "depth": DEPTH, "delay_s": 2 * DEPTH * UNIT}
    print(f"GW250114 remnant in the detector frame: GM/c^3 = {ms:.4f} ms; 220 mode at {out['mode']['frequency_hz']:.1f} Hz,"
          f" damping time {out['mode']['damping_time_ms']:.2f} ms")
    print(f"Outermost film at depth {DEPTH:.2f}; first echo {2 * DEPTH * UNIT * 1e3:.1f} ms after the ringdown begins")
    lo = (1 - 0.011 / 0.627) * (1 - 0.0075) * (1 - 0.01 / 1.09)
    print(f"   uncertainty from mass (1.7%), spin (0.01) and redshift (0.01): about +-{100 * (1 - lo):.1f}%,"
          f" or +-{2 * DEPTH * UNIT * 1e3 * (1 - lo):.0f} ms")
    out["delay_uncertainty_fraction"] = float(1 - lo)

    spacings = (2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0)
    ratios = (0.3, 0.5, 0.7, 0.85, 0.95)
    y_ref, target = 0.1, 5.0 / 40.0
    print(f"\nEcho signal-to-noise ratio as a fraction of the 220 mode's, for y0 = {y_ref} (rows: spacing in GM/c^3; columns: fading ratio)")
    print("   spacing  pulse gap    " + "".join(f"p = {p:<8}" for p in ratios))
    table, needed = {}, {}
    for a in spacings:
        row, need = [], []
        for p in ratios:
            row.append(snr_ratio(echo(a, p, y_ref)))
            lo_y, hi_y = 1e-3, 200.0                    # strength needed for a fraction of 5/40
            if snr_ratio(echo(a, p, hi_y)) < target:
                need.append(None)
            else:
                for _ in range(40):
                    mid = np.sqrt(lo_y * hi_y)
                    lo_y, hi_y = (mid, hi_y) if snr_ratio(echo(a, p, mid)) < target else (lo_y, mid)
                need.append(float(hi_y))
        table[str(a)], needed[str(a)] = row, need
        print(f"   {a:5.0f}   {2 * a * ms:6.2f} ms    " + "".join(f"{v:<12.4f}" for v in row))
    out["scan"] = {"spacings": spacings, "ratios": ratios, "y0": y_ref, "snr_fraction": table,
                   "y0_needed_for_fraction_0.125": needed}
    print(f"\nStrength y0 needed for the echo to reach {target:.3f} of the mode's signal-to-noise ratio (5 if the mode has 40)")
    print("   spacing      " + "".join(f"p = {p:<8}" for p in ratios))
    for a in spacings:
        print(f"   {a:5.0f}        " + "".join(f"{'none':<12s}" if v is None else f"{v:<12.3f}" for v in needed[str(a)]))

    print("\nChecks and sensitivity for one case (spacing 8, ratio 0.7, y0 = 0.1)")
    e_ref = echo(8.0, 0.7, y_ref)
    base = snr_ratio(e_ref)
    onset = T_START + 2 * DEPTH
    ahead = lambda gap: float(np.abs(e_ref[T_AXIS < onset - gap]).max() / np.abs(e_ref).max())
    early = ahead(10.0)
    print(f"   echo signal ahead of the predicted onset: {100 * early:.1f}% of its peak earlier than {10 * ms:.1f} ms before,"
          f" {100 * ahead(30.0):.1f}% earlier than {30 * ms:.0f} ms before")
    print("   (the stand-in fixes the onset only to a few GM/c^3, and the finite band leaves a floor near 1%)")
    print(f"   kernel cut at 1.3 instead of 1.5: {snr_ratio(echo(8.0, 0.7, y_ref, top=1.3)):.4f} against {base:.4f}")
    out["checks"] = {"signal_over_peak_earlier_than_10": early, "signal_over_peak_earlier_than_30": ahead(30.0),
                     "band_top_1.3": snr_ratio(echo(8.0, 0.7, y_ref, top=1.3))}
    print(f"   common phase 0, 90, 180 degrees: {base:.4f}, {snr_ratio(echo(8.0, 0.7, y_ref, np.pi / 2)):.4f}, {snr_ratio(echo(8.0, 0.7, y_ref, np.pi)):.4f}")
    first_only = np.zeros(N, dtype=complex)
    w = OMEGA[BAND]
    rho = stack_reflectivity((w - M_OMEGA_H).astype(complex), films(8.0, 0.7, y_ref)) * SQRT_G(w) * PARITY(w)
    first_only[BAND] = rho * FIRST(w)
    print(f"   first echo alone: {snr_ratio(np.fft.ifft(first_only * _RING_F)):.4f}")
    curv = CubicSpline(_w, np.array(_k["first_curvature_level"]["re"]) + 1j * np.array(_k["first_curvature_level"]["im"]))
    alt = np.zeros(N, dtype=complex)
    alt[BAND] = rho * curv(w) / (1.0 - R_BH(w) * rho)
    print(f"   with the source copied at the level of curvature instead of wave amplitude: {snr_ratio(np.fft.ifft(alt * _RING_F)):.4f}")
    out["sensitivity"] = {"base": base, "curvature_level_source": snr_ratio(np.fft.ifft(alt * _RING_F))}

    # Binary stack: each film sits where the blueshift has doubled, a = ln 2 / kappa (one bit of depth per film)
    kappa = surface_gravity(SPIN)
    a_bin = np.log(2.0) / kappa
    print(f"\nBinary stack: spacing ln 2 / kappa = {a_bin:.4f} GM/c^3, pulses {2 * a_bin * ms:.2f} ms apart;"
          f" the band L_log is {L_LOG / np.log(2):.2f} bits wide")
    f_h = M_OMEGA_H / (2 * np.pi * UNIT)
    tooth = 1.0 / (2 * a_bin * UNIT)
    print(f"   comb teeth {tooth:.0f} Hz apart in the horizon frame: observed at {f_h:.0f}, {f_h + tooth:.0f}, {f_h + 2 * tooth:.0f} Hz")
    print("   fading ratio   memory time 2a/ln(1/p)   in units of 1/kappa   SNR fraction (y0 = 0.1)   y0 for a fraction of 1/8")
    out["binary"] = {"spacing": float(a_bin), "pulse_gap_ms": float(2 * a_bin * ms), "bits_in_band": float(L_LOG / np.log(2)),
                     "comb_spacing_hz": float(tooth), "horizon_rotation_hz": float(f_h), "rows": {}}
    for pr in (0.25, 0.5, 0.7071, 0.9):
        tau = 2 * a_bin / np.log(1 / pr)
        frac = snr_ratio(echo(a_bin, pr, y_ref))
        lo_y, hi_y = 1e-3, 200.0
        for _ in range(40):
            mid = np.sqrt(lo_y * hi_y)
            lo_y, hi_y = (mid, hi_y) if snr_ratio(echo(a_bin, pr, mid)) < target else (lo_y, mid)
        out["binary"]["rows"][str(pr)] = {"memory_time": float(tau), "memory_time_kappa": float(tau * kappa), "snr_fraction": frac, "y0_needed": float(hi_y)}
        print(f"   {pr:<12}   {tau:8.3f}                 {tau * kappa:6.3f}                {frac:.4f}                    {hi_y:.3f}")

    # The author's binary stack (2026-10-10): whole bits, strengths halving, one free number
    n1, n_films, _ = stack_from_floor(SPIN, MASS, REDSHIFT)
    d_bin = bit_depth(SPIN, n1)
    onset_bin = 2 * d_bin * UNIT
    print(f"\nBinary stack on the Planck floor with halving strengths: {n_films} films, outermost at {n1:.2f} bits, depth {d_bin:.2f},"
          f" onset {onset_bin * 1e3:.1f} ms; memory time 2/kappa = {2 / kappa * ms:.2f} ms")
    print("   y0      reflectivity of the outermost film   echo peak / initial ringdown   SNR fraction")
    out["binary_whole_bits"] = {"outermost_bit": float(n1), "films": n_films, "depth": float(d_bin), "onset_s": float(onset_bin), "rows": {}}
    for y0 in (0.05, 0.1, 0.2, 0.5, 1.0, 2.0):
        e = echo(0, 0, 0, stack=binary_stack(y0))
        out["binary_whole_bits"]["rows"][str(y0)] = {"peak": float(np.abs(e).max()), "snr_fraction": snr_ratio(e)}
        print(f"   {y0:<6}  {y0 / (2 + y0):.3f}                                {np.abs(e).max():.4f}                        {snr_ratio(e):.4f}")
    lo_y, hi_y = 1e-3, 200.0
    for _ in range(40):
        mid = np.sqrt(lo_y * hi_y)
        lo_y, hi_y = (mid, hi_y) if snr_ratio(echo(0, 0, 0, stack=binary_stack(mid))) < target else (lo_y, mid)
    out["binary_whole_bits"]["y0_needed_for_fraction_0.125"] = float(hi_y)
    print(f"   y0 for an echo at 1/8 of the mode's signal-to-noise ratio: {hi_y:.3f}")

    # templates for the record: time in seconds after the start of the ringdown, strain per unit initial ringdown amplitude
    keep = (T_AXIS >= T_START) & (T_AXIS < T_START + 1.2 / UNIT)
    cases = {"a8_p0.7": (8.0, 0.7), "a24_p0.7": (24.0, 0.7), "a4_p0.5": (4.0, 0.5)}
    cols = {"time_s": (T_AXIS[keep] - T_START) * UNIT, "ringdown": RINGDOWN[keep].real}
    for name, (a, p) in cases.items():
        cols[f"echo_{name}_y0.1"] = echo(a, p, y_ref)[keep].real
    cols["echo_binary_y0.1"] = echo(0, 0, 0, stack=binary_stack(y_ref))[keep].real
    (HERE / "templates").mkdir(exist_ok=True)
    np.savetxt(HERE / "templates" / "gw250114_echo_templates.csv", np.column_stack(list(cols.values())), delimiter=",",
               header=",".join(cols), comments="", fmt="%.6e")
    out["templates"] = {"file": "templates/gw250114_echo_templates.csv", "cases": cases, "y0": y_ref,
                        "peak_over_initial_ringdown": {n: float(np.abs(cols[f"echo_{n}_y0.1"]).max()) for n in list(cases) + ["binary"]}}
    for n in list(cases) + ["binary"]:
        e = cols[f"echo_{n}_y0.1"]
        print(f"   template {n}: largest echo {np.abs(e).max():.4f} of the initial ringdown amplitude, at {cols['time_s'][np.abs(e).argmax()] * 1e3:.1f} ms")
    (HERE / "echo_template.json").write_text(json.dumps(out, indent=1))
