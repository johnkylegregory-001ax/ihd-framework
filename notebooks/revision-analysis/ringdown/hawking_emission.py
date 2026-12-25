"""Hawking radiation read as the heat of erasure (author's identification, 2026-10-10).

If every unit of heat a black hole radiates is erasure heat at the Landauer bound, the erasure
rate is  (heat radiated per unit time) / (k T_H ln 2)  bits per unit time, and by the first law the
total over the hole's life is its entropy in bits, A / (4 l_P^2 ln 2).

For a spinning hole the heat is not the whole luminosity.  A quantum of energy omega and angular
momentum m changes the horizon entropy by -(omega - m Omega_H) / T_H = -k / T_H, so only the
fraction k / omega of its energy is heat; the rest is rotational work.  Below omega = m Omega_H the
emitted quantum raises the horizon entropy.

The luminosity is computed here for gravitons from the greybody factors of kerr_greybody.py:
    power per mode and polarisation = (1 / 2 pi) int omega Gamma(omega) / (e^{2 pi k / kappa} - 1) d omega,
    heat  per mode and polarisation = (1 / 2 pi) int   k   Gamma(omega) / (e^{2 pi k / kappa} - 1) d omega.
Below omega = m Omega_H both Gamma and the thermal factor are negative and the mode radiates by
spontaneous superradiance.

Check: the non-spinning l = 2 graviton power against Page (1976), who gives 2% of 2.0e-4 hbar c^6 / G^2 M^2.

Run with:  uv run python hawking_emission.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import simpson

import kerr_response as kr
from film_depth import GM_SUN_OVER_C2, GM_SUN_OVER_C3, PLANCK_LENGTH, surface_gravity
from kerr_greybody import scan

HERE = Path(__file__).parent
HBAR, C, G_N, KB, SIGMA_SB, M_SUN = 1.054571817e-34, 2.99792458e8, 6.67430e-11, 1.380649e-23, 5.670374419e-8, 1.98841e30


def mode_rates(spin, omegas, n_modes):
    """Power and heat in units of hbar / M^2 (G = c = 1) for n_modes copies of the l = m = 2 mode."""
    gamma = scan(spin, omegas)
    rp = kr.horizon(spin)[0]
    k = omegas - 2 * spin / (2 * rp)
    x = 2 * np.pi * k / surface_gravity(spin)
    occupation = np.where(np.abs(x) < 1e-6, 0.0, 1.0 / np.expm1(x))
    quanta = gamma * occupation
    return {"power": n_modes * simpson(omegas * quanta, x=omegas) / (2 * np.pi),
            "heat": n_modes * simpson(k * quanta, x=omegas) / (2 * np.pi),
            "omega": omegas, "k": k, "gamma": gamma, "quanta": quanta}


def mode_power(spin, omegas, n_modes):
    r = mode_rates(spin, omegas, n_modes)
    return r["power"], r["omega"] * r["quanta"]


if __name__ == "__main__":
    out = {}
    w0 = np.linspace(0.06, 0.90, 85)
    p0, _ = mode_power(0.0, w0, 10)                       # five m values, two polarisations
    print(f"1. No spin, l = 2 gravitons: {p0:.3e} hbar c^6/(G^2 M^2)   Page (1976): about 2% of 2.0e-4 = 4e-6 (all l)")
    out["schwarzschild_l2_gravitons"] = float(p0)

    spin, mass, z = 0.68, 62.7, 0.09
    w = np.linspace(0.04, 0.84, 81)
    r22 = mode_rates(spin, w, 2)                           # two polarisations of l = m = 2
    p22, heat22, integrand = r22["power"], r22["heat"], r22["omega"] * r22["quanta"]
    below = r22["k"] < 0
    frac_super = simpson(integrand[below], x=w[below]) / simpson(integrand, x=w)
    unit_w = HBAR * C**6 / (G_N**2 * (mass * M_SUN) ** 2)
    kappa = surface_gravity(spin)
    time = mass * GM_SUN_OVER_C3
    t_h = HBAR * kappa / time / (2 * np.pi * KB)
    e_bit = KB * t_h * np.log(2)
    step_s = np.log(2) / kappa * time
    print(f"\n2. Spin {spin}, l = m = 2 gravitons: {p22:.3e} hbar c^6/(G^2 M^2), {100 * frac_super:.0f}% of it below omega = m Omega_H")
    print(f"   for {mass} solar masses: {p22 * unit_w:.2e} W   (no-spin photons and gravitons after Page: {3.8e-5 * unit_w:.2e} W)")
    print(f"   largest superradiant gain of the barrier on this grid: {-100 * r22['gamma'].min():.3f}% in energy")
    rate_energy = p22 * unit_w / e_bit
    rate = heat22 * unit_w / e_bit
    gain = -simpson((r22["k"] * r22["quanta"])[below], x=w[below]) / np.pi * unit_w / e_bit
    print(f"   energy / (k T_H ln 2): {rate_energy:.1f} per second, {rate_energy * step_s:.4f} per depth step")
    print(f"   heat is {100 * heat22 / p22:.1f}% of that energy; the rest is rotational work, which removes no entropy")
    print(f"   read as erasure heat: {rate:.2f} bits per second, {rate * step_s:.5f} bits per depth step, one bit every {1 / (rate * step_s):.0f} steps")
    print(f"   (quanta below omega = m Omega_H add {gain:.2f} bits per second to the horizon; those above remove {rate + gain:.2f})")
    out["kerr_l2m2_gravitons"] = {"power_geometric": float(p22), "heat_geometric": float(heat22), "power_W": float(p22 * unit_w),
                                  "superradiant_fraction": float(frac_super), "max_superradiant_gain": float(-r22["gamma"].min()),
                                  "energy_over_kT_ln2_per_second": float(rate_energy),
                                  "bits_per_second": float(rate), "bits_per_depth_step": float(rate * step_s),
                                  "bits_added_below_threshold_per_second": float(gain),
                                  "omega": w.tolist(), "greybody": r22["gamma"].tolist()}

    print("\n3. Totals")
    rp = kr.horizon(spin)[0]
    info = 8 * np.pi * rp * (mass * GM_SUN_OVER_C2) ** 2 / (4 * PLANCK_LENGTH**2)
    print(f"   bits the hole can erase in all, by the first law: S / ln 2 = {info / np.log(2):.3e}")
    out["total_bits"] = float(info / np.log(2))

    print("\n4. The cosmic background, which is hotter than the hole")
    t_cmb = 2.7255 * (1 + z)
    absorbed = 27 * np.pi * (mass * GM_SUN_OVER_C2) ** 2 * 4 * SIGMA_SB * t_cmb**4      # non-spinning capture cross-section
    print(f"   background at the source {t_cmb:.2f} K against T_H = {t_h:.2e} K: ratio {t_cmb / t_h:.1e}")
    print(f"   background power absorbed: about {absorbed:.1e} W, adding {absorbed / e_bit:.1e} bits of horizon entropy per second")
    print(f"   absorbed / radiated in this graviton channel: {absorbed / (p22 * unit_w):.0e}")
    cool = t_cmb / t_h
    print(f"   the two balance only when the background has cooled by {cool:.1e}, the universe that many times larger")
    out["background"] = {"temperature_K": float(t_cmb), "hawking_temperature_K": float(t_h), "absorbed_W": float(absorbed),
                         "bits_gained_per_second": float(absorbed / e_bit), "cooling_factor_to_balance": float(cool)}

    print("\n5. The band as the universe cools, with the floor of the well one Planck length above the horizon")
    from film_depth import L_LOG, floor_bit
    bits_now = L_LOG / np.log(2)
    n_floor = floor_bit(spin, mass)
    print(f"   the band gains one bit each time the background temperature halves; today {bits_now:.2f} bits; the floor is at {n_floor:.2f} bits")
    print(f"   the band's end reaches the floor after {n_floor - bits_now:.2f} halvings (cooling by {2 ** (n_floor - bits_now):.1e}); after that no film is left")
    out["band_drift"] = {"bits_now": float(bits_now), "floor_bit": float(n_floor), "halvings_to_floor": float(n_floor - bits_now)}
    (HERE / "hawking_emission.json").write_text(json.dumps(out, indent=1))
