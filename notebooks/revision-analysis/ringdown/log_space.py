"""Evaporation, erasure and the absorption / emission balance in logarithmic variables.

The floor of the well is one Planck length above the horizon (author, 2026-10-10); films sit at
heights 2^j Planck lengths.  The horizon's clock is eta = kappa t: one depth step is ln 2 in eta.

In these variables:

    T_H = (T_P / 2 pi) 2^-n_floor ,          n_floor = log2(1 / kappa l_P) ;
    entropy lost per unit eta, in nats  =  bits lost per depth step
        = sum over channels of  int_0^inf x Gamma(x) / (e^{2 pi x} - 1) dx ,   x = omega / kappa ,
    and an open channel (Gamma = 1) gives exactly 1/24.

Sections 2 and 6 use a Regge-Wheeler solver for spin-s waves on a non-spinning hole,
    psi'' + (omega^2 - V) psi = 0 ,   V = f [l(l+1)/r^2 + 2 (1 - s^2)/r^3] ,   f = 1 - 2/r ,
checked against Page (1976, 1983).  Section 3 reads the spinning greybody scan written by
hawking_emission.py, which must be run first.

Units G = c = hbar = k = M = 1 unless SI is stated.

Run with:  uv run python log_space.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad, simpson, solve_ivp
from scipy.interpolate import CubicSpline

import kerr_response as kr
from film_depth import (GM_SUN_OVER_C2, GM_SUN_OVER_C3, L_LOG, PLANCK_LENGTH, bit_depth, floor_bit, stack_from_floor,
                        surface_gravity)
from film_stack import geometric, stack_reflectivity

HERE = Path(__file__).parent
HBAR, C, G_N, KB, SIGMA_SB, M_SUN = 1.054571817e-34, 2.99792458e8, 6.67430e-11, 1.380649e-23, 5.670374419e-8, 1.98841e30
T_PLANCK = 1.416784e32                # K
T_CMB = 2.7255                        # K
GYR = 3.15576e16                      # s
MASS, SPIN, REDSHIFT = 62.7, 0.68, 0.09


def amplitudes(omega, ell, s, n_terms=14):
    """Horizon-ingoing solution e^{-i omega x} continued to infinity as A_in e^{-i omega x} + A_out e^{+i omega x}.

    x = r + 2 ln(r/2 - 1).  The greybody factor is 1 / |A_in|^2 and the barrier's reflection amplitude
    for a wave reaching it from inside, referred to x = 0, is -conj(A_out) / A_in.
    """
    lam, q = ell * (ell + 1), 1 - s * s

    def rhs(r, y):                      # psi = e^{-i omega x} g(r)
        return [y[1], ((2j * omega - 2 / r**2) * y[1] + (lam / r**2 + 2 * q / r**3) * y[0]) / (1 - 2 / r)]

    d = 1e-5
    g1 = (lam + q) / 4 / (0.5 - 2j * omega)
    r_far = max(60.0, 40.0 / omega)
    g, dg = solve_ivp(rhs, (2 + d, r_far), np.array([1 + g1 * d, g1], dtype=complex), method="DOP853", rtol=1e-11, atol=1e-13).y[:, -1]

    def series(w):                      # e^{+i w x} sum_n c_n / r^n
        cs, prev2, prev1 = [1.0 + 0j], 0j, 1.0 + 0j
        for m in range(1, n_terms):
            cm = (((m - 1) * m - lam) * prev1 - (2 * (m - 2) * m + 2 * q) * prev2) / (2j * w * m)
            cs.append(cm)
            prev2, prev1 = prev1, cm
        cs, n = np.array(cs), np.arange(n_terms)
        return np.sum(cs / r_far**n), np.sum(-n * cs / r_far ** (n + 1))

    (h_out, dh_out), (h_in, dh_in) = series(omega), series(-omega)
    e = np.exp(2j * omega * (r_far + 2 * np.log(r_far / 2 - 1)))
    mat = np.array([[h_in, e * h_out], [dh_in, e * (dh_out + 2j * omega / (1 - 2 / r_far) * h_out)]])
    return np.linalg.solve(mat, np.array([g, dg]))


def film_shares(k, films):
    """Stack alone, unit wave arriving from above: (reflectivity amplitude at x = 0, fraction absorbed in each film
    listed outermost first, fraction passed on below the deepest film).  Even parity; films = (depth, y, tau)."""
    films = sorted(films, key=lambda f: -f[0])                 # deepest first
    amp_in, amp_out, absorbed = 1.0 + 0j, 0.0 + 0j, []
    for depth, y0, tau in films:
        e_m, e_p = np.exp(1j * k * depth), np.exp(-1j * k * depth)      # e^{-ikx}, e^{+ikx} at x = -depth
        psi = amp_in * e_m + amp_out * e_p
        y = y0 / (1.0 - 1j * k * tau)
        absorbed.append(np.real(y) * abs(psi) ** 2)
        amp_in, amp_out = amp_in + 0.5 * y * psi / e_m, amp_out - 0.5 * y * psi / e_p
    norm = abs(amp_in) ** 2
    return amp_out / amp_in, np.array(absorbed[::-1]) / norm, 1.0 / norm


def source_emission(k, films, m):
    """Upward amplitude at the top of the stack from a unit source on film m (outermost = 0): [psi'] = -i k y psi - 1."""
    films = sorted(films, key=lambda f: f[0])                  # outermost first
    n = len(films)
    # regions: 0 above the stack (upgoing only), j between film j-1 and film j, n below (downgoing only)
    # unknowns: U_0, (D_1, U_1), ..., (D_{n-1}, U_{n-1}), D_n
    idx_d = lambda j: None if j == 0 else 2 * j - 1
    idx_u = lambda j: None if j == n else (0 if j == 0 else 2 * j)
    mat, rhs = np.zeros((2 * n, 2 * n), dtype=complex), np.zeros(2 * n, dtype=complex)
    for j, (depth, y0, tau) in enumerate(films):
        e_m, e_p = np.exp(1j * k * depth), np.exp(-1j * k * depth)
        y = y0 / (1.0 - 1j * k * tau)
        for region, sign in ((j, +1), (j + 1, -1)):                     # above minus below
            for col, wave, slope in ((idx_d(region), e_m, -1j * k), (idx_u(region), e_p, 1j * k)):
                if col is None:
                    continue
                mat[2 * j, col] += sign * wave                          # continuity
                mat[2 * j + 1, col] += sign * slope * wave              # jump in the derivative
                if sign > 0:
                    mat[2 * j + 1, col] += 1j * k * y * wave            # ... equals -i k y psi - source
        rhs[2 * j + 1] = -1.0 if j == m else 0.0
    return np.linalg.solve(mat, rhs)[0]


def lcdm_time_gyr(scale, h0=67.4, omega_m=0.315):
    """Cosmic time from today until the universe is `scale` times larger, flat LCDM."""
    ol = 1 - omega_m
    t = lambda a: 2 / (3 * np.sqrt(ol)) * np.arcsinh(np.sqrt(ol / omega_m) * a**1.5)
    return (t(scale) - t(1.0)) * 977.8 / h0


if __name__ == "__main__":
    out = {}
    length, time = MASS * GM_SUN_OVER_C2, MASS * GM_SUN_OVER_C3
    kappa = surface_gravity(SPIN)
    rp = kr.horizon(SPIN)[0]
    t_h = HBAR * kappa / time / (2 * np.pi * KB)
    area = 8 * np.pi * rp
    info = area * length**2 / (4 * PLANCK_LENGTH**2)

    print("1. The floor and the temperature ladder (GW250114 remnant)")
    n_floor = floor_bit(SPIN, MASS)
    n_out, n_films, span = stack_from_floor(SPIN, MASS, REDSHIFT)
    print(f"   floor at {n_floor:.2f} bits of blueshift; (T_P / 2 pi) 2^-n_floor = {T_PLANCK / (2 * np.pi) * 2.0**-n_floor:.4e} K; T_H = {t_h:.4e} K")
    print(f"   a film at height 2^j Planck lengths is at T_P / (2 pi 2^j) on every black hole: floor {T_PLANCK / (2 * np.pi):.3e} K,"
          f" outermost film (j = {n_films - 1}) {T_PLANCK / (2 * np.pi) / 2.0 ** (n_films - 1):.3e} K")
    cells = area * length**2 / PLANCK_LENGTH**2
    print(f"   cells on the floor: A / l_P^2 = {cells:.3e} = {cells / info:.2f} I_H, so {info / cells:.2f} nat ({info / cells / np.log(2):.3f} bit) per floor cell")
    trip_floor, t_scr = 2 * bit_depth(SPIN, n_floor), np.log(info) / kappa
    print(f"   round trip to the floor {trip_floor:.1f} GM/c^3; scrambling time ln(I_H)/kappa = {t_scr:.1f}; round trip to the outermost film {2 * bit_depth(SPIN, n_out):.1f}")
    t_ratio = T_CMB * (1 + REDSHIFT) / t_h
    print(f"   log2(T_background / T_H) = {np.log2(t_ratio):.2f} = films span {span:.2f} bits + log2((2 pi)^1.5) = {1.5 * np.log2(2 * np.pi):.2f}")
    print(f"   whole bits counted from infinity instead (floor cutting the grid off): outermost film at bit {int(np.ceil(n_floor - span))},"
          f" delay {2 * bit_depth(SPIN, np.ceil(n_floor - span)):.2f}; deepest film at height {2 ** (n_floor - np.floor(n_floor)):.2f} Planck lengths")
    out["floor"] = {"floor_bit": n_floor, "films": n_films, "span_bits": span, "floor_temperature_K": T_PLANCK / (2 * np.pi),
                    "floor_cells_over_info": float(cells / info), "round_trip_floor": float(trip_floor), "t_scr": float(t_scr),
                    "round_trip_outermost": float(2 * bit_depth(SPIN, n_out)), "log2_temperature_ratio": float(np.log2(t_ratio))}

    print("\n2. Erasure per depth step, no spin (bits per step = nats per unit of kappa t = 32 pi x power in hbar c^6 / G^2 M^2)")
    open_channel = quad(lambda x: x / np.expm1(2 * np.pi * x), 0, 40.0)[0]
    print(f"   open channel: int x / (e^(2 pi x) - 1) dx = {open_channel:.10f}; 1/24 = {1 / 24:.10f}")
    temp = 1 / (8 * np.pi)
    w = np.arange(0.01, 1.6001, 0.01)
    occ = 1 / np.expm1(w / temp)
    page = {2: (3.84e-6, 1.3481), 1: (3.37e-5, 1.5003)}
    out["schwarzschild"], total_power, total_srad = {}, 0.0, 0.0
    print("   field       power (hbar c^6/G^2 M^2)   Page 1976   bits per step   radiation entropy / horizon entropy lost   Page 1983")
    for s, name, ells in ((2, "gravitons", (2, 3, 4)), (1, "photons", (1, 2, 3, 4))):
        power = srad = 0.0
        for ell in ells:
            gam = np.array([1 / abs(amplitudes(x, ell, s)[0]) ** 2 for x in w])
            mean = gam * occ
            power += 2 * (2 * ell + 1) * simpson(w * mean, x=w) / (2 * np.pi)
            srad += 2 * (2 * ell + 1) * simpson((1 + mean) * np.log1p(mean) - mean * np.log(mean), x=w) / (2 * np.pi)
        total_power, total_srad = total_power + power, total_srad + srad
        out["schwarzschild"][name] = {"power": float(power), "bits_per_step": float(32 * np.pi * power), "entropy_ratio": float(srad * temp / power)}
        print(f"   {name:10s}  {power:.4e}                 {page[s][0]:.2e}    {32 * np.pi * power:.3e}       {srad * temp / power:.4f}"
              f"                                     {page[s][1]:.4f}")
    rate = 32 * np.pi * total_power
    print(f"   photons and gravitons together: {rate:.4e} bits per step, one bit every {1 / rate:.0f} steps, whatever the mass;"
          f" equal to {24 * rate:.3f} of one open channel")
    print(f"   the radiation carries {total_srad * temp / total_power:.3f} bits for each bit the horizon loses")
    out["schwarzschild"]["total"] = {"power": float(total_power), "bits_per_step": float(rate), "steps_per_bit": float(1 / rate),
                                     "open_channel_equivalent": float(24 * rate), "entropy_ratio": float(total_srad * temp / total_power)}

    print("\n3. Evaporation in levels (no spin, photons and gravitons, no infall)")
    m_kg = MASS * M_SUN
    t_evap = G_N**2 * m_kg**3 / (HBAR * C**4) / (3 * total_power)
    s0_bits = 4 * np.pi * length**2 / PLANCK_LENGTH**2 / np.log(2)
    n0 = floor_bit(0.0, MASS)
    print(f"   {MASS} solar masses: well {n0:.2f} bits deep, entropy {s0_bits:.3e} bits, lifetime {t_evap / GYR:.2e} Gyr, {s0_bits / rate:.2e} depth steps")
    print("   each halving of the mass: one level off the well, 3/4 of the remaining bits erased, remaining lifetime divided by 8")
    print(f"   the well has no depth left at kappa l_P = 1: M = M_Planck / 4, horizon area {np.pi:.3f} Planck areas, entropy {np.pi / 4 / np.log(2):.2f} bits")
    out["evaporation"] = {"well_bits": n0, "entropy_bits": float(s0_bits), "lifetime_gyr": float(t_evap / GYR), "depth_steps": float(s0_bits / rate)}

    print(f"\n4. The spinning remnant (spin {SPIN}, l = m = 2 gravitons; from hawking_emission.json)")
    hk = json.loads((HERE / "hawking_emission.json").read_text())["kerr_l2m2_gravitons"]
    wk, gk = np.array(hk["omega"]), np.array(hk["greybody"])
    k_h = wk - 2 * SPIN / (2 * rp)
    quanta = gk / np.expm1(2 * np.pi * k_h / kappa)
    energy_step = 2 * simpson(wk * quanta, x=wk) / kappa**2
    heat_step = 2 * simpson(k_h * quanta, x=wk) / kappa**2
    print(f"   energy / (k T_H ln 2) per depth step: {energy_step:.5f} = 1/{1 / energy_step:.1f}; two open channels would give {2 / 24:.5f}")
    print(f"   heat per depth step (bits the horizon loses): {heat_step:.5f} = 1/{1 / heat_step:.0f}; heat / energy = {heat_step / energy_step:.3f}")
    print(f"   largest superradiant gain {100 * hk['max_superradiant_gain']:.3f}%: a stack reflecting less than {100 / (1 + hk['max_superradiant_gain']):.1f}% of the energy cannot make the hole unstable")
    out["kerr"] = {"energy_bits_per_step": float(energy_step), "heat_bits_per_step": float(heat_step), "heat_fraction": float(heat_step / energy_step)}

    print("\n5. Absorption today (cosmic background only)")
    t_bg = T_CMB * (1 + REDSHIFT)
    absorbed = 27 * np.pi * length**2 * 4 * SIGMA_SB * t_bg**4
    photons = absorbed / (2.701 * KB * t_bg)
    step_s = np.log(2) / kappa * time
    bits_in = absorbed / (KB * t_h * np.log(2))
    emitted_w = hk["power_W"]
    print(f"   {absorbed:.2e} W, {photons:.2e} photons per second; each adds 2.70 T_bg / T_H = {2.701 * t_ratio:.2e} nats to the horizon and carried 3.60 nats")
    print(f"   horizon entropy gained / radiation entropy absorbed = (3/4) T_bg / T_H = {0.75 * t_ratio:.2e} = 2^{np.log2(0.75 * t_ratio):.2f}")
    one_channel = np.pi / 12 * (KB * t_bg) ** 2 / HBAR
    print(f"   that is {absorbed / one_channel:.2e} open channels at the background temperature, each writing (1/24)(T_bg / T_H)^2 = {t_ratio**2 / 24:.2e} bits per depth step")
    print(f"   bits written per depth step: {bits_in * step_s:.2e} = 2^{np.log2(bits_in * step_s):.1f}; bits erased per step (section 4): 2^{np.log2(heat_step):.1f}")
    print(f"   absorbed / emitted power: {absorbed / emitted_w:.1e} = 2^{np.log2(absorbed / emitted_w):.1f}; 4 log2(T_bg / T_H) = {4 * np.log2(t_ratio):.1f}")
    halv_films, halv_balance = n_floor - L_LOG / np.log(2), np.log2(T_CMB / t_h)
    print(f"   from today: the last film leaves the band after {halv_films:.2f} halvings of the background temperature, about {lcdm_time_gyr(2**halv_films):.0f} Gyr;")
    print(f"   background and hole are equally hot after {halv_balance:.2f} halvings, about {lcdm_time_gyr(2**halv_balance):.0f} Gyr (cosmological-constant future)")
    fade = quad(lambda a: a**-5 / np.sqrt(0.315 * a**-3 + 0.685), 1, np.inf)[0] * 977.8 / 67.4      # int a^-4 dt, Gyr
    print(f"   mass absorbed from the background from now on: {absorbed * fade * GYR / C**2:.1e} kg (the background fades as the fourth power of the expansion)")
    out["absorption"] = {"absorbed_W": float(absorbed), "photons_per_second": float(photons), "entropy_gain_factor": float(0.75 * t_ratio),
                         "open_channels": float(absorbed / one_channel), "bits_per_step_per_channel": float(t_ratio**2 / 24),
                         "bits_written_per_step": float(bits_in * step_s), "halvings_until_no_films": float(halv_films),
                         "halvings_until_balance": float(halv_balance), "gyr_until_no_films": float(lcdm_time_gyr(2**halv_films)),
                         "gyr_until_balance": float(lcdm_time_gyr(2**halv_balance))}

    print("\n6. Films and the emission (no spin, l = 2 gravitons, the remnant's mass)")
    n_out0, count0, _ = stack_from_floor(0.0, MASS, REDSHIFT)
    d1, a_step = bit_depth(0.0, n_out0), 4 * np.log(2)
    print(f"   {count0} films, outermost at depth {d1:.2f}, spacing {a_step:.4f}; fringes every pi / d1 = {np.pi / d1:.5f} in omega")
    coarse = np.arange(0.04, 0.9001, 0.0025)
    amps = np.array([amplitudes(x, 2, 2) for x in coarse])
    a_in, a_out = CubicSpline(coarse, amps[:, 0]), CubicSpline(coarse, amps[:, 1])
    fine = np.arange(0.05, 0.9, 0.0002)
    gam, r_bh = 1 / np.abs(a_in(fine)) ** 2, -np.conj(a_out(fine)) / a_in(fine)
    planck = fine / np.expm1(fine / temp)
    bare = simpson(gam * planck, x=fine)
    print(f"   check: bare power on this grid {10 * bare / (2 * np.pi):.4e} (section 2, l = 2 only: 3.8007e-06)")
    y_src = 0.7
    stack = geometric(d1, a_step, count0, y_src, 0.5)
    ratios = []
    for k_test in (0.2, 0.37):
        _, shares, _ = film_shares(k_test, stack)
        for m in (0, 1, 5, 12):
            up = source_emission(k_test, stack, m)
            ratios.append(stack[m][1] * abs(up) ** 2 * 4 * k_test**2 / shares[m])
    print(f"   Kirchhoff check, y0 = {y_src}: (noise a film sends upward) / (what it absorbs from above), 8 cases: {min(ratios):.10f} to {max(ratios):.10f}")
    out["films_emission"] = {"kirchhoff_ratio_range": [float(min(ratios)), float(max(ratios))], "rows": {}}
    print("   y0     power with films / bare   fringe-averaged formula   share of the emission from films   peak / trough of the fringes at omega = 0.38")
    spectra = {"omega": fine, "bare": gam * planck}
    for y0 in (0.1, 0.5, 0.7, 1.0, 2.0):
        stack = geometric(d1, a_step, count0, y0, 0.5)
        rho = stack_reflectivity(fine.astype(complex), stack)
        res = [film_shares(x, stack) for x in fine[::10]]
        film_part = CubicSpline(fine[::10], [r[1].sum() for r in res])(fine)
        build = 1 / np.abs(1 - r_bh * rho) ** 2
        total = gam * (1 - np.abs(rho) ** 2) * build
        averaged = gam * (1 - np.abs(rho) ** 2) / (1 - (1 - gam) * np.abs(rho) ** 2)
        from_films = gam * film_part * build
        i0 = int(np.argmin(np.abs(fine - 0.38)))
        window = slice(i0 - 40, i0 + 40)
        contrast = (total[window] / gam[window]).max() / (total[window] / gam[window]).min()
        row = {"power_ratio": float(simpson(total * planck, x=fine) / bare), "averaged_ratio": float(simpson(averaged * planck, x=fine) / bare),
               "film_share": float(simpson(from_films * planck, x=fine) / simpson(total * planck, x=fine)), "fringe_contrast": float(contrast),
               "abs_rho_at_0.38": float(abs(rho[i0]))}
        out["films_emission"]["rows"][str(y0)] = row
        spectra[f"y0_{y0}"] = total * planck
        print(f"   {y0:<5}  {row['power_ratio']:.4f}                    {row['averaged_ratio']:.4f}                    {row['film_share']:.3f}"
              f"                              {contrast:.2f}")
    np.savez_compressed(HERE / "log_space_spectra.npz", **spectra)

    print(f"\n   spinning remnant, l = m = 2, fringe-averaged: with films / bare")
    stack_k = lambda y0: geometric(bit_depth(SPIN, n_out), np.log(2) / kappa, n_films, y0, 0.5)
    out["films_emission"]["kerr"] = {}
    for y0 in (0.1, 0.7, 1.0):
        rho2 = np.abs(stack_reflectivity(k_h.astype(complex), stack_k(y0))) ** 2
        g_av = gk * (1 - rho2) / (1 - (1 - gk) * rho2)
        q_av = g_av / np.expm1(2 * np.pi * k_h / kappa)
        row = {"energy_ratio": float(simpson(wk * q_av, x=wk) / simpson(wk * quanta, x=wk)),
               "heat_ratio": float(simpson(k_h * q_av, x=wk) / simpson(k_h * quanta, x=wk))}
        out["films_emission"]["kerr"][str(y0)] = row
        print(f"   y0 = {y0}: energy {row['energy_ratio']:.4f}, heat {row['heat_ratio']:.4f}")

    print("\n7. What fixes the temperature")
    print("   with sigma nats on each floor cell, S = sigma A / l_P^2 and the first law gives T = hbar kappa / (8 pi sigma k):")
    out["temperature"] = {}
    for label, sigma in (("1/4 nat (one nat on each cell of the film above the floor)", 0.25), ("one bit", np.log(2)), ("one nat", 1.0)):
        out["temperature"][label] = float(1 / (4 * sigma))
        print(f"   {label:60s} T = {1 / (4 * sigma):.3f} T_H")
    (HERE / "log_space.json").write_text(json.dumps(out, indent=1))
