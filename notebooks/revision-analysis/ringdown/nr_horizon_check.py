"""What the simulation's own horizon says about the wave that enters it after merger.

The public SXS catalogue gives, for the common horizon of SXS:BBH:0389, its irreducible mass,
total mass and spin against time.  The area deficit 1 - A/A_final measures the heat still to be
absorbed: (kappa / 8 pi) (A_final - A) for a horizon close to its final state.

Three questions:
  1. Does the late growth follow the dominant ringdown mode?  (Its rate should be twice the mode's
     damping rate.)
  2. How much more does the horizon take up early on than that mode alone would give?
  3. Is the amount consistent with what the up-going-wave relation of echo_model.py predicts from
     the waveform at infinity?  For a wave seen at infinity with energy spectrum dE/domega, the same
     up-going wave sends back toward the horizon the energy |1 - Gamma| / |Gamma| x dE, of which the
     fraction |k| / omega is heat.

The simulation's horizon time and the retarded time of the waveform are different labels, so
question 3 can only be answered up to a shift between them.

Run with:  uv run python nr_horizon_check.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import echo_model as em
import kerr_kernel

HERE = Path(__file__).parent

if __name__ == "__main__":
    import sxs
    out = {}
    sim = sxs.load(em.SXS_ID, progress=False)
    mf, chif = sim.metadata["remnant_mass"], float(sim.metadata["remnant_dimensionless_spin"][2])
    h = sim.h
    t, h22 = np.asarray(h.t), np.asarray(h[:, h.index(2, 2)])
    tp = t[np.argmax(np.abs(h22))]
    peak = float(np.abs(h22).max())
    c = sim.horizons.C
    tc, mirr, mchr = np.asarray(c.time), np.asarray(c.areal_mass).ravel(), np.asarray(c.christodoulou_mass).ravel()
    deficit = 1 - (mirr / mirr[-1]) ** 2
    rp = 1 + np.sqrt(1 - chif**2)
    kappa = np.sqrt(1 - chif**2) / (2 * rp) / mf                      # per unit total mass
    gamma2 = 2 * 0.08129 / mf                                         # twice the 220 damping rate at this spin
    heat_per_deficit = kappa / (8 * np.pi) * 16 * np.pi * mirr[-1] ** 2
    print(f"{em.SXS_ID}: remnant mass {mf:.5f}, spin {chif:.5f}; strain peak at {tp:.2f}; common horizon first found at {tc[0]:.2f} ({tc[0] - tp:+.2f})")
    print(f"   at formation: irreducible mass {mirr[0]:.5f} of {mirr[-1]:.5f}, mass {mchr[0]:.5f} of {mchr[-1]:.5f}; area deficit {deficit[0]:.4f}")

    print("\n1. Late growth of the horizon")
    rates = []
    for a, b in ((15, 30), (20, 40), (30, 50)):
        m = (tc > tc[0] + a) & (tc < tc[0] + b) & (deficit > 0)
        rates.append(float(-np.polyfit(tc[m], np.log(deficit[m]), 1)[0]))
        print(f"   decay rate of the area deficit, {a} to {b} after formation: {rates[-1]:.4f}   (twice the 220 damping rate: {gamma2:.4f})")
    m = (tc > tc[0] + 20) & (tc < tc[0] + 40)
    d0 = float(np.exp(np.mean(np.log(deficit[m]) + gamma2 * (tc[m] - tc[0]))))       # 220 part extrapolated to formation
    out["late"] = {"rates": rates, "twice_220_damping": gamma2, "mode_deficit_at_formation": d0}

    print("\n2. The horizon's growth against the dominant mode extrapolated back")
    print("   time after formation   area deficit   220 mode alone   ratio")
    out["early"] = []
    for dt in (0, 1, 2, 3, 5, 7.6, 10, 15, 20):
        i = np.searchsorted(tc, tc[0] + dt)
        mode = d0 * np.exp(-gamma2 * dt)
        out["early"].append({"t": dt, "deficit": float(deficit[i]), "mode": float(mode)})
        print(f"   {dt:5.1f}                  {deficit[i]:.5f}        {mode:.5f}          {deficit[i] / mode:.2f}")
    print(f"   heat still to be absorbed at formation: {heat_per_deficit * deficit[0]:.4f} of the total mass (first law with the final surface gravity);"
          f" the 220 mode alone: {heat_per_deficit * d0:.4f}")
    hd = np.gradient(np.asarray(h.data), t, axis=0)
    flux = np.sum(np.abs(hd) ** 2, axis=1) / (16 * np.pi)
    after = lambda u: float(np.trapezoid(flux[t >= u], t[t >= u]))
    print(f"   for scale, energy radiated to infinity after the strain peak: {after(tp):.4f}; after the formation label: {after(tc[0]):.4f}")
    out["energy_to_infinity_after_peak"] = after(tp)

    print("\n3. Heat predicted from the waveform at infinity by the up-going-wave relation")
    k = kerr_kernel.load(0.68)
    w = np.array(k["omega"])
    gb = CubicSpline(w, k["greybody"])
    wave = em.nr_waveform()
    omega = em.OMEGA
    out["predicted"] = {}
    print("   source starts        heat, band from 0.20   from 0.30   from 0.40      area deficit this corresponds to (band from 0.20)")
    for name in ("formation", "peak", "late"):
        src = wave * em._switch(em.STARTS[name])
        spec = np.abs(np.fft.fft(src) * em.DT) ** 2                                   # |h(omega)|^2, peak amplitude 1, remnant units
        row = []
        for lo in (0.20, 0.30, 0.40):
            band = (omega >= lo) & (omega <= w[-1])
            om = omega[band]
            g = gb(om)
            dq = np.abs(om - k["m_omega_h"]) / om * np.abs(1 - g) / np.maximum(np.abs(g), 1e-12) * om**2 * spec[band]
            order = np.argsort(om)
            row.append(float(peak**2 / (8 * np.pi * mf) * np.trapezoid(dq[order], om[order]) / (2 * np.pi)))
        out["predicted"][name] = row
        print(f"   {name:10s}           {row[0]:.5f}                {row[1]:.5f}     {row[2]:.5f}        {row[0] / heat_per_deficit:.5f}")
    late_start = em.STARTS["late"] * mf                                                 # in total-mass units from the peak
    mode_heat_late = heat_per_deficit * d0 * np.exp(-gamma2 * (tp + late_start - tc[0]))
    shift = np.log(out["predicted"]["late"][0] / mode_heat_late) / gamma2
    print(f"   the horizon's 220 heat remaining at the same time label as the 'late' start: {mode_heat_late:.5f};"
          f" prediction {out['predicted']['late'][0]:.5f}")
    print(f"   the two agree if the horizon's time label runs {shift:+.1f} masses behind the waveform's, or to a factor {out['predicted']['late'][0] / mode_heat_late:.2f} in energy with no shift")
    out["label_shift"] = float(shift)
    (HERE / "nr_horizon_check.json").write_text(json.dumps(out, indent=1))
