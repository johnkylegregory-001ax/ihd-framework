"""How large is the echo of the ringdown itself?

If the wave entering the horizon is the ringdown mode, A_H e^{-i w0 v}, the reflected wave reaches
the barrier at the barrier's own resonant frequency.  The response to a resonant drive grows
linearly before it decays:

    first echo(t) = -i D r (t - t_e) x [ringdown as it was 2 d_1 earlier],

with D the response coefficient of the mode (delta w = D R) and r the stack's reflectivity at
the mode frequency.  Its peak, one damping time after onset, is  |D| |r| / (e |Im w0|)  times the
ringdown amplitude at the start, and its energy relative to the ringdown gives a signal-to-noise
ratio of  |D| |r| / (sqrt(2) |Im w0|)  times that of the mode (white noise over the band).

Part 1 tests the linear growth directly: a decaying sinusoid at the mode frequency is sent out
through the inner boundary of the Zerilli problem and the transmitted wave is fitted.

Run with:  uv run python echo_amplitude.py
"""

import json
from pathlib import Path

import numpy as np

import layer
import wall_evolution as we

HERE = Path(__file__).parent

if __name__ == "__main__":
    out = {}
    print("1. Resonant drive from inside (non-spinning, even parity)")
    layer.X_MATCH = we.X_OBS
    w0 = layer.qnm("even")
    h = 1e-5
    dp = (layer.pq(w0 + h, "even")[0] - layer.pq(w0 - h, "even")[0]) / (2 * h)
    x_w = -40.0
    predicted = np.exp(-1j * w0 * x_w) / dp                         # coefficient of t e^{-i w0 t}
    drive = lambda t: np.exp(w0.imag * t) * (w0.imag * np.sin(w0.real * t) + w0.real * np.cos(w0.real * t))
    t, sig = we.evolve(x_w, parity="even", inject=drive)
    rows = []
    for t0, t1 in ((115.0, 200.0), (125.0, 220.0), (135.0, 240.0)):
        m = (t > t0) & (t < t1)
        e = np.exp(w0.imag * t[m])
        basis = np.column_stack([e * np.cos(w0.real * t[m]), e * np.sin(w0.real * t[m]),
                                 t[m] * e * np.cos(w0.real * t[m]), t[m] * e * np.sin(w0.real * t[m])])
        coef = np.linalg.lstsq(basis, sig[m], rcond=None)[0]
        c1 = coef[2] + 1j * coef[3]
        rows.append({"window": [t0, t1], "fitted": [c1.real, c1.imag], "relative_difference": float(abs(c1 - predicted) / abs(predicted))})
        print(f"   fit on t in [{t0:.0f}, {t1:.0f}]: growth coefficient {c1:.5f}   predicted {predicted:.5f}"
              f"   difference {rows[-1]['relative_difference']:.1%}")
    out["resonant_drive"] = {"predicted": [predicted.real, predicted.imag], "fits": rows}

    print("\n2. Size of the first echo of the dominant mode")
    lr = json.loads((HERE / "layer_results.json").read_text())["coefficients"]
    kerr = json.loads((HERE / "kerr_results.json").read_text())["response"]["0.68"]
    grey = json.loads((HERE / "kerr_greybody.json").read_text())
    g = next(r["g"] for r in grey["sn_energy_factor"] if abs(r["omega"] - grey["at_220"]["omega"]) < 1e-6)
    cases = {
        "no spin, even parity": (abs(complex(*lr["D_even"])), abs(lr["omega_220"][1]), 1.0),
        "spin 0.68": (kerr["abs_D"], abs(kerr["omega"][1]), np.sqrt(g)),
    }
    print("   case                    |D| per unit energy reflectivity   peak echo / initial ringdown   echo SNR / mode SNR   (per unit |r|)")
    out["first_echo"] = {}
    for name, (d_abs, gamma, conv) in cases.items():
        d_e = d_abs * conv
        peak, snr = d_e / (np.e * gamma), d_e / (np.sqrt(2) * gamma)
        out["first_echo"][name] = {"abs_D_energy_normalised": float(d_e), "peak_per_unit_reflectivity": float(peak),
                                   "snr_ratio_per_unit_reflectivity": float(snr), "damping_time": float(1 / gamma)}
        print(f"   {name:22s}  {d_e:.4f}                              {peak:.3f}                          {snr:.3f}")
    print(f"   (spin 0.68: |D| in the Sasaki-Nakamura convention is {kerr['abs_D']:.4f}; converted to energy reflectivity with"
          f" sqrt(g) = {np.sqrt(g):.3f} taken at the real part of the mode frequency)")
    out["sn_to_energy_sqrt_g"] = float(np.sqrt(g))

    print("\n3. Even parity against odd parity, with spin")
    print("   ratio of effective reflectivities = -(D_TS - 12 i w)/(D_TS + 12 i w), D_TS^2 = |C|^2 - 144 w^2")
    import kerr_response as kr
    from kerr_greybody import starobinsky_sq
    out["parity_factor"] = {}
    for spin in (0.0, 0.68):
        w_ref, a_ref, _ = kr._MODE(a=spin)
        for label, w in (("real part of the mode frequency", complex(w_ref.real)), ("mode frequency", w_ref)):
            lam = kr.separation(spin, w, a_ref) + spin * spin * w * w - 2.0 * spin * kr.M_AZ * w
            d_ts = np.sqrt(starobinsky_sq(spin, w, lam) - 144.0 * w * w)
            fac = -(d_ts - 12j * w) / (d_ts + 12j * w)
            out["parity_factor"][f"{spin}, {label}"] = {"D_TS": [d_ts.real, d_ts.imag], "modulus": float(abs(fac)),
                                                         "phase_deg": float(np.degrees(np.angle(fac)))}
            print(f"   spin {spin}, {label:32s}: D_TS = {d_ts.real:8.4f}{d_ts.imag:+.4f}i   modulus {abs(fac):.4f}   phase {np.degrees(np.angle(fac)):+.2f} deg")
    (HERE / "echo_amplitude.json").write_text(json.dumps(out, indent=1))
