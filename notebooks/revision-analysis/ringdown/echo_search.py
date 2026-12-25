"""Search of the public GW250114 strain for the echo of the binary film stack.

The rules of this search are fixed in ECHO_SEARCH_CONTRACT.md, committed before the strain was
downloaded.  This file implements them and nothing else.

Outline (the contract has the reasons):
  1. Whiten each detector's 4096 s of data with a median Welch spectrum; keep 40-1500 Hz.
  2. Fit the model's own ringdown stand-in (echo_template.RINGDOWN) to each detector by matched
     filter near the catalogue time.  The peak gives the reference time t0 and the complex
     amplitude A of that detector.
  3. The model then predicts the echo in each detector as Re[c A E(t - t0 - tau)], with E the
     complex echo train of echo_template.echo and c = 1.  The search leaves the complex number c
     free (two numbers for the network) and scans the onset shift tau over +-12 ms.
     Statistic: the largest coherent signal-to-noise ratio squared in that window.
  4. Background: the same statistic at reference times shifted by multiples of 0.1 s through the
     rest of the data.
  5. Upper limit on y0: the predicted echo, for each y0, added at random background positions.

Run with:  uv run python echo_search.py --simulate     (Gaussian noise, checks of the method)
           uv run python echo_search.py                 (the data)
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import welch

import echo_template as et

HERE = Path(__file__).parent
DATA = HERE / "data"
URL = "https://gwosc.org/archive/data/O4b_4KHZ_R1/1420820480/"
FILES = {"H1": "H-H1_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5", "L1": "L-L1_GWOSC_O4b_4KHZ_R1-1420877824-4096.hdf5"}
EVENT_GPS = 1420878141.2
FS = 4096
F_LOW, F_HIGH = 40.0, 1500.0
Y0_SEARCH = 0.5                       # shape of the search template
Y0_GRID = (0.1, 0.2, 0.3, 0.5, 0.7, 1.0, 1.5, 2.0)
TEMPLATE_END = 1.0                    # seconds after the ringdown begins
WINDOW = 0.012                        # half-width of the onset scan, seconds
INJECT_SPREAD = 0.008                 # half-width of the onset used for injections, seconds
STEP = 0.1                            # spacing of background reference times, seconds
EXCLUDE = 2.0                         # background kept this far from the event, seconds
EDGE = 8.0                            # and this far from the ends of the data, seconds
SEED = 20261010


def load(det):
    import h5py
    with h5py.File(DATA / FILES[det], "r") as f:
        strain = f["strain/Strain"][:]
        start = float(f["meta/GPSstart"][()])
        assert abs(1.0 / f["strain/Strain"].attrs["Xspacing"] - FS) < 1e-6
    return strain, start


def design_asd(f):
    """Analytic fit to the advanced-LIGO design noise, used only for the simulated check."""
    x = np.maximum(f, 10.0) / 215.0
    return np.sqrt(1e-49 * (x**-4.14 - 5 * x**-2 + 111 * (1 - x**2 + 0.5 * x**4) / (1 + 0.5 * x**2)))


def simulate(n, rng, echo_y0=None, snr_ringdown=28.0):
    """Two detectors of Gaussian noise with a ringdown stand-in (and optionally its echo) 317.2 s in."""
    f = np.fft.rfftfreq(n, 1 / FS)
    asd = design_asd(f)
    out = {}
    for det, phase, shift in (("H1", 0.7, 0.0), ("L1", 2.9, 0.0031)):
        white = rng.standard_normal(n)
        noise = np.fft.irfft(np.fft.rfft(white) * asd * np.sqrt(FS / 2), n)
        t = np.arange(n) / FS - (317.2 + shift)
        ring = RING(t)
        amp = 1.0
        sig = np.real(np.exp(1j * phase) * ring)
        # scale to the requested matched-filter signal-to-noise ratio
        sw = np.fft.irfft(np.fft.rfft(sig) / (asd * np.sqrt(FS / 2)) * ((f > F_LOW) & (f < F_HIGH)), n)
        amp = snr_ringdown / np.sqrt(np.sum(sw**2))
        total = amp * sig
        if echo_y0 is not None:
            total = total + amp * np.real(np.exp(1j * phase) * ECHO[echo_y0](t))
        out[det] = (noise + total, 0.0)
    return out


def _spline(values):
    t = (et.T_AXIS - et.T_START) * et.UNIT
    keep = (t > -0.02) & (t < TEMPLATE_END + 0.05)
    spline = CubicSpline(t[keep], values[keep])
    lo, hi = t[keep][0], t[keep][-1]
    return lambda x: np.where((x > lo) & (x < hi), spline(np.clip(x, lo, hi)), 0.0)


def _echo(y0):
    """Complex echo train of the binary stack, kept from 20 ms before the predicted onset to TEMPLATE_END."""
    t = (et.T_AXIS - et.T_START) * et.UNIT
    onset = 2 * et.binary_stack(y0)[0][0] * et.UNIT
    e = et.echo(0.0, 0.5, y0, stack=et.binary_stack(y0))
    taper = np.clip((t - (onset - 0.020)) / 0.005, 0.0, 1.0) * np.clip((TEMPLATE_END - t) / 0.02, 0.0, 1.0)
    return _spline(e * np.sin(0.5 * np.pi * taper) ** 2)


RING = _spline(et.RINGDOWN)
ECHO = {y: _echo(y) for y in Y0_GRID}
ONSET = 2 * et.binary_stack(Y0_SEARCH)[0][0] * et.UNIT


class Detector:
    def __init__(self, strain, gps_start, event_gps):
        self.n = len(strain)
        bad = ~np.isfinite(strain)
        self.bad = bad
        strain = np.where(bad, 0.0, strain)
        self.t_event = event_gps - gps_start
        f, psd = welch(strain[~bad] if bad.any() else strain, FS, nperseg=4 * FS, noverlap=2 * FS, average="median")
        self.freq = np.fft.rfftfreq(self.n, 1 / FS)
        asd = np.sqrt(np.interp(self.freq, f, psd))
        band = np.clip((self.freq - F_LOW) / 4.0, 0, 1) * np.clip((F_HIGH - self.freq) / 20.0, 0, 1)
        self.filt = np.where(band > 0, np.sin(0.5 * np.pi * band) ** 2 / np.maximum(asd * np.sqrt(FS / 2), 1e-300), 0.0)
        self.data_f = np.fft.rfft(strain) * self.filt
        self.psd = (f, psd)

    def whiten(self, x):
        return np.fft.irfft(np.fft.rfft(x) * self.filt, self.n)

    def correlate(self, template_w):
        """sum_t data_w(t) template_w(t - lag) for every lag."""
        return np.fft.irfft(self.data_f * np.conj(np.fft.rfft(template_w)), self.n)

    def basis(self, func, frac=0.0):
        """Whitened real and imaginary parts of a complex template whose t = 0 sits at sample `frac`."""
        t = (np.arange(self.n) - frac) / FS
        t = np.where(t > self.n / FS / 2, t - self.n / FS, t)
        z = func(t)
        return self.whiten(z.real), self.whiten(z.imag)

    def fit_ringdown(self):
        """Reference sample (fractional) and complex amplitude of the ringdown stand-in: data ~ Re[A R]."""
        rr, ri = self.basis(RING)
        gram = np.array([[rr @ rr, -(rr @ ri)], [-(rr @ ri), ri @ ri]])
        cr, ci = self.correlate(rr), -self.correlate(ri)
        ginv = np.linalg.inv(gram)
        centre = int(round(self.t_event * FS))
        idx = np.arange(centre - int(0.03 * FS), centre + int(0.03 * FS))
        snr2 = ginv[0, 0] * cr[idx] ** 2 + 2 * ginv[0, 1] * cr[idx] * ci[idx] + ginv[1, 1] * ci[idx] ** 2
        k = int(np.argmax(snr2))
        k = min(max(k, 1), len(idx) - 2)
        frac = 0.5 * (snr2[k - 1] - snr2[k + 1]) / (snr2[k - 1] - 2 * snr2[k] + snr2[k + 1])
        self.n0, self.frac = int(idx[k]), float(frac)
        rr, ri = self.basis(RING, self.frac)                          # refit at the sub-sample position
        gram = np.array([[rr @ rr, -(rr @ ri)], [-(rr @ ri), ri @ ri]])
        c = np.array([np.roll(rr, self.n0) @ self.whiten_data(), -(np.roll(ri, self.n0) @ self.whiten_data())])
        a, b = np.linalg.solve(gram, c)
        self.amp = complex(a, b)
        self.snr_ringdown = float(np.sqrt(c @ np.linalg.solve(gram, c)))
        return self

    def whiten_data(self):
        if not hasattr(self, "_dw"):
            self._dw = np.fft.irfft(self.data_f, self.n)
        return self._dw

    def echo_terms(self, y0=Y0_SEARCH):
        """Correlations of the data with u = w[Re(A E)] and v = -w[Im(A E)], aligned so that index j is an
        onset shift of j samples from this detector's reference time, and the Gram matrix of (u, v)."""
        er, ei = self.basis(ECHO[y0], self.frac)
        a, b = self.amp.real, self.amp.imag
        u, v = a * er - b * ei, -(a * ei + b * er)
        gram = np.array([[u @ u, u @ v], [u @ v, v @ v]])
        cu, cv = np.roll(self.correlate(u), -self.n0), np.roll(self.correlate(v), -self.n0)
        return (cu, cv), gram, (u, v)


def network_series(dets, y0=Y0_SEARCH):
    """Coherent signal-to-noise ratio squared and the fitted complex factor c, for every reference offset."""
    terms = [d.echo_terms(y0) for d in dets]
    cu = sum(t[0][0] for t in terms)
    cv = sum(t[0][1] for t in terms)
    gram = sum(t[1] for t in terms)
    ginv = np.linalg.inv(gram)
    rho2 = ginv[0, 0] * cu**2 + 2 * ginv[0, 1] * cu * cv + ginv[1, 1] * cv**2
    p, q = ginv[0, 0] * cu + ginv[0, 1] * cv, ginv[0, 1] * cu + ginv[1, 1] * cv
    incoherent = sum(np.einsum("ij,ik,jk->k", np.linalg.inv(t[1]), np.array(t[0]), np.array(t[0])) for t in terms)
    return rho2, p + 1j * q, incoherent, (cu, cv, ginv, terms)


def window_max(series, centres, half):
    idx = centres[:, None] + np.arange(-half, half + 1)[None, :]
    return series[idx % len(series)].max(axis=1)


def background_centres(dets):
    n = dets[0].n
    span = np.arange(-n, n, int(STEP * FS))
    keep = np.abs(span) > EXCLUDE * FS
    for d in dets:
        pos = d.n0 + span
        keep &= (pos > EDGE * FS) & (pos < n - (EDGE + TEMPLATE_END) * FS)
        if d.bad.any():
            cum = np.concatenate([[0], np.cumsum(d.bad)])
            lo, hi = np.clip(pos - 2 * FS, 0, n), np.clip(pos + int((TEMPLATE_END + 2) * FS), 0, n)
            keep &= (cum[hi] - cum[lo]) == 0
    return span[keep]


def injection_response(dets, y0, pieces, scale=1.0):
    """Contribution to (cu, cv) of the predicted echo for this y0 added with onset shift 0,
    as a function of the search shift j (samples), for |j| up to twice the window."""
    half = 2 * int(WINDOW * FS) + int(INJECT_SPREAD * FS) + 2
    lags = np.arange(-half, half + 1)
    su = np.zeros(len(lags))
    sv = np.zeros(len(lags))
    for d, term in zip(dets, pieces):
        er, ei = d.basis(ECHO[y0], d.frac)
        a, b = d.amp.real, d.amp.imag
        s = scale * (a * er - b * ei)                                  # whitened predicted echo, c = 1
        u, v = term[2]
        fs_ = np.fft.rfft(s)
        xu = np.fft.irfft(fs_ * np.conj(np.fft.rfft(u)), d.n)           # sum_t s(t) u(t - j)
        xv = np.fft.irfft(fs_ * np.conj(np.fft.rfft(v)), d.n)
        su += xu[lags % d.n]
        sv += xv[lags % d.n]
    return lags, su, sv


def run(dets, label, rng, out):
    for d in dets:
        d.fit_ringdown()
    names = list(FILES)
    print(f"{label}: ringdown stand-in fitted to each detector")
    for name, d in zip(names, dets):
        print(f"   {name}: reference time {(d.n0 + d.frac) / FS - d.t_event:+.5f} s from the catalogue time; signal-to-noise ratio {d.snr_ringdown:.2f};"
              f" |A| = {abs(d.amp):.3e}, phase {np.degrees(np.angle(d.amp)):+.1f} deg")
    net = float(np.sqrt(sum(d.snr_ringdown**2 for d in dets)))
    print(f"   network signal-to-noise ratio of the stand-in: {net:.2f}; arrival-time difference {1e3 * ((dets[0].n0 + dets[0].frac) - (dets[1].n0 + dets[1].frac)) / FS:+.2f} ms")
    rho2, cfac, incoh, (cu, cv, ginv, pieces) = network_series(dets)
    half = int(WINDOW * FS)
    on = np.arange(-half, half + 1)
    j_best = int(on[np.argmax(rho2[on])])
    stat = float(rho2[j_best])
    centres = background_centres(dets)
    bg = window_max(rho2, centres, half)
    p_value = (1 + np.sum(bg >= stat)) / (1 + len(bg))
    bg_inc = window_max(incoh, centres, half)
    stat_inc = float(incoh[on].max())
    print(f"   predicted onset {ONSET * 1e3:.1f} ms after the reference time; scanned +-{WINDOW * 1e3:.0f} ms")
    print(f"   on-source: largest coherent signal-to-noise ratio {np.sqrt(stat):.2f} at shift {1e3 * j_best / FS:+.2f} ms;"
          f" fitted factor c = {abs(cfac[j_best]):.2f} at {np.degrees(np.angle(cfac[j_best])):+.0f} deg (model: 1 at 0 deg for y0 = {Y0_SEARCH})")
    print(f"   background: {len(bg)} reference times; median {np.sqrt(np.median(bg)):.2f}, 90% {np.sqrt(np.quantile(bg, 0.9)):.2f},"
          f" 99% {np.sqrt(np.quantile(bg, 0.99)):.2f}; p-value {p_value:.4f}")
    single = rho2[centres % len(rho2)]
    print(f"   check on the noise: mean of the unmaximised statistic {single.mean():.3f} (2 for Gaussian noise), 99% point {np.quantile(single, 0.99):.2f} (9.21)")
    print(f"   (added after the first run on data, diagnostic only: median {np.median(single):.3f} (1.386), largest {single.max():.1f},"
          f" fraction above 20: {np.mean(single > 20):.5f} (0.00005))")
    print(f"   cross-check without the link between detectors: {np.sqrt(stat_inc):.2f}, p-value {(1 + np.sum(bg_inc >= stat_inc)) / (1 + len(bg_inc)):.4f}")
    res = {"ringdown": {n_: {"offset_s": (d.n0 + d.frac) / FS - d.t_event, "snr": d.snr_ringdown, "amp_abs": abs(d.amp), "amp_phase_deg": float(np.degrees(np.angle(d.amp)))}
                        for n_, d in zip(names, dets)},
           "network_ringdown_snr": net, "on_source": {"snr": float(np.sqrt(stat)), "shift_ms": 1e3 * j_best / FS, "c_abs": float(abs(cfac[j_best])),
                                                      "c_phase_deg": float(np.degrees(np.angle(cfac[j_best])))},
           "background": {"n": int(len(bg)), "median_snr": float(np.sqrt(np.median(bg))), "q90_snr": float(np.sqrt(np.quantile(bg, 0.9))),
                          "q99_snr": float(np.sqrt(np.quantile(bg, 0.99))), "mean_single": float(single.mean()),
                          "median_single": float(np.median(single)), "max_window_snr": np.sqrt(np.sort(bg)).tolist()},
           "p_value": float(p_value), "incoherent": {"snr": float(np.sqrt(stat_inc)), "p_value": float((1 + np.sum(bg_inc >= stat_inc)) / (1 + len(bg_inc)))}}

    print("   injections of the predicted echo at 2000 background positions: fraction recovered above the on-source value")
    print("   y0      expected SNR   stand-in x 0.5   stand-in x 1   stand-in x 2")
    pick = rng.choice(centres, size=min(2000, len(centres)), replace=False)
    spread = int(INJECT_SPREAD * FS)
    shifts = rng.integers(-spread, spread + 1, size=len(pick))
    res["injections"] = {}
    for y0 in Y0_GRID:
        lags, su, sv = injection_response(dets, y0, pieces)
        zero = len(lags) // 2
        expected = float(np.sqrt(np.array([su[zero], sv[zero]]) @ ginv @ np.array([su[zero], sv[zero]])))
        row = {"expected_snr": expected}
        for scale in (0.5, 1.0, 2.0):
            best = np.empty(len(pick))
            for i, (c0, sh) in enumerate(zip(pick, shifts)):
                j = np.arange(-half, half + 1)
                a_u = cu[(c0 + j) % len(cu)] + scale * su[zero + j - sh]
                a_v = cv[(c0 + j) % len(cv)] + scale * sv[zero + j - sh]
                best[i] = (ginv[0, 0] * a_u**2 + 2 * ginv[0, 1] * a_u * a_v + ginv[1, 1] * a_v**2).max()
            row[str(scale)] = float(np.mean(best > stat))
        res["injections"][str(y0)] = row
        print(f"   {y0:<5}   {expected:6.2f}         {row['0.5']:.3f}            {row['1.0']:.3f}          {row['2.0']:.3f}")
    res["upper_limit_90"] = {}
    for scale in ("0.5", "1.0", "2.0"):
        eff = np.array([res["injections"][str(y)][scale] for y in Y0_GRID])
        above = np.where(eff >= 0.9)[0]
        if len(above) == 0:
            limit = None
        elif above[0] == 0:
            limit = float(Y0_GRID[0])
        else:
            i = above[0]
            limit = float(np.interp(0.9, [eff[i - 1], eff[i]], [Y0_GRID[i - 1], Y0_GRID[i]]))
        res["upper_limit_90"][scale] = limit
        print(f"   90% upper limit on y0 with the stand-in amplitude x {scale}: " + ("above 2.0" if limit is None else f"{limit:.2f}"))
    res["series"] = {"shift_ms": (1e3 * np.arange(-int(0.25 * FS), int(0.8 * FS)) / FS).tolist(),
                     "snr": np.sqrt(rho2[np.arange(-int(0.25 * FS), int(0.8 * FS)) % len(rho2)]).tolist()}
    out[label] = res
    return res


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    out = {}
    if "--simulate" in sys.argv:
        n = 1024 * FS
        for label, y0 in (("simulated, no echo", None), ("simulated, echo with y0 = 1.0", 1.0), ("simulated, echo with y0 = 0.5", 0.5)):
            sim = simulate(n, rng, echo_y0=y0)
            dets = [Detector(sim[k][0], sim[k][1], 317.2) for k in FILES]
            run(dets, label, rng, out)
            print()
        (HERE / "echo_search_simulated.json").write_text(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "series"} for k, v in out.items()}, indent=1))
    else:
        loaded = {k: load(k) for k in FILES}
        for k, (strain, start) in loaded.items():
            print(f"{k}: {len(strain) / FS:.0f} s from GPS {start:.0f}; {np.sum(~np.isfinite(strain))} samples without data")
        if "--trim" in sys.argv:
            # Cross-check added after the first run on data (not part of the contract): each file holds one
            # unbroken stretch of data from its start.  Keep the stretch common to both detectors and fade
            # its ends in and out over 4 s, instead of padding the missing part with zeros.
            n_ok = min(int(np.flatnonzero(~np.isfinite(s_))[0]) if np.any(~np.isfinite(s_)) else len(s_) for s_, _ in loaded.values())
            n_ok -= n_ok % 2
            ramp = np.clip(np.minimum(np.arange(n_ok), n_ok - 1 - np.arange(n_ok)) / (4.0 * FS), 0, 1)
            taper = np.sin(0.5 * np.pi * ramp) ** 2
            print(f"cross-check: the first {n_ok / FS:.0f} s of both files, ends faded over 4 s")
            dets = [Detector(s_[:n_ok] * taper, start, EVENT_GPS) for s_, start in loaded.values()]
            run(dets, "GW250114, trimmed", rng, out)
            (HERE / "echo_search_trimmed.json").write_text(json.dumps(out, indent=1))
        else:
            dets = [Detector(s_, start, EVENT_GPS) for s_, start in loaded.values()]
            run(dets, "GW250114", rng, out)
            (HERE / "echo_search.json").write_text(json.dumps(out, indent=1))
