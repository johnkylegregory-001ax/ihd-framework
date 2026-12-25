"""Second echo search: templates sourced by a numerical-relativity waveform, several events.

The rules are fixed in ECHO_SEARCH_CONTRACT_V2.md, committed before this file was run on any strain.

Differences from echo_search.py (first search, GW250114 only):
  - the echo is the film stack applied to the simulated post-merger waveform (echo_model.py),
    not to a single ringdown mode;
  - the reference time and amplitude are fitted with the simulated waveform itself;
  - each event has its own remnant, delay and scan window (echo_events.json);
  - the data are cut to the unbroken stretch around the event and faded at the ends;
  - upper limits are given for three start times of the source ("formation", "peak", "late");
  - the events are combined with weights fixed in advance.

Run with:  uv run python echo_search_v2.py --simulate      (Gaussian noise, checks of the method)
           uv run python echo_search_v2.py                  (the data)
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy.signal import welch

import echo_model as em

HERE = Path(__file__).parent
DATA = HERE / "data"
FS = 4096
F_LOW, F_HIGH = 40.0, 1500.0
Y0_SEARCH = 0.3
Y0_GRID = (0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 0.7, 1.0)
MODELS = ("formation", "peak", "late")
# Added after the contract, for the limits only (see ECHO_SEARCH_V2 write-up): the source from the peak with
# the echo kept only above m Omega_H.
EXTRA_MODELS = ("peak_corotating",)
ALL_MODELS = MODELS + EXTRA_MODELS
FIT_HALF = 0.1                        # the reference time is looked for this far either side of the catalogue time, seconds
REFERENCE_SLACK = 0.004               # allowance for when the source begins, seconds
SPIN_ERROR = 0.015                    # fractional delay error from the remnant spin
STEP, EXCLUDE, EDGE, FADE = 0.1, 2.0, 8.0, 4.0
MIN_STRETCH = 256.0
N_INJ = 1000
N_DRAW = 20000
SEED = 20261011


def design_asd(f):
    x = np.maximum(f, 10.0) / 215.0
    return np.sqrt(1e-49 * (x**-4.14 - 5 * x**-2 + 111 * (1 - x**2 + 0.5 * x**4) / (1 + 0.5 * x**2)))


class Templates:
    """Everything the model says about one event, as functions of detector-frame time from the strain peak."""

    def __init__(self, ev):
        self.rem = rem = em.Remnant(ev["final_mass_source"], ev["kernel_spin"], ev["redshift"])
        self.delay = rem.delay
        self.window = rem.delay * np.hypot(ev["mass_error_fraction"], SPIN_ERROR) + REFERENCE_SLACK
        self.end = 3.3 * rem.delay
        self.fit = rem.in_seconds(rem.fit_waveform(), t_min=(em.FIT_FROM - 25) * rem.unit, t_max=0.12)
        t = em.T_AXIS * rem.unit
        taper = np.clip((t - (rem.delay - 0.025)) / 0.005, 0, 1) * np.clip((self.end - t) / 0.02, 0, 1)
        self.taper = np.sin(0.5 * np.pi * taper) ** 2
        self._echo = {}

    def echo(self, y0, model="peak"):
        key = (y0, model)
        if key not in self._echo:
            start, corot = (model.split("_")[0], True) if model.endswith("_corotating") else (model, False)
            e = self.rem.echo(y0, self.rem.source(start), corotating_only=corot) * self.taper
            self._echo[key] = self.rem.in_seconds(e, t_min=self.rem.delay - 0.03, t_max=self.end)
        return self._echo[key]


class Detector:
    def __init__(self, strain, t_event):
        self.n = len(strain)
        self.t_event = t_event
        f, psd = welch(strain, FS, nperseg=4 * FS, noverlap=2 * FS, average="median")
        self.freq = np.fft.rfftfreq(self.n, 1 / FS)
        asd = np.sqrt(np.interp(self.freq, f, psd))
        band = np.clip((self.freq - F_LOW) / 4.0, 0, 1) * np.clip((F_HIGH - self.freq) / 20.0, 0, 1)
        self.filt = np.where(band > 0, np.sin(0.5 * np.pi * band) ** 2 / np.maximum(asd * np.sqrt(FS / 2), 1e-300), 0.0)
        self.data_f = np.fft.rfft(strain) * self.filt
        self.data_w = np.fft.irfft(self.data_f, self.n)

    def whiten(self, x):
        return np.fft.irfft(np.fft.rfft(x) * self.filt, self.n)

    def correlate(self, template_w):
        return np.fft.irfft(self.data_f * np.conj(np.fft.rfft(template_w)), self.n)

    def basis(self, func, frac=0.0):
        t = (np.arange(self.n) - frac) / FS
        t = np.where(t > self.n / FS / 2, t - self.n / FS, t)
        z = func(t)
        return self.whiten(z.real), self.whiten(z.imag)

    def fit(self, func):
        """Reference sample (with fraction) and complex amplitude: data ~ Re[A F(t - t0)]."""
        fr, fi = self.basis(func)
        gram = np.array([[fr @ fr, -(fr @ fi)], [-(fr @ fi), fi @ fi]])
        cr, ci = self.correlate(fr), -self.correlate(fi)
        ginv = np.linalg.inv(gram)
        centre = int(round(self.t_event * FS))
        idx = np.arange(centre - int(FIT_HALF * FS), centre + int(FIT_HALF * FS))
        snr2 = ginv[0, 0] * cr[idx] ** 2 + 2 * ginv[0, 1] * cr[idx] * ci[idx] + ginv[1, 1] * ci[idx] ** 2
        k = min(max(int(np.argmax(snr2)), 1), len(idx) - 2)
        frac = 0.5 * (snr2[k - 1] - snr2[k + 1]) / (snr2[k - 1] - 2 * snr2[k] + snr2[k + 1])
        self.n0, self.frac = int(idx[k]), float(frac)
        fr, fi = self.basis(func, self.frac)
        gram = np.array([[fr @ fr, -(fr @ fi)], [-(fr @ fi), fi @ fi]])
        c = np.array([np.roll(fr, self.n0) @ self.data_w, -(np.roll(fi, self.n0) @ self.data_w)])
        a, b = np.linalg.solve(gram, c)
        self.amp, self.snr_fit = complex(a, b), float(np.sqrt(c @ np.linalg.solve(gram, c)))
        return self

    def predicted(self, func):
        """Whitened predicted echo for c = 1, and the pair (u, v) spanning a free complex c."""
        er, ei = self.basis(func, self.frac)
        a, b = self.amp.real, self.amp.imag
        return a * er - b * ei, -(a * ei + b * er)


def search_terms(dets, tm):
    """Aligned correlations of the data with the search template, the network Gram matrix, and the template pieces."""
    cu = cv = 0.0
    gram = np.zeros((2, 2))
    pieces, single = [], []
    for d in dets:
        u, v = d.predicted(tm.echo(Y0_SEARCH))
        g = np.array([[u @ u, u @ v], [u @ v, v @ v]])
        du, dv = np.roll(d.correlate(u), -d.n0), np.roll(d.correlate(v), -d.n0)
        cu, cv, gram = cu + du, cv + dv, gram + g
        gi = np.linalg.inv(g)
        single.append(gi[0, 0] * du**2 + 2 * gi[0, 1] * du * dv + gi[1, 1] * dv**2)
        pieces.append((np.fft.rfft(u), np.fft.rfft(v)))
    return cu, cv, np.linalg.inv(gram), pieces, single


def quad(ginv, a, b):
    return ginv[0, 0] * a * a + 2 * ginv[0, 1] * a * b + ginv[1, 1] * b * b


def background_centres(dets, tm):
    n = dets[0].n
    span = np.arange(-n, n, int(STEP * FS))
    keep = np.abs(span) > EXCLUDE * FS
    for d in dets:
        pos = d.n0 + span
        keep &= (pos > EDGE * FS) & (pos < n - (EDGE + tm.end) * FS)
    return span[keep]


SHORT = 16 * FS                      # templates last under a second, so their cross-correlations are done on a 16 s grid


def short_pair(d, func):
    """Fourier transforms, on the 16 s grid, of the whitened pair (c = 1 prediction, and its quadrature) for one detector."""
    if not hasattr(d, "filt_short"):
        d.filt_short = np.interp(np.fft.rfftfreq(SHORT, 1 / FS), d.freq, d.filt)
    t = (np.arange(SHORT) - d.frac) / FS
    t = np.where(t > SHORT / FS / 2, t - SHORT / FS, t)
    z = func(t)
    er, ei = np.fft.rfft(z.real) * d.filt_short, np.fft.rfft(z.imag) * d.filt_short
    a, b = d.amp.real, d.amp.imag
    return a * er - b * ei, -(a * ei + b * er)


def injection_response(dets, tm, pieces, y0, model, half):
    """Contribution of an added echo (c = 1) to the search correlations, against the search shift in samples.

    Technical change after the first attempt: computed on a 16 s grid instead of the full stretch of data.
    The two agree closely (checked on GW250114, see the write-up) and this is about a hundred times faster.
    """
    lags = np.arange(-half, half + 1)
    su, sv = np.zeros(len(lags)), np.zeros(len(lags))
    for d in dets:
        if not hasattr(d, "search_short"):
            d.search_short = short_pair(d, tm.echo(Y0_SEARCH))
        fu, fv = d.search_short
        fs_, _ = short_pair(d, tm.echo(y0, model))
        su += np.fft.irfft(fs_ * np.conj(fu), SHORT)[lags % SHORT]
        sv += np.fft.irfft(fs_ * np.conj(fv), SHORT)[lags % SHORT]
    return su, sv


def injection_response_full(dets, tm, pieces, y0, model, half):
    """The same on the full stretch of data (the form written with the contract); kept for the comparison."""
    lags = np.arange(-half, half + 1)
    su, sv = np.zeros(len(lags)), np.zeros(len(lags))
    for d, (fu, fv) in zip(dets, pieces):
        s, _ = d.predicted(tm.echo(y0, model))
        fs_ = np.fft.rfft(s)
        su += np.fft.irfft(fs_ * np.conj(fu), d.n)[lags % d.n]
        sv += np.fft.irfft(fs_ * np.conj(fv), d.n)[lags % d.n]
    return su, sv


def run_event(ev, dets, names, rng, quiet=False):
    say = (lambda *a: None) if quiet else print
    tm = Templates(ev)
    for d in dets:
        d.fit(tm.fit)
    say(f"{ev['name']}: remnant {ev['final_mass_source']} solar masses, spin {ev['kernel_spin']}, z = {ev['redshift']}; {tm.rem.n_films} films;"
        f" predicted onset {tm.delay * 1e3:.1f} ms, scanned +-{tm.window * 1e3:.1f} ms; {dets[0].n / FS:.0f} s of data")
    for name, d in zip(names, dets):
        say(f"   {name}: reference time {(d.n0 + d.frac) / FS - d.t_event:+.4f} s from the catalogue time; fitted waveform SNR {d.snr_fit:.1f}; phase {np.degrees(np.angle(d.amp)):+.0f} deg")
    if len(dets) > 1:
        say(f"   arrival-time difference {1e3 * ((dets[0].n0 + dets[0].frac) - (dets[1].n0 + dets[1].frac)) / FS:+.2f} ms")
    cu, cv, ginv, pieces, single = search_terms(dets, tm)
    rho2 = quad(ginv, cu, cv)
    half = int(tm.window * FS)
    on = np.arange(-half, half + 1)
    stat = float(rho2[on].max())
    centres = background_centres(dets, tm)
    idx = centres[:, None] + on[None, :]
    bg = rho2[idx % len(rho2)].max(axis=1)
    p_value = (1 + np.sum(bg >= stat)) / (1 + len(bg))
    unmax = rho2[centres % len(rho2)]
    say(f"   on-source: largest coherent SNR {np.sqrt(stat):.2f} at {1e3 * on[np.argmax(rho2[on])] / FS:+.1f} ms; background ({len(bg)} positions): median {np.sqrt(np.median(bg)):.2f},"
        f" 90% {np.sqrt(np.quantile(bg, 0.9)):.2f}, 99% {np.sqrt(np.quantile(bg, 0.99)):.2f}; p-value {p_value:.3f}")
    say(f"   noise check: median of the unmaximised statistic {np.median(unmax):.3f} (1.386 for Gaussian noise); each detector alone on-source: "
        + ", ".join(f"{n_} {np.sqrt(s[on].max()):.2f}" for n_, s in zip(names, single)))
    # injections
    spread = max(half - int(REFERENCE_SLACK * FS), 1)
    resp_half = half + spread + 2
    pick = rng.choice(centres, size=min(N_INJ, len(centres)), replace=False)
    shifts = rng.integers(-spread, spread + 1, size=len(pick))
    j = np.arange(-half, half + 1)
    base_u = cu[(pick[:, None] + j[None, :]) % len(cu)]
    base_v = cv[(pick[:, None] + j[None, :]) % len(cv)]
    sel = resp_half + j[None, :] - shifts[:, None]
    inj, expected = {}, {}
    for model in ALL_MODELS:
        for y0 in Y0_GRID:
            su, sv = injection_response(dets, tm, pieces, y0, model, resp_half)
            expected[(model, y0)] = float(np.sqrt(quad(ginv, su[resp_half], sv[resp_half])))
            inj[(model, y0)] = quad(ginv, base_u + su[sel], base_v + sv[sel]).max(axis=1)
    mu = expected[("peak", Y0_SEARCH)]
    limits = {m: upper_limit({y: np.mean(inj[(m, y)] > stat) for y in Y0_GRID}) for m in ALL_MODELS}
    say("   expected echo SNR (source from the peak): " + ", ".join(f"y0 {y}: {expected[('peak', y)]:.2f}" for y in Y0_GRID))
    say("   90% upper limit on y0: " + ", ".join(f"source from {m}: {fmt(limits[m])}" for m in ALL_MODELS))
    wide = np.arange(-int(0.15 * FS), int(0.5 * FS))
    return {"name": ev["name"], "stat": stat, "bg": bg, "inj": inj, "mu": mu, "p_value": float(p_value), "limits": limits, "expected": expected,
            "window_ms": 1e3 * tm.window, "delay_ms": 1e3 * tm.delay,
            "fit": {n_: {"offset_s": (d.n0 + d.frac) / FS - d.t_event, "snr": d.snr_fit, "phase_deg": float(np.degrees(np.angle(d.amp)))} for n_, d in zip(names, dets)},
            "series": (1e3 * wide / FS, np.sqrt(rho2[wide % len(rho2)])), "single_on": {n_: float(np.sqrt(s[on].max())) for n_, s in zip(names, single)},
            "noise_median": float(np.median(unmax))}


def upper_limit(eff):
    ys = sorted(eff)
    vals = np.array([eff[y] for y in ys])
    above = np.where(vals >= 0.9)[0]
    if len(above) == 0:
        return None
    i = above[0]
    return float(ys[0]) if i == 0 else float(np.interp(0.9, [vals[i - 1], vals[i]], [ys[i - 1], ys[i]]))


def fmt(x):
    return "above 1.0" if x is None else f"{x:.2f}"


def combine(results, rng):
    """Weighted sum of the events' statistics, weights = (expected SNR of the search template)^2."""
    w = np.array([r["mu"] ** 2 for r in results])
    on = float(sum(wi * r["stat"] for wi, r in zip(w, results)))
    draw = lambda arrs: sum(wi * rng.choice(a, size=N_DRAW) for wi, a in zip(w, arrs))
    bg = draw([r["bg"] for r in results])
    p_value = (1 + np.sum(bg >= on)) / (1 + N_DRAW)
    limits = {m: upper_limit({y: float(np.mean(draw([r["inj"][(m, y)] for r in results]) > on)) for y in Y0_GRID}) for m in ALL_MODELS}
    return {"weights": (w / w.sum()).tolist(), "p_value": float(p_value), "limits": limits}


def stretch(strain, i_event):
    """First and last+1 index of the unbroken run of data around the event, or None."""
    ok = np.isfinite(strain)
    if not ok[i_event]:
        return None
    bad = np.flatnonzero(~ok)
    lo = bad[bad < i_event].max() + 1 if np.any(bad < i_event) else 0
    hi = bad[bad > i_event].min() if np.any(bad > i_event) else len(strain)
    return int(lo), int(hi)


def load_event(ev):
    import h5py
    got = {}
    for det, url in ev["files"].items():
        path = DATA / url.split("/")[-1]
        if not path.exists():
            continue
        with h5py.File(path, "r") as f:
            strain, start = f["strain/Strain"][:], float(f["meta/GPSstart"][()])
        run = stretch(strain, int(round((ev["gps"] - start) * FS)))
        if run is not None and (run[1] - run[0]) / FS >= MIN_STRETCH:
            got[det] = (strain, start, run)
    if not got:
        return [], []
    lo, hi = max(r[2][0] for r in got.values()), min(r[2][1] for r in got.values())
    if (hi - lo) / FS < MIN_STRETCH:                       # keep only the detector with the longest stretch
        best = max(got, key=lambda k: got[k][2][1] - got[k][2][0])
        got = {best: got[best]}
        lo, hi = got[best][2]
    n = (hi - lo) // (16 * FS) * 16 * FS
    ramp = np.clip(np.minimum(np.arange(n), n - 1 - np.arange(n)) / (FADE * FS), 0, 1)
    taper = np.sin(0.5 * np.pi * ramp) ** 2
    dets = [Detector(s[lo:lo + n] * taper, ev["gps"] - start - lo / FS) for s, start, _ in got.values()]
    return dets, list(got)


def simulate(ev, rng, y0=None, snr_fit=30.0, seconds=1024):
    tm = Templates(ev)
    n = seconds * FS
    f = np.fft.rfftfreq(n, 1 / FS)
    asd = design_asd(f)
    dets = []
    for phase, shift in ((0.7, 0.0), (2.9, 0.0031)):
        noise = np.fft.irfft(np.fft.rfft(rng.standard_normal(n)) * asd * np.sqrt(FS / 2), n)
        t = np.arange(n) / FS - (317.2 + shift)
        sig = np.real(np.exp(1j * phase) * tm.fit(t))
        sw = np.fft.irfft(np.fft.rfft(sig) / (asd * np.sqrt(FS / 2)) * ((f > F_LOW) & (f < F_HIGH)), n)
        amp = snr_fit / np.sqrt(np.sum(sw**2))
        total = amp * sig
        if y0 is not None:
            total = total + amp * np.real(np.exp(1j * phase) * tm.echo(y0, "peak")(t))
        dets.append(Detector(noise + total, 317.2))
    return dets


def summary(r):
    return {"p_value": r["p_value"], "on_source_snr": float(np.sqrt(r["stat"])), "limits": r["limits"], "mu": r["mu"], "window_ms": r["window_ms"],
            "delay_ms": r["delay_ms"], "fit": r["fit"], "single_on": r["single_on"], "noise_median": r["noise_median"],
            "background_snr_quantiles": {q: float(np.sqrt(np.quantile(r["bg"], float(q)))) for q in ("0.5", "0.9", "0.99")}, "n_background": int(len(r["bg"])),
            "expected_snr": {f"{m} {y}": v for (m, y), v in r["expected"].items()},
            "efficiency": {f"{m} {y}": float(np.mean(v > r["stat"])) for (m, y), v in r["inj"].items()}}


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    events = json.loads((HERE / "echo_events.json").read_text())
    if "--simulate" in sys.argv:
        ev = events[0]
        out = {}
        for label, y0 in (("no echo", None), ("echo with y0 = 0.2", 0.2), ("echo with y0 = 0.3", 0.3)):
            print(f"--- simulated, {label}")
            r = run_event(ev, simulate(ev, rng, y0), ["H1", "L1"], rng)
            out[label] = summary(r)
            print()
        two = [run_event(ev, simulate(ev, rng, 0.15, snr_fit=s), ["H1", "L1"], rng, quiet=True) for s in (30.0, 12.0, 12.0)]
        c = combine(two, rng)
        print("--- three simulated events sharing y0 = 0.15 (fit SNR 30, 12, 12): single p-values " + ", ".join(f"{r['p_value']:.3f}" for r in two)
              + f"; combined p-value {c['p_value']:.4f}; weights " + ", ".join(f"{x:.2f}" for x in c["weights"]))
        out["combination"] = c
        (HERE / "echo_search_v2_simulated.json").write_text(json.dumps(out, indent=1))
    else:
        # Technical change after the first attempt was cut off: each event has its own random stream and its
        # result is kept on disk, so an interrupted run can be resumed without changing any number.
        import pickle
        results, out = [], {"events": {}}
        for i_ev, ev in enumerate(events):
            cache = DATA / f"v2_{ev['name']}.pkl"
            if cache.exists():
                r = pickle.loads(cache.read_bytes())
                print(f"{ev['name']}: read from {cache.name}; p-value {r['p_value']:.3f}; limits " + ", ".join(f"{m}: {fmt(r['limits'][m])}" for m in ALL_MODELS))
                names = list(r["fit"])
            else:
                dets, names = load_event(ev)
                if not dets:
                    print(f"{ev['name']}: no usable data")
                    continue
                r = run_event(ev, dets, names, np.random.default_rng([SEED, i_ev]))
                cache.write_bytes(pickle.dumps(r))
                del dets
            results.append(r)
            out["events"][ev["name"]] = summary(r) | {"detectors": names, "series_ms": r["series"][0].tolist(), "series_snr": r["series"][1].tolist()}
            print()
        c = combine(results, rng)
        out["combined"] = c | {"events": [r["name"] for r in results]}
        print("Combined: weights " + ", ".join(f"{r['name'].split('_')[0]} {x:.2f}" for r, x in zip(results, c["weights"])))
        print(f"   p-value {c['p_value']:.4f}; 90% upper limit on y0: " + ", ".join(f"source from {m}: {fmt(c['limits'][m])}" for m in ALL_MODELS))
        rest = [r for r in results if not r["name"].startswith("GW250114")]
        if rest and len(rest) < len(results):
            c2 = combine(rest, rng)
            out["combined_without_GW250114"] = c2 | {"events": [r["name"] for r in rest]}
            print(f"   without GW250114: p-value {c2['p_value']:.4f}; upper limit " + ", ".join(f"source from {m}: {fmt(c2['limits'][m])}" for m in ALL_MODELS))
        (HERE / "echo_search_v2.json").write_text(json.dumps(out, indent=1))
