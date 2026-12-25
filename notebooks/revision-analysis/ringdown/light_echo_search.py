"""Search of Cyg X-1's X-ray light curve for a delayed copy of itself.

The rules are fixed in LIGHT_ECHO_CONTRACT.md, committed before the data files were downloaded.

Prediction (LIGHT_AND_SOURCES.md section 6, returned_light.py): a black hole returns a fraction of
the light that falls in after a fixed delay tau.  A light curve x(t) = s(t) + f s(t - tau) has its
power spectrum multiplied by 1 + 2 f cos(2 pi nu tau) + f^2: a ripple of period 1/tau.

Method.  Average power spectrum of the binned-mode data (2 ms) in 64 s segments; a smooth model of
it (polynomial in log-log); for each trial delay the least-squares size of the ripple,

    f(tau) = sum_k r_k g_k / sum_k g_k^2 ,   r_k = P_k / P_smooth,k - 1 ,   g_k = 2 s_k cos(2 pi nu_k tau) ,

with s_k the share of the power that comes from the source and not from counting noise.  The
statistic is the largest f / sigma_f over the predicted range of delays.  Its null distribution, and
the upper limit on f, come from artificial spectra drawn about the smooth model.

Run with:  uv run python light_echo_search.py --simulate
           uv run python light_echo_search.py
"""

import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
DATA = HERE / "data" / "cygx1"
DT = 1.0 / 512.0
SEG = 64.0
N_SEG = int(SEG / DT)
BAND = (3.0, 100.0)
FIT_BAND = (2.0, 128.0)
NOISE_BAND = (180.0, 250.0)
DEGREE = 7
TAU_RANGE = (0.11, 2.6)               # predicted delays, seconds (returned_light.py: mass 19 to 23.4, spin 0.95 to 0.9999)
TAU_OFF = (3.0, 8.0)                  # where no copy is predicted; used as a check on the noise
TAU_STEP = 0.002
F_GRID = (0.002, 0.003, 0.005, 0.0075, 0.01, 0.015, 0.02, 0.03, 0.05)
N_BOOT = 400
SEED = 20261011


def read_binned(path):
    """Rows of a B_2ms_8B file: start times and counts per 1/512 s summed over energy bands and detectors."""
    from astropy.io import fits
    with fits.open(path) as hdul:
        tab = hdul[1].data
        time = np.asarray(tab["Time"], dtype=float)
        cnt = np.asarray(tab["XeCnt"]).astype(np.int64)
        spill = np.asarray(tab["Spillage"]) if "Spillage" in tab.names else np.zeros(len(time))
    cnt = cnt.reshape(len(time), -1, 2048).sum(axis=1)
    good = (spill == 0) & (cnt.sum(axis=1) > 0)
    return time[good], cnt[good]


def segments(time, cnt):
    """Unbroken 64 s stretches (16 rows of 4 s)."""
    out, start = [], 0
    for i in range(1, len(time) + 1):
        if i == len(time) or abs(time[i] - time[i - 1] - 4.0) > 1e-3:
            n = (i - start) // 16
            out += [cnt[start + 16 * j:start + 16 * (j + 1)].ravel() for j in range(n)]
            start = i
    return out


def average_spectrum(segs):
    freq = np.fft.rfftfreq(N_SEG, DT)[1:]
    total = np.zeros(len(freq))
    for c in segs:
        total += 2.0 * np.abs(np.fft.rfft(c)[1:]) ** 2 / c.sum()
    return freq, total / len(segs)


def smooth_model(freq, power):
    """Polynomial in log-log through logarithmically binned power."""
    edges = np.geomspace(FIT_BAND[0], FIT_BAND[1], 70)
    idx = np.digitize(freq, edges)
    x = np.array([np.log(freq[idx == i]).mean() for i in range(1, len(edges)) if np.any(idx == i)])
    y = np.array([np.log(power[idx == i].mean()) for i in range(1, len(edges)) if np.any(idx == i)])
    coef = np.polynomial.polynomial.polyfit(x, y, DEGREE)
    return np.exp(np.polynomial.polynomial.polyval(np.log(np.clip(freq, FIT_BAND[0], FIT_BAND[1])), coef))


_COS = {}


def ripple_scan(freq, power, n_avg, taus, noise=None):
    """f(tau), its standard error, and the pieces used."""
    smooth = smooth_model(freq, power)
    if noise is None:
        noise = power[(freq > NOISE_BAND[0]) & (freq < NOISE_BAND[1])].mean()
    m = (freq >= BAND[0]) & (freq <= BAND[1])
    share = np.clip(1.0 - noise / smooth[m], 0.0, 1.0)
    r = power[m] / smooth[m] - 1.0
    key = (len(taus), float(taus[0]), int(m.sum()))
    if key not in _COS:
        c = np.cos(2 * np.pi * np.outer(taus, freq[m]))
        _COS[key] = (c, c * c)
    c, c2 = _COS[key]
    norm = 4.0 * (c2 @ (share * share))
    f_hat = 2.0 * (c @ (share * r)) / norm
    return f_hat, 1.0 / np.sqrt(n_avg * norm), smooth, noise, share


def analyse(freq, power, n_avg, rng, label, verbose=True):
    taus = np.arange(TAU_RANGE[0], TAU_RANGE[1], TAU_STEP)
    off = np.arange(TAU_OFF[0], TAU_OFF[1], TAU_STEP)
    f_hat, sig, smooth, noise, share = ripple_scan(freq, power, n_avg, taus)
    z = f_hat / sig
    f_off, sig_off, *_ = ripple_scan(freq, power, n_avg, off)
    z_off = f_off / sig_off
    i = int(np.argmax(z))
    m = (freq >= BAND[0]) & (freq <= BAND[1])
    # artificial spectra about the smooth model: each averaged estimate is Gamma(n_avg) / n_avg
    best_null = np.empty(N_BOOT)
    for b in range(N_BOOT):
        fake = smooth * rng.gamma(n_avg, 1.0 / n_avg, size=len(freq))
        fb, sb, *_ = ripple_scan(freq, fake, n_avg, taus, noise)
        best_null[b] = (fb / sb).max()
    p_value = (1 + np.sum(best_null >= z[i])) / (1 + N_BOOT)
    eff = {}
    for f in F_GRID:
        hits = 0
        for b in range(N_BOOT // 2):
            tau0 = rng.uniform(*TAU_RANGE)
            ripple = np.ones(len(freq))
            ripple[m] = 1.0 + 2.0 * f * share * np.cos(2 * np.pi * freq[m] * tau0)
            fake = smooth * ripple * rng.gamma(n_avg, 1.0 / n_avg, size=len(freq))
            fb, sb, *_ = ripple_scan(freq, fake, n_avg, taus, noise)
            hits += (fb / sb).max() > z[i]
        eff[f] = hits / (N_BOOT // 2)
    vals = np.array([eff[f] for f in F_GRID])
    above = np.where(vals >= 0.9)[0]
    limit = None if len(above) == 0 else F_GRID[0] if above[0] == 0 else float(np.interp(0.9, [vals[above[0] - 1], vals[above[0]]], [F_GRID[above[0] - 1], F_GRID[above[0]]]))
    if verbose:
        print(f"{label}: {n_avg} segments of {SEG:.0f} s ({n_avg * SEG / 1e3:.1f} ks); counting-noise level {noise:.4f}; source share of the power"
              f" {share[0]:.3f} at {BAND[0]:.0f} Hz, {share[np.searchsorted(freq[m], 10.0)]:.3f} at 10 Hz, {share[np.searchsorted(freq[m], 30.0)]:.3f} at 30 Hz")
        print(f"   smallest detectable copy (1 sigma) at a delay of 0.25 s: {100 * sig[np.searchsorted(taus, 0.25)]:.3f}%")
        print(f"   largest ripple in the predicted range: f = {100 * f_hat[i]:.3f}% at {taus[i]:.3f} s, {z[i]:.2f} standard errors; p-value {p_value:.3f}")
        print(f"   outside the predicted range (3 to 8 s): f / sigma has mean {z_off.mean():+.2f}, spread {z_off.std():.2f} (1 expected), largest {z_off.max():.2f}")
        print("   added ripples recovered above the observed value: " + ", ".join(f"{100 * f:g}%: {eff[f]:.2f}" for f in F_GRID))
        print(f"   90% upper limit on a copy at any delay in the range: " + ("above 5%" if limit is None else f"{100 * limit:.2f}%"))
    return {"n_segments": n_avg, "noise": float(noise), "f_max": float(f_hat[i]), "tau_max": float(taus[i]), "z_max": float(z[i]), "p_value": float(p_value),
            "off_range": {"mean": float(z_off.mean()), "std": float(z_off.std()), "max": float(z_off.max())}, "efficiency": {str(f): eff[f] for f in F_GRID},
            "upper_limit": limit, "sigma_at_0.25": float(sig[np.searchsorted(taus, 0.25)]),
            "scan": {"tau": taus.tolist(), "z": z.tolist(), "f": f_hat.tolist()},
            "spectrum": {"freq": freq[::8].tolist(), "power": power.reshape(-1, 8).mean(axis=1).tolist() if len(power) % 8 == 0 else power[::8].tolist(),
                         "smooth": smooth[::8].tolist()}}


def simulate(rng, f_copy=0.0, tau=0.3, n_avg=600, rate=5000.0):
    """Counts with a Cyg X-1-like spectrum of broad components, with or without a delayed copy of the rate."""
    freq = np.fft.rfftfreq(N_SEG, DT)
    lor = lambda f0, w, rms: rms**2 * (w / np.pi) / ((freq - f0) ** 2 + w**2)
    psd = lor(0.0, 0.3, 0.20) + lor(0.0, 2.5, 0.18) + lor(0.0, 9.0, 0.10) + lor(0.0, 40.0, 0.05)     # fractional rms^2 per Hz, one-sided
    segs = []
    shift = int(round(tau / DT))
    for _ in range(n_avg):
        amp = np.sqrt(psd * N_SEG / (2 * DT))
        spec = amp * (rng.standard_normal(len(freq)) + 1j * rng.standard_normal(len(freq))) / np.sqrt(2)
        spec[0] = 0.0
        x = np.fft.irfft(spec, N_SEG)
        r = np.clip(1.0 + x, 0.0, None)
        r = r + f_copy * np.roll(r, shift)
        segs.append(rng.poisson(rate * DT * r))
    return segs


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    out = {}
    if "--simulate" in sys.argv:
        for label, f in (("simulated, no copy", 0.0), ("simulated, copy of 1% at 0.3 s", 0.01), ("simulated, copy of 2% at 0.3 s", 0.02)):
            freq, power = average_spectrum(simulate(rng, f))
            res = analyse(freq, power, 600, rng, label)
            out[label] = {k: v for k, v in res.items() if k not in ("scan", "spectrum")}
            print()
        (HERE / "light_echo_simulated.json").write_text(json.dumps(out, indent=1))
    else:
        listing = json.loads((HERE / "light_echo_files.json").read_text())
        segs = []
        for ob in listing["observations"]:
            n0 = len(segs)
            for name in ob["files"]:
                segs += segments(*read_binned(DATA / name))
            rate = np.mean([s.sum() for s in segs[n0:]]) / SEG if len(segs) > n0 else 0.0
            print(f"{ob['obs']}: {len(segs) - n0} segments, mean rate {rate:.0f} counts/s")
        freq, power = average_spectrum(segs)
        out["Cyg X-1"] = analyse(freq, power, len(segs), rng, "Cyg X-1, ten observations")
        (HERE / "light_echo_search.json").write_text(json.dumps(out, indent=1))
