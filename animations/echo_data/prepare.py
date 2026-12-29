"""Data for the film "the echo against the data": GW250114's record, the cells-law echo, and what the search computes.

The third search's machinery (analysis/ringdown/echo_search_v3.py) is used unchanged on the public strain
already stored for that search.  Nothing here was used to decide any result; it re-derives the stored
numbers and keeps the curves the film draws.

Run with:  uv run python prepare.py      (writes echo_data.npz; needs about 6 GB of memory)
"""

import json
import pickle
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
RING = HERE.parents[1] / "notebooks" / "revision-analysis" / "ringdown"
sys.path.insert(0, str(RING))

import echo_search_v2 as v2  # noqa: E402
import echo_search_v3 as v3  # noqa: E402,F401  (replaces the templates of v2 by the cells law)

FS = v2.FS
SHOW_LOW, SHOW_HIGH = 60.0, 500.0     # band of the record as drawn, Hz (the search itself uses 40 to 1500 Hz)
T_SHOW = (-0.12, 0.92)                # stretch of the record kept, seconds from the fitted peak
LAGS = (-0.25, 0.60)                  # shifts of the template kept, seconds from the predicted onset


def shown(d, x_w):
    """A whitened series, cut around the event and limited to the drawn band."""
    n_pad = 2 * FS
    k = np.arange(int(T_SHOW[0] * FS) - n_pad, int(T_SHOW[1] * FS) + n_pad)
    seg = x_w[(d.n0 + k) % d.n]
    f = np.fft.rfftfreq(len(seg), 1 / FS)
    band = np.clip((f - SHOW_LOW) / 10.0, 0, 1) * np.clip((SHOW_HIGH - f) / 40.0, 0, 1)
    edge = np.sin(0.5 * np.pi * np.clip(np.minimum(np.arange(len(seg)), len(seg) - 1 - np.arange(len(seg))) / (0.5 * FS), 0, 1)) ** 2
    out = np.fft.irfft(np.fft.rfft(seg * edge) * np.sin(0.5 * np.pi * band) ** 2, len(seg))
    return out[n_pad:-n_pad]


if __name__ == "__main__":
    ev = json.loads((RING / "echo_events.json").read_text())[0]
    stored = pickle.loads((v2.DATA / f"v3_{ev['name']}.pkl").read_bytes())
    dets, names = v2.load_event(ev)
    tm = v2.Templates(ev)
    for d in dets:
        d.fit(tm.fit)
    print(f"{ev['name']}: " + ", ".join(f"{n} fitted SNR {d.snr_fit:.1f}" for n, d in zip(names, dets))
          + f"; onset {1e3 * tm.delay:.1f} +- {1e3 * tm.window:.1f} ms")

    cu, cv, ginv, pieces, single = v2.search_terms(dets, tm)
    rho2 = v2.quad(ginv, cu, cv)
    half_win = int(tm.window * FS)
    on = np.arange(-half_win, half_win + 1)
    stat = float(rho2[on].max())
    print(f"on-source {np.sqrt(stat):.3f} (stored {np.sqrt(stored['stat']):.3f})")

    lags = np.arange(int(LAGS[0] * FS), int(LAGS[1] * FS) + 1)
    half = int(max(-LAGS[0], LAGS[1]) * FS) + 2
    out = {"lag_ms": 1e3 * lags / FS, "cu": cu[lags % len(cu)], "cv": cv[lags % len(cv)], "ginv": ginv,
           "bg": np.sqrt(stored["bg"]), "stat": np.sqrt(stat), "delay_ms": 1e3 * tm.delay, "window_ms": 1e3 * tm.window,
           "t_ms": 1e3 * np.arange(int(T_SHOW[0] * FS), int(T_SHOW[1] * FS)) / FS, "names": np.array(names),
           "snr_fit": np.array([d.snr_fit for d in dets]), "show_band": np.array([SHOW_LOW, SHOW_HIGH])}
    for model in ("peak", "formation"):
        su, sv = v2.injection_response(dets, tm, pieces, 1.0, model, half)
        out[f"su_{model}"], out[f"sv_{model}"] = su[half + lags], sv[half + lags]
        expected = float(np.sqrt(v2.quad(ginv, su[half], sv[half])))
        with_echo = np.sqrt(v2.quad(ginv, cu[on] + su[half + on], cv[on] + sv[half + on]).max())
        print(f"   source from {model}: expected SNR of the prediction {expected:.2f} (stored {stored['expected'][(model, 1.0)]:.2f});"
              f" on-source value with the predicted echo added to the record {with_echo:.2f};"
              f" share of noise positions above that {np.mean(np.sqrt(stored['bg']) >= with_echo):.4f}")
    # Largest value in the whole stretch drawn, and how often noise alone gives as much in a stretch of the same length.
    # (Looked at after the search; the contract's window is the +-10.8 ms around the predicted onset only.)
    scan = np.sqrt(rho2[lags % len(rho2)])
    centres = v2.background_centres(dets, tm)
    scan_bg = np.concatenate([np.sqrt(rho2[(c[:, None] + lags[None, ::2]) % len(rho2)].max(axis=1)) for c in np.array_split(centres, 40)])
    k = int(np.argmax(scan))
    out |= {"scan_bg": scan_bg, "scan_max": scan[k], "scan_max_ms": 1e3 * (tm.delay + lags[k] / FS),
            "scan_max_single": np.array([np.sqrt(s_[lags[k] % len(s_)]) for s_ in single])}
    print(f"largest value in the stretch drawn: {scan[k]:.2f}, {out['scan_max_ms']:.1f} ms after the peak ("
          + ", ".join(f"{n} alone {x:.2f}" for n, x in zip(names, out["scan_max_single"]))
          + f"); share of {len(scan_bg)} noise stretches of the same length reaching it: {np.mean(scan_bg >= scan[k]):.3f};"
          f" share of single windows: {np.mean(np.sqrt(stored['bg']) >= scan[k]):.4f}; median largest value in a noise stretch {np.median(scan_bg):.2f}")
    for name, d in zip(names, dets):
        fr, fi = d.basis(tm.fit, d.frac)
        merger = np.roll(d.amp.real * fr - d.amp.imag * fi, d.n0)
        out[f"data_{name}"] = shown(d, d.data_w)
        out[f"merger_{name}"] = shown(d, merger)
        for model in ("peak", "formation"):
            u, _ = d.predicted(tm.echo(1.0, model))
            out[f"echo_{model}_{name}"] = shown(d, np.roll(u, d.n0))
        quiet = out[f"data_{name}"][out["t_ms"] > 120]
        print(f"   {name}: record as drawn, rms after the merger {quiet.std():.3f}; merger peak {np.abs(out[f'merger_{name}']).max():.2f};"
              f" predicted echo peak {np.abs(out[f'echo_peak_{name}']).max():.3f} (peak source), {np.abs(out[f'echo_formation_{name}']).max():.3f} (formation)")
    np.savez_compressed(HERE / "echo_data.npz", **out)
    print("wrote echo_data.npz")
