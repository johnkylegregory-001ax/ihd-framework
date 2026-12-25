"""Third echo search: the cells law, which has no free number.  Contract: ECHO_SEARCH_CONTRACT_V3.md.

The machinery of echo_search_v2.py is used unchanged (reference-time fit, statistic, background, added
echoes, combination).  Only the template differs:

    film j sits at height 2^j Planck lengths above the horizon, j = 1 ... 24, with strength 4^-j;
    behind it is the floor, which absorbs everything.

The stack is anchored at the floor, so it does not depend on where the corpus's band ends.  The one
number scanned is an amplitude scale s on the predicted echo (s = 1 is the prediction); it stands for
the share of the signal that came up through the barrier (MICROSCOPIC_SPECTRUM_AND_OPEN_ITEMS.md section 7).

Run with:  uv run python echo_search_v3.py [--simulate]
"""

import json
import pickle
import sys
from pathlib import Path

import numpy as np

import echo_model as em
import echo_search_v2 as v2
from film_depth import bit_depth, floor_bit
from film_stack import stack_reflectivity

HERE = Path(__file__).parent
N_CELL_FILMS = 24
S_GRID = (0.25, 0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.8)
SEED = 20261012


class CellsTemplates(v2.Templates):
    """Templates of the second search with the film stack replaced by the cells law."""

    def __init__(self, ev):
        super().__init__(ev)
        rem = self.rem
        step = np.log(2.0) / rem.kappa
        d_floor = bit_depth(rem.spin, floor_bit(rem.spin, rem.mass))
        self.films = [(d_floor - j * step, 4.0 ** -j, 0.0) for j in range(1, N_CELL_FILMS + 1)]
        self.delay = 2 * (d_floor - step) * rem.unit
        self.window = self.delay * np.hypot(ev["mass_error_fraction"], v2.SPIN_ERROR) + v2.REFERENCE_SLACK
        self.end = 3.3 * self.delay
        t = em.T_AXIS * rem.unit
        taper = np.clip((t - (self.delay - 0.030)) / 0.005, 0, 1) * np.clip((self.end - t) / 0.02, 0, 1)
        self.taper = np.sin(0.5 * np.pi * taper) ** 2
        self._echo = {}

    def echo(self, scale, model="peak"):
        key = (scale, model)
        if key not in self._echo:
            rem = self.rem
            start, corot = (model.split("_")[0], True) if model.endswith("_corotating") else (model, False)
            w = em.OMEGA[rem.band]
            rho = stack_reflectivity((w - rem.m_omega_h).astype(complex), self.films) * rem.sqrt_g(w) * rem.parity(w)
            round_trip = rho * rem.r_bh(w)
            transfer = np.zeros(em.N, dtype=complex)
            transfer[rem.band] = round_trip / (1.0 - round_trip) * ((w > rem.m_omega_h) if corot else 1.0)
            e = scale * np.fft.ifft(transfer * np.fft.fft(rem.source(start))) * self.taper
            self._echo[key] = rem.in_seconds(e, t_min=self.delay - 0.035, t_max=self.end)
        return self._echo[key]


# The second search's functions read these names from their own module.
v2.Templates = CellsTemplates
v2.Y0_SEARCH = 1.0
v2.Y0_GRID = S_GRID


def summary(r):
    eff = lambda m, s: float(np.mean(r["inj"][(m, s)] > r["stat"]))
    return {"p_value": r["p_value"], "on_source_snr": float(np.sqrt(r["stat"])), "delay_ms": r["delay_ms"], "window_ms": r["window_ms"],
            "background_snr_quantiles": {q: float(np.sqrt(np.quantile(r["bg"], float(q)))) for q in ("0.5", "0.9", "0.99")},
            "n_background": int(len(r["bg"])), "fit": r["fit"], "single_on": r["single_on"], "noise_median": r["noise_median"],
            "expected_snr_at_prediction": {m: r["expected"][(m, 1.0)] for m in v2.ALL_MODELS},
            "fraction_of_predicted_echoes_above_on_source": {m: eff(m, 1.0) for m in v2.ALL_MODELS},
            "scale_limit_90": r["limits"],
            "efficiency": {f"{m} {s}": eff(m, s) for m in v2.ALL_MODELS for s in S_GRID}}


def report(r):
    q = np.sqrt(np.quantile(r["bg"], [0.5, 0.9, 0.99]))
    print(f"{r['name']}: onset {r['delay_ms']:.1f} +- {r['window_ms']:.1f} ms; fitted SNR " + ", ".join(f"{k} {v['snr']:.1f}" for k, v in r["fit"].items()))
    print(f"   on-source {np.sqrt(r['stat']):.2f}; background median {q[0]:.2f}, 90% {q[1]:.2f}, 99% {q[2]:.2f}; p = {r['p_value']:.3f};"
          f" noise median {r['noise_median']:.3f}")
    print("   predicted echo (s = 1): expected SNR " + ", ".join(f"{m} {r['expected'][(m, 1.0)]:.2f}" for m in v2.ALL_MODELS))
    print("   share of added predicted echoes above on-source: " + ", ".join(f"{m} {np.mean(r['inj'][(m, 1.0)] > r['stat']):.2f}" for m in v2.ALL_MODELS))
    print("   90% limit on the scale s: " + ", ".join(f"{m} {'above 2.8' if r['limits'][m] is None else format(r['limits'][m], '.2f')}" for m in v2.ALL_MODELS))


def combined(results, rng):
    c = v2.combine(results, rng)
    w = np.array([r["mu"] ** 2 for r in results])
    on = float(sum(wi * r["stat"] for wi, r in zip(w, results)))
    eff = {m: float(np.mean(sum(wi * rng.choice(r["inj"][(m, 1.0)], size=v2.N_DRAW) for wi, r in zip(w, results)) > on)) for m in v2.ALL_MODELS}
    return {"weights": c["weights"], "p_value": c["p_value"], "scale_limit_90": c["limits"], "fraction_of_predicted_echoes_above_on_source": eff}


def show_combined(label, c, names):
    print(f"{label}: weights " + ", ".join(f"{n.split('_')[0]} {x:.2f}" for n, x in zip(names, c["weights"])))
    print(f"   p = {c['p_value']:.4f}; share of predicted echoes above on-source: "
          + ", ".join(f"{m} {v:.3f}" for m, v in c["fraction_of_predicted_echoes_above_on_source"].items()))
    print("   90% limit on the scale s: " + ", ".join(f"{m} {'above 2.8' if v is None else format(v, '.2f')}" for m, v in c["scale_limit_90"].items()))


if __name__ == "__main__":
    events = json.loads((HERE / "echo_events.json").read_text())
    if "--simulate" in sys.argv:
        rng = np.random.default_rng(SEED)
        ev = events[0]
        out = {}
        for label, scale in (("no echo", None), ("predicted echo, s = 1", 1.0), ("half the predicted echo, s = 0.5", 0.5)):
            print(f"--- simulated, {label}")
            r = v2.run_event(ev, v2.simulate(ev, rng, scale), ["H1", "L1"], rng, quiet=True)
            report(r)
            out[label] = summary(r)
        trio = [v2.run_event(ev, v2.simulate(ev, rng, 1.0, snr_fit=s), ["H1", "L1"], rng, quiet=True) for s in (30.0, 12.0, 12.0)]
        c = combined(trio, rng)
        show_combined("--- three simulated events with the predicted echo (fit SNR 30, 12, 12); single p-values "
                      + ", ".join(f"{r['p_value']:.3f}" for r in trio), c, [ev["name"]] * 3)
        out["combination"] = c
        (HERE / "echo_search_v3_simulated.json").write_text(json.dumps(out, indent=1))
    else:
        results, out = [], {"events": {}}
        for i_ev, ev in enumerate(events):
            cache = v2.DATA / f"v3_{ev['name']}.pkl"
            if cache.exists():
                r = pickle.loads(cache.read_bytes())
                names = list(r["fit"])
            else:
                dets, names = v2.load_event(ev)
                if not dets:
                    print(f"{ev['name']}: no usable data")
                    continue
                r = v2.run_event(ev, dets, names, np.random.default_rng([SEED, i_ev]), quiet=True)
                cache.write_bytes(pickle.dumps(r))
                del dets
            report(r)
            results.append(r)
            out["events"][ev["name"]] = summary(r) | {"detectors": names, "series_ms": r["series"][0].tolist(), "series_snr": r["series"][1].tolist()}
            sys.stdout.flush()
        rng = np.random.default_rng(SEED)
        c = combined(results, rng)
        out["combined"] = c | {"events": [r["name"] for r in results]}
        show_combined("Combined", c, [r["name"] for r in results])
        rest = [r for r in results if not r["name"].startswith("GW250114")]
        if rest and len(rest) < len(results):
            c2 = combined(rest, rng)
            out["combined_without_GW250114"] = c2 | {"events": [r["name"] for r in rest]}
            show_combined("Without GW250114", c2, [r["name"] for r in rest])
        (HERE / "echo_search_v3.json").write_text(json.dumps(out, indent=1))
