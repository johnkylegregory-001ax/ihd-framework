"""Additions made after the third search was run (reads its stored results; changes none of them).

1. Limits with the on-source value replaced by the background's median ("typical"), because the on-source
   value of the loudest event fell at the 1st percentile of its background and the as-run limits then sit
   on the bottom of the grid.  The second search needed the same addition.
2. The chance that the search would have reached p < 0.05 had the prediction been true.
3. A look at the on-source value: how low it is, in each detector, and in the series around it.

Run with:  uv run python echo_search_v3_summary.py
"""

import json
import pickle
from pathlib import Path

import numpy as np

import echo_search_v3 as v3
from echo_search_v2 import ALL_MODELS, DATA, N_DRAW, upper_limit

HERE = Path(__file__).parent
events = json.loads((HERE / "echo_events.json").read_text())
results = [pickle.loads((DATA / f"v3_{ev['name']}.pkl").read_bytes()) for ev in events]
rng = np.random.default_rng(v3.SEED + 1)
out = {"events": {}}
fmt = lambda x: "above 2.8" if x is None else f"{x:.2f}"

print("Each event: percentile of the on-source value in its background; limits on s, as run and typical; power at p < 0.05")
for r in results:
    med, q95 = np.median(r["bg"]), np.quantile(r["bg"], 0.95)
    typ = {m: upper_limit({s: float(np.mean(r["inj"][(m, s)] > med)) for s in v3.S_GRID}) for m in ALL_MODELS}
    power = {m: float(np.mean(r["inj"][(m, 1.0)] > q95)) for m in ALL_MODELS}
    pct = 100 * float(np.mean(r["bg"] < r["stat"]))
    out["events"][r["name"]] = {"percentile": pct, "typical_limit": typ, "as_run_limit": r["limits"], "power_at_prediction": power}
    print(f"   {r['name']:17s} percentile {pct:5.1f}; as run " + ", ".join(fmt(r["limits"][m]) for m in ALL_MODELS)
          + "; typical " + ", ".join(fmt(typ[m]) for m in ALL_MODELS) + "; power " + ", ".join(f"{power[m]:.2f}" for m in ALL_MODELS))


def combine(rs, label):
    w = np.array([r["mu"] ** 2 for r in rs])
    draw = lambda arrs: sum(wi * rng.choice(a, size=N_DRAW) for wi, a in zip(w, arrs))
    on = float(sum(wi * r["stat"] for wi, r in zip(w, rs)))
    bg = draw([r["bg"] for r in rs])
    med, q95 = np.median(bg), np.quantile(bg, 0.95)
    inj = {(m, s): draw([r["inj"][(m, s)] for r in rs]) for m in ALL_MODELS for s in v3.S_GRID}
    res = {"percentile": 100 * float(np.mean(bg < on)),
           "typical_limit": {m: upper_limit({s: float(np.mean(inj[(m, s)] > med)) for s in v3.S_GRID}) for m in ALL_MODELS},
           "as_run_limit": {m: upper_limit({s: float(np.mean(inj[(m, s)] > on)) for s in v3.S_GRID}) for m in ALL_MODELS},
           "power_at_prediction": {m: float(np.mean(inj[(m, 1.0)] > q95)) for m in ALL_MODELS},
           "prediction_above_background_median": {m: float(np.mean(inj[(m, 1.0)] > med)) for m in ALL_MODELS},
           "typical_efficiency_at_0p25": {m: float(np.mean(inj[(m, 0.25)] > med)) for m in ALL_MODELS}}
    print(f"{label}: on-source at percentile {res['percentile']:.2f} of the combined background")
    for key in ("as_run_limit", "typical_limit"):
        print(f"   {key.replace('_', ' ')}: " + ", ".join(f"{m} {fmt(res[key][m])}" for m in ALL_MODELS))
    print("   chance of p < 0.05 had the prediction been true: " + ", ".join(f"{m} {res['power_at_prediction'][m]:.3f}" for m in ALL_MODELS))
    print("   share of predicted echoes above the background median: " + ", ".join(f"{m} {res['prediction_above_background_median'][m]:.3f}" for m in ALL_MODELS))
    return res


out["combined"] = combine(results, "All seven")
out["combined_without_GW250114"] = combine([r for r in results if not r["name"].startswith("GW250114")], "Without GW250114")
out["GW250114_alone"] = combine([r for r in results if r["name"].startswith("GW250114")], "GW250114 alone")

r = results[0]
t, s = r["series"]
near = np.abs(t) < 60
print(f"GW250114 on-source: network {np.sqrt(r['stat']):.2f}; each detector alone " + ", ".join(f"{k} {v:.2f}" for k, v in r["single_on"].items()))
print(f"   series within 60 ms of the predicted onset: smallest {s[near].min():.2f}, median {np.median(s[near]):.2f}, largest {s[near].max():.2f} at {t[near][np.argmax(s[near])]:+.1f} ms")
print(f"   whole stored series (-150 to +500 ms): median {np.median(s):.2f}, largest {s.max():.2f} at {t[np.argmax(s)]:+.1f} ms")
lows = np.array([np.mean(x["bg"] < x["stat"]) for x in results])
print(f"all seven on-source percentiles: " + ", ".join(f"{100 * v:.0f}" for v in lows) + f"; Fisher statistic for 'too low' {-2 * np.sum(np.log(np.maximum(lows, 1e-4))):.1f} on 14 degrees of freedom")
(HERE / "echo_search_v3_summary.json").write_text(json.dumps(out, indent=1))
