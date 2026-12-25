"""Sensitivity of the second echo search, added after the run (not part of the contract).

The contract's upper limit is the y0 at which 90% of added echoes exceed the on-source statistic.
When the on-source value happens to fall low in its background, that limit is tighter than the
search can really support (GW150914: on-source at the 6th percentile, limit at the bottom of the grid).
Here the same calculation is repeated with the on-source value replaced by the median of the
background: the limit a typical quiet outcome would give.  The larger of the two is the safer number.

Reads the per-event results kept by echo_search_v2.py in data/.

Run with:  uv run python echo_search_v2_summary.py
"""

import json
import pickle
from pathlib import Path

import numpy as np

from echo_search_v2 import ALL_MODELS, DATA, N_DRAW, SEED, Y0_GRID, fmt, upper_limit

HERE = Path(__file__).parent

if __name__ == "__main__":
    events = json.loads((HERE / "echo_events.json").read_text())
    results = [pickle.loads((DATA / f"v2_{ev['name']}.pkl").read_bytes()) for ev in events]
    out = json.loads((HERE / "echo_search_v2.json").read_text())
    print("event              percentile of on-source   limit as run (peak)   limit at the background median: formation / peak / corotating / late")
    for r in results:
        med = float(np.median(r["bg"]))
        sens = {m: upper_limit({y: float(np.mean(r["inj"][(m, y)] > med)) for y in Y0_GRID}) for m in ALL_MODELS}
        out["events"][r["name"]]["sensitivity"] = sens
        pct = 100 * float(np.mean(r["bg"] < r["stat"]))
        print(f"{r['name']:18s} {pct:5.0f}                     {fmt(r['limits']['peak']):>9s}             "
              + " / ".join(fmt(sens[m]) for m in ("formation", "peak", "peak_corotating", "late")))
    rng = np.random.default_rng([SEED, 99])
    for label, group in (("combined", results), ("combined_without_GW250114", [r for r in results if not r["name"].startswith("GW250114")])):
        w = np.array([r["mu"] ** 2 for r in group])
        draw = lambda arrs: sum(wi * rng.choice(a, size=N_DRAW) for wi, a in zip(w, arrs))
        bg = draw([r["bg"] for r in group])
        med = float(np.median(bg))
        on = float(sum(wi * r["stat"] for wi, r in zip(w, group)))
        sens = {m: upper_limit({y: float(np.mean(draw([r["inj"][(m, y)] for r in group]) > med)) for y in Y0_GRID}) for m in ALL_MODELS}
        out[label]["sensitivity"] = sens
        out[label]["on_source_percentile"] = 100 * float(np.mean(bg < on))
        print(f"{label:26s} on-source at percentile {out[label]['on_source_percentile']:.0f}; as run: "
              + " / ".join(fmt(out[label]["limits"][m]) for m in ("formation", "peak", "peak_corotating", "late"))
              + "; at the median: " + " / ".join(fmt(sens[m]) for m in ("formation", "peak", "peak_corotating", "late")))
    (HERE / "echo_search_v2.json").write_text(json.dumps(out, indent=1))
