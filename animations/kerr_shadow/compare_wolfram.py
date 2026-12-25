"""Compare trace.py with the independent Wolfram integration of the same rays (check.wls, check_wolfram.csv).

Run with:  wolframscript -file check.wls  &&  uv run python compare_wolfram.py
"""

from pathlib import Path

import numpy as np

import trace

rows = np.array([[float(v.strip('"').split("`")[0]) for v in line.split(",")] for line in (Path(__file__).parent / "check_wolfram.csv").read_text().split()])
kind, th1, ph1, *_ = trace.trace(rows[:, 0], rows[:, 1], eps=0.01)
worst = 0.0
print("   x       y      Wolfram (polar, azimuth)     trace.py (polar, azimuth)     apart")
for (x, y, tw, pw), k, t, p in zip(rows, kind, np.degrees(th1), np.degrees(ph1) % 360):
    if tw < 0 or k != 0:
        print(f"{x:6.3f} {y:6.3f}   " + ("horizon" if tw < 0 else "sky").ljust(27) + ("horizon" if k == 1 else "sky"))
        assert (tw < 0) == (k == 1)
        continue
    apart = np.degrees(np.arccos(np.clip(np.cos(np.radians(tw)) * np.cos(np.radians(t)) + np.sin(np.radians(tw)) * np.sin(np.radians(t)) * np.cos(np.radians(pw - p)), -1, 1)))
    worst = max(worst, apart)
    print(f"{x:6.3f} {y:6.3f}   {tw:10.5f} {pw:10.5f}      {t:10.5f} {p:10.5f}      {apart:.1e} deg")
print(f"largest difference {worst:.1e} deg")
