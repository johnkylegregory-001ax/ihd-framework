"""How many simple closed forms land on the coefficient of eps_I = c L^2 u_gamma?

A fixed family of expressions is enumerated and those within the stated windows are counted.  The point is
calibration: if many forms fit, agreement with one of them is not evidence, and only a derivation can choose.

Run with:  uv run python constant_count.py
"""

import json
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.special import zeta

HERE = Path(__file__).parent
REGISTRY = (2.45858, 2.46103)          # eps_I / (L^2 u_gamma) with hbar: Rev 9 frozen and active registry (normalisation.py)
DATA = (2.52, 0.03)                    # DESI DR2 + Planck, IHD background (candidate_tests.py)

fracs = sorted({Fraction(p, q) for q in range(1, 9) for p in range(1, 33) if Fraction(p, q) <= 8})
bases = {"1": 1.0, "pi": np.pi, "pi^2": np.pi**2, "1/pi": 1 / np.pi, "sqrt(pi)": np.sqrt(np.pi), "e": np.e, "ln 2": np.log(2),
         "zeta(3)": float(zeta(3)), "golden ratio": (1 + 5**0.5) / 2, "Catalan": 0.915965594177219}
family = {}
for name, b in bases.items():
    for f in fracs:
        family[f"{f} x {name}" if name != "1" else f"{f}"] = float(f) * b
for n in range(2, 41):
    for root, label in ((2, "sqrt"), (3, "cbrt"), (4, "fourth root of ")):
        v = n ** (1 / root)
        if abs(v - round(v)) > 1e-9:
            family[f"{label}({n})"] = v

values = np.array(sorted(set(round(v, 9) for v in family.values())))
print(f"family: {len(family)} expressions, {len(values)} distinct values between {values.min():.3f} and {values.max():.1f}")
out = {"family_size": len(family)}
mid = np.mean(REGISTRY)
for label, lo, hi in (("within 0.5% of the registry", mid * 0.995, mid * 1.005), ("between the two registry values", *REGISTRY),
                      ("within 1 sigma of the data", DATA[0] - DATA[1], DATA[0] + DATA[1]), ("within 2 sigma of the data", DATA[0] - 2 * DATA[1], DATA[0] + 2 * DATA[1])):
    hits = sorted(((v, k) for k, v in family.items() if lo <= v <= hi))
    seen, uniq = set(), []
    for v, k in hits:
        if round(v, 9) not in seen:
            seen.add(round(v, 9))
            uniq.append((v, k))
    dens = len(values[(values > 2) & (values < 3)])
    print(f"{label} [{lo:.4f}, {hi:.4f}]: {len(uniq)} distinct values (the family has {dens} between 2 and 3, so {dens * (hi - lo):.1f} expected by chance)")
    print("   " + "; ".join(f"{k} = {v:.4f}" for v, k in uniq[:14]) + (" ..." if len(uniq) > 14 else ""))
    out[label] = {"count": len(uniq), "expected": float(dens * (hi - lo)), "examples": [k for _, k in uniq[:14]]}
(HERE / "constant_count.json").write_text(json.dumps(out, indent=1))
