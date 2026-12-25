import csv, numpy as np
from haldane_wu import haldane_wu_occupation
rows=list(csv.DictReader(open('outputs/mathematica/JWL_M02/JWL_M02_corridor_smoke_grid.csv')))
print("S4 -- Mathematica JWL_M02 grid vs Python haldane_wu_occupation")
print(f"{'x':>6} {'g':>6} {'n (Mathematica)':>22} {'n (Python)':>22} {'rel diff':>12}")
print("-"*74)
worst=0.0
for r in rows:
    x=float(r['x']); g=float(r['g']); nm=float(r['n'])
    npy=float(haldane_wu_occupation(np.array([x]), 1.0, 0.0, g=g)[0])
    d=abs(npy-nm)/abs(nm); worst=max(worst,d)
    print(f"{x:>6} {g:>6} {nm:>22.16f} {npy:>22.16f} {d:>12.2e}")
print("-"*74)
print(f"worst relative disagreement between the two implementations: {worst:.3e}")
