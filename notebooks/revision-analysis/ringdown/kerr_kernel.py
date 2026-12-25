"""Transfer coefficients of the Kerr barrier for any remnant spin (l = m = 2), cached per spin.

Same quantities as kerr_transfer.py computes for spin 0.68, without the pieces that belong to the
ringdown stand-in:

    r_bh     what the barrier sends back down, per unit outgoing amplitude (Sasaki-Nakamura convention)
    sqrt_g   converts an energy reflectivity into that convention
    parity   the even-parity factor of the membrane boundary condition
    greybody the fraction of the energy that crosses the barrier

With these, a wave that leaves the region inside the barrier and is seen at infinity as Z(omega)
returns from a reflector of reflectivity rho as echoes

    rho R_bh / (1 - rho R_bh) x Z(omega),

because the same up-going wave that sends Z to infinity sends R_bh / T x Z back to the horizon
(the relation used by Ma et al. 2022 to obtain the horizon-going wave from numerical relativity).

Run with:  uv run python kerr_kernel.py 0.66 0.68 0.70 0.72
"""

import json
import sys
import time
from pathlib import Path

import numpy as np

import kerr_response as kr
from kerr_greybody import greybody, starobinsky_sq
from kerr_transfer import pieces

HERE = Path(__file__).parent
CACHE = HERE / "kernels"
GRID = np.round(np.arange(0.20, 1.5001, 0.01), 4)


def compute(spin):
    w_ref, sep_ref, _ = kr._MODE(a=spin)
    rp = kr.horizon(spin)[0]
    order = np.argsort(np.abs(GRID - w_ref.real))
    store, seps = {}, {}
    for i in order:
        w = float(GRID[i])
        near = min(seps, key=lambda j: abs(GRID[j] - GRID[i])) if seps else None
        guess = sep_ref if near is None else seps[near]
        pc = pieces(spin, w, guess)
        gb, _, _ = greybody(spin, w, guess)
        seps[i] = pc["sep"]
        csq = starobinsky_sq(spin, w, pc["lam"]).real
        d_ts = np.sqrt(csq - 144.0 * w * w)
        g = gb**2 * 64 * w**6 * abs(pc["w0"]) ** 2 * abs(pc["B"]) ** 4 * abs(pc["c_out"]) ** 2 / (csq * abs(pc["c_in"]) ** 2)
        store[i] = (pc["c_in"] * pc["A"] / (pc["c_out"] * pc["B"]), np.sqrt(g), (d_ts - 12j * w) / (d_ts + 12j * w), gb)
    col = lambda j: [store[i][j] for i in range(len(GRID))]
    cplx = lambda v: {"re": np.real(v).tolist(), "im": np.imag(v).tolist()}
    return {"spin": spin, "omega": GRID.tolist(), "m_omega_h": float(kr.M_AZ * spin / (2.0 * rp)), "mode": [w_ref.real, w_ref.imag],
            "r_bh": cplx(col(0)), "sqrt_g": [float(v) for v in col(1)], "parity": cplx(col(2)), "greybody": [float(v) for v in col(3)]}


def load(spin):
    """Kernel for this spin, computed once and kept in kernels/."""
    path = CACHE / f"kernel_{spin:.2f}.json"
    if not path.exists():
        CACHE.mkdir(exist_ok=True)
        path.write_text(json.dumps(compute(round(spin, 2)), indent=1))
    return json.loads(path.read_text())


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        t0 = time.time()
        k = load(float(arg))
        print(f"spin {k['spin']}: mode {k['mode'][0]:.5f}{k['mode'][1]:+.5f}i, m Omega_H = {k['m_omega_h']:.5f}, {time.time() - t0:.0f} s")
    if "0.68" in sys.argv[1:]:
        old = json.loads((HERE / "kerr_transfer.json").read_text())["kernel"]
        new = load(0.68)
        diff = max(np.max(np.abs(np.array(old["r_bh"][p]) - np.array(new["r_bh"][p]))) for p in ("re", "im"))
        print(f"spin 0.68 against kerr_transfer.json: largest difference in r_bh {diff:.1e}, in sqrt_g {np.max(np.abs(np.array(old['sqrt_g']) - np.array(new['sqrt_g']))):.1e}")
