"""The horizon leaf as a stack of thin viscous films.

Near the horizon the potential is negligible and both parity master functions obey
psi'' + k^2 psi = 0 in the tortoise coordinate (k = omega, or omega - m Omega_H with spin).
Write psi = A e^{-ikx} + B e^{+ikx}; the local reflection coefficient is rho(x) = (B/A) e^{2ikx}.

A film at depth d (x = -d) is a sheet at rest in the static frame with shear viscosity
y(k) = y0 / (1 - i k tau), in units of the black-hole value 1/16 pi G.  Its junction conditions:

    even parity:  psi continuous,   psi' jumps by  -i k y psi     (admittances add:  Y -> Y + y)
    odd parity:   psi' continuous,  psi  jumps by  -y psi'/(i k)  (impedances add:   Z -> Z + y)

with Y = (1 - rho)/(1 + rho) = 1/Z.  Behind the last film is the horizon, rho = 0.  A single film
gives rho = -y/(2+y) (even) and +y/(2+y) (odd), the membrane result for viscosity 1 + y.

Run with:  uv run python film_stack.py
"""

import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent


def stack_reflectivity(k, films, parity="even"):
    """Reflection coefficient of the stack, phases referred to x = 0.

    films: (depth, y0, tau) triples.  k may be an array and may be complex.
    """
    films = sorted(films, key=lambda f: f[0])
    rho = np.zeros_like(np.asarray(k, dtype=complex))
    for i in range(len(films) - 1, -1, -1):
        depth, y0, tau = films[i]
        y = y0 / (1.0 - 1j * k * tau)
        if parity == "even":
            adm = (1.0 - rho) / (1.0 + rho) + y
            rho = (1.0 - adm) / (1.0 + adm)
        else:
            imp = (1.0 + rho) / (1.0 - rho) + y
            rho = (imp - 1.0) / (imp + 1.0)
        rho = rho * np.exp(2j * k * (depth - (films[i - 1][0] if i > 0 else 0.0)))
    return rho


def structure_factor(k, films):
    """S(k) = sum_j y_j(k) e^{2ik(d_j - d_1)}: the weak-film reflectivity is -/+ S/2 (even/odd)."""
    films = sorted(films, key=lambda f: f[0])
    return sum(y0 / (1.0 - 1j * k * tau) * np.exp(2j * k * (d - films[0][0])) for d, y0, tau in films)


def periodic(first, spacing, n, y0, tau=0.0):
    return [(first + spacing * j, y0, tau) for j in range(n)]


def geometric(first, spacing, n, y0, ratio, tau=0.0):
    return [(first + spacing * j, y0 * ratio**j, tau) for j in range(n)]


# the three stacks used for illustration; depths in GM/c^3
EXAMPLES = {
    "one film": [(40.0, 0.30, 0.0)],
    "six equal films, spacing 8": periodic(40.0, 8.0, 6, 0.05),
    "eight films fading with depth, spacing 4": geometric(40.0, 4.0, 8, 0.12, 0.7),
}

if __name__ == "__main__":
    out = {}
    k = np.linspace(0.01, 1.2, 2400)

    print("1. Checks of the stack rule")
    y = 0.2
    single = stack_reflectivity(k, [(10.0, y, 0.0)])
    c1 = np.abs(single - (-y / (2 + y)) * np.exp(2j * k * 10.0)).max()
    two = stack_reflectivity(k, [(10.0, 0.07, 0.0), (10.0, 0.13, 0.0)])
    c2 = np.abs(two - single).max()
    odd = stack_reflectivity(k, [(10.0, y, 0.0)], "odd")
    c3 = np.abs(odd + single).max()
    n_f, a = 6, 8.0
    bragg = stack_reflectivity(np.array([np.pi / a, 2 * np.pi / a]), periodic(0.0, a, n_f, 0.05))
    c4 = np.abs(bragg - (-n_f * 0.05 / (2 + n_f * 0.05))).max()
    weak = geometric(0.0, 4.0, 8, 1e-4, 0.7)
    c5 = np.abs(stack_reflectivity(k, weak) + structure_factor(k, weak) / 2).max() / 1e-4
    rng = np.random.default_rng(1)
    worst = 0.0
    for _ in range(200):
        films = [(rng.uniform(0, 60), rng.uniform(0, 3), rng.uniform(0, 30)) for _ in range(rng.integers(1, 9))]
        for par in ("even", "odd"):
            worst = max(worst, np.abs(stack_reflectivity(k, films, par)).max())
    print(f"   one film gives -y/(2+y) e^(2ikd):                 {c1:.1e}")
    print(f"   two films at one depth act as their sum:           {c2:.1e}")
    print(f"   odd parity is minus even parity for one film:      {c3:.1e}")
    print(f"   N equal films at k a = n pi act as one of N y:     {c4:.1e}")
    print(f"   weak films: rho = -S/2, error relative to y:       {c5:.1e}")
    print(f"   passivity: largest |rho| over 200 random stacks:   {worst:.6f}")
    out["checks"] = {"single_film": c1, "coincident_films_add": c2, "odd_is_minus_even": c3, "bragg_peak": c4,
                     "born_limit_relative": c5, "largest_abs_rho_random_passive": worst}

    print("\n2. A fading stack and the single-pole memory kernel")
    print("   y_j = y0 p^j at spacing a, p = e^(-2a/tau).  Exact: S = y0 / (1 - p e^(2ika)).  As a -> 0: y0 (tau/2a) / (1 - i k tau)")
    tau, rows = 6.0, []
    kk = np.array([0.1, 0.3737, 0.6])
    for a in (4.0, 1.0, 0.25, 0.05):
        p_ = np.exp(-2 * a / tau)
        films = geometric(0.0, a, int(400 / a), 1.0, p_)
        exact = np.abs(structure_factor(kk, films) * (1 - p_ * np.exp(2j * kk * a)) - 1.0).max()
        kernel = np.abs(structure_factor(kk, films) / (tau / (2 * a)) * (1 - 1j * kk * tau) - 1.0).max()
        rows.append({"spacing": a, "closed_form_error": float(exact), "difference_from_kernel": float(kernel)})
        print(f"   spacing {a:5.2f}: closed form holds to {exact:.1e};  difference from the kernel {kernel:.3f}")
    out["debye_limit"] = {"tau": tau, "rows": rows}
    a, p_ = 4.0, 0.7
    print(f"   at finite spacing the kernel has a ladder of poles, k = n pi/a - i ln(1/p)/(2a):"
          f" for a = {a}, p = {p_}: {np.pi / a:.4f} n - {np.log(1 / p_) / (2 * a):.4f} i")
    out["pole_ladder_example"] = {"spacing": a, "ratio": p_, "real_step": np.pi / a, "imag": -np.log(1 / p_) / (2 * a)}

    print("\n3. The illustration stacks (even parity): |rho| at the ringdown frequencies and at its peak")
    modes = {"220": 0.37367, "330": 0.59944, "440": 0.80918}
    out["examples"] = {}
    for name, films in EXAMPLES.items():
        r = np.abs(stack_reflectivity(k, films))
        at = {m: float(np.abs(stack_reflectivity(np.array([w]), films))[0]) for m, w in modes.items()}
        out["examples"][name] = {"films": films, "at_modes": at, "max": float(r.max()), "k_of_max": float(k[r.argmax()]),
                                 "total_viscosity": float(sum(f[1] for f in films))}
        print(f"   {name:42s} sum y = {sum(f[1] for f in films):.3f}   " + "  ".join(f"{m}: {v:.3f}" for m, v in at.items())
              + f"   max {r.max():.3f} at M omega = {k[r.argmax()]:.3f}")

    print("\n4. Time-domain film against the stack rule (flat space, pulse reflected by a stack with memory)")
    import wall_evolution as we
    saved = we.potential
    we.potential = lambda x, bump=None, parity="odd": np.zeros_like(x)
    films = [(10.0, 0.25, 0.0), (16.0, 0.4, 5.0), (25.0, 0.15, 0.0)]
    t, sig = we.evolve(-60.0, films=films)
    we.potential = saved
    # incident wave at x = 0 is F(t) = pulse(t); reflected wave at the observer is delayed by X_OBS
    n = len(t)
    inc = np.exp(-0.5 * ((t - we.X_PULSE) / we.W_PULSE) ** 2)
    omega = -2 * np.pi * np.fft.fftfreq(n, we.DT)        # e^{-i omega t} convention
    refl = stack_reflectivity(np.where(omega == 0, 1e-12, omega), films)
    pred = np.real(np.fft.ifft(np.fft.fft(inc) * refl))
    pred = np.interp(t - we.X_OBS, t, pred, left=0.0)
    m = (t > 60) & (t < 250)
    err = np.abs(sig - pred)[m].max() / np.abs(pred[m]).max()
    print(f"   largest difference between the evolved and predicted reflected signal: {err:.1e} of its peak")
    out["time_domain_check"] = float(err)

    print("\n5. Echoes from the illustration stacks (Zerilli equation, even parity)")
    t, bh = we.evolve(we.X_ABSORB, parity="even")
    a_pk = np.abs(bh).max()
    direct = we.X_PULSE + we.X_OBS
    waves = {"t": t, "black_hole": bh}
    out["echoes"] = {}
    print("   stack                                      first echo onset   largest echo / primary peak   change before light returns")
    for name, films in EXAMPLES.items():
        _, w = we.evolve(we.X_ABSORB, films=films, parity="even")
        diff = np.abs(w - bh) / a_pk
        onset = t[np.argmax(diff > 0.01 * diff.max())] - direct
        early = float(diff[t < direct + 2 * min(f[0] for f in films) - 8 * we.W_PULSE].max())
        waves[name.replace(" ", "_").replace(",", "")] = w
        out["echoes"][name] = {"onset_after_direct": float(onset), "largest_over_primary": float(diff.max()),
                               "max_change_before_light_return": early}
        print(f"   {name:42s} {onset:8.1f}             {diff.max():.4f}                      {early:.1e}")
    np.savez_compressed(HERE / "film_stack_waves.npz", **waves)
    (HERE / "film_stack.json").write_text(json.dumps(out, indent=1))
