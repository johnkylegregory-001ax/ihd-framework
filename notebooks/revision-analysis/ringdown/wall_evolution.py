"""Time-domain response of a Schwarzschild black hole with a reflecting layer near the horizon.

Evolves the l = 2 Regge-Wheeler equation  psi_tt - psi_xx + V psi = 0  (units M = 1) from an
ingoing Gaussian pulse, with the layer as the left boundary at x = x_w:

    outgoing part = kernel * ingoing part,   kernel(omega) = r0 / (1 - i omega tau),

which is frequency-independent reflection for tau = 0 and the Revision 14.7 single-pole
memory kernel otherwise.  r0 = 0 is the black hole.

The questions are those of Revision 14.8 section 3-4: what the waveform contains, and when.

Run with:  uv run python wall_evolution.py
"""

import json
from pathlib import Path

import numpy as np
from scipy.optimize import curve_fit
from scipy.ndimage import maximum_filter1d
from scipy.special import lambertw

HERE = Path(__file__).parent
DX = 0.05
DT = DX / 2.0
X_RIGHT = 320.0
X_OBS = 50.0
X_PULSE, W_PULSE = 20.0, 1.0
T_END = 480.0
X_PEAK = 1.61                      # tortoise position of the top of the potential barrier
W_GR = 0.37367168 - 0.08896232j
# The discrete absorbing boundary reflects about 1e-4 of what reaches it.  The black-hole
# reference therefore has its boundary so deep that this cannot return before T_END.
X_ABSORB = -(T_END - X_PULSE - X_OBS) / 2.0 - 10.0


def potential(x, bump=None, parity="odd"):
    """Regge-Wheeler (odd) or Zerilli (even) potential for l = 2, plus an optional Gaussian bump."""
    u = lambertw(np.exp((x - 2.0) / 2.0)).real
    r, f = 2.0 * (1.0 + u), u / (1.0 + u)
    if parity == "odd":
        v = f * (6.0 / r**2 - 6.0 / r**3)
    else:
        v = f * 2.0 * (12.0 * r**3 + 12.0 * r**2 + 18.0 * r + 9.0) / (r**3 * (2.0 * r + 3.0) ** 2)
    if bump is not None:
        amp, centre, width = bump
        v = v + amp * np.exp(-0.5 * ((x - centre) / width) ** 2)
    return v


def evolve(x_w, r0=0.0, tau=0.0, bump=None, films=(), parity="odd", probe=None, inject=None):
    """Signal at X_OBS.  Returns (t, psi), or (t, psi, psi at x = probe) when probe is given.

    inject: a function of time giving the derivative of an outgoing wave sent in through the left
    boundary.  When given, there is no initial pulse.

    films: (depth, y0, tau) triples.  A film is a thin viscous sheet at x = -depth with shear
    viscosity y0 / (1 - i omega tau) in units of the black-hole value.  In the even-parity
    variable it is a friction term,  psi_tt - psi_xx + V psi + sum_j delta(x - x_j) [y_j * psi_t] = 0,
    which gives the junction condition [psi'] = -i omega y psi.
    """
    x = np.arange(x_w, X_RIGHT + DX / 2, DX)
    v = potential(x, bump, parity)
    pulse = lambda y: np.exp(-0.5 * ((y - X_PULSE) / W_PULSE) ** 2)
    cur, old = pulse(x), pulse(x - DT)             # ingoing: psi = F(t + x)
    if inject is not None:
        cur, old = np.zeros_like(x), np.zeros_like(x)
    i_obs = int(round((X_OBS - x_w) / DX))
    n_steps = int(T_END / DT)
    out = np.empty(n_steps)
    i_probe = None if probe is None else int(round((probe - x_w) / DX))
    rec = np.empty(n_steps) if probe is not None else None
    lam2 = (DT / DX) ** 2
    alpha, beta = 1 / (4 * DT) + 1 / (4 * DX), 1 / (4 * DT) - 1 / (4 * DX)
    g_prev = l_prev = 0.0
    film_i = [int(round((-d - x_w) / DX)) for d, _, _ in films]
    film_q = [0.0] * len(films)
    for n in range(n_steps):
        new = np.empty_like(cur)
        new[1:-1] = 2 * cur[1:-1] - old[1:-1] + lam2 * (cur[2:] - 2 * cur[1:-1] + cur[:-2]) - DT**2 * v[1:-1] * cur[1:-1]
        new[-1] = 0.0
        for j, (i, (_, y0, ftau)) in enumerate(zip(film_i, films)):
            if ftau == 0.0:                         # centred friction, implicit in the new value
                gam = y0 * DT / (2 * DX)
                new[i] = (new[i] + gam * old[i]) / (1.0 + gam)
            else:                                   # force with exponential memory, updated exactly
                new[i] -= DT**2 / DX * film_q[j]
                decay = np.exp(-DT / ftau)
                film_q[j] = decay * film_q[j] + y0 * (1.0 - decay) * (new[i] - cur[i]) / DT
        # layer: with T, X the time and space derivatives centred on the first half-cell,
        # outgoing part g = (T - X)/2 and ingoing part l = (T + X)/2, both linear in new[0]
        a0 = (-cur[0] + new[1] - cur[1]) / (2 * DT)
        b0 = (new[1] + cur[1] - cur[0]) / (2 * DX)
        g_c, l_c = (a0 - b0) / 2, (a0 + b0) / 2
        if tau == 0.0:
            src = 0.0 if inject is None else inject((n + 0.5) * DT)
            new[0] = (r0 * l_c + src - g_c) / (alpha - r0 * beta)
        else:                                       # tau g' + g = r0 l, Crank-Nicolson
            k = tau / DT
            rhs = (k - 0.5) * g_prev + 0.5 * r0 * l_prev
            new[0] = (rhs - (k + 0.5) * g_c + 0.5 * r0 * l_c) / ((k + 0.5) * alpha - 0.5 * r0 * beta)
            g_prev, l_prev = g_c + alpha * new[0], l_c + beta * new[0]
        old, cur = cur, new
        out[n] = cur[i_obs]
        if rec is not None:
            rec[n] = cur[i_probe]
    t = DT * np.arange(1, n_steps + 1)
    return (t, out) if rec is None else (t, out, rec)


def envelope(y):
    """Running maximum of |y| over one ringdown period.

    (A Hilbert-transform envelope is not usable here: the transform of a burst has a 1/t tail
    that swamps the late signal.)
    """
    return maximum_filter1d(np.abs(y), size=int(2 * np.pi / W_GR.real / DT))


def fit_mode(t, psi, t0, t1, guess=W_GR):
    """Least-squares fit of one damped sinusoid on [t0, t1]; returns the complex frequency."""
    m = (t >= t0) & (t <= t1)
    tt = t[m] - t0
    model = lambda s, a, b, wr, wi: np.exp(wi * s) * (a * np.cos(wr * s) + b * np.sin(wr * s))
    p, _ = curve_fit(model, tt, psi[m], p0=[psi[m][0], 0.0, guess.real, guess.imag], maxfev=20000)
    return p[2] + 1j * p[3]


if __name__ == "__main__":
    out = {"grid": {"dx": DX, "dt": DT, "observer": X_OBS, "pulse_centre": X_PULSE, "pulse_width": W_PULSE}}
    t, gr = evolve(X_ABSORB)
    i_pk = int(np.argmax(np.abs(gr)))
    t_pk, a_pk = t[i_pk], abs(gr[i_pk])
    w_fit = fit_mode(t, gr, t_pk + 30, t_pk + 90)
    print(f"Black hole: peak at t = {t_pk:.1f}; fitted ringdown {w_fit.real:.5f}{w_fit.imag:+.5f}i  (exact {W_GR.real:.5f}{W_GR.imag:+.5f}i)")
    out["black_hole"] = {"t_peak": t_pk, "fitted_omega": [w_fit.real, w_fit.imag]}
    waves = {"black_hole": gr}

    print("\n1. Reflecting layer, local reflectivity 0.05, at depth d below x = 0")
    print("   depth   echo onset after the direct light-travel time   size / primary peak   change before light can return")
    direct = X_PULSE + X_OBS                                  # in to x = 0 and out to the observer
    rows = []
    for depth in (10.0, 20.0, 40.0, 80.0):
        _, w = evolve(-depth, r0=0.05)
        _, same = evolve(-depth)                               # absorbing boundary at the same place
        diff = np.abs(w - gr) / a_pk
        t_echo = t[np.argmax(diff > 0.01 * diff.max())]
        early = np.abs(w - same)[t < direct + 2 * depth - 8 * W_PULSE].max() / a_pk
        rows.append({"depth": depth, "echo_onset_after_direct": float(t_echo - direct), "echo_over_primary": float(diff.max()),
                     "max_change_before_light_return": float(early)})
        waves[f"layer_depth_{depth:.0f}"] = w
        print(f"   {depth:5.0f}   {t_echo - direct:10.1f}  (2d = {2 * depth:4.0f})                        {diff.max():.4f}                {early:.1e}")
    out["layers"] = rows

    print("\n2. Memory kernel r0 / (1 - i omega tau) at depth 10: is there a slow exponential?")
    print("   r0     tau    e-folding time of the late difference from GR   largest slow e^{-t/tau} term allowed / primary peak")
    rows = []
    t_ret = direct + 20.0
    for r0, tau in ((0.10, 0.0), (0.05, 20.0), (0.10, 20.0), (0.10, 40.0)):
        _, w = evolve(-10.0, r0=r0, tau=tau)
        env = envelope(w - gr) / a_pk
        m = (t > t_ret + 60) & (t < t_ret + 200)
        efold = -1.0 / np.polyfit(t[m], np.log(env[m]), 1)[0]
        late = (t > t_ret + 60) & (t < T_END - 20)
        bound = float((env[late] * np.exp((t[late] - t_ret) / tau)).min()) if tau else None
        rows.append({"r0": r0, "tau": tau, "late_efolding_time": float(efold), "slow_term_bound_at_return": bound})
        waves[f"memory_r{r0}_tau{tau:.0f}"] = w
        print(f"   {r0:.2f}   {tau:4.0f}   {efold:10.2f}                                     " + ("-" if bound is None else f"{bound:.1e}"))
    out["memory_tail"] = rows

    print("\n3. Smooth self-energy near the barrier instead of a layer: Gaussian bump, centre x = -2, width 2")
    from layer import pq, qnm as qnm_exact, secant
    w0 = qnm_exact("odd")
    rows = []
    for amp in (0.002, 0.005):
        _, w = evolve(X_ABSORB, bump=(amp, -2.0, 2.0))
        fitted = fit_mode(t, w, t_pk + 30, t_pk + 90)
        prof = lambda x: amp * np.exp(-0.5 * ((x + 2.0) / 2.0) ** 2)
        exact = secant(lambda om: pq(om, "odd", extra=prof)[0], w0, tol=1e-11)
        rows.append({"amplitude": amp, "fitted_shift": [(fitted - w_fit).real, (fitted - w_fit).imag],
                     "mode_shift": [(exact - w0).real, (exact - w0).imag]})
        waves[f"bump_{amp}"] = w
        print(f"   amplitude {amp}: shift fitted to the waveform {fitted - w_fit:.5f}   from the mode equation {exact - w0:.5f}")
    out["smooth_profile"] = rows

    np.savez_compressed(HERE / "wall_evolution_waves.npz", t=t, **waves)
    out["t_peak"] = t_pk
    (HERE / "wall_evolution.json").write_text(json.dumps(out, indent=1))
