"""Light rays round the spinning remnant, traced back from a camera: which part of the sky each pixel shows.

Geometry: Kerr, spin a, in units GM/c^2 = 1, Boyer-Lindquist coordinates.  A ray has energy 1, angular
momentum L about the spin axis and Carter's constant Q.  With Mino's parameter (d lambda = d tau / Sigma)
the null rays are the flow of

    H = (1/2) [ Delta p_r^2 + p_th^2 - P^2 / Delta + (L - a sin^2 th)^2 / sin^2 th ],   P = r^2 + a^2 - a L,

on H = 0, which gives the five equations in `deriv`.  The camera is an observer at rest with respect to the
local space (zero angular momentum) at radius R_CAM; a pixel at tangent-plane position (x, y), x to the
right and y up with the spin axis up, is the ray arriving from the direction -r + x phi - y theta.

Each ray is followed backwards.  It ends in one of two ways:

    sky       it reaches large radius; its direction there is the point of the sky the pixel shows;
    horizon   it reaches the horizon.  In general relativity the pixel is black.

For the second kind the ray is also continued as the film stack would continue it.  A film is a uniform
sheet turning with the horizon (LIGHT_AND_SOURCES.md section 3: a resistive sheet), so it returns a wave
with the same energy and the same L, and with its momentum across the sheet reversed.  The sheet lies at a
fixed height above the horizon, which is the surface r = r_+ + c / Sigma_+(theta), Sigma_+ = r_+^2 + a^2 cos^2 theta,
not a surface of fixed r.  Reflection off it reverses p_r and changes p_theta by

    - (1 - Omega_H L) / kappa  x  a^2 sin(2 theta) / Sigma_+(theta)

whatever the height (check_kick.wls).  The returned ray is followed out to the sky.  Its azimuth is given for
a return at r_+ + R_C_OFF; a film below that adds a turn about the spin axis that depends only on the film
and on the latitude where the ray met it, which is kept (render.py).

Run with:  uv run python trace.py [width height samples]      (writes shadow_map.npz)
           uv run python trace.py --check                      (tests only)
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

HERE = Path(__file__).parent
A_SPIN = 0.68
R_CAM, TH_CAM = 30.0, np.radians(70.0)
X_MAX = np.tan(np.radians(28.0))       # half-width of the picture on the tangent plane
R_FAR = 1500.0
R_C_OFF = 1e-4
EPS = 0.03
MAX_STEPS = 6000


def horizon(a):
    return 1 + np.sqrt(1 - a * a), 1 - np.sqrt(1 - a * a)


def turn(a, off):
    """Turn about the spin axis added to a returned ray by the stretch between a film at r_+ + off and large radius, both ways."""
    rp, rm = horizon(a)
    return 2 * a / (rp - rm) * np.log((rp + off - rm) / off)


def camera_rays(a, r0, th0, x, y):
    """(L, p_r, p_th) with energy 1 for the pixels at tangent-plane positions x, y."""
    s0, c0 = np.sin(th0), np.cos(th0)
    sig, dl = r0 * r0 + a * a * c0 * c0, r0 * r0 - 2 * r0 + a * a
    big = (r0 * r0 + a * a) ** 2 - a * a * dl * s0 * s0
    lapse, drag, arm = np.sqrt(sig * dl / big), 2 * a * r0 / big, s0 * np.sqrt(big / sig)
    n = np.sqrt(1 + x * x + y * y)
    n_r, n_ph, n_th = 1 / n, -x / n, y / n
    energy = lapse + drag * arm * n_ph
    return arm * n_ph / energy, np.sqrt(sig / dl) * n_r / energy, np.sqrt(sig) * n_th / energy


def deriv(a, r, th, pr, pth, L):
    s, c = np.sin(th), np.cos(th)
    dl = r * r - 2 * r + a * a
    P = r * r + a * a - a * L
    return (dl * pr, pth, a * P / dl - a + L / (s * s),
            -(r - 1) * pr * pr + (2 * r * P * dl - P * P * (r - 1)) / (dl * dl), c * (L * L / (s * s * s) - a * a * s))


def carter(a, th, pth, L):
    s, c = np.sin(th), np.cos(th)
    return pth * pth + c * c * (L * L / (s * s) - a * a)


def sky_direction(a, r, th, ph, pr, pth, L, sign):
    """Direction on the sky (polar angle, azimuth) of the ray's backward velocity at large radius."""
    dr, dth, dph, _, _ = deriv(a, r, th, pr, pth, L)
    v_r, v_th, v_ph = sign * dr, sign * r * dth, sign * r * np.sin(th) * dph
    s, c, sp, cp = np.sin(th), np.cos(th), np.sin(ph), np.cos(ph)
    vx = v_r * s * cp + v_th * c * cp - v_ph * sp
    vy = v_r * s * sp + v_th * c * sp + v_ph * cp
    vz = v_r * c - v_th * s
    return np.arccos(np.clip(vz / np.sqrt(vx * vx + vy * vy + vz * vz), -1, 1)), np.arctan2(vy, vx)


def trace(x, y, a=A_SPIN, r0=R_CAM, th0=TH_CAM, eps=EPS, r_c_off=R_C_OFF, r_far=R_FAR, bounce=True):
    """Follow the rays of pixels (x, y) backwards.

    Returns kind (0 sky, 1 horizon, 2 not finished), the sky direction (th1, ph1) of the kind-0 rays, the sky
    direction (th2, ph2) of the kind-1 rays after the films' return, the latitude th_h at which those met the
    horizon, and the largest drift of Carter's constant along the rays that never met it.
    """
    x, y = np.asarray(x, float).ravel(), np.asarray(y, float).ravel()
    n = len(x)
    rp, rm = horizon(a)
    r_c = rp + r_c_off
    kappa, om_h = (rp - rm) / (4 * rp), a / (2 * rp)
    L, pr, pth = camera_rays(a, r0, th0, x, y)
    r, th, ph = np.full(n, r0), np.full(n, th0), np.zeros(n)
    q0 = carter(a, th, pth, L)
    leg = np.zeros(n, dtype=np.int8)                 # 0: towards the hole or the sky; 1: after the return
    kind = np.full(n, 2, dtype=np.int8)
    out = np.full((5, n), np.nan)
    drift = 0.0
    idx = np.arange(n)
    for step in range(MAX_STEPS):
        if len(idx) == 0:
            break
        f = lambda r_, th_, ph_, pr_, pth_: deriv(a, r_, th_, pr_, pth_, L)
        k1 = f(r, th, ph, pr, pth)
        s = np.abs(np.sin(th))
        h = -eps * np.minimum.reduce([1 / r, (r - rp + 0.3 * r_c_off) / (np.abs(k1[0]) + 1e-30), np.maximum(s, 1e-6) / (np.abs(pth) + 1e-30), s * s / (np.abs(L) + 1e-30)])
        st = (r, th, ph, pr, pth)
        k2 = f(*[u + 0.5 * h * k for u, k in zip(st, k1)])
        k3 = f(*[u + 0.5 * h * k for u, k in zip(st, k2)])
        k4 = f(*[u + h * k for u, k in zip(st, k3)])
        r, th, ph, pr, pth = [u + h / 6 * (p + 2 * q + 2 * w + z) for u, p, q, w, z in zip(st, k1, k2, k3, k4)]
        hit = (r < r_c) & (leg == 0)
        if hit.any():
            kind[idx[hit]] = 1
            if bounce:
                # the step ends a little below r_c; take out the extra turn about the axis that this adds
                ph[hit] += turn(a, r[hit] - rp) - turn(a, r_c_off)
                out[4, idx[hit]] = th[hit]
                # going back through the return: p_r reversed, and the change of p_theta at a sheet of fixed height undone
                pth[hit] += (1 - om_h * L[hit]) / kappa * a * a * np.sin(2 * th[hit]) / (rp * rp + (a * np.cos(th[hit])) ** 2)
                pr[hit] = -pr[hit]
                leg[hit] = 1
        gone = (r > r_far) & (pr < 0)                 # moving outwards along the backward ray
        done = gone | (hit if not bounce else False)
        if gone.any():
            tha, pha = sky_direction(a, r[gone], th[gone], ph[gone], pr[gone], pth[gone], L[gone], -1.0)
            first = leg[gone] == 0
            g = idx[gone]
            kind[g[first]] = 0
            out[0, g[first]], out[1, g[first]] = tha[first], pha[first]
            out[2, g[~first]], out[3, g[~first]] = tha[~first], pha[~first]
            if first.any():
                drift = max(drift, float(np.max(np.abs(carter(a, th[gone], pth[gone], L[gone]) - q0[gone])[first] / (1 + np.abs(q0[gone][first])))))
        if np.any(done):
            keep = ~done
            r, th, ph, pr, pth, L, leg, q0, idx = [u[keep] for u in (r, th, ph, pr, pth, L, leg, q0, idx)]
    return kind, out[0], out[1], out[2], out[3], drift, out[4]


def rim(a=A_SPIN, r0=R_CAM, th0=TH_CAM, n=4000):
    """Edge of the shadow on the tangent plane, in closed form from the orbits of trapped light (Bardeen 1973)."""
    f = lambda r: r**3 - 6 * r * r + 9 * r - 4 * a * a
    from scipy.optimize import brentq
    r1, r2 = brentq(f, 1.0001, 3.0), brentq(f, 3.0, 4.0)
    rs = np.linspace(r1, r2, n)
    lam = -(rs**3 - 3 * rs * rs + a * a * rs + a * a) / (a * (rs - 1))
    q = -rs**3 * f(rs) / (a * a * (rs - 1) ** 2)
    s0, c0 = np.sin(th0), np.cos(th0)
    theta = q - c0 * c0 * (lam * lam / (s0 * s0) - a * a)
    ok = theta >= 0
    lam, theta, rs = lam[ok], theta[ok], rs[ok]
    sig, dl = r0 * r0 + a * a * c0 * c0, r0 * r0 - 2 * r0 + a * a
    big = (r0 * r0 + a * a) ** 2 - a * a * dl * s0 * s0
    lapse, drag, arm = np.sqrt(sig * dl / big), 2 * a * r0 / big, s0 * np.sqrt(big / sig)
    e_loc = (1 - drag * lam) / lapse
    n_ph, n_th = lam / arm / e_loc, np.sqrt(theta / sig) / e_loc
    n_r = np.sqrt(np.clip(1 - n_ph**2 - n_th**2, 0, None))
    x, y = -n_ph / n_r, n_th / n_r
    return np.concatenate([x, x[::-1]]), np.concatenate([y, -y[::-1]]), np.concatenate([rs, rs[::-1]])


def pixel_grid(width, height, samples):
    """Tangent-plane positions of the sub-pixel samples, shape (height * samples, width * samples)."""
    w, h = width * samples, height * samples
    xs = (np.arange(w) + 0.5) / w * 2 - 1
    ys = 1 - (np.arange(h) + 0.5) / h * 2
    return np.meshgrid(xs * X_MAX, ys * X_MAX * height / width)


def _job(args):
    return trace(*args)


def checks():
    # 1. no spin: the turn of a ray returned from the horizon, and the bending of a passing ray, against quadrature
    from scipy.integrate import quad
    from scipy.optimize import brentq
    r0 = 400.0
    place = lambda b: np.tan(np.arcsin(b * np.sqrt(1 - 2 / r0) / r0))       # tangent-plane position of the ray with impact parameter b
    sweep = lambda b, u_lo, u_hi: quad(lambda u: b / np.sqrt(1 - b * b * u * u * (1 - 2 * u)), u_lo, u_hi, limit=400)[0]
    print("1. No spin, camera at radius 400.  A ray returned at the horizon with its angular momentum kept leaves at this azimuth")
    print("   (0 deg: straight back to where the light came from; 180 deg: straight on):")
    bs = np.array([0.5, 1.0, 2.0, 3.0, 4.0, 4.5, 5.0, 5.15])
    print("   impact parameter b:      " + ", ".join(f"{b:7.2f}" for b in bs))
    for off in (1e-2, 1e-3, 1e-4):
        kind, _, _, th2, ph2, drift, _ = trace(place(bs), 0 * bs, a=1e-9, r0=r0, th0=0.5 * np.pi, eps=0.01, r_c_off=off, r_far=4000.0)
        print(f"   traced, film at 2 + {off:<6g}" + ", ".join(f"{np.degrees(p) % 360:7.2f}" for p in ph2))
    print("   quadrature:              " + ", ".join(f"{np.degrees(sweep(b, 1 / r0, 0.5) + sweep(b, 0, 0.5)) % 360:7.2f}" for b in bs))
    b = np.array([8.0, 20.0, 80.0])
    kind, th1, ph1, _, _, _, _ = trace(place(b), 0 * b, a=1e-9, r0=r0, th0=0.5 * np.pi, eps=0.01, r_far=40000.0)
    exact = []
    for v in b:
        u_p = brentq(lambda u: 1 - v * v * u * u * (1 - 2 * u), 1e-9, 1 / 3)
        part = lambda u_lo: quad(lambda w: 2 * u_p * w * v / np.sqrt(1 - v * v * (u_p * (1 - w * w)) ** 2 * (1 - 2 * u_p * (1 - w * w))),
                                 0, np.sqrt(1 - u_lo / u_p), limit=400)[0]
        exact.append(np.degrees(part(1 / r0) + part(0.0)))
    print("   a passing ray, b = 8, 20, 80: azimuth of its direction on the sky, traced " + ", ".join(f"{np.degrees(p) % 360:.4f}" for p in ph1)
          + "; quadrature " + ", ".join(f"{e:.4f}" for e in exact))
    # 2. the remnant: edge of the shadow against the closed form, and step-size convergence
    xr, yr, _ = rim()
    print(f"2. Spin {A_SPIN}, camera at {R_CAM:.0f}, {np.degrees(TH_CAM):.0f} deg from the axis.  Closed-form edge: x from {xr.min():.5f} to {xr.max():.5f}, y to +-{yr.max():.5f}")
    worst = 0.0
    for k in range(0, len(xr), len(xr) // 16):
        cx, cy = 0.5 * (xr.min() + xr.max()), 0.0
        d = np.array([xr[k] - cx, yr[k] - cy])
        t = np.linspace(0.97, 1.03, 241)
        kind = trace(cx + t * d[0], cy + t * d[1])[0]
        edge = t[np.argmax(kind != 1)] - 0.5 * (t[1] - t[0])
        worst = max(worst, abs(edge - 1))
    print(f"   traced edge against the closed form along 16 lines from the centre: largest difference {100 * worst:.3f}% of the radius (sampling step 0.025%)")
    rng = np.random.default_rng(3)
    x, y = rng.uniform(-X_MAX, X_MAX, 4000), rng.uniform(-X_MAX * 9 / 16, X_MAX * 9 / 16, 4000)
    ref = trace(x, y, eps=0.006, r_c_off=1e-4)
    for eps, off in ((0.03, 1e-3), (0.015, 1e-3)):
        t0 = time.time()
        got = trace(x, y, eps=eps, r_c_off=off)
        same = got[0] == ref[0]
        ang = lambda i, j, m: np.degrees(np.arccos(np.clip(np.cos(got[i][m]) * np.cos(ref[i][m]) + np.sin(got[i][m]) * np.sin(ref[i][m]) * np.cos(got[j][m] - ref[j][m] - shift), -1, 1)))
        shift = 0.0
        m0 = same & (ref[0] == 0)
        e_sky = ang(1, 2, m0)
        shift = -(turn(A_SPIN, off) - turn(A_SPIN, 1e-4))             # a film nearer the horizon turns the returned ray further
        m1 = same & (ref[0] == 1) & np.isfinite(got[3]) & np.isfinite(ref[3])
        e_ret = ang(3, 4, m1)
        lost = np.sum((got[0] == 1) & ~np.isfinite(got[3]))
        print(f"   step {eps}, film at r_+ + {off:g}: {np.sum(~same)} of 4000 rays end differently from the reference (step 0.006, film at r_+ + 1e-4);"
              f" sky direction differs by median {np.median(e_sky):.4f}, 99% {np.quantile(e_sky, 0.99):.3f} deg;"
              f" returned rays by median {np.median(e_ret):.4f}, 99% {np.quantile(e_ret, 0.99):.3f} deg once the common turn is taken out;"
              f" returned rays not finished {lost}; Carter drift {got[5]:.1e}; {time.time() - t0:.1f} s")
    print(f"   kinds in the reference: sky {np.sum(ref[0] == 0)}, horizon {np.sum(ref[0] == 1)}, unfinished {np.sum(ref[0] == 2)}")


if __name__ == "__main__":
    if "--check" in sys.argv:
        checks()
        sys.exit()
    width, height, samples = (int(v) for v in sys.argv[1:4]) if len(sys.argv) >= 4 else (1280, 720, 2)
    gx, gy = pixel_grid(width, height, samples)
    rows = np.array_split(np.arange(gx.shape[0]), 64)
    t0 = time.time()
    with Pool(8) as pool:
        parts = pool.map(_job, [(gx[r_].ravel(), gy[r_].ravel()) for r_ in rows])
    kind = np.concatenate([p[0] for p in parts]).reshape(gx.shape)
    maps = [np.concatenate([p[i] for p in parts]).reshape(gx.shape).astype(np.float32) for i in (1, 2, 3, 4, 6)]
    xr, yr, rs = rim()
    np.savez_compressed(HERE / "shadow_map.npz", kind=kind, th1=maps[0], ph1=maps[1], th2=maps[2], ph2=maps[3], th_h=maps[4], rim_x=xr, rim_y=yr, rim_r=rs,
                        a=A_SPIN, r_cam=R_CAM, th_cam=TH_CAM, x_max=X_MAX, r_c_off=R_C_OFF, width=width, height=height, samples=samples)
    print(f"{kind.size} rays in {time.time() - t0:.0f} s: sky {np.mean(kind == 0):.4f}, horizon {np.mean(kind == 1):.4f}, unfinished {np.mean(kind == 2):.5f};"
          f" largest Carter drift {max(p[5] for p in parts):.1e}")
