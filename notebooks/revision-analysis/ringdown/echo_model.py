"""Echo templates of the binary film stack for any remnant, sourced by a numerical-relativity waveform.

Source.  The waveform at infinity after the merger, Z(omega), is taken from the simulation
SXS:BBH:0389 (equal masses, no spin; remnant mass 0.9516, spin 0.686), scaled in time by the
remnant's mass.  The same up-going wave that sends Z to infinity sends R_bh / T x Z back toward the
horizon (Ma et al. 2022, eq. 8a), so the echoes seen at infinity are

    E(omega) = rho R_bh / (1 - rho R_bh) x Z(omega),

with rho the stack's reflectivity and R_bh the barrier's reflection from inside (kerr_kernel.py).
This replaces the single-mode stand-in of echo_template.py.  What is left open is the time from
which the relation applies, so the source is switched on at a chosen start time:

    "formation"   when the common horizon first exists in the simulation (7.6 M before the peak)
    "peak"        the peak of the strain (the choice of the first search)
    "late"        10 remnant masses after the peak (from where Ma et al. find the description valid)

Times are in detector-frame seconds from the peak of the strain.

Run with:  uv run python echo_model.py
"""

from functools import lru_cache

import numpy as np
from scipy.interpolate import CubicSpline

import kerr_kernel
from film_depth import GM_SUN_OVER_C3, bit_depth, stack_from_floor, surface_gravity
from film_stack import geometric, stack_reflectivity

SXS_ID = "SXS:BBH:0389"
DT, N = 0.5, 2**15                    # time step and length, in remnant GM/c^3
T_ZERO = 400.0                        # position of the strain peak on the internal time axis
T_RISE = 6.0
FIT_FROM = -90.0                      # the waveform fitted to the data starts this long before the peak
STARTS = {"formation": None, "peak": 0.0, "late": 10.0}     # in remnant masses from the peak; formation is set from the simulation
T_AXIS = DT * np.arange(N) - T_ZERO
OMEGA = -2 * np.pi * np.fft.fftfreq(N, DT)


@lru_cache(maxsize=1)
def simulation():
    """(time from the strain peak in remnant masses, h22, horizon-formation time, remnant mass, remnant spin)."""
    import sxs
    sim = sxs.load(SXS_ID, progress=False)
    mf = sim.metadata["remnant_mass"]
    h = sim.h
    t, h22 = np.asarray(h.t), np.asarray(h[:, h.index(2, 2)])
    tp = t[np.argmax(np.abs(h22))]
    return (t - tp) / mf, h22, (float(sim.horizons.C.time[0]) - tp) / mf, mf, float(sim.metadata["remnant_dimensionless_spin"][2])


@lru_cache(maxsize=1)
def nr_waveform():
    """h22 on T_AXIS with the convention e^{-i omega t}, peak amplitude 1."""
    t, h22, t_form, _, _ = simulation()
    keep = (t > T_AXIS[0] - 5) & (t < T_AXIS[-1] + 5)
    wave = CubicSpline(t[keep], h22[keep])(np.clip(T_AXIS, t[keep][0], t[keep][-1]))
    wave = np.where(T_AXIS <= t[keep][-1], wave, 0.0)
    wave = wave / np.abs(wave).max()
    i = int(np.argmin(np.abs(T_AXIS)))
    if np.angle(wave[i + 4] / wave[i - 4]) > 0:              # make the phase run as e^{-i omega t}
        wave = np.conj(wave)
    STARTS["formation"] = t_form
    return wave


def _switch(t_on, rise=T_RISE):
    return np.sin(0.5 * np.pi * np.clip((T_AXIS - t_on) / rise, 0.0, 1.0)) ** 2


class Remnant:
    def __init__(self, mass_source, spin, redshift):
        self.mass, self.spin, self.redshift = mass_source, round(spin, 2), redshift
        self.unit = mass_source * (1 + redshift) * GM_SUN_OVER_C3
        k = kerr_kernel.load(self.spin)
        w = np.array(k["omega"])
        cplx = lambda key: CubicSpline(w, np.array(k[key]["re"]) + 1j * np.array(k[key]["im"]))
        self.r_bh, self.parity, self.sqrt_g = cplx("r_bh"), cplx("parity"), CubicSpline(w, k["sqrt_g"])
        self.m_omega_h, self.mode = k["m_omega_h"], complex(*k["mode"])
        self.band = (OMEGA >= w[0]) & (OMEGA <= w[-1])
        self.kappa = surface_gravity(self.spin)
        self.n_out, self.n_films, _ = stack_from_floor(self.spin, mass_source, redshift)
        self.depth = bit_depth(self.spin, self.n_out)
        self.delay = 2 * self.depth * self.unit

    def stack(self, y0):
        return geometric(self.depth, np.log(2.0) / self.kappa, self.n_films, y0, 0.5)

    def fit_waveform(self):
        """The simulated waveform from FIT_FROM on, for fitting the reference time and amplitude."""
        return nr_waveform() * _switch(FIT_FROM, 20.0)

    def source(self, start="peak"):
        wave = nr_waveform()
        return wave * _switch(STARTS[start])

    def ringdown(self):
        """The single-mode stand-in of the first search, for comparison: the 220 mode from the peak."""
        return _switch(0.0) * np.where(T_AXIS >= 0, np.exp(-1j * self.mode * np.clip(T_AXIS, 0, None)), 0.0)

    def echo(self, y0, source, corotating_only=False):
        """Echo train of a source waveform given on T_AXIS.

        corotating_only keeps only frequencies above m Omega_H, where the wave turns the same way as the
        horizon but faster.  Below it the relation used for the horizon-going wave is not supported by the
        simulation's own horizon (nr_horizon_check.py).
        """
        w = OMEGA[self.band]
        rho = stack_reflectivity((w - self.m_omega_h).astype(complex), self.stack(y0)) * self.sqrt_g(w) * self.parity(w)
        transfer = np.zeros(N, dtype=complex)
        round_trip = rho * self.r_bh(w)
        transfer[self.band] = round_trip / (1.0 - round_trip) * ((w > self.m_omega_h) if corotating_only else 1.0)
        return np.fft.ifft(transfer * np.fft.fft(source))

    def in_seconds(self, values, t_min=None, t_max=None):
        """A function of detector-frame time (seconds from the strain peak), zero outside [t_min, t_max]."""
        t = T_AXIS * self.unit
        lo = t[0] if t_min is None else t_min
        hi = t[-1] if t_max is None else t_max
        keep = (t > lo - 0.01) & (t < hi + 0.01)
        spline = CubicSpline(t[keep], values[keep])
        return lambda x: np.where((x > lo) & (x < hi), spline(np.clip(x, t[keep][0], t[keep][-1])), 0.0)


if __name__ == "__main__":
    t, h22, t_form, mf, chif = simulation()
    wave = nr_waveform()
    print(f"{SXS_ID}: remnant mass {mf:.5f}, spin {chif:.5f}; common horizon first found {t_form:+.2f} remnant masses from the strain peak")
    rem = Remnant(62.7, 0.68, 0.09)
    print(f"GW250114 remnant: {rem.n_films} films, depth {rem.depth:.2f}, delay {rem.delay * 1e3:.1f} ms; GM/c^3 = {rem.unit * 1e3:.4f} ms")
    late = (T_AXIS > 25) & (T_AXIS < 55)
    fit = np.polyfit(T_AXIS[late], np.log(np.abs(wave[late])) + 1j * np.unwrap(np.angle(wave[late])), 1)
    print(f"late-time h22: frequency {-fit[0].imag:.5f}, decay {-fit[0].real:.5f} per remnant mass (220 mode at spin {rem.spin}: {rem.mode.real:.5f}, {-rem.mode.imag:.5f});"
          f" 220 amplitude extrapolated to the peak {abs(np.exp(fit[1])):.3f} of the peak strain")
    print("   |h22| / peak at 0, 5, 10, 20, 30, 40 remnant masses after the peak: " + ", ".join(f"{abs(wave[int((T_ZERO + x) / DT)]):.4f}" for x in (0, 5, 10, 20, 30, 40)))
    norm = lambda x: np.sqrt(np.sum(np.abs(x) ** 2))
    band = lambda x: np.fft.ifft(np.where(rem.band, np.fft.fft(x), 0.0))
    print("\nEcho size for flat noise, as a fraction of the signal after the peak (in the kernel's band)")
    post = norm(band(rem.source("peak")))
    print("   y0      stand-in (220 from the peak)   simulation from formation   from the peak   from 10 M after")
    for y0 in (0.1, 0.3, 0.5, 0.7, 1.0):
        row = [norm(rem.echo(y0, rem.ringdown() * abs(np.exp(fit[1])))) / post] + [norm(rem.echo(y0, rem.source(s))) / post for s in ("formation", "peak", "late")]
        print(f"   {y0:<5}   {row[0]:.4f}                         {row[1]:.4f}                     {row[2]:.4f}          {row[3]:.4f}")
    e_peak, e_ring = rem.echo(0.5, rem.source("peak")), rem.echo(0.5, rem.ringdown() * abs(np.exp(fit[1])))
    onset = T_ZERO + 2 * rem.depth
    i0 = int(onset / DT)
    for name, e in (("simulation from the peak", e_peak), ("stand-in", e_ring)):
        seg = np.abs(e[i0 - 200:i0 + 400])
        print(f"   {name}: echo envelope peaks {(np.argmax(seg) - 200) * DT * rem.unit * 1e3:+.2f} ms from the nominal onset; largest value {seg.max():.4f}")
    overlap = abs(np.vdot(e_ring, e_peak)) / (norm(e_ring) * norm(e_peak))
    print(f"   overlap between the two echo shapes (flat noise, free phase): {overlap:.3f}")
