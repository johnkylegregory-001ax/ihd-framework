"""Numbers for the film of evaporation in levels (analysis/EVAPORATION_LOG_SPACE.md sections 2 to 5).

A hole without spin, 62.7 solar masses, emitting photons and gravitons only, nothing falling in once the sky is colder
than it.  Everything is a power of two of the starting values:

    level k: mass M0 / 2^k, depth of the well D0 - k bits, temperature T0 2^k, bits S0 / 4^k, time left tau0 / 8^k.

The well has no depth left at kappa l_P = 1, which is M = M_Planck / 4.

Run with:  uv run python levels.py      (prints the table of landmarks the film uses)
"""

import math

G, C, HBAR, KB = 6.67430e-11, 2.99792458e8, 1.054571817e-34, 1.380649e-23
M_SUN, YEAR = 1.98841e30, 3.15576e7
L_PLANCK, M_PLANCK, T_PLANCK = math.sqrt(HBAR * G / C**3), math.sqrt(HBAR * C / G), math.sqrt(HBAR * C**5 / G) / KB
T_SKY = 2.7255
POWER = 3.7476e-5                      # photons and gravitons, in hbar c^6 / (G^2 M^2)  (EVAPORATION_LOG_SPACE.md section 3)

M0 = 62.7 * M_SUN
D0 = math.log2(4 * G * M0 / C**2 / L_PLANCK)                 # log2(1 / (kappa l_P)), kappa = c^2 / 4GM in units of 1/length
T0 = HBAR * C**3 / (8 * math.pi * G * M0 * KB)
S0 = 4 * math.pi * G * M0**2 / (HBAR * C) / math.log(2)      # bits
TAU0 = G**2 * M0**3 / (3 * POWER * HBAR * C**4)              # seconds
FILMS0 = math.log2(T_SKY / T0) - math.log2(2 * math.pi)      # films in the band = this, rounded up (hbar at the top of the band)
EQUAL = math.log2(T_SKY / T0)                                # halvings of the sky's temperature until it is as cold as the hole

mass = lambda k: M0 / 2**k
temperature = lambda k: T0 * 2**k
bits = lambda k: S0 / 4**k
time_left = lambda k: TAU0 / 8**k
radius = lambda k: 2 * G * mass(k) / C**2
level_of_mass = lambda m: math.log2(M0 / m)
level_of_temperature = lambda t: math.log2(t / T0)
level_of_time = lambda s: math.log2(TAU0 / s) / 3


def cooling_time_gyr(halvings, h0=67.4, omega_m=0.315):
    """Cosmic time from today until the sky's temperature has halved this many times (flat LCDM)."""
    ol = 1 - omega_m
    t = lambda a: 2 / (3 * math.sqrt(ol)) * math.asinh(math.sqrt(ol / omega_m) * a**1.5)
    return (t(2.0**halvings) - t(1.0)) * 977.8 / h0


SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


def sci(x, digits=1):
    """2.9 × 10⁷², or a plain number between 0.01 and 10000."""
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    if -2 <= e < 4:
        return f"{x:.{0 if e >= 2 else digits - min(e, 0)}f}"
    m = x / 10**e
    if round(m, digits) >= 10:
        m, e = m / 10, e + 1
    return f"{m:.{digits}f} × 10{str(e).translate(SUP)}"


def mass_text(m):
    if m >= 1e-3 * M_SUN:
        return f"{sci(m / M_SUN)} solar masses"
    if m >= 1.0:
        return f"{sci(m)} kg"
    return f"{sci(m * 1e3)} g" if m >= 1e-6 else f"{sci(m * 1e9)} micrograms"


def length_text(r):
    if r >= 1e3:
        return f"{sci(r / 1e3)} km"
    return f"{sci(r)} m" if r >= 1e-3 else (f"{sci(r)} m" if r > 100 * L_PLANCK else f"{r / L_PLANCK:.1f} Planck lengths")


def time_text(s):
    if s >= YEAR:
        return f"{sci(s / YEAR)} years"
    return f"{sci(s)} seconds" if s > 1e3 * math.sqrt(HBAR * G / C**5) else f"{s / math.sqrt(HBAR * G / C**5):.0f} Planck times"


LANDMARKS = (("as hot as the sky is today", level_of_temperature(T_SKY)), ("room temperature", level_of_temperature(293.0)),
             ("as hot as the surface of the Sun", level_of_temperature(5772.0)), ("time left: the present age of the universe", level_of_time(13.8e9 * YEAR)),
             ("one year left", level_of_time(YEAR)), ("one second left", level_of_time(1.0)), ("no depth left", D0))

if __name__ == "__main__":
    print(f"start: {mass_text(M0)}, depth {D0:.2f} bits, T = {sci(T0, 2)} K, {sci(S0)} bits, lifetime {time_text(TAU0)}, radius {length_text(radius(0))}")
    print(f"films in the band today: {FILMS0:.2f}, rounded up {math.ceil(FILMS0)};  last one leaves after {FILMS0:.2f} halvings of the sky's temperature,"
          f" {cooling_time_gyr(FILMS0):.0f} billion years;  sky as cold as the hole after {EQUAL:.2f} halvings, {cooling_time_gyr(EQUAL):.0f} billion years")
    for name, k in LANDMARKS:
        print(f"   level {k:6.2f}  {name:45s} mass {mass_text(mass(k)):24s} radius {length_text(radius(k)):22s} T {sci(temperature(k))} K;  bits {sci(bits(k))};  left {time_text(time_left(k))}")
    k = D0
    print(f"end: M / M_Planck = {mass(k) / M_PLANCK:.4f}; T / (T_Planck / 2 pi) = {temperature(k) / (T_PLANCK / (2 * math.pi)):.4f}; area / Planck area = {4 * math.pi * radius(k)**2 / L_PLANCK**2:.4f}; bits {bits(k):.3f}")
    print("Moon 7.35e22 kg; Mount Everest about 1e15 kg; mass at the sky's temperature / Moon:", mass(level_of_temperature(T_SKY)) / 7.35e22)
