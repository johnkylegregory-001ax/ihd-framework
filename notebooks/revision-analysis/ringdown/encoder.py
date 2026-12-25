"""What the binary film stack does to the content of a signal.

Binary stack: films a apart (a = ln 2 / kappa), strengths y0 2^-j.  For weak films the reflected
wave is the input passed through

    S(z) = y0 / (1 - z/2),      z = e^{2 i k a},

a one-pole recursive filter: with samples 2a apart, e_n = s_n + e_{n-1}/2.  So

    e_n = sum_j 2^-j s_{n-j}:

the echo amplitude is the binary number whose digits are the past samples, newest first.  The
filter has no zeros, so the input is recovered exactly by s_n = e_n - e_{n-1}/2.

Everything here is flat space (the stack alone, no barrier), using the exact stack rule.

Run with:  uv run python encoder.py
"""

import json
from pathlib import Path

import numpy as np

from film_depth import surface_gravity
from film_stack import geometric, stack_reflectivity

HERE = Path(__file__).parent
A_STEP = np.log(2.0) / surface_gravity(0.68)


def pulse_amplitudes(y0, n_films=70, n=8192):
    """Amplitudes c_j of the reflected pulse train: rho = sum_j c_j z^j."""
    k = np.pi * np.arange(n) / (A_STEP * n)
    return np.fft.ifft(np.conj(stack_reflectivity(k.astype(complex), geometric(0.0, A_STEP, n_films, y0, 0.5)))).conj()


def budget(k, films):
    """Fractions of the incident energy reflected, absorbed in the films, and passed on to the horizon (even parity)."""
    films = sorted(films, key=lambda f: -f[0])                # deepest first
    amp_in, amp_out = 1.0 + 0j, 0.0 + 0j                       # below the deepest film: purely ingoing
    for depth, y0, tau in films:
        x = -depth
        e_m, e_p = np.exp(-1j * k * x), np.exp(1j * k * x)
        psi = amp_in * e_m + amp_out * e_p
        y = y0 / (1.0 - 1j * k * tau)
        # psi continuous; psi' jumps by -i k y psi going outward
        new_in = amp_in + 0.5 * y * psi / e_m
        new_out = amp_out - 0.5 * y * psi / e_p
        amp_in, amp_out = new_in, new_out
    refl, horizon = abs(amp_out / amp_in) ** 2, abs(1.0 / amp_in) ** 2
    return refl, 1.0 - refl - horizon, horizon


if __name__ == "__main__":
    out = {}
    print("1. Ratio of successive pulses (the author's 'bias'): 1/2 for weak films, larger for strong ones")
    print("   y0      first ratio   late ratio   (late - 1/2) / y0")
    out["bias"] = {}
    for y0 in (0.001, 0.01, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0):
        c = np.abs(pulse_amplitudes(y0))
        late = c[26] / c[25]
        out["bias"][str(y0)] = {"first": float(c[1] / c[0]), "late": float(late)}
        print(f"   {y0:<6}  {c[1] / c[0]:.4f}        {late:.4f}       {(late - 0.5) / y0:+.4f}")

    print("\n2. The echo as a binary number (weak films, y0 = 0.01; 64 random bits sent in as short pulses 2a apart)")
    rng = np.random.default_rng(7)
    bits = rng.integers(0, 2, 64)
    y0, n = 0.01, 2**15
    dt = 2 * A_STEP / 64.0
    t = dt * np.arange(n)
    t0 = 40 * 2 * A_STEP
    signal = sum(b * np.exp(-0.5 * ((t - t0 - 2 * A_STEP * j) / (0.15 * A_STEP)) ** 2) for j, b in enumerate(bits))
    omega = -2 * np.pi * np.fft.fftfreq(n, dt)
    stack = geometric(0.0, A_STEP, 70, y0, 0.5)
    rho = stack_reflectivity(np.where(omega == 0, 1e-12, omega).astype(complex), stack)
    echo = np.real(np.fft.ifft(np.fft.fft(signal) * rho))
    idx = np.round((t0 + 2 * A_STEP * np.arange(64)) / dt).astype(int)
    samples = echo[idx] / (-y0 / (2 + y0))                     # in units of one film's reflection
    expected = np.array([sum(bits[m - j] * 0.5**j for j in range(m + 1)) for m in range(64)])
    decoded = np.round(samples - 0.5 * np.concatenate([[0.0], samples[:-1]])).astype(int)
    out["binary_number"] = {"largest_error": float(np.abs(samples - expected).max()), "bit_errors": int(np.sum(decoded != bits))}
    print(f"   largest difference between the sampled echo and the binary number: {np.abs(samples - expected).max():.4f} (one bit = 1)")
    print(f"   decoding with s_n = e_n - e_(n-1)/2: {np.sum(decoded != bits)} errors in 64 bits")
    print(f"   first eight bits {bits[:8].tolist()} -> echo samples " + " ".join(f"{v:.3f}" for v in samples[:8]))

    print("\n3. Strong films (y0 = 1): decoding")
    y0 = 1.0
    stack = geometric(0.0, A_STEP, 70, y0, 0.5)
    rho = stack_reflectivity(np.where(omega == 0, 1e-12, omega).astype(complex), stack)
    echo = np.fft.ifft(np.fft.fft(signal) * rho)
    samples = np.real(echo)[idx] / (-y0 / (2 + y0))
    naive = np.round(samples - 0.5 * np.concatenate([[0.0], samples[:-1]])).astype(int)
    band = np.abs(np.fft.fft(signal)) > 1e-6 * np.abs(np.fft.fft(signal)).max()
    recovered = np.real(np.fft.ifft(np.where(band, np.fft.fft(echo) / rho, 0.0)))
    exact = np.round(recovered[idx]).astype(int)
    out["strong_films"] = {"naive_bit_errors": int(np.sum(naive != bits)), "exact_inverse_bit_errors": int(np.sum(exact != bits)),
                           "min_abs_rho": float(np.abs(rho).min()), "max_abs_rho": float(np.abs(rho).max())}
    print(f"   two-tap decoder: {np.sum(naive != bits)} errors; dividing by the exact reflectivity: {np.sum(exact != bits)} errors")
    print(f"   |rho| stays between {np.abs(rho).min():.3f} and {np.abs(rho).max():.3f}: no frequency is lost, so the code can always be inverted")

    print("\n4. Where the energy goes, binary stack, at the first comb trough and tooth")
    print("   y0      reflected            absorbed in films      on to the horizon")
    out["budget"] = {}
    for y0 in (0.1, 0.5, 0.7, 1.0):
        stack = geometric(0.0, A_STEP, 70, y0, 0.5)
        tr, tt = budget(np.pi / (2 * A_STEP), stack), budget(np.pi / A_STEP, stack)
        out["budget"][str(y0)] = {"trough": tr, "tooth": tt}
        print(f"   {y0:<5}  {tr[0]:.4f} / {tt[0]:.4f}     {tr[1]:.4f} / {tt[1]:.4f}        {tr[2]:.4f} / {tt[2]:.4f}")

    print("\n5. How many bits an echo can carry back (Shannon), by its signal-to-noise ratio")
    print("   echo SNR   one known waveform: (1/2) log2(1 + SNR^2)   upper limit if spread thin: SNR^2 / (2 ln 2)")
    out["capacity"] = {}
    for snr in (1.0, 2.0, 5.0, 10.0):
        out["capacity"][str(snr)] = {"single": 0.5 * np.log2(1 + snr**2), "upper": snr**2 / (2 * np.log(2))}
        print(f"   {snr:5.0f}      {0.5 * np.log2(1 + snr**2):6.2f}                                   {snr**2 / (2 * np.log(2)):7.1f}")
    (HERE / "encoder.json").write_text(json.dumps(out, indent=1))
