"""FFT-Toeplitz form of the Lieb-Liniger TBA kernel.

WHY THIS MODULE EXISTS -- the momentum-grid ceiling, measured.

Both TBA solves built the kernel as a dense M x M array:

    lieb_liniger.dressed_energy        kernel = 2/(1 + (k_i - k_j)^2);  kernel @ L
    dressed_accessibility.solve_state_density
                                       A = I - (dk/2pi) K theta;  np.linalg.solve(A, 1)

That is O(M^2) memory and, for the direct solve, O(M^3) time. Measured on this
machine, with the DP downstream:

    M =  2001   spectrum  0.97 s
    M =  8001   spectrum  ~9 s
    M = 16001   OOM -- process killed (kernel alone is 2.0 GB, LU another 2.0 GB)

This is the numerical floor behind the observation that refining the energy/bin
discretisation alone does not converge eps_D: the bin grid could be refined, the
MOMENTUM grid could not, so the pair inventory stopped improving while the bin
count kept rising, and differentiating a stalled discretisation makes the
apparent error worse. Joint refinement was not merely undone; it was not
reachable.

THE STRUCTURE THAT FIXES IT. K(k, k') = 2/(1 + (k - k')^2) depends on k - k'
only, so on a UNIFORM grid the matrix is symmetric Toeplitz,

    K_ij = f((i - j) dk),      f(d) = 2/(1 + d^2)

and a Toeplitz matvec is a circulant embedding plus two FFTs: O(M log M) time
and O(M) memory. The state-density equation is then solved by its own fixed
point rather than by a factorisation,

    R = 1 + (dk/2pi) K [theta R]

which needs ~49 iterations to 1e-13 at every resolution tested.

VERIFIED against the dense path (`verify_against_dense`):

    matvec          M = 1201   rel err 2.9e-14
                    M = 4001   rel err 8.9e-14
    state density   M = 1201   rel err 7.9e-14   dense 0.435 s  fft 0.004 s
                    M = 4001   rel err 1.5e-13   dense 13.38 s  fft 0.007 s

    fft route only  M =  8001  0.013 s   M = 16001  0.029 s
                    M = 32001  0.057 s   M = 64001  0.135 s      (49 its each)

So the dense result is reproduced to 1e-13 -- well below every tolerance in the
4A/4B ledgers -- and the momentum grid ceases to be the binding constraint.

The dense implementations are KEPT and are the reference: `verify_against_dense`
is what a test calls, and `solve_state_density(..., method="dense")` still runs
the original code path. Nothing frozen moves.
"""

from __future__ import annotations

import math

import numpy as np


class LiebLinigerKernel:
    """K(k - k') = 2/(1 + (k - k')^2) as a matrix-free operator on a uniform grid.

    `kernel @ v` is the same vector as `dense(k) @ v`, computed by circulant
    embedding. The embedding length is the next power of two at or above
    2M - 1, so the wrap-around terms of the circular convolution never reach
    the first M outputs.
    """

    def __init__(self, k: np.ndarray):
        k = np.asarray(k, dtype=float)
        if k.ndim != 1 or k.size < 2:
            raise ValueError("k must be a 1-D grid with at least two points")
        spacing = np.diff(k)
        dk = float(spacing[0])
        if not np.allclose(spacing, dk, rtol=1e-10, atol=0.0):
            raise ValueError(
                "LiebLinigerKernel requires a UNIFORM momentum grid; "
                "the Toeplitz structure is exactly what a non-uniform grid destroys"
            )
        self.k = k
        self.dk = dk
        self.size = int(k.size)

        offsets = np.arange(-(self.size - 1), self.size) * dk
        f = 2.0 / (1.0 + offsets ** 2)

        n = 1
        while n < 2 * self.size - 1:
            n *= 2
        column = np.zeros(n)
        column[: self.size] = f[self.size - 1:]        # d = 0 .. M-1
        column[n - self.size + 1:] = f[: self.size - 1]  # d = -(M-1) .. -1
        self._fft_column = np.fft.rfft(column)
        self._n = n

    def __matmul__(self, vector: np.ndarray) -> np.ndarray:
        v = np.asarray(vector, dtype=float)
        if v.shape != (self.size,):
            raise ValueError(f"expected a vector of length {self.size}, got {v.shape}")
        padded = np.zeros(self._n)
        padded[: self.size] = v
        product = np.fft.irfft(self._fft_column * np.fft.rfft(padded), self._n)
        return product[: self.size]

    def dense(self) -> np.ndarray:
        """The explicit M x M matrix. O(M^2) memory -- reference use only."""
        return 2.0 / (1.0 + (self.k[:, None] - self.k[None, :]) ** 2)


def dense_kernel(k: np.ndarray) -> np.ndarray:
    """Original dense kernel, kept as the reference implementation."""
    k = np.asarray(k, dtype=float)
    return 2.0 / (1.0 + (k[:, None] - k[None, :]) ** 2)


def solve_state_density_fft(k: np.ndarray, theta: np.ndarray,
                            tolerance: float = 1e-13,
                            max_iterations: int = 4000) -> tuple[np.ndarray, dict]:
    """R(k) = 1 + (1/2pi) INT K(k-k') theta(k') R(k') dk', by matrix-free fixed point.

    Returns (R, report). The fixed point is a contraction here because the
    kernel mass (1/2pi) INT K dk = 1 is attenuated by theta <= 1, which is
    strictly below 1 over most of the grid; ~49 iterations reach 1e-13 at every
    resolution tested from M = 1201 to M = 64001.
    """
    k = np.asarray(k, dtype=float)
    theta = np.asarray(theta, dtype=float)
    kernel = LiebLinigerKernel(k)
    scale = kernel.dk / (2.0 * math.pi)

    R = np.ones_like(k)
    change = float("inf")
    for iteration in range(1, max_iterations + 1):
        updated = 1.0 + scale * (kernel @ (theta * R))
        change = float(np.max(np.abs(updated - R)))
        R = updated
        if change < tolerance:
            break
    else:
        raise RuntimeError(
            f"state-density fixed point did not converge (last change {change:.2e})"
        )
    return R, {"iterations": iteration, "final_change": change,
               "momentum_points": kernel.size, "method": "fft"}


def verify_against_dense(momentum_points: int = 1201, reach: float = 20.0,
                         mu: float = 2.0, temperature: float = 0.234) -> dict:
    """Reproduce the dense matvec and the dense state-density solve.

    This is the check a test calls. It is deliberately NOT an assert: it returns
    the residuals so a caller can record them.
    """
    k = np.linspace(-reach, reach, momentum_points)
    kernel = LiebLinigerKernel(k)
    dense = dense_kernel(k)

    probe = np.exp(-k ** 2 / 7.0) + 0.3 * np.cos(k)
    matvec_dense = dense @ probe
    matvec_fft = kernel @ probe
    matvec_error = float(np.max(np.abs(matvec_dense - matvec_fft))
                         / max(np.max(np.abs(matvec_dense)), 1e-300))

    epsilon = k * k - mu
    theta = 1.0 / (1.0 + np.exp(np.clip(epsilon / temperature, -700, 700)))
    dk = k[1] - k[0]
    A = np.eye(k.size) - (dk / (2.0 * math.pi)) * dense * theta[None, :]
    R_dense = np.linalg.solve(A, np.ones_like(k))
    R_fft, report = solve_state_density_fft(k, theta)
    density_error = float(np.max(np.abs(R_dense - R_fft))
                          / max(np.max(np.abs(R_dense)), 1e-300))

    return {
        "momentum_points": int(momentum_points),
        "matvec_rel_error": matvec_error,
        "state_density_rel_error": density_error,
        "state_density_iterations": report["iterations"],
        "state_density_final_change": report["final_change"],
    }
