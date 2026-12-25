"""Jewel accessibility statistics: available fractions, entropy and occupation laws.

All laws use Wu's bosonic counting in an occupation-dependent number of
available states, W = Gamma(N + d) / (Gamma(N + 1) Gamma(d)) with d = G y(n),
n = N / G.  The three available fractions compared here are

    Haldane-Wu       y = 1 - g n
    minimal local    y = (1 - g n) exp(-chi),  chi = mu [-ln(1 - g n) - g n]
    self-consistent  y = 1 - g n - (lam / 2) g (1 - g) n^2

with mu = lam (1 - g) / g  (Foundations Rev9, sections 6.2 and 10.2).
x always denotes beta (E - mu_chem).
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaln, xlogy


class Law:
    """An available-fraction law y(n) on 0 < n < n_max."""

    def __init__(self, name, g, lam=0.0):
        self.name, self.g, self.lam = name, g, lam

    # -- available fraction and its slope a = -dy/dn ------------------------
    def y(self, n):
        g, lam = self.g, self.lam
        if self.name == "hw":
            return 1.0 - g * n
        if self.name == "minimal":
            s = g * n
            mu = lam * (1.0 - g) / g
            return (1.0 - s) * np.exp(-mu * (-np.log1p(-s) - s))
        if self.name == "selfconsistent":
            return 1.0 - g * n - 0.5 * lam * g * (1.0 - g) * n**2
        raise ValueError(self.name)

    def a(self, n):
        g, lam = self.g, self.lam
        if self.name == "hw":
            return g + 0.0 * n
        if self.name == "minimal":
            s = g * n
            mu = lam * (1.0 - g) / g
            return (g + lam * g * (1.0 - g) * n) * np.exp(-mu * (-np.log1p(-s) - s))
        if self.name == "selfconsistent":
            return g + lam * g * (1.0 - g) * n
        raise ValueError(self.name)

    def chi(self, n):
        """Excess depth of the minimal kernel."""
        s = self.g * n
        return self.lam * (1.0 - self.g) / self.g * (-np.log1p(-s) - s)

    @property
    def n_max(self):
        """Occupation at which the available fraction reaches zero."""
        g = self.g
        if self.name == "selfconsistent" and self.lam > 0:
            b = self.lam * g * (1.0 - g)
            return (np.sqrt(g * g + 2.0 * b) - g) / b
        return 1.0 / g

    # -- leading-order thermodynamics ---------------------------------------
    def entropy(self, n):
        """Entropy per state, s(n) = lim ln W / G."""
        y = self.y(n)
        return xlogy(n + y, n + y) - xlogy(n, n) - xlogy(y, y)

    def phi(self, n):
        """ds/dn.  Stationary occupations solve phi(n) = x."""
        y, a = self.y(n), self.a(n)
        w = y / n
        return xlogy(a, w) + (1.0 - a) * np.log1p(w)

    def dphi(self, n, h=1e-6):
        return (self.phi(n * (1 + h)) - self.phi(n * (1 - h))) / (2 * n * h)

    # -- occupation law ------------------------------------------------------
    def grid(self, m=20001):
        """Occupation grid, log-dense near both ends of (0, n_max)."""
        lo = np.logspace(-12, np.log10(0.5 * self.n_max), m // 2, endpoint=False)
        hi = self.n_max * (1.0 - np.logspace(np.log10(0.5), -12, m // 2))
        return np.concatenate([lo, hi])

    def occupation(self, x, grid=None):
        """Equilibrium occupation: the global maximiser of s(n) - x n.

        Returns (n, at_edge).  at_edge is True when the maximum sits at
        n_max (the saturated state) rather than at an interior stationary point.
        """
        n = self.grid() if grid is None else grid
        obj = self.entropy(n) - x * n
        i = int(np.argmax(obj))
        edge_value = -x * self.n_max  # s -> 0 at the saturated edge
        if i == 0 or i == len(n) - 1:
            return (self.n_max if i else n[0]), bool(i)
        # phi - x changes sign across an interior maximum of s(n) - x n
        root = brentq(lambda v: self.phi(v) - x, n[i - 1], n[i + 1], xtol=1e-15)
        if self.entropy(root) - x * root < edge_value:
            return self.n_max, True
        return root, False

    def stationary_branch(self, x):
        """First (low-n) root of phi(n) = x, or nan if there is none."""
        n = self.grid()
        f = self.phi(n) - x
        idx = np.where(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]
        if len(idx) == 0:
            return np.nan
        i = idx[0]
        return brentq(lambda v: self.phi(v) - x, n[i], n[i + 1], xtol=1e-14)

    def instability_onset(self):
        """Lowest n at which dphi/dn turns positive (nan if never)."""
        n = self.grid(40001)
        d = self.dphi(n)
        idx = np.where((d[:-1] < 0) & (d[1:] >= 0))[0]
        if len(idx) == 0:
            return np.nan
        i = idx[0]
        return brentq(self.dphi, n[i], n[i + 1], xtol=1e-13)

    # -- exact finite-G counting ---------------------------------------------
    def exact_occupation(self, x, G):
        """argmax over integer N of ln W(N) - x N, with the exact Gamma-function W."""
        N = np.arange(1, int(np.floor(G * self.n_max)) + 1)
        d = G * self.y(N / G)
        ok = d > 0
        N, d = N[ok], d[ok]
        lnw = gammaln(N + d) - gammaln(N + 1) - gammaln(d)
        return N[np.argmax(lnw - x * N)] / G


def hw_closed_form(x, g):
    """Wu's law n = 1 / (w + g), with w^g (1 + w)^(1 - g) = e^x."""
    f = lambda lw: g * lw + (1 - g) * np.log1p(np.exp(lw)) - x
    lw = brentq(f, -800.0 / max(g, 1e-9), 800.0)
    return 1.0 / (np.exp(lw) + g)
