"""Observable predictions for the IHD background plus the coherent T-B1 response.

Baseline: IHD P-B0 background through CAMB (as in analysis/desi/de_fit.py), parameters
(omega_b, omega_c, h).  Response: one coherent regular mismatch mode released from rest at
z_i with amplitude phi_i; s = phi_i^2 >= 0 is the single response parameter.

    E^2(z) = E_b^2(z) + rho_Phi(z) / rho_c0        (additive-excitation closure, Rev 10.1 section 11)

The transfer coefficients B and Q are evaluated on the baseline background.  Above z_i the
corpus does not define the mode; `extension` chooses "frozen" (rho_Phi constant at its z_i
value) or "off" (no response).  Early-universe quantities (r_*, r_drag, z_*) are unaffected.
"""

import sys
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "desi"))
import de_fit as D  # noqa: E402

from response import coherent_energy, ihd_background  # noqa: E402

Z_I = 3.0
OMNU_H2 = 0.06 / 93.14


class Prediction:
    """Distances and derived quantities for one parameter point."""

    def __init__(self, wb, wc, h, s=0.0, closure="S", z_i=Z_I, extension="frozen", base="ihd"):
        res = D.background(base, wb, wc, h)
        der = res.get_derived_params()
        self.rdrag, self.rstar, self.zstar = der["rdrag"], der["rstar"], der["zstar"]
        self.h, self.wb, self.wc = h, wb, wc
        dh0 = D.C_KMS / (100.0 * h)                       # c / H0(baseline) in Mpc

        omega_m = (wb + wc + OMNU_H2) / h**2
        omega_r = res.get_Omega("photon") + res.get_Omega("neutrino")
        bg = ihd_background(omega_m, omega_r, z_max=z_i, points=1501)
        z = bg.z
        e_b = res.hubble_parameter(z) / (100.0 * h)
        if s > 0.0:
            rho, _ = coherent_energy(bg, closure, np.sqrt(s))
        else:
            rho = np.zeros_like(z)
        self.rho0, self.rho_i = float(rho[-1]), float(rho[0])
        e = np.sqrt(e_b**2 + rho)
        self.h0_true = 100.0 * h * e[-1]

        # comoving distance for z <= z_i:  D_M = (c/H0) int_N^0 e^{-N'} / E dN'
        integrand = CubicSpline(bg.n, np.exp(-bg.n) / e)
        anti = integrand.antiderivative()
        self._z, self._dm, self._e = z[::-1], dh0 * (anti(0.0) - anti(bg.n))[::-1], e[::-1]
        self._dh0 = dh0

        # distance to last scattering
        zz = np.geomspace(1.0 + z_i, 1.0 + self.zstar, 600) - 1.0
        eb = res.hubble_parameter(zz) / (100.0 * h)
        tail = res.comoving_radial_distance(self.zstar) - res.comoving_radial_distance(z_i)
        if s > 0.0 and extension == "frozen":
            f = 1.0 / np.sqrt(eb**2 + self.rho_i) - 1.0 / eb
            tail += dh0 * np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(zz))
        elif extension not in ("frozen", "off"):
            raise ValueError(extension)
        self.dm_star = self._dm[-1] + tail

    def dm(self, z):
        return np.interp(z, self._z, self._dm)

    def e(self, z):
        return np.interp(z, self._z, self._e)

    # -- model vectors ---------------------------------------------------------------
    def bao(self):
        dm = self.dm(D.BAO_Z)
        dh = self._dh0 / self.e(D.BAO_Z)
        dv = (D.BAO_Z * dm**2 * dh) ** (1.0 / 3.0)
        return np.where(D.BAO_Q == "DM", dm, np.where(D.BAO_Q == "DH", dh, dv)) / self.rdrag

    def cmb(self):
        return np.array([self.rstar / self.dm_star, self.wb, self.wb + self.wc])

    def sn_mu(self, sn):
        return 5.0 * np.log10((1.0 + sn.zhel) * self.dm(sn.zcmb)) + 25.0


def chi2_parts(p, sn_name=None):
    """Chi-square against the observed data (used only after the contract is frozen)."""
    r = D.BAO_D - p.bao()
    out = {"bao": float(r @ D.BAO_ICOV @ r)}
    r = p.cmb() - D.CMB_MEAN
    out["cmb"] = float(r @ D.CMB_ICOV @ r)
    if sn_name:
        sn = D.supernovae(sn_name)
        d = sn.mag - p.sn_mu(sn)
        out["sn"] = float(d @ sn.icov @ d - (sn.icov_one @ d) ** 2 / sn.norm)
    return out
