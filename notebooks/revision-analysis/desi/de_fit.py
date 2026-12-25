"""Joint DESI BAO + CMB prior + supernova likelihood for LCDM, w0wa and the IHD background.

All three models share one code path.  CAMB supplies the background: the sound
horizons r_* and r_drag, the acoustic angle theta_*, and distances.  The IHD
sector enters CAMB as a tabulated equation of state w_I(a) obtained from the
implicit IHD expansion law (Revision 15.4), which is the corpus's P-B0 branch.

Data
    BAO   DESI DR2, 13 points with covariance (CobayaSampler/bao_data)
    CMB   DESI DR2 Appendix A Gaussian prior on (theta_*, omega_b, omega_bc)
    SN    Pantheon+, Union3, DES-SN5YR, DES-Dovekie (CobayaSampler/sn_data),
          absolute magnitude marginalised analytically

Free parameters: omega_b, omega_c, h, plus (w0, wa) for the evolving model.
"""

import os

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

from pathlib import Path

import camb
import numpy as np
from scipy.optimize import minimize
from scipy.stats import chi2 as chi2_dist
from scipy.stats import norm

HERE = Path(__file__).parent
DATA = HERE / "data"
L_LOG = 73.94740646          # Revision 14.4
C_KMS = 299792.458

# DESI DR2 (arXiv:2503.14738) Appendix A, eqs. A1-A2
CMB_MEAN = np.array([0.01041, 0.02223, 0.14208])
CMB_ICOV = np.linalg.inv(1e-9 * np.array([[0.006621, 0.12444, -1.1929],
                                          [0.12444, 21.344, -94.001],
                                          [-1.1929, -94.001, 1488.4]]))

# -- BAO ------------------------------------------------------------------------
_rows = [ln.split() for ln in (DATA / "desi_gaussian_bao_ALL_GCcomb_mean.txt").read_text().splitlines()
         if ln.strip() and not ln.startswith("#")]
BAO_Z = np.array([float(r[0]) for r in _rows])
BAO_D = np.array([float(r[1]) for r in _rows])
BAO_Q = np.array([r[2].split("_")[0] for r in _rows])
BAO_ICOV = np.linalg.inv(np.loadtxt(DATA / "desi_gaussian_bao_ALL_GCcomb_cov.txt"))


# -- supernovae -------------------------------------------------------------------
class Supernovae:
    """Distance-modulus data with the absolute magnitude marginalised analytically."""

    def __init__(self, zcmb, zhel, mag, icov):
        self.zcmb, self.zhel, self.mag, self.icov = zcmb, zhel, mag, icov
        self.icov_one = icov.sum(axis=1)
        self.norm = self.icov_one.sum()

    def chi2(self, dm_of_z):
        d = self.mag - (5.0 * np.log10((1.0 + self.zhel) * dm_of_z(self.zcmb)) + 25.0)
        return d @ self.icov @ d - (self.icov_one @ d) ** 2 / self.norm


def _square(path):
    v = np.loadtxt(path)
    n = int(v[0])
    return v[1:].reshape(n, n)


def load_sn(name):
    sn = DATA / "sn"
    if name == "pantheonplus":
        t = np.genfromtxt(sn / "PantheonPlus/Pantheon+SH0ES.dat", names=True, dtype=None, encoding=None)
        keep = t["zHD"] > 0.01
        cov = _square(sn / "PantheonPlus/Pantheon+SH0ES_STAT+SYS.cov")[np.ix_(keep, keep)]
        return Supernovae(t["zHD"][keep], t["zHEL"][keep], t["m_b_corr"][keep], np.linalg.inv(cov))
    if name == "desy5":
        t = np.genfromtxt(sn / "DESY5/DES-SN5YR_HD.csv", names=True, delimiter=",")
        cov = _square(sn / "DESY5/covsys_000.txt") + np.diag(t["MUERR_FINAL"] ** 2)
        return Supernovae(t["zHD"], t["zHEL"], t["MU"], np.linalg.inv(cov))
    if name == "dovekie":
        t = np.genfromtxt(sn / "DES-Dovekie/DES-Dovekie_HD.csv", names=True, delimiter=",")
        with np.load(sn / "DES-Dovekie/covtot_inv_000.npz") as f:
            n, packed = int(f["nsn"][0]), f["cov"].astype(float)
        icov = np.zeros((n, n))                # inverse covariance, packed upper triangle
        icov[np.triu_indices(n)] = packed
        icov = icov + icov.T - np.diag(np.diag(icov))
        return Supernovae(t["zHD"], t["zHEL"], t["MU"], icov)
    if name == "union3":
        zcmb, zhel, mb = np.loadtxt(sn / "Union3/lcparam_full.txt", usecols=(1, 2, 4), unpack=True)
        return Supernovae(zcmb, zhel, mb, np.linalg.inv(_square(sn / "Union3/mag_covmat.txt")))
    raise ValueError(name)


_SN_CACHE = {}


def supernovae(name):
    if name not in _SN_CACHE:
        _SN_CACHE[name] = load_sn(name)
    return _SN_CACHE[name]


# -- backgrounds ------------------------------------------------------------------
def _params(wb, wc, h, w0=-1.0, wa=0.0):
    return camb.set_params(H0=100.0 * h, ombh2=wb, omch2=wc, mnu=0.06, num_massive_neutrinos=1,
                           nnu=3.044, TCMB=2.7255, w=w0, wa=wa, dark_energy_model="ppf")


def f_i(delta):
    return 1.0 - (np.arctanh(delta) + delta) / L_LOG


_LNA = np.linspace(np.log(1e-5), 0.0, 3001)


def ihd_sector(wb, wc, h):
    """IHD sector on the standard matter + radiation content: returns (ln a, w_I, E^2, alpha_I)."""
    ref = camb.get_background(_params(wb, wc, h), no_thermo=True)
    omega_de = ref.get_Omega("de")
    other = (ref.hubble_parameter(np.exp(-_LNA) - 1.0) / (100.0 * h)) ** 2 - omega_de

    # normalisation today: Omega_de = alpha F_I(sqrt(alpha / (1 + alpha)))
    alpha = omega_de
    for _ in range(60):
        alpha = omega_de / f_i(np.sqrt(alpha / (1.0 + alpha)))
    # implicit expansion law: E^2 = other + alpha F_I(sqrt(alpha / (alpha + E^2)))
    e2 = other + omega_de
    for _ in range(60):
        e2 = other + alpha * f_i(np.sqrt(alpha / (alpha + e2)))
    ln_rho = np.log(alpha * f_i(np.sqrt(alpha / (alpha + e2))))
    w = -1.0 - np.gradient(ln_rho, _LNA) / 3.0
    return _LNA, w, e2, alpha


def background(model, wb, wc, h, w0=-1.0, wa=0.0):
    if model == "ihd":
        lna, w, _, _ = ihd_sector(wb, wc, h)
        pars = _params(wb, wc, h)
        de = camb.dark_energy.DarkEnergyPPF()
        de.set_w_a_table(np.exp(lna), w)
        pars.DarkEnergy = de
    elif model == "lcdm":
        pars = _params(wb, wc, h)
    elif model == "w0wa":
        pars = _params(wb, wc, h, w0, wa)
    else:
        raise ValueError(model)
    return camb.get_background(pars)


# -- total chi-square ---------------------------------------------------------------
N_PAR = {"lcdm": 3, "ihd": 3, "w0wa": 5}
_ZGRID = np.concatenate([[0.0], np.geomspace(1e-3, 2.6, 600)])


def chi2_parts(model, x, sn=None, cmb=True):
    wb, wc, h = x[:3]
    w0, wa = (x[3], x[4]) if model == "w0wa" else (-1.0, 0.0)
    if not (0.015 < wb < 0.03 and 0.05 < wc < 0.2 and 0.5 < h < 0.9):
        return None
    if model == "w0wa" and not (-3.0 < w0 < 1.0 and -3.0 < wa < 2.0 and w0 + wa < 0.0):
        return None
    res = background(model, wb, wc, h, w0, wa)
    der = res.get_derived_params()

    dm = res.comoving_radial_distance(BAO_Z)
    dh = C_KMS / res.hubble_parameter(BAO_Z)
    th = np.where(BAO_Q == "DM", dm, np.where(BAO_Q == "DH", dh, (BAO_Z * dm**2 * dh) ** (1.0 / 3.0))) / der["rdrag"]
    r = BAO_D - th
    out = {"bao": float(r @ BAO_ICOV @ r)}
    if cmb:
        r = np.array([der["thetastar"] / 100.0, wb, wb + wc]) - CMB_MEAN
        out["cmb"] = float(r @ CMB_ICOV @ r)
    if sn:
        grid = res.comoving_radial_distance(_ZGRID)
        out["sn"] = float(supernovae(sn).chi2(lambda z: np.interp(z, _ZGRID, grid)))
    return out


def chi2_total(model, x, sn=None, cmb=True):
    p = chi2_parts(model, x, sn, cmb)
    return 1e30 if p is None else sum(p.values())


X0 = {"lcdm": [0.02223, 0.1198, 0.682], "ihd": [0.02223, 0.1198, 0.682],
      "w0wa": [0.02223, 0.1198, 0.66, -0.75, -0.9]}
STEP = np.array([0.0003, 0.002, 0.01, 0.15, 0.4])


def fit(model, sn=None, cmb=True, x0=None, fixed=None, quick=False):
    """Best fit by repeated Nelder-Mead.  fixed = (w0, wa) profiles the other parameters.

    quick=True does one looser pass, enough for drawing profile contours.
    """
    if fixed is not None:
        f = lambda v: chi2_total("w0wa", np.concatenate([v, fixed]), sn, cmb)
        start = np.array(X0["lcdm"] if x0 is None else x0)
    else:
        f = lambda v: chi2_total(model, v, sn, cmb)
        start = np.array(X0[model] if x0 is None else x0)
    n = len(start)
    best = None
    tol = 1e-4 if quick else 1e-7
    for scale in ((0.5,) if quick else (1.0, 0.3, 0.1)):
        simplex = np.vstack([start] + [start + scale * STEP[i] * np.eye(n)[i] for i in range(n)])
        res = minimize(f, start, method="Nelder-Mead",
                       options={"initial_simplex": simplex, "xatol": tol, "fatol": tol, "maxiter": 4000})
        start = res.x
        if best is None or res.fun < best.fun:
            best = res
    return best.x, best.fun


def n_sigma(delta_chi2, dof=2):
    """Gaussian-equivalent significance of a chi-square improvement (DESI DR2 eq. 22)."""
    if delta_chi2 <= 0:
        return 0.0
    return float(norm.isf(chi2_dist.sf(delta_chi2, dof) / 2.0))
