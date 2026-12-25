"""Reproducible diagnostics for the DESI–Euclid paper notebooks.

Physics source: IHD Revision 15.4, §§4–5, and analysis/desi/fit_bao.py.
The DESI fit is observationally conditioned; the independent epsilon_I closure
of Revision 15.4 §11 is deliberately left unresolved.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import quad


def repository_root(start: Path) -> Path:
    for candidate in (start.resolve(), *start.resolve().parents):
        if (candidate / "pyproject.toml").exists() and (candidate / "corpus").exists():
            return candidate
    raise FileNotFoundError("IHD repository root not found")


def source_gate(root: Path, record: dict) -> dict:
    paper = root / "Literature/DESI_Euclid_2026" / record["pdf_location"]
    if not paper.is_file():
        return {"status": "UNRESOLVED", "reason": "Archived PDF missing", "path": str(paper)}
    digest = hashlib.sha256(paper.read_bytes()).hexdigest()
    return {"status": "PASS" if digest == record["pdf_sha256"] else "FAIL",
            "sha256": digest, "expected_sha256": record["pdf_sha256"],
            "path": str(paper), "bytes": paper.stat().st_size}


def covariance_gate(cov: np.ndarray, n: int, labels: list[str] | None = None) -> dict:
    cov = np.asarray(cov, dtype=float)
    if cov.shape != (n, n) or not np.all(np.isfinite(cov)):
        return {"status": "FAIL", "reason": "Non-finite or wrong covariance dimensions"}
    symmetry = float(np.max(np.abs(cov - cov.T)))
    eig = np.linalg.eigvalsh((cov + cov.T) / 2)
    status = "PASS" if symmetry < 1e-10 and eig[0] > 0 else "FAIL"
    return {"status": status, "dimension": n, "labels": labels,
            "symmetry_max_abs": symmetry, "min_eigenvalue": float(eig[0]),
            "condition_number": float(eig[-1] / eig[0]) if eig[0] > 0 else None}


def geometry(root: Path, z_values: list[float], omega_m: float) -> dict:
    import sys
    sys.path.insert(0, str(root / "analysis/desi"))
    import fit_bao as base
    e_ihd = base.e_ihd(omega_m)
    e_lcdm = base.e_lcdm(omega_m)
    rows = []
    for z in z_values:
        if not (0 < z < 5):
            raise ValueError("Geometry diagnostic z must be in (0,5)")
        chi_i = quad(lambda t: 1 / e_ihd(t), 0, z, epsrel=1e-10)[0]
        chi_l = quad(lambda t: 1 / e_lcdm(t), 0, z, epsrel=1e-10)[0]
        ei, el = e_ihd(z), e_lcdm(z)
        rows.append({"z": float(z), "E_IHD": float(ei), "E_LCDM": float(el),
                     "H_ratio_IHD_to_LCDM": float(ei / el),
                     "dimensionless_DM_IHD": float(chi_i),
                     "dimensionless_DH_IHD": float(1 / ei),
                     "dimensionless_DM_LCDM": float(chi_l),
                     "F_AP_IHD": float(chi_i * ei),
                     "F_AP_LCDM": float(chi_l * el),
                     "AP_ratio_IHD_to_LCDM": float(chi_i * ei / (chi_l * el))})
    return {"rows": rows, "units": "E and F_AP dimensionless; DM and DH in c/H0",
            "status": "PASS" if all(r["E_IHD"] > 0 and r["dimensionless_DM_IHD"] > 0 for r in rows) else "FAIL",
            "interpretation": "Kinematic diagnostic at the existing Rev 15.4 observational IHD fit; not a new fit or perturbation prediction"}


def case_diagnostic(root: Path, paper_id: str, mode: str, z_values: list[float],
                    published: dict) -> dict:
    import sys
    sys.path.insert(0, str(root / "analysis/desi"))
    import fit_bao as base
    old_fit = json.loads((root / "analysis/desi/results.json").read_text())
    best = old_fit["Low-z BAO + Lya full-shape, 13"]["IHD"]
    om = best["omega_m"]
    result = {"mode": mode, "observational_baseline": {
        "source": "analysis/desi/results.json, Rev 15.4 low-z BAO + Ly-alpha full-shape fit",
        "omega_m_obs_given_IHD": om, "ruler_A": best["A"], "A_units": "dimensionless c/(H0 r_d)"},
        "published_summary": published,
        "theory_matter_fraction": {"status": "UNRESOLVED",
            "reason": "Independent microscopic epsilon_I normalization is absent; observational Omega_m is forbidden as its input"}}
    if z_values:
        result["geometry"] = geometry(root, z_values, om)

    if mode in {"bao_full", "bao_validation", "lyman_bao", "joint", "bispectrum_joint"}:
        cov = base.C_BAO
        result["archived_bao_covariance"] = covariance_gate(cov, len(base.D_BAO), base.Q_BAO)
        result["bao_units"] = {"status": "PASS" if set(base.Q_BAO) <= {"DM", "DH", "DV"} else "FAIL",
                               "observables": "D_M/r_d, D_H/r_d, D_V/r_d (dimensionless)",
                               "ruler": "A=c/(H0 r_d) dimensionless; H0 and r_d not separately identified"}
        if mode in {"bao_full", "bao_validation"}:
            model = base.e_ihd(om)
            chi2, a = base.profiled_chi2(model, base.DATASETS["BAO, all 13"])
            result["bao_diagnostic"] = {"chi2_all_13": float(chi2), "A_all_13": float(a),
                                        "note": "Existing DR2 BAO vector; do not append to the Rev 15.4 combined block"}
        if mode == "bao_full":
            reproduced = base.fit(base.e_ihd, base.DATASETS["BAO, all 13"])
            archived = old_fit["BAO, all 13"]["IHD"]
            omega_error = abs(reproduced["omega_m"] - archived["omega_m"])
            chi2_error = abs(reproduced["chi2"] - archived["chi2"])
            result["bao_full_fit"] = {"status": "PASS" if omega_error < 1e-8 and chi2_error < 1e-8 else "FAIL",
                "omega_m_obs_given_IHD": reproduced["omega_m"], "chi2": reproduced["chi2"],
                "A": reproduced["A"], "omega_regression_abs": omega_error,
                "chi2_regression_abs": chi2_error,
                "note": "Reproduces archived BAO-only IHD fit; remains observationally conditioned"}
        if mode == "lyman_bao":
            mask = np.isclose(base.Z_BAO, 2.33)
            d = base.D_BAO[mask]
            c = cov[np.ix_(mask, mask)]
            s = base.shape(base.e_ihd(om), base.Z_BAO[mask], [q for q, keep in zip(base.Q_BAO, mask) if keep])
            resid = d - best["A"] * s
            result["lyman_bao_diagnostic"] = {
                "covariance": covariance_gate(c, 2, [q for q, keep in zip(base.Q_BAO, mask) if keep]),
                "observed": d.tolist(), "predicted": (best["A"] * s).tolist(),
                "residual": resid.tolist(), "chi2_at_rev15_4_fit": float(resid @ np.linalg.solve(c, resid)),
                "note": "These two DR2 BAO points overlap the 13-point DR2 BAO vector; not independent of it"}
    if mode == "bao_angular":
        result["angular_bao"] = {"theta_deg": [float(np.degrees(1 / (best["A"] * row["dimensionless_DM_IHD"])))
                                               for row in result["geometry"]["rows"]],
                                 "units": "degrees", "assumption": "Uses the existing fitted ruler A, not an independent DR1 angular fit"}
    if mode == "void":
        result["published_count_check"] = {"total_voids": published["bgs_voids"] + published["lrg_voids"],
                                           "count_ratio_BGS_to_LRG": published["bgs_voids"] / published["lrg_voids"]}
    if mode == "groups":
        result["published_surface_density"] = {"galaxies_per_deg2": published["galaxies"] / published["area_deg2"],
                                                "units": "galaxies / deg^2"}
    if mode == "growth":
        result["published_growth"] = {"gamma_AP_free": published["gamma_ap_free"],
                                      "gamma_AP_fixed": published["gamma_ap_fixed"],
                                      "note": "Same HETDEX sample; estimates are correlated. No IHD growth law is supplied."}
    if mode == "full_shape":
        result["published_LRG2"] = {"alpha_iso": published["alpha_iso"],
                                    "alpha_AP": published["alpha_AP"], "f_sigma8": published["f_sigma8"],
                                    "note": "Paper's DR1 LRG2 constraints; joint covariance absent, so no chi-square or IHD growth fit"}
    if mode == "euclid_bypass":
        sigma_z = published["sigma_z"]
        result["radial_error"] = {"sigma_z": sigma_z,
            "sigma_r_times_H0_over_c": [float(sigma_z / row["E_IHD"]) for row in result["geometry"]["rows"]],
            "units": "dimensionless; multiply by c/H0 for Mpc",
            "note": "IHD-conditioned conversion of the paper's simulated redshift error, not measured Euclid cosmology"}
    if mode == "euclid_q1":
        result["published_density"] = {"objects_per_deg2_approx": published["objects_approx"] / published["area_deg2"],
                                       "units": "objects / deg^2", "note": "Q1 release inventory, not a clustering likelihood"}
    if mode == "inverse_ladder":
        result["published_H0_shift"] = {"DES_minus_DES_legacy_km_s_Mpc": published["H0_DES"] - published["H0_DES_legacy"],
            "note": "Nested overlapping SN samples; no independent-sample significance calculated"}
    if mode == "local_ladder":
        a, b = published["H0_local"], published["H0_CMB_LCDM"]
        result["published_nominal_difference"] = {"difference_km_s_Mpc": a[0] - b[0],
            "quadrature_sigma": float(np.hypot(a[1], b[1])), "note": "Published local vs CMB-LCDM comparison; not IHD H0"}
    if mode == "lens":
        result["published_precision"] = {"fractional_lower": published["H0_minus"] / published["H0"],
            "fractional_upper": published["H0_plus"] / published["H0"],
            "note": "Published flat-LCDM-conditioned H0; lens likelihood and kinematics are absent"}
    if mode == "gp":
        z = np.array(z_values)
        kernel = np.exp(-0.5 * ((z[:, None] - z[None, :]) / 1.0) ** 2)
        result["kernel_math_check"] = covariance_gate(kernel, len(z), [f"z={v}" for v in z])
        result["kernel_math_check"]["note"] = "Illustrative squared-exponential kernel check only; paper hyperparameters and data likelihood unavailable"
    if mode in {"euclid_validation", "cloelib"}:
        from scipy.integrate import fixed_quad
        efunc = base.e_ihd(om)
        checks = []
        for row in result["geometry"]["rows"]:
            z = row["z"]
            independent = fixed_quad(lambda x: np.array([1 / efunc(float(t)) for t in x]), 0.0, z, n=64)[0]
            checks.append({"z": z, "gauss_64_DM": float(independent),
                           "quad_DM": row["dimensionless_DM_IHD"],
                           "relative_error": float(abs(independent / row["dimensionless_DM_IHD"] - 1))})
        result["distance_quadrature_check"] = {"status": "PASS" if max(r["relative_error"] for r in checks) < 1e-8 else "FAIL",
            "rows": checks, "units": "D_M/(c/H0), dimensionless",
            "note": "64-point Gaussian quadrature vs adaptive quadrature on the same Rev 15.4 IHD law"}
    if mode == "euclid_forecast":
        step = 1e-3
        plus = geometry(root, z_values, om + step)["rows"]
        minus = geometry(root, z_values, om - step)["rows"]
        result["geometry_response"] = {"d_ln_DM_d_Omega_m": [
            float((np.log(p["dimensionless_DM_IHD"]) - np.log(m["dimensionless_DM_IHD"])) / (2 * step))
            for p, m in zip(plus, minus)], "redshifts": z_values,
            "note": "Finite-difference geometric derivative only; no Euclid Fisher forecast without its covariance"}
    return result


def save_result(path: Path, result: dict) -> None:
    path.write_text(json.dumps(result, indent=2, ensure_ascii=False) + "\n")
