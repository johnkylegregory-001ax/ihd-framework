"""Create one non-overwriting paper notebook per DESI–Euclid archive entry.

Sources: Literature/DESI_Euclid_2026/00_MANIFEST/PAPERS.json and each archived
paper PDF; IHD Revision 15.4 §§4–5 and analysis/desi/fit_bao.py.
Run with a Python environment containing nbformat (the ringdown notebook venv
on this host is suitable): python analysis/desi/build_literature_notebooks.py.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import nbformat as nbf

ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = ROOT / "Literature/DESI_Euclid_2026"
ATTACHMENTS = ARCHIVE / "10_NOTEBOOK_ATTACHMENTS"

# Redshifts are paper-specific where quoted; otherwise the list is empty.
# No synthetic observations, uncertainties, or covariances enter these specs.
SPECS = {
    "DESI-BAO-001": ("bao_full", [0.295, 0.706, 1.321, 2.33], {}, "Does the published DR2 BAO vector reproduce the archived IHD background diagnostic?"),
    "DESI-BAO-002": ("bao_angular", [0.4, 0.7, 1.0, 1.49, 2.1], {}, "What angular BAO scale follows from the existing IHD-conditioned ruler over the paper's 0.4<z<2.1 sample?"),
    "DESI-BAO-003": ("bao_validation", [0.295, 0.706, 1.321, 2.33], {}, "Is the archived DR2 BAO covariance numerically usable, and what does the existing IHD fit predict?"),
    "DESI-FSH-001": ("full_shape", [0.7], {"alpha_iso": [0.950, -0.016, 0.017], "alpha_AP": [1.030, -0.058, 0.064], "f_sigma8": [0.444, -0.047, 0.050]}, "What IHD geometric AP response occurs at the DR1 LRG2 effective redshift, without claiming an IHD growth fit?"),
    "DESI-FSH-002": ("primordial_features", [], {}, "What primordial-spectrum and bispectrum inputs are needed before oscillatory-feature constraints can test IHD?"),
    "DESI-FSH-003": ("simulation_priors", [], {}, "Can simulation-based full-shape priors be propagated through an IHD likelihood with released prior matrices?"),
    "DESI-FSH-004": ("combined_probes", [], {}, "Which DR1 clustering and external probes require a joint covariance before IHD reanalysis?"),
    "DESI-FSH-005": ("joint", [0.706, 1.321], {}, "Can DR1 full shape and DR2 BAO be jointly fit to IHD without dropping their cross-covariance?"),
    "DESI-FSH-006": ("bispectrum_joint", [0.706, 1.321], {}, "Can the bispectrum, power spectrum, and DR2 BAO be jointly fit to IHD with their mock cross-covariance?"),
    "DESI-LSS-001": ("void", [0.1, 0.3, 0.4, 0.8], {"bgs_voids": 1114, "lrg_voids": 216}, "How do the released BGS and LRG void redshift bins map into IHD comoving geometry?"),
    "DESI-LSS-002": ("groups", [], {"galaxies": 2229741, "area_deg2": 2680}, "What catalogue coverage is available for an IHD halo-occupation or growth test?"),
    "DESI-LSS-003": ("growth", [0.48], {"gamma_ap_free": [0.60, 0.07], "gamma_ap_fixed": [0.55, 0.05]}, "What does the AP-marginalized HETDEX growth-index result imply as an external benchmark, before an IHD perturbation prediction exists?"),
    "DESI-LYA-001": ("lyman_bao", [2.33], {}, "What is the IHD residual for the archived DR2 Ly-alpha BAO subblock at z=2.33?"),
    "DESI-LYA-002": ("multipoles", [2.33], {}, "What AP geometry is relevant to Ly-alpha multipoles, and which multipole covariance is needed?"),
    "DESI-LYA-003": ("lyman_mocks", [], {}, "Can the published synthetic Ly-alpha validation be rerun from available mocks?"),
    "DESI-LYA-004": ("lyman_ap", [2.33], {}, "What IHD AP factor F_AP=D_M H/c occurs near the DR2 Ly-alpha effective redshift?"),
    "DESI-LYA-005": ("lyman_fullshape_validation", [2.33], {}, "Can DR2 Ly-alpha full-shape biases and covariance be checked under an IHD background?"),
    "DESI-LYA-006": ("colore_mocks", [], {}, "Are CoLoRe-2LPT mocks available for a like-for-like IHD Ly-alpha validation?"),
    "DESI-LYA-007": ("holography", [], {}, "Can the released 1D flux power and emulator support a 3D Ly-alpha IHD test?"),
    "EUC-001": ("euclid_recipe", [0.9, 1.3, 1.8], {}, "Which IHD distance and growth functions would CLOE's theoretical recipe need?"),
    "EUC-002": ("euclid_code", [0.9, 1.3, 1.8], {}, "Can CLOE's code accept the bridge-corrected IHD background with consistent units?"),
    "EUC-003": ("euclid_forecast", [0.9, 1.3, 1.8], {}, "What IHD geometric response could enter CLOE forecasts once their covariance and derivatives are available?"),
    "EUC-004": ("euclid_validation", [0.9, 1.3, 1.8], {}, "Does the IHD distance integral pass an independent quadrature check before CLOE code comparison?"),
    "EUC-005": ("euclid_extended", [0.9, 1.3, 1.8], {}, "Which IHD perturbation observables remain unspecified for CLOE's extended probes?"),
    "EUC-006": ("euclid_systematics", [0.9, 1.3, 1.8], {}, "Which nuisance priors and cross-covariances are needed for an IHD Euclid systematics study?"),
    "EUC-007": ("cloelib", [0.9, 1.3, 1.8], {}, "Can cloelib's observable interface represent IHD background distances with explicit units?"),
    "EUC-008": ("cloelike", [0.9, 1.3, 1.8], {}, "Can cloelike evaluate an IHD likelihood after its data vector and covariance are supplied?"),
    "EUC-009": ("euclid_bypass", [0.9, 1.3, 1.8], {"purity": 0.74, "completeness": 0.45, "sigma_z": 9.4e-4}, "How does the simulated Euclid redshift-error width map to IHD radial distance over 0.9<z<1.8?"),
    "EUC-010": ("euclid_q1", [], {"area_deg2": 63.1, "objects_approx": 30000000}, "What is the scope of Q1 data, and does it yet provide a cosmology likelihood for IHD?"),
    "EXT-001": ("cmb_compression", [], {}, "Can CMBComp be applied to IHD before early-universe transfer functions and the compressed covariance are validated?"),
    "EXT-002": ("gp", [0.295, 0.706, 1.321, 2.33], {}, "How can the hierarchical GP expansion comparison avoid reusing the same DESI DR2 BAO likelihood?"),
    "LNS-001": ("lens", [], {"H0": 71.1, "H0_minus": 2.3, "H0_plus": 2.4}, "What is the precision of the paper's lensing H0 result, and what lens data are needed for IHD refitting?"),
    "SNI-001": ("inverse_ladder", [], {"H0_DES": 76.25, "H0_DES_sigma": 2.87, "H0_DES_legacy": 67.98, "H0_DES_legacy_sigma": 0.69, "rd_Mpc": 147.05}, "How large is the paper's DES-only versus DES-plus-legacy H0 shift, keeping overlapping SN samples separate?"),
    "SNI-002": ("local_ladder", [], {"H0_local": [73.499, 0.809], "H0_CMB_LCDM": [67.24, 0.35]}, "What published local-vs-CMB H0 comparison is reported, without treating it as an IHD H0 measurement?"),
}

SAMPLE = {
    "BAO": "DESI DR2 galaxy/quasar and Ly-alpha BAO; DR1 angular BAO overlaps tracers with DR1 3D BAO",
    "FSH": "DESI DR1 full-shape; joint papers include correlated DR2 BAO",
    "LYA": "DESI DR2 Ly-alpha forest; several papers reuse the same sightlines/mocks",
    "LSS": "DESI DR1 BGS/LRG for voids/groups; HETDEX PDR1 is a separate survey",
    "EUC": "Euclid methods, simulations, or Q1 release; not independent cosmological likelihoods",
    "CMB": "SPT/ACT/Planck compression, potentially overlaps existing CMB priors",
    "EXT": "DESI DR2 BAO plus Planck and Pantheon+; overlaps the existing IHD BAO fit",
    "LNS": "TDCOSMO lenses; paper's combined fit additionally reuses DESI/SN",
    "SNI": "DES-Dovekie/Pantheon+ SN; SNI-001 additionally reuses DESI DR2 BAO",
}

REGISTRY_SPECIALIZATION = {"EXT-001": "CMB"}

MODE_PLAN = {
    "bao_full": "Reproduce the DR2 compressed-vector IHD fit with its 13×13 covariance; report the profiled ruler and chi-square.",
    "bao_angular": "Acquire the DR1 angular alpha_perp vector, its mock covariance, and template fiducial distances; compare with theta_BAO=r_d/D_M, preserving DR1 3D overlap.",
    "bao_validation": "Acquire the paper's mock ensembles and pipeline settings; test bias and coverage against the already checked DR2 compressed covariance.",
    "full_shape": "Acquire the LRG2 joint covariance for alpha_iso, alpha_AP, and f sigma8; supply an IHD perturbation prediction before a three-observable chi-square.",
    "primordial_features": "Supply an IHD primordial P(k) and B(k), DESI DR1 window functions, measured spectra, and covariance before testing oscillatory templates.",
    "simulation_priors": "Obtain the simulation-trained prior density and DESI DR1 likelihood; compare posterior shifts under a declared IHD full-shape model.",
    "combined_probes": "Obtain the DR1 probe-level likelihood and cross-covariance, plus external-prior lineage; refit jointly only after overlap review.",
    "joint": "Obtain the ShapeFit DR1–DR2 joint vector and EZmock cross-covariance; the local DR2 BAO block alone cannot reproduce the joint fit.",
    "bispectrum_joint": "Obtain the bispectrum and power-spectrum vectors, window functions, and mock cross-covariance with DR2 BAO before any IHD amplitude fit.",
    "void": "Load the released BGS/LRG void catalogues and selection functions; recompute size functions in the paper's reconstructed coordinates and an IHD coordinate map.",
    "groups": "Load the released group catalogue, flux mask, completeness, and central/satellite flags; recompute satellite fraction by mass bin before model comparison.",
    "growth": "Acquire HETDEX monopole/quadrupole vectors, covariance, and AP treatment; compare only after an independent IHD growth prediction is specified.",
    "lyman_bao": "Use the archived DR2 Ly-alpha BAO subblock and its 2×2 covariance; do not add it beside the 13-point vector that already contains it.",
    "multipoles": "Acquire Ly-alpha multipole vectors, window, and covariance; compare AP dilation using the IHD F_AP diagnostic after fiducial conversion.",
    "lyman_mocks": "Acquire the synthetic Ly-alpha ensembles and recovered alpha estimates; test bias and coverage rather than treating mocks as new sky data.",
    "lyman_ap": "Acquire the DR2 Ly-alpha AP vector and covariance and its fiducial distance definitions; compare with IHD F_AP at the stated redshift.",
    "lyman_fullshape_validation": "Acquire full-shape mocks and recovered parameters; verify bias/coverage and the growth model before applying IHD geometry.",
    "colore_mocks": "Acquire CoLoRe-2LPT mock catalogues and analysis settings; compare synthetic correlation statistics to the paper's validation targets.",
    "holography": "Acquire DESI P1D data/covariance and the ForestFlow emulator; propagate 1D constraints to 3D flux power before an IHD comparison.",
    "euclid_recipe": "Implement the paper's 3×2pt and spectroscopic observables with an IHD perturbation spectrum, selection functions, and covariance.",
    "euclid_code": "Install the exact CLOE release and test the IHD H(z), distance, and growth callbacks against its code interface and fiducial units.",
    "euclid_forecast": "Combine the computed distance derivative with released CLOE observable derivatives and covariance; only then form a Fisher or posterior forecast.",
    "euclid_validation": "Compare the IHD distance-integral quadratures here; a CLOE validation requires the external code outputs and tolerance tables.",
    "euclid_extended": "Provide IHD weak-lensing, cluster, and CMB cross-correlation predictions plus their nuisance model before an extended-probe likelihood.",
    "euclid_systematics": "Obtain the nuisance-prior alternatives and full photometric/spectroscopic covariance; recompute posterior shifts, not just background distances.",
    "cloelib": "Verify background distance quadrature here; install cloelib and compare its same-input observable outputs when IHD callbacks are available.",
    "cloelike": "Provide a Euclid vector, full covariance, masks, and IHD theory predictions before evaluating the Gaussian likelihood.",
    "euclid_bypass": "Convert the paper's simulated sigma_z into radial distance here; ingest its redshift-dependent selection, purity, and interloper files before clustering inference.",
    "euclid_q1": "Inventory Q1 survey area and object count; obtain a cosmology-ready selection and covariance before using Q1 as an IHD likelihood.",
    "cmb_compression": "Obtain CMBComp's compressed vector/covariance and validate IHD early-time transfer functions and sound horizon before using CMB distances.",
    "gp": "Validate the kernel matrix mathematically here; use the paper's posterior samples/covariance for comparison, never add its reused DR2 BAO as independent data.",
    "lens": "Obtain lens time delays, image/kinematic likelihoods, and selection model; compute IHD time-delay distances rather than substituting the paper's LCDM H0.",
    "inverse_ladder": "Acquire DES-Dovekie homogeneous and legacy SN vectors/covariances plus DR2 BAO cross-use map; refit IHD H(z) with the paper's sound-horizon prior.",
    "local_ladder": "Acquire corrected SN calibrator/host data and covariance; assess local H0 under its calibration model without substituting CMB-LCDM H0 into IHD.",
}


def build_notebook(paper_id: str, record: dict, spec: tuple) -> nbf.NotebookNode:
    mode, z_values, published, question = spec
    parts = paper_id.split("-")
    specialization, number = (parts[1], parts[2]) if len(parts) == 3 else (parts[0], parts[1])
    specialization = REGISTRY_SPECIALIZATION.get(paper_id, specialization)
    notebook_id = f"IHD-{specialization}-{number}"
    title = record["title"].replace("\\Euclid", "Euclid")
    source = f"{record['canonical_source_url']} · archived {record['arxiv_version']} · SHA-256 `{record['pdf_sha256']}`"
    source_file = record["pdf_location"]
    research_gate = "PASS" if mode == "bao_full" else "UNRESOLVED"
    cells = [
        nbf.v4.new_markdown_cell(f"# {notebook_id} · {title}\n\n## tl;dr\nThis executable companion audits one verified paper and computes only what the archived inputs support. Its gate table below states the usable result; **no new IHD matter-fraction closure is claimed**.\n\n**Scientific question:** {question}"),
        nbf.v4.new_markdown_cell(f"## Context & Methods\n\n**Paper:** {source}\n\n**Archived PDF:** `{source_file}`\n\n**IHD sources:** `corpus/text/IHD_Revision_15_4_Open_Item_Closure_and_PSD_Gate_Freeze.txt`, §§4–5, 11; `analysis/desi/fit_bao.py`; `analysis/desi/results.json`. The Rev 15.4 background is an **observationally conditioned diagnostic**. Its historical `L_log` is kept as coded; later theory-side normalization is not silently substituted.\n\n### Key Assumptions\nThe flat-background distances use the Rev 15.4 bridge-corrected implicit equation. Geometry uses $E(z)=H(z)/H_0$, $D_M/(c/H_0)=\\int_0^z dz'/E(z')$, $D_H/(c/H_0)=1/E(z)$, and $F_{{AP}}=D_M H/c$. The BAO ruler $A=c/(H_0r_d)$ is profiled in the existing fit. It does not identify $H_0$ or $r_d$ separately. No paper's published $\\Lambda$CDM matter fraction is inserted into IHD theory closure."),
        nbf.v4.new_markdown_cell(f"## Data\n\nThe local archive records this paper as `{record['verification_status']}`. Its PDF hash is checked at execution. Paper-specific numerical summaries below were transcribed from the archived PDF and are used only for arithmetic or context. The full paper likelihood/catalogue is treated as unavailable unless a local data vector and covariance are actually read.\n\n**Observation reuse:** {SAMPLE[specialization]}. No likelihoods are stacked in this notebook.\n\n**Paper-specific calculation gate:** {MODE_PLAN[mode]}"),
        nbf.v4.new_code_cell("from pathlib import Path\nimport sys, json, numpy as np\nfrom IPython.display import display\nfrom pprint import pprint\nstart = Path.cwd()\nROOT = next(p for p in (start, *start.parents) if (p / 'pyproject.toml').exists() and (p / 'corpus').exists())\nsys.path.insert(0, str(ROOT / 'analysis/desi'))\nimport literature_notebook_support as ihd_nb\nARCHIVE = ROOT / 'Literature/DESI_Euclid_2026'\n" + f"PAPER_ID = {paper_id!r}\nMODE = {mode!r}\nZ_VALUES = {z_values!r}\nPUBLISHED = {published!r}\nNOTEBOOK_ID = {notebook_id!r}\n" + "record = json.loads((ARCHIVE / '10_NOTEBOOK_ATTACHMENTS' / PAPER_ID / 'paper_reference.json').read_text())\nsource = ihd_nb.source_gate(ROOT, record)\nprint('Source integrity:', source['status'], source.get('sha256', source.get('reason')))"),
        nbf.v4.new_markdown_cell("## Results\n\n### 1. Paper-specific diagnostic and IHD geometry\nThe calculations below are conditional on the archived Rev 15.4 observational baseline. They do not replace the paper's own fit or establish IHD perturbation physics."),
        nbf.v4.new_code_cell("diagnostic = ihd_nb.case_diagnostic(ROOT, PAPER_ID, MODE, Z_VALUES, PUBLISHED)\npprint({k: v for k, v in diagnostic.items() if k != 'geometry'}, width=110, depth=4)\nif 'geometry' in diagnostic:\n    display(__import__('pandas').DataFrame(diagnostic['geometry']['rows']).round(6))"),
    ]
    if z_values:
        cells.extend([
            nbf.v4.new_markdown_cell("### 2. Geometry figure\nThe plotted AP ratio compares IHD and flat $\\Lambda$CDM at the **same observational matter fraction**. It is a background sensitivity check, not a likelihood ratio. Redshifts come from this paper's stated range or the declared diagnostic grid."),
            nbf.v4.new_code_cell("import matplotlib.pyplot as plt\nrows = diagnostic['geometry']['rows']\nfig, ax = plt.subplots(figsize=(6.4, 3.7))\nax.plot([r['z'] for r in rows], [r['AP_ratio_IHD_to_LCDM'] - 1 for r in rows], 'o-', color='#205b91', lw=1.8)\nax.axhline(0, color='#343a40', lw=0.8)\nax.set(xlabel='Redshift z', ylabel='IHD / LCDM AP ratio − 1', title='Bridge-corrected IHD background AP response')\nax.grid(alpha=0.25)\nfig.tight_layout()\nplt.show()"),
        ])
    cells.extend([
        nbf.v4.new_markdown_cell(f"## Takeaways and gates\nA **PASS** verifies an implemented check only. **UNRESOLVED** means the paper's likelihood, mocks, catalogue, IHD perturbation law, or independent microscopic $\\epsilon_I$ normalization is still needed. The gate table is written beside this notebook as JSON.\n\nThe paper-specific science gate starts as `{research_gate}`: this notebook never promotes a partial calculation into an IHD constraint."),
        nbf.v4.new_code_cell("has_bao_cov = 'archived_bao_covariance' in diagnostic\nscience_gate = diagnostic.get('bao_full_fit', {}).get('status', 'UNRESOLVED')\ngates = {\n    'source_integrity': source['status'],\n    'background_units': diagnostic.get('geometry', {}).get('status', 'UNRESOLVED' if not Z_VALUES else 'FAIL'),\n    'covariance': diagnostic['archived_bao_covariance']['status'] if has_bao_cov else 'UNRESOLVED',\n    'observation_reuse_control': 'PASS',\n    'paper_specific_IHD_likelihood': science_gate,\n    'independent_IHD_theory_matter_fraction': 'UNRESOLVED',\n}\nblocked = []\nif gates['covariance'] == 'UNRESOLVED': blocked.append('Paper-specific measurement vector and full covariance not archived locally')\nif science_gate == 'UNRESOLVED': blocked.append('Full paper likelihood/catalogue, fiducial conventions, and where applicable perturbation or nuisance model not validated for IHD')\nblocked.append('Independent microscopic epsilon_I normalization required for theory matter-fraction closure')\nresult = {'notebook_id': NOTEBOOK_ID, 'paper_id': PAPER_ID, 'paper_arxiv_id': record['arxiv_id'], 'paper_url': record['canonical_source_url'], 'source': source, 'sample_overlap': " + repr(SAMPLE[specialization]) + ", 'gates': gates, 'blocked_items': blocked, 'diagnostic': diagnostic}\noutput = ARCHIVE / '10_NOTEBOOK_ATTACHMENTS' / PAPER_ID / f'{NOTEBOOK_ID}_results.json'\nihd_nb.save_result(output, result)\nprint('Gate status:', gates)\nprint('Machine-readable output:', output)"),
    ])
    return nbf.v4.new_notebook(cells=cells, metadata={"kernelspec": {"display_name": "Python 3", "language": "python", "name": "python3"},
                                                "language_info": {"name": "python"},
                                                "ihd_paper_id": paper_id, "ihd_notebook_id": notebook_id})


def main() -> None:
    directories = sorted(p for p in ATTACHMENTS.iterdir() if p.is_dir())
    if set(SPECS) != {p.name for p in directories}:
        raise RuntimeError(f"Specs/directories differ: {set(SPECS) ^ {p.name for p in directories}}")
    for folder in directories:
        record = json.loads((folder / "paper_reference.json").read_text())
        paper_id = folder.name
        parts = paper_id.split("-")
        specialization, number = (parts[1], parts[2]) if len(parts) == 3 else (parts[0], parts[1])
        specialization = REGISTRY_SPECIALIZATION.get(paper_id, specialization)
        notebook_id = f"IHD-{specialization}-{number}"
        path = folder / f"{notebook_id}.ipynb"
        if path.exists():
            print("SKIP existing", path)
            continue
        notebook = build_notebook(paper_id, record, SPECS[paper_id])
        nbf.validate(notebook)
        with path.open("x") as stream:
            nbf.write(notebook, stream)
        print("CREATED", path)


if __name__ == "__main__":
    main()
