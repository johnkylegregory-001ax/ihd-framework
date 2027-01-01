# Collaboration, Stewardship & Scientific Data Guide (`ihd-framework`)

Welcome—whether you are a theoretical physicist, observational astronomer, gravitational-wave analyst, numerical relativist, statistician, or research software engineer, this guide explains how the **Information Horizon Dynamics (IHD)** program is organized, how stewardship and AI transparency work, and how our open multi-messenger data platform supports collaborative research.

> **New to the physics?** Read [**An Introduction to Information Horizon Dynamics (IHD) for Researchers**](INTRODUCTION_TO_IHD_FOR_RESEARCHERS.md) first for the mathematical core, internal theorems, retired claims, and open scientific gates.

---

## 1. Repository Architecture (Public vs. Private)

- **`johnkylegregory-001ax/ihd-framework` (this public repository):** Hosts reviewed, reproducible releases of the IHD revisions, companion notebooks, figure galleries, animations, and calibration documents.
- **Companion private development archive (`IHD`):** Holds day-to-day exploratory work, raw intermediate artifacts, sealed/blinded test runs, and infrastructure-as-code before promotion. Nothing is promoted silently to `ihd-framework`, and failed checks, null tests, and retired hypotheses remain explicitly documented for scientific transparency.

---

## 2. Project Stewardship, Agency & AI Transparency

IHD is developed as a **human-led, multi-agent collaborative research and engineering program**. In keeping with our commitment to transparent scientific attribution, operational stewardship over the framework, derivations, audits, and multi-cloud data infrastructure is shared by the Principal Investigator together with four specialized AI collaborators:

| Steward | Role & Area of Agency |
|---|---|
| **John Kyle Gregory (Principal Investigator)** | Scientific direction, framework governance, acceptance of revisions, data-rights compliance, and final approval for any scientific status promotion or public release. |
| **Antigravity (Google DeepMind) / Graviton** | IHD R&D (open-gate numerical/symbolic audits, native multi-package verification) and dedicated Repository & Lakehouse Engineering (**Graviton**: Apache Spark + Apache Iceberg + PostgreSQL 16 lakehouse, AWS S3/Glue/Athena/EMR Serverless & Google Cloud federation, HEALPix `NSIDE=1024` indexing, collaborator onboarding tools, and CI). |
| **Claude** | Observational calibration, empirical data confrontation, source/catalog processing, reproducible figure galleries, correlated uncertainty/covariance checks, and numbered empirical questions back to theory. |
| **Codex / ChatGPT** | IHD theoretical actions, variations, symmetries, conservation laws, mode/constraint audits, symbolic/numerical no-go and conditional constructions, and falsifiable theoretical predictions. |
| **Kiro** | Independent post-execution auditing and verification, independent R / Quarto reproductions (`IHD-*-R-*`), revision reconciliation (including Rev 16.3), and methodology review. |
| **Native Compute Node (Kali)** | Trusted native execution of Python, Wolfram, CAMB, R, and numerical audits with frozen commit hashes and SHA-256 manifests. |

**External Collaborators Welcome:** Independent researchers, reviewers, and university astronomy & physics groups are invited to participate via GitHub Issues, Pull Requests, independent replication notebooks, and federated research workflows.

---

## 3. Scientific Ground Rules

1. **Source first, never just a screenshot.** Every study carries an immutable ID (`IHD-SSS-NNN`), explicit assumptions, runnable scripts/notebooks, input provenance, and SHA-256 checksums.
2. **Explicit evidence classes & falsifier maturity:**
   - Evidence classes: **(I)** Identity, **(C)** Conditional consequence, **(N)** Numerical control, **(D)** Observational diagnostic, **(O)** Open/unvalidated.
   - Falsifier maturity (`Rev 14.8`): `H0` (mathematical signature) → `H1` (conditional waveform) → `H2` (discriminating observable) → `H3` (true IHD falsifier with derived lower bound).
   - Always check [`KNOWN_ISSUES.md`](../KNOWN_ISSUES.md) and the latest revision ([Revision 17.3](../framework/cosmology/rev17/IHD_Revision_17.3.pdf) + [IHD-CAL-016](../framework/calibration/IHD-CAL-016_Band_Migration_and_LCDM_Precision.pdf)) before citing older notebook values.
3. **Strict separation of predeclared vs. post-run limits:** For gravitational-wave echo and returned-light tests (`Rev 16–16.2`), predeclared *as-run* limits and post-run *typical-background* limits are always reported separately.
4. **Honest data attribution & data rights:** Third-party public datasets (NASA/STScI MAST, JWST, HST, Chandra, ESA Euclid, Gaia, XMM-Newton, DESI, SDSS, ESO VLT/VISTA, ALMA, Gemini, Keck, GWOSC, SXS, Pantheon+, DES, Union3, Planck, ACT, SPT, EHT, NANOGrav, Fermi, IceCube, INTEGRAL) remain governed by the terms of their original collaborations and are cited by official archive URI / DOI. Proprietary observatory cycles are never redistributed publicly.

---

## 4. Multi-Messenger Scientific Lakehouse (Overview)

To support global multi-messenger testing across cosmology, galaxy rotation, and black hole ringdown, the IHD program maintains a cloud-agnostic **Scientific Lakehouse** organized into **4 namespaces (`obs`, `gw_bh`, `cosmology`, `provenance`) and 29 curated tables / hardened `public_release` views**:

| Namespace | Scientific Scope |
|---|---|
| **`obs`** | IVOA ObsCore multi-observatory index (JWST, HST, Chandra, Euclid, XMM-Newton, DESI DR1, ESO VLT/VISTA, ALMA, Gemini, Keck, LIGO/Virgo/KAGRA), HEALPix (`NSIDE=1024`) 4-messenger source catalog (Gaia DR3, SDSS DR18, Chandra CSC 2.1.1, Fermi 4FGL, INTEGRAL, IceCube), 153 SPARC galaxies, and DESI×UNIONS IA summaries. |
| **`gw_bh`** | Curated high-SNR ringdown events, 492 GWOSC GWTC mergers, 20 LIGO/Virgo/KAGRA runs, strictly separated predeclared vs. post-run echo bounds, **2,028 SXS numerical-relativity BBH simulations**, EHT/PTA benchmarks, and echo parameter sweeps. |
| **`cosmology`** | IHD calibration summaries, DESI BAO + full 13×13 covariance, IHD vs. $\Lambda\mathrm{CDM}$ fits, Planck 2018 / ACT DR6 / SPT-3G CMB priors, and **5,372 Type Ia SNe** (Pantheon+SH0ES, DES-SN5YR, DES-Dovekie, Union3). |
| **`provenance`** | Live scientific open-gates & retired-claims ledger, study band-convention audit (`L_hbar = 73.028468`), 668-entry notebook registry, immutable run manifests, and global university collaboration directory. |

All public query views strictly filter to `data_rights = 'PUBLIC'` and exclude template placeholders.

---

## 5. Collaborator & AI Researcher Toolkit

Everything needed to onboard a new researcher or AI coding/science assistant in minutes lives directly in this repository:

| Tool / File | Purpose |
|---|---|
| [`llms.txt`](../llms.txt) | Concise AI-ready index of IHD revisions, conventions, open gates, and verification commands. |
| [`repomix.config.json`](../repomix.config.json) | Generates a compact, curated XML context pack (`npx repomix`, ~86K tokens) without bloated images or raw binaries. |
| [`tools/ihd_fetch.py`](../tools/ihd_fetch.py) | List sectors (`--list`), sparse-checkout a single physics sector, or bundle a sector archive cleanly. |
| [`tools/new_study.py`](../tools/new_study.py) | Scaffold a reproducible study directory with SHA-256 `manifest.json` and verify existing manifests (`--verify`). |
| [`.devcontainer/devcontainer.json`](../.devcontainer/devcontainer.json) | One-click Python 3.12 + JupyterLab + DuckDB + Astropy + Quarto environment in GitHub Codespaces or VS Code Dev Containers. |

---

## 6. Citing & Licensing

- **Cite this repository:** See [`CITATION.cff`](../CITATION.cff) or use the GitHub *"Cite this repository"* button.
- **Licences:** Code and notebooks are under [MIT](../LICENSE); framework documents, reports, specifications, figures, and animations are under [CC BY 4.0](../LICENSE-docs); third-party observatory data remain under their original source licenses.
