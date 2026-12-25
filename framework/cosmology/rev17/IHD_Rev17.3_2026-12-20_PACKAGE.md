# IHD Revision 17.3 — integrated release package

**Research framework:** John Kyle Gregory  
**Revision date (Pacific):** 2026-12-20  
**Status:** theory and numerical audit; SPT-3G D1 v3.0.1 official KK likelihood inference **BLOCKED**.

## Files

- `Updates/IHD_Revision_17.3.pdf` — 54-page integrated mathematical research revision; retains the full Rev 17.2 technical text with additional Rev 17.3 sections.
- `Updates/IHD_Revision_17.3.tex` — compilable LaTeX source (requires figure PNGs in the source ZIP).
- `Updates/IHD_Revision_17.3_Source.zip` — LaTeX, figure assets, and build instructions.

## Research incorporated since 17.2

- Baryonic candidate `Omega_b/Omega_m ?= 1/(2*pi)` and derived matter remainder; algebraic `Omega_R/Omega_b=2*pi-1`; no physical matter-sector projector yet.
- HOR-045 covariance-aware ACT/Planck/DESI/FRB comparisons; HOR-046 exact ACT DR6 chain-derived baryon fraction, with reported mean 0.1537805231 and P(f_b>1/(2*pi))=0.02231599 under declared conventions.
- HOR-047 orbit-completion and m=±2 second-order angular selection; physical second metric-stress vertex remains open.
- HOR-050--055: two-mode clock participation, scale/covariance audit, physical metric-source identifiability, retarded kernel, finite-k vertices, and a conditional covariant S/I action.
- CMB-001--005: 17-bin GMV data/covariance diagnostics, CAMB reference, frozen IHD background, Weyl lensing projection, and numerical closure checks. Reported maxima over 7 tested multipoles: Nchi512/1024=0.001%; kmax25/50=0.052%; CAMB accuracy1/2=21.729%; extended Limber/CAMB accuracy2=5.608%. Last two remain OPEN.
- Mathematica companion notebook validation is deferred; no such runs are claimed by this revision.

## Source and evidence policy

Distinguishes mathematical identities in declared models, conditional relations, numerical controls, and observational diagnostics from unique IHD physical predictions. No claim of an official D1 likelihood fit or a derived one-third gravitational mass fraction is made.

## Build

Run `pdflatex IHD_Revision_17.3.tex` twice from the extracted source ZIP folder. Check the PDF after rendering. The PDF includes user-shared SPT notebook figures.

## Release trace

- PDF Git blob SHA: `a6927a5b8f01552feae371c3fe5fc3543b11b587` (build artifact)
- Source ZIP Git blob SHA: `f756620815558da5c72ff04bb01c1d9855e8d8cf`
- LaTeX Git blob SHA: `13484a2a09aa71c0e0c2c4f4032598f33d02b8bc`

This package appends to the existing Rev 17.2 release record without rewriting it.
