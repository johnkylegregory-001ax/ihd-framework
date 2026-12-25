# T-B1 response: likelihood contract for the diagnostic fit

Frozen 2026-10-10, before any observed central value was evaluated with a nonzero response.
The commit that adds this file is the record; `fit_response.py` was first run on data after it.

## Status of this test

- This is a **diagnostic fitted-shape test** in the sense of Revision 14.9 §3 and §7. The amplitude is fitted, so the result "concerns closure shape, not the physical IHD amplitude".
- It is **not** F-10. No microscopic spectrum exists, so no amplitude is predicted (PSD gate open).
- Every data set used was published before the closures were written (August 2026), so by Revision 14.9 §7 all of them are post-hoc and none is consumed as a holdout. Roman-era and later data remain untouched.

## Model

- **Baseline:** IHD P-B0 background, parameters ω_b, ω_c, h (L_log = 73.94740646; one massive neutrino of 0.06 eV; N_eff = 3.044). Evaluated through CAMB as in `analysis/desi/de_fit.py`.
- **Response:** one coherent regular mismatch mode.
  - Equation: Revision 10.1 eq. 110, Φ'' + B Φ' + Q sinh Φ = 0, with the running-scale coefficients of Revision 14.11, B = 3 − χ* + χ_M and Q = 4√(α_I + E²)/(E M_Z), evaluated on the baseline.
  - Source: Revision 10.1 eq. 144, ρ_Φ/ρ_c0 = α_I[cosh Φ − 1 + η_M Φ'²/(2Q)], added to E² (additive-excitation closure).
  - Initial condition: at rest at z_i = 3, the grid edge of Revisions 14.10–14.11: Φ = φ_i, Φ' = 0.
  - Above z_i: ρ_Φ held at its z_i value ("frozen"). Declared variant: no response above z_i ("off").
  - One free parameter: s = φ_i² ≥ 0, scanned as φ_i from 0 to 2 in steps of 0.05.
- **Closures:** S, A and N with the Revision 10.1 §13 settings held fixed: M_Z0 = 0.8, β = 0.15, pulse amplitude 0.08 at z = 0.8 with σ_N = 0.25. These are the corpus's "stress-test settings", not predictions.
- **Null:** the same baseline with s = 0.

The full sinh equation is used because gate 4 (below) shows the detectable amplitude lies outside the linear domain s < 0.1 of decision D14.10-3. For s < 0.1 the model reduces to δ ln H = A² vᵀK_H v.

## Data

DESI DR2 BAO (13 points), the DESI DR2 CMB prior on (θ*, ω_b, ω_bc), and one supernova sample at a time: none, Pantheon+, Union3, DES-SN5YR, DES-Dovekie. Files and hashes as in `analysis/desi/data/`. Supernova absolute magnitude is marginalised analytically. H₀ and r_d are not fixed: both follow from the fitted parameters.

## Statistic

- T = χ²(s = 0) − min over s ≥ 0 of χ², with the baseline re-minimised at every s.
- Reference law: the boundary mixture ½δ₀ + ½χ²₁ (Revision 14.10 §2), so p = ½·P(χ²₁ ≥ T) for T > 0. Checked by a parametric bootstrap of 220 null mocks for DESI + CMB, closure S.
- Upper limit: the φ_i above the minimum at which χ² rises by 2.71 (one-sided 95%).
- Multiplicity: 3 closures × 5 data combinations = 15 correlated tests. All are reported. Any claim of preference requires the smallest p-value times 15 to be below 0.0027.

## What was established before data (gate 4, `gate4_design.py`)

Using covariances and redshifts only:

- The baseline has full rank 3 and the response direction is identifiable in every design.
- Conditional error σ(s) = 0.32–0.43. Expected 95% limit s = 0.55–0.73 (φ_i = 0.74–0.86). ΛCDM and IHD design fiducials agree to 0.3%.
- The linear domain is s < 0.1, where the largest response is δ ln H = 0.16–0.20%. That is 3 to 4 times below σ(s): the linear response is not detectable with these data.
- At the expected limit, today's expansion rate moves by −0.57 to −0.83 km/s/Mpc. The response lowers H₀.

## Reading of outcomes, fixed in advance

- T below about 2.7: no preference; report the upper limit on φ_i.
- T large in one closure only, or only with one supernova sample: not robust; report as such.
- A preference passing the multiplicity rule in all supernova samples would be a result about the template shape k(z), to be tested on held-out data. It would not establish the IHD amplitude.
