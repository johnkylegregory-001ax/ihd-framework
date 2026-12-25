# IHD Unified Framework — consolidation record (current: Revision 13)

Companion to `IHD_Unified_Framework_Rev13.pdf` (60 pp., 27 Aug 2026), built from the internal corpus
(V1–V3, LC2, Jewel Rev.5–10, Horizon Rev.1–3, Cosmology Rev.5, IHD Rev.7.1–11) reconciled against the
foundational-literature map in `corpus-map-rev3-review.md`. Rev.12 (53 pp.) is the first reading;
Rev.13 is the second, and supersedes it. This file is the durable record of *what was decided* so a
later session does not re-litigate it.

---

## 1. Architecture

**One kernel, four sectors.** The sectors share the accessibility kernel and — apart from the
normalization identity `G = c³/(4ħρ_I^H)` — no equations.

```
E_acc → f = Tr(ρ E_acc) → D_I = −ln f → g_I = 1 − e^{−D_I};  J_I = D_I′(0);  u^μ∇_μ D_I = Γ_I ≥ 0
   │
   ├── II  Statistics (Jewel):  y_g(n), λ = J_I/g₀
   ├── III Geometry:            X_A, G_A^μ, ℓ_I, A_u, collapse
   ├── IV  Horizon:             R^op_H, G_I (BKM), HIMI, Π^R_G, clocks
   └── V   Cosmology:           Â, Δ, ε_I, F_I, Φ, Z_Φ, K_O
```

Six axioms: (1) positive effect `0 ⪯ E_acc ⪯ 1`; (2) `f`, `D_I`, `g_I`; (3) exact state/effect split;
(4) multiplicative composition, additive depth only under factorization; (5) Forward Time `Γ_I ≥ 0`;
(6) response layer, not geometry — no second light cone.

## 2. Decisions (do not re-open without new argument)

| # | Decision |
|---|---|
| D1 | **Canonical Jewel kernel is self-consistent**: `y_g = 1 − g₀n − (B/2)n²`, `B = λg₀(1−g₀)`. The minimal excess kernel `(1−gn)e^{−χ_g}` is retired — proved unstable at the Fermi edge for every λ>0. Rev.9's compact spine still prints the unstable form; that is the bug. |
| D2 | **Canonical occupancy law is Fork B**, not the frozen `n = 1/(w+g_I)`. |
| D3 | **The weld**: `E_acc = Θ(Δ⁻¹−Â)` on `w(q) = 1/(4πL_log q³)` gives `f̄ = artanh Δ/L_log`. Material is Rev.5 (measure, gate, `f̄`) + Rev.9.1 (threshold); Rev.12 promotes, does not discover. |
| D4 | **Δ is the dressed law.** Rev.5's `√(1−4ħ²H²/E*²)` is the same map with `E* = E*_eff` — proved to 10 digits. With the bare scale it returns an imaginary Δ today (`2ħH₀/E*₀ = 1.190284`). |
| D5 | **`ρ_I = ε_I F_I(Δ)` is derived.** `F_I = (1−f̄) − C_eff` — the Rev.5 lapse variation with the dressed susceptibility. |
| D6 | **Perturbation sector suspended** — and see §3(a): the reason is far stronger than superseded susceptibilities. |
| D7 | **Shear rigidity forces a dynamical leaf.** θ≡0 ⇒ `R_LL = −σ²`; NEC ⇒ `σ_AB = 0`, `T_LL = 0`. So `B_σ = −iMωP` is *O(ε)*. Standard GR; the corpus never applied it. Makes Ashtekar–Krishnan / Hayward prerequisites. |
| D8 | **Schur signs**: bulk/edge `Ω_I + CᵀΩ_B⁻¹C` (lower-left block written −Cᵀ); coupled GR–IHD `L − W†G_I W`. Rev.3's pole-shift convention canonical. |
| D9 | **QM-reference `ḟ` retired** — double-counts the unitary channel, no projector-motion term. |
| D10 | **One status legend** ([E]/[D]/[C]/[O]/[S]) replacing five. Status does not propagate upward. |
| D11 | **Replacement Test framework-wide.** |
| **D12** | **Everything downstream of `E_acc` is channel-indexed** — `E_*^{(c)}`, `f^{(c)}`, `D_I^{(c)}`, `g_I^{(c)}`. *New in Rev.13.* There is no universal accessibility scale. This resolves C-2 and dissolves the He II burden paradox. **Price:** "the natural scale is ħH not Planck" becomes an observation about one channel, not a prediction. |

## 3. New in Revision 13

**(a) The quasi-static validity bound — the headline result.**
The perturbation closure's coupling has a closed form the corpus never writes:

```
ξ(z) = κ_I(z)/2 = α_I / (2E²(z)),      κ_I = ζ_I Δ²/(1−Δ²)
```
Validated: at Δ = 1/√3, κ_I = 1/2, ξ = 1/4, so `s_A = ξC_A = 0.005859441`, `γ_slip = 0.994175`,
`μ = 1.011788`, `Σ = 1.008841` — Rev.7.1's published numbers to every printed digit, from ξ alone.

The reduction's own expansion parameter is `τ = ξ A d`, `d = K²/3ℋ²`. Solving τ = 1:

| z | ξ | A_sharp | K_max^sharp | A_eff | K_max^eff |
|---|---|---|---|---|---|
| 0.00 | 0.35290 | +0.012260 | 0.00878 | 0.022497 | 0.00648 |
| 0.30 | 0.25763 | +0.001373 | 0.02766 | 0.020976 | 0.00708 |
| 1.00 | 0.11171 | −0.078356 | 0.00549 | 0.016281 | 0.01204 |
| 3.00 | 0.01729 | −1.990795 | 0.00352 | 0.007335 | 0.05794 |

*(K in h Mpc⁻¹.)* Rev.5/7.1 tabulate at **K = 0.02–0.2**. So the published μ, Σ, γ_slip were evaluated
**2–30× outside their own domain** — at K = 0.1, z = z_A, τ ≈ 198 — and the coefficient
`c = 1 + ξC − ξAd` **vanishes at K* ≈ 0.0065–0.0088 h/Mpc**, so the quoted LSS values sit on the far
side of a pole of the reduction.

**Corollary:** the "response shell" at z_A is not a feature inside a valid calculation. `K_max^sharp`
*peaks* at z ≈ 0.30 precisely because `A_sharp → 0` there — the shell is the thin island where the
calculation is valid at all, and its K⁻² narrowness is the K⁻² scaling of the validity boundary.

**(b) `A_eff > 0` identically** (since `3−Δ² ∈ (2,3)`), so the second dressed susceptibility never
changes sign. Rev.7.1's open question — does the Response-Reorganization Epoch survive as a
growth/lensing feature, a crossover, or a pure background inflection — is answered: **background
inflection only.** Caveat: this is the conclusion of the *substitution* `C_sharp,A_sharp → C_eff,A_eff`,
and substitution ≠ re-derivation, because under the dressed law `δS_L = ⟨δΞ̂_R⟩_L + δ⟨·⟩_L[Ξ̂_R]` and
the second term (the coarse-graining state's response) has no Rev.5 counterpart.

**(c) C-8 repaired, not suspended:** `det H_G = |Mω|⁴ A_SE² det G_I ≥ 0` with the positive metric `G_I`
in place of the curvature `H_D`.

**(d) C-5 downgraded:** the parity↔polarization intertwiner is the standard E/B decomposition of a
spin-−2 field. A dyad rotation gives `R_H → R_H R(2χ)ᵀ`, `det R = 1`, so **`A_SE = |det R_H|` and the
rank test are invariant — falsifier F-1 is not blocked.** Only the *entries* need conventions attached.

**(e) Closed-form Jewel occupancy law** (from Rev.12, retained):
```
Φ_J(n) = a ln w + (1−a) ln(1+w) = β(E−μ),   w = 1/n − g₀ − (B/2)n,  a = g₀ + Bn
n(w) = [ √((w+g₀)² + 2B) − (w+g₀) ] / B   →  1/(w+g₀)  as λ→0
```
Stability bracket simplifies to `(a+w)/[w(1+w)]` — positive with no case analysis on `1−a`, so
stability is unconditional even outside `λ ≤ (1+g₀)/2g₀`.

**(f) The Rev.10.2 repropagation** (from Rev.12, retained). Δ₀ = 0.6432433842, α_I = 0.7057919951,
F_I = 0.9809739071, E*₀ = 2.430522159e−33 eV, E*_eff = 3.778542024e−33 eV, ε_I = 5.479295479e−10 J m⁻³,
f̄₀ = 0.0103274317, C_eff,0 = 0.0086986613, A_eff,0 = 0.0224968079, ε_H0 = 0.4637578847,
q₀ = −0.5362421153, w_I0 = −0.9978256305, z_acc = 0.6500525259, z_A = 0.3261679033,
z_eq,I = 0.3115940549, Λ_I0 = 1.116207531e−52 m⁻², t₀ = 13.7927 Gyr.
Inputs: H₀ = 67.8134755, Ω_m0 = 0.307546469, Ω_I0 = 0.692363531, Ω_r0 = 9e−5, L_log = 73.9474, ζ_I = 1.
The solver reproduces every published Rev.7.1 and Rev.9/10 value to all quoted digits.

**Two corrections to published numbers.** Rev.7.1's printed `E*₀ = 2ħH₀√(Δ₀/(1−Δ₀²))` is a typesetting
artefact; correct is `2ħH₀Δ₀/√(1−Δ₀²)`. The calibration CSV's `α_I = 0.705908677` is `Ω_I0` divided by
the *Rev.7.1* `F_I`; correct value **0.7058279389**.

## 4. Contradiction register — after the Rev.13 re-derivation

Rev.12 registered 22. Rev.13 re-derived each. **Live column is now 8, of which 5 are editorial or
arithmetic.**

**Live:**
- **C-3** perturbation sector (see §3(a)). *Closes when:* derive `|L⟩`'s response to a metric
  perturbation, then the time-nonlocal kernel. Substitution alone is insufficient.
- **C-5′** normalization `N_ℓ` and E/B phase unfixed; `R^op_H` pointwise vs `B_σ` ℓm-diagonal.
- **C-9′** the overlap experiment's magnitude — half-resolved, see below.
- **C-19′** superseded acoustic numbers still stand in the text — resolved by adoption, needs striking.
- **C-22** bibliography omits Haldane 1991 / Wu 1994; Tomita & Takesaki are ghost citations.
- **C-23** *(new)* `ΔD_Q = 0.938` vs slope `∂_pD_Q = 0.794` differ by 18% in one table; fit intercept
  2.669 sits ≈3.9σ above the measured `D_Q(0) = 2.638 ± 0.008`.
- **C-24** *(new)* stale status tables contradict their bodies (Rev.9 §19 "λ OPEN" vs §13's closure;
  §21.1 prints 55% and 30% in adjacent paragraphs).
- **C-25** *(new)* the He II six-point MLE is reported as 2.26, 2.27 and ~2.3 in one document.

**Resolved in Rev.13:** C-2 (channel-indexing, D12) · C-8 (repaired with `G_I`) · C-9 (the overlap
"λ" scales with σ², i.e. second order, while `λ_occupancy` is first order in β_occ — *different orders,
so the measured quantity is not λ*; testing it against a bound on λ is a category error) ·
C-19 (both acoustic pairs reproduce exactly — `144.940/13966.072 → 1.037801` and
`144.935252/13963.135478 → 1.037985`; **adopt the §12 physical closure chain**, required correction
+0.3001% vs delivered +0.299485%).

**Dissolved / struck:** C-1 (`F_I` derived) · **C-6** (σ_μν is first order about FLRW so σ² is second
order — `δΞ_R = δΞ` exactly at linear order; the shear completion matters only at second order) ·
C-15 (`ε_I = E*I₊/2π` *is* the Energy Floor Integral) · the He II burden paradox (dissolved by D12).

## 5. Priority queue — restructured by tractability

**Track A — closable now (≈1 week; closes 5 of 8 live contradictions). Do this first.**
1. Withdraw every number resting on a mixed or superseded closure: Rev.5/7.1 μ,Σ,γ_slip tables, the
   response-shell redshifts, the Rev.8 §8 acoustic pair.
2. Repropagate the Rev.11 Stage-4 collapse diagnostics onto the Rev.10.2 registry (the structural
   results — `X_A^local → 0`, finite `r_s²Ξ_R` — are unaffected).
3. Relabel every response-cluster number balance-mode (`M_Z = 1`); give the `M_Z(0)=0.8` counterparts
   (`ω_map,0 = 4.50192e−18`, `Ω_Φ0 = 3.0678e−18`, `r₀ = 1.3967`).
4. Regenerate the stale status tables from their bodies; name the He II MLE of record.
5. Fix the bibliography (4 entries).
6. Acquire, in order: Petz–Hasegawa & Lashkari–Van Raamsdonk (they license `G_I` as an *information*
   metric) · Ashtekar–Krishnan & Hayward (forced by D7) · Anghel · Bardeen–Steinhardt–Turner.

**Track B — one derivation each**
- **B1. Compute `K_H` for the three microscopic closures against real `H(z)`.** No prerequisites,
  weeks of work, and the only falsifier that depends on neither the calibration debt nor the suspended
  perturbation sector. **Start here.**
- B2. Fix dyad + E/B phase, decompose `R^op_H` into ℓm → unlocks `Π^R_G` and F-2.
- B3. Derive `y_g` from the projector algebra (closes the statistics sector's last [C]).
- B4. Derive `g₀` for one system (currently only `λg₀ = J_I` is model-independent).
- B5. Discharge Mori (ii) Mori-orthogonal projector in the BKM product and (iii) the reduced propagator.
- B6. Rebuild `B_σ` on a dynamical MOTS leaf with the O(ε) ordering explicit.
- B7. **Derive `|L⟩`'s response to a metric perturbation, then the time-nonlocal kernel** → closes C-3
  and gives IHD its first way to be wrong about DESI/Euclid. Highest unlock in Track B, also hardest.
- B8. Determine or model `Ŝ_I(ω,q)`.

**Track C — the programme**
- C1. **Construct `E_acc` from IHD dynamics for one system.** Most tractable entry: the cosmological
  gate, where the weld supplies the form and only `E_*²Â`-as-second-variation-kernel is missing.
- C2. Prove `f → 1 ⇒ ρ_I^FS → 0` (Minkowski). GR half exact; IHD half owed.
- C3. Answer the firewall obligation — IHD holds P1–P3, so name which of P1/P2 breaks and at what scale.
- C4. **One quantity differing from GR + semiclassical QFT + membrane/holographic, no free parameters.**
  The bar the framework set for itself in Horizon Rev.1 and has not cleared.

**Critical path.** Observational: `B1 → F-10` (no prerequisites) ‖ `B7 → C-3 closes → μ,Σ → DESI/Euclid`
‖ `B2+B6 → Π^R_G → F-2 → C4`. Foundational: `C1 → all [C] tags → B3, B4, C2`.

## 6. Honesty ledger (what is fit vs predicted) — unchanged from Rev.12

`H₀`, `Ω_m0` anchored to DESI DR2 · `Ω_r0`, `ζ_I = 1` assumed · `L_log ≈ 73.9` **fitted** by a CMB-geometry
scan *and* independently equal to `ln(√(2π)T_P/T_γ) = 73.947` — striking, must not be used twice ·
`100θ* = 1.0411` **target-informed** by the corpus's own statement; `ℓ_A = π/θ*` is the same number
twice · surrogate `χ²: 4.3854 → 0.0` is a *solve* (4 params, 9 observables, 3 with targets identical to
the baseline to 16 digits) · **the 20-object residual improvement is circular** (model-vs-model, and the
improvement comes from adopting the reference's own parameters) · every χ² in the corpus lacks a dof
count and a covariance; no AIC/BIC anywhere.

## 7. Working artefacts

- `IHD_Unified_Framework_Rev13.pdf` / `.tex` — **current**, in `Documents/IHD/Jewel Distribution Docs/`.
- `IHD_Unified_Framework_Rev12.pdf` / `.tex` — first reading, superseded.
- `_extracted_text/` — plain-text extractions of all 37 corpus PDFs. Greppable; delete when done.
