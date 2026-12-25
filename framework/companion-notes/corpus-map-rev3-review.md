# IHD Foundational Corpus — Map, Tiers, and Rev4 Obligations

Compiled 27 Aug 2026 from the 71 PDFs in `Documents/IHD/Foundational Docs`, each read in full and placed against the Rev3 spine. Written **before** the IHD revision documents were available in the project; merge against Rev1/Rev2/Rev3 and the Jewel foundations doc on the next pass.

**Tiers.** T1 load-bearing (primary, refereed, can carry a derivation) · T2 supporting (solid specialist work; attribute, don't found on it) · T3 pointer only (cite as an example of an approach, or for its bibliography) · T4 do not cite.

---

## 1. Headline

The collection maps almost exactly onto IHD's own architecture. Five of eight layers have a complete T1 backbone.

**IHD's most contested move is its best supported one.** The Rev1 switch from a global event horizon to a quasi-local MOTS leaf is independently licensed twice:

- **Jacobson 1995** (PRL 75, 1260) derives the Einstein equation from local Rindler horizons whose defining condition at the point is θ = σ = 0 — the marginal condition itself — and states outright that it is "not necessary that the horizon be a black hole event horizon" (verbatim). It also fixes η = (4ħG)⁻¹, i.e. the 1/4, with no global horizon and no teleology.
- **Bousso 1999** (JHEP 07, 004) arrives at the same surface from covariance: a surface that is "marginally outer trapped and possesses three light-sheets" (verbatim), and his cosmological corollary singles out the apparent horizon as the largest region one can hope to treat as a Bekenstein system.

Rev4 should open the horizon sector with these two, not with Bekenstein and Hawking.

---

## 2. Nine findings that change Rev4

**01 · Lead with Jacobson (strengthen).** See above. Source the 1/4 from Jacobson — not from Casini, not from Ryu–Takayanagi.

**02 · The equilibrium shear vanishes identically (correct).** On a strictly non-expanding leaf, θ ≡ 0 along the generators, so null Raychaudhuri gives R_LL = −σ_AB σ^AB. Imposing NEC (T_LL ≥ 0) forces **σ_AB = 0 and T_LL = 0**. So B_σ cannot live on an isolated horizon. It must be an O(ε) object on a slowly-evolving/dynamical leaf with θ = O(ε), with σ² and T_LL entering the capacity balance at O(ε²). That is a good scheme but a perturbative one, and it induces an ordering in ε among t_g, t_S, t_E that Rev3 has not stated.

**03 · HIMI is modelled on Mori–Zwanzig, not yet a specialization (correct).** Mori 1965a gives exactly IHD's dressed response Ξ(z) = [z − iω + φ(z)]⁻¹ with the kernel defined by the reduced propagator. Four conditions must hold:
 (i) a KMS reference state (quasi-stationary horizon supplies it);
 (ii) P in B_σ = −iMωP must be the **Mori-orthogonal projector in the BKM product** (Mori eq. 2.13), not a geometric polarization projector chosen for tensorial reasons;
 (iii) Σ must be built with the **reduced** propagator e^{t(1−P)iL} (eq. 3.4) — Mori eq. (3.14) is the explicit statement that the full-propagator kernel is a *different object*; this is the condition most easily violated silently;
 (iv) the second FDT (eq. 3.12) must hold as an identity, not an assumption.
Until (ii) and (iii) are discharged, say "modelled on."

**04 · The Schur complement subtracts (correct).** For positive M = [[Ω_I, C],[Cᵀ, Ω_B]], the Schur complement is Ω_I − Cᵀ Ω_B⁻¹ C. Rev3 writes "+". That is correct only if Ω denotes an *inverse* metric (a covariance, conditional → marginal). State the convention or the criterion reads backwards — as written it double-counts harder.

**05 · The passivity bound is a tautology unless derived from Re R_H ⪰ 0 (correct).** If Γ is PSD, |Γ_SE|² ≤ Γ_SS Γ_EE is automatic Cauchy–Schwarz and constrains nothing. It becomes physical as the two-port form of passivity: Callen–Welton 1951 eq. (4-8), ⟨V²⟩ = (2/π)∫R(ω)E(ω,T)dω with E(ω,T) = ½ħω + ħω/(e^{ħω/kT}−1) — **keep the zero-point term**; Callen and Welton describe E(ω,T) as "the expression for the mean energy at the temperature T of an oscillator of natural frequency ω." Fluctuation positivity and R(ω) ≥ 0 are the same statement; the multi-port version is Re R_H(ω) ⪰ 0, whose 2×2 minor is IHD's bound. Two cautions: Callen–Welton require **densely distributed levels**, whereas t_spec = 1/min(−Im ω_p) is a discrete-spectrum clock (real gap); and Susskind–Thorlacius–Uglum report a horizon fluid with **negative bulk viscosity**, so a horizon is not passive in the textbook sense.

**06 · E_acc has a rigorous algebraic reading, at a price (decide).** The horizon algebra is type III₁ and has no trace, so `Tr(ρ E_acc)` is undefined there — rewrite as ⟨Ψ|E_acc Ψ⟩. Identifying E_acc with a power Δ^α of the relative modular operator against the vacuum makes D = −ln f a Petz–Rényi divergence, with Araki 1976 eq. (4.16): S(φ|ψ) = −lim_{α→0⁺} ⟨ψ|(Δ^α_{η,ψ} − 1)ψ⟩/α. Then g_I = 1 − e^{−D_I} is one minus the Rényi overlap with the vacuum; D_I = 0 iff ρ = ρ_vac by strict positivity; monotonicity gives accessibility its ordering free. **Price:** E_acc becomes state-dependent and is not an algebra element, which breaks its presentation as a fixed observable. Pick one reading. Either way Bisognano–Wichmann fixes the accessibility flow rate at 2π (Δ = e^{2πK₃}) — not a modelling choice.

**07 · Casini does not give the 1/4; AdS/CFT cannot give an area law (re-source).** Casini's inequality contains no area, no G, no ℓ_P, and he states relative entropy "becomes ill-defined once the backreaction is included." Cite him for the vacuum-subtraction prescription that makes I_H finite and cutoff-independent, and for monotonicity in region size.

On AdS, quote Aharony, Gubser, Maldacena, Ooguri & Oz against themselves — the full sentence, verbatim: *"any field theory in AdS would be holographic in the sense that the number of degrees of freedom within some (large enough) volume is proportional to the area (and also to the volume)."* The parenthetical is the point: in AdS the two scale together, so the area law is nearly automatic there and only the R-dependence is non-trivial. AdS/CFT's success is therefore **not** evidence that a general spacetime obeys an area law. Maldacena, RT, ADH and Penington are lineage and structural template only.

**08 · A perturbative kernel is blind to information return (declare).** Page 1993 eq. (7): dI_r/dt ~ e^{−4π/y}, y = M_Pl/M — non-analytic in the expansion parameter. State that the dressed retarded response describes **capacity and energy transport, not information recovery**, and that the two clocks decouple before the Page time. This independently supports the Rev3 retirement of t_scr ~ t_R ln I_H. Also: t_E is two scales, capacity depletion (~M³) and the Page time.

**09 · IHD holds AMPS postulates 1–3; the MOTS leaf does not dodge it (declare).** I_H = A_H/4ℓ_P² as a state count is P3; a unitary dressed response returning information is P1; linear response in QFTCS outside the horizon is P2. The monogamy argument is a counting statement at the Page time, indifferent to whether the surface is teleological or quasi-local — if anything a MOTS leaf sharpens it, being exactly the observer-independent surface P2 needs. State that no-drama is abandoned, or name which of P1/P2 breaks and at what scale. AMPS extends the question to cosmological horizons — live for the cosmology branch.

---

## 3. Layer map

### L0 · Information axioms — complete
Shannon 1948 (BSTJ 27, 379) T1 · Jaynes 1957 (Phys. Rev. 106, 620) T1 [+ duplicate scan, don't double-count] · Landauer 1961 (IBM JRD 5, 183) T1 · Bennett 1982 (IJTP 21, 905) T1 · Callen & Welton 1951 (Phys. Rev. 83, 34) T1 · von Neumann 1932/2018 — T1 as a work but **extraction stops at p. 12**, T3 as held.

Key import: Jaynes eq. (2-14), Δf² = ∂²lnZ/∂λ², is the classical Fisher metric — G_I is its non-commuting generalization, and this is exactly why G_I is positive while H_D, not being a covariance, is not.
**Obligation:** Bennett shows the thermodynamic charge falls at *record reset*, not measurement. If D_I is a cost, locate the reset. Landauer's data-dependence (no information → no cost) also sits awkwardly with area-only bookkeeping.

### L1 · Response and memory — best covered layer
Mori 1965a (PTP 33, 423) T1 · Mori 1965b (PTP 34, 399) T1 · Zwanzig 1961 (Phys. Rev. 124, 983) T1 · Kubo 1957 I (JPSJ 12, 570) T1 · Onsager 1931 II (Phys. Rev. 38, 2265) T1 · Onsager 1931 I T2 · Kubo–Yokota–Nakajima 1957 II (JPSJ 12, 1203) T2 · Nakajima 1958 (PTP 20, 948) T2 · Grabert 1982 (STMP 95) T2.

- BKM metric citation: **Mori 1965a eq. (4.1b)** — derived, not posited (unique product for which the random force vanishes along the most-probable path, eqs. 4.5–4.7).
- Constructive Σ: **Mori 1965b eq. (3.6)**, continued fraction from static correlations; truncation gives poles e^{(iΩ−Γ)t} — structurally a ringdown, natural home for t_spec.
- **Zwanzig eq. (49)**: Onsager symmetry of the kernel holds instant-by-instant, hence at *every frequency* in R_H(ω). Stronger than the static statement.
- **Grabert**, not Mori, is the right home for a projector built from E_acc (maximum-entropy relevant state, Ch. 2.2–2.3, 3.1; double-counting treated in Ch. 4.5–4.6).

Limits: Kubo needs a KMS state → the layer applies only for t_E ≫ t_S. Onsager symmetry for a rotating horizon needs simultaneous reversal of Ω_H (Onsager II eq. 6.3; Nakajima §5 — symmetric part only). **Mori's continued fraction and Leaver's QNM continued fraction are formally similar but genealogically unrelated** — do not present the coincidence as evidence.

### L2 · Modular theory
Araki 1976 (Publ. RIMS 11, 809) T1 · Araki 1973 (Publ. RIMS 9, 165) T1 · Bisognano–Wichmann 1975 (JMP 16, 985) T1 · Bisognano–Wichmann 1976 (JMP 17, 303) T2 · Casini 2008 (CQG 25, 205021) T2 · Faulkner & Hollands 2022 (LMP 112, 26) T2.

- Araki 1973 eq. (4.17): log Δ_Φ = log Δ_Ψ − h + JhJ — the exact linear-response statement for modular Hamiltonians; the Connes cocycle u_t = Δ_Φ^{it}Δ_Ψ^{−it} is a memory-kernel-dressed propagator.
- Faulkner–Hollands' weight p(t) = π[1 + cosh 2πt]⁻¹ is a **derived** modular-time memory kernel of unit mass — the one case fixed by theorem. Check HIMI against it.
- **Gap:** BW is flat-space, global-wedge, tempered Wightman fields of finite component number. A MOTS leaf is not a Killing horizon and has no exact boost. Need Hollands–Sanders / Sewell, or an explicit approximate-boost error bound. **Nothing in the corpus proves BKM = ∂²(relative entropy)** — that's Petz–Hasegawa and Lashkari–Van Raamsdonk, both absent.

### L3 · Accessibility basis — a specification list, not a construction
Zurek 2003 (RMP 75, 715) T1 · Zurek 2002 (Los Alamos Sci. 27) T2.

Pointer condition **including the self-Hamiltonian**: [H_A + H_AE, P_A] = 0 (RMP eq. 4.41), not the bare [Π,H_int] = 0. Predictability sieve ς_Ψ(t) = Tr ρ_Ψ²(t) (4.42). Redundancy R_I = Σ_k I(S:E_k)/H(S) (7.13) is the only place a *number* attaches to accessibility — suggests E_acc = Σ_i λ(R_i) Π_i.

To make D non-arbitrary IHD must fix: (i) the tensor factorization ("what constitutes a system" is an open problem in Zurek §IX); (ii) the evaluation time — pointer states are quasi-stationary only between τ_D and τ_R; (iii) 0 ≤ E_acc ≤ 1 so g_I ∈ [0,1); (iv) whether E_acc is state-independent — if not, f is not affine in ρ. Also say plainly that −ln⟨E⟩ is a one-shot/Rényi quantity, **not** von Neumann entropy.

### L4 · Null geometry
Penrose 1965 (PRL 14, 57) T1 · **Raychaudhuri 1955 (Phys. Rev. 98, 1123)** T1 — *the file "Relativistic Cosmology I" is Raychaudhuri, not Lifshitz and not Bardeen; it was mis-filed in the cosmology group* · Hopfmüller 2020 (Waterloo thesis) T1 physics / cite Freidel–Hopfmüller and Freidel–Hopfmüller–Riello journal papers · Jeans 1902 (Phil. Trans. A 199, 1) T1 · Clarke 1975 (CMP 41, 65) T2 — **not** Hawking's theorem · Mandal 2021 (arXiv:2109.05321) T3.

Hopfmüller gives the shear as canonical momentum: bulk pairs (γ_ab, ½σ̃^ab) spin-2, (L^a, −η̄_a) spin-1, ((D−2)φ, −μ) spin-0; gravitational fluxes T^G_LL = σ² − μθ, T^G_vL = v^a(d_a μ − d_b σ_a^b). Fourier-transforming σ̃^AB = −½∂₀γ^AB + e^{2φ}d^{⟨A}A₀^{B⟩} gives σ̃ ~ (iω/2)γ — the only honest origin of a −iMωP structure here.

Four open steps for the shear map: (1) show P is the traceless spin-2 projector; (2) show M is the conformal weight e^{2φ} plus the shift-gradient contribution (and say whether that term is gauge-fixed away); (3) fix the sign of −i by the retarded prescription and boost gauge; (4) establish that ω exists at all, which needs a preferred leaf time. **Kinematics is not response** — the identity has no poles and no imaginary part; t_spec needs linearized dynamics with ingoing boundary conditions, absent from this layer.

For the Schur criterion: the bulk/corner split is explicitly "a choice of polarization" (ambiguous under θ → θ + δa + dα), and Ω = δΘ is **pre**-symplectic, degenerate precisely along the edge modes a Schur complement would invert. Fix the polarization by a stated principle and exhibit the gauge-fixing, or reformulate for a degenerate form.

**NEC split (state this in Rev4):** the response spine is NEC-independent; the capacity spine is NEC-dependent from the ground up. Breaks without NEC: Penrose focusing and the theorem, existence/stability of the leaf, monotonicity of I_H and hence t_E, the reading of T^G_LL as outgoing energy, and the σ = 0 rigidity of finding 02. Survives: Clarke entirely; Hopfmüller's symplectic decomposition and conservation laws entirely.

### L5 · Horizon thermodynamics
Jacobson 1995 T1 · Hawking 1975 (CMP 43, 199) T1 · Bekenstein 1973 (PRD 7, 2333) T1 · Unruh 1976 (PRD 14, 870) T1 · Page 1993 (PRL 71, 3743) T1 · Corichi et al. 2007 (PRL 98, 181301) T2 · Gibbons–Hawking 1977 (PRD 15, 2738) T2 · Bekenstein 1981 (PRD 23, 287) T2.

- Bekenstein's own coefficient: his eq. gives f(α) = (½ln2)ħ⁻¹α with α = A/4π, i.e. **η = ln2/8π ≈ 0.0276, not 1/4** (verified verbatim). The 1/4 is pinned by Hawking, and independently by Jacobson.
- Hawking's teleology is structural (packets traced back from ℐ⁺; the exponential redshift comes from rays that just fail to escape). On a MOTS leaf IHD loses the Killing surface gravity that makes T = κ/2π well-defined, the zeroth law, the area theorem, and foliation independence. What it buys: a horizon computable at finite time.
- **Corichi et al. is the best in-corpus existence proof for the quasi-local move** — isolated-horizon boundary conditions with the interior excised still recover S = A/4. Caveat: an isolated horizon is the *equilibrium* special case; the dynamical generalization (Ashtekar–Krishnan, Hayward) is absent.
- Quantization is a **soft conflict**: ΔS ≈ 2γ₀ ln 3 ≈ 0.60 nats ladder, independent of the Immirzi parameter. Continuity of g_I is a valid coarse-graining for A_H ≫ ℓ_P² — say so, and flag O(1)-nat corrections where t_E terminates.
- Greybody cross-link worth pursuing: Hawking's Γ_jn comes from the same Regge–Wheeler barrier at r = 3M as the (2,2,0) QNM benchmark Mω = 0.37367168 − 0.08896232i.

### L6 · Entropy bounds and holography — one paper carries it
Bousso 1999 T1 · 't Hooft 1993 (gr-qc/9310026) T2 · Susskind 1994 (JMP 36, 6377) T2 · Almheiri–Dong–Harlow 2015 (JHEP 04, 163) T2 · Almheiri et al. 2020 replica wormholes (JHEP 05, 013) T2 · Maldacena / Aharony et al. / Ryu–Takayanagi / Penington T3 · Chang et al. 2025 TT̄ (PRD 112, 026013) T4.

Three caveats to state, not bury: (1) Bousso bounds entropy **on a light-sheet**, not capacity **on the leaf** — I_H as an *equality* still comes from Bekenstein–Hawking on a stationary horizon; conflating them is the likeliest overclaim. (2) It is a conjecture — don't write "guarantees." (3) A MOTS leaf sits at θ = 0, the boundary of the allowed region, where saturation is generic and the DEC decides the sign of dθ/dλ under perturbation.

- 't Hooft gives ≤, not =; and his construction is non-covariant (preferred slice, global energy).
- ADH's reconstruction criterion is a **commutant condition on an algebra** (their eq. 3.28), not a block elimination — the genuine no-double-counting theorem there is complementary recovery / algebraic no-cloning, a *partition* statement. Recast the criterion that way if QEC support is wanted.
- **Islands** (Almheiri et al.) are a live threat to any purely local bulk/edge partition: an entropy contribution from a region spatially disconnected from the one being described is exactly what a local criterion assumes away.
- Chang et al. is a useful **negative** datum: pulling the holographic screen to a finite cutoff surface costs locality (SSA/BSSA violated) and, in dS, reality of the central charge. Any claim that a quasi-local leaf carries a well-behaved local dual owes an explanation of why it escapes this.

### L7 · Complementarity
Susskind–Thorlacius–Uglum 1993 (PRD 48, 3743) T1 · AMPS 2013 (JHEP 02, 062) T1.

STU's membrane Ohm law (eqs. 3.11–3.14; complete absorption at ρ = 4π) is **Markovian** — a real, frequency-independent conductivity, i.e. a δ-function kernel. So R_H(ω) and HIMI are IHD's own strict generalization and need an independent source for the frequency dependence (QNM ringdown / holographic retarded correlators). What STU *does* legitimately supply is the fluctuation half: horizon-area Brownian motion and the Einstein relation ∂⟨E⟩/∂β = −Var(E) (eq. 4.3). Also: §V.C negative bulk viscosity.

### L8 · Cosmology branch — not groundable on this cluster
MFB 1992 (Phys. Rep. 215, 203) T1 · Bardeen 1980 (PRD 22, 1882) T1 · Sasaki 1986 (PTP 76, 1036) T1 · Chung–Yoo–Zhou 2013 (PRD 87, 123502) T2 · Uggla–Wainwright 2011 (arXiv:1102.5039) T2 · Braglia MSc thesis T3 · O'Raifeartaigh et al. T3 · Kohli 2016 T3 · Vázquez notes T4 · Porcelli–Scibona 2014 T4.

- Cleanest target: ζ = ⅔(H⁻¹Ψ̇ + Ψ)/(1+w) + Ψ (MFB eq. 6.58), exactly conserved outside the Hubble radius for adiabatic perturbations, so "no information flux" is a *theorem* and any IHD memory term appears as a violation of eq. (6.59) — immediately falsifiable. **ζ is not in Bardeen 1980** — it is Bardeen–Steinhardt–Turner 1983.
- **Nine of eleven documents never write "event horizon" or "apparent horizon" at all**; none discusses horizon area, temperature or entropy. Bardeen substitutes an "effective particle horizon" when w < −1/3; MFB deliberately say "Hubble radius." There is no bridge from Hubble crossing to a thermodynamic surface.
- **Hard constraint:** Chung–Yoo–Zhou show super-Hubble ζ is a spatial dilatation — effectively a gauge mode — protected by a Ward identity. Verbatim: ζ "freezes out after its horizon exit, after which it can be effectively treated as a gauge mode." A diffeomorphism-violating estimate inflates the cross-correlation by ~10⁵. Any cosmological information-memory term must respect the identity or explicitly break diffeomorphism invariance. The suppression is non-analytic at p = 0, which is memory-kernel-friendly.
- **Standing objection:** Sasaki §3 — the Guth–Pi classicalization criterion ⟨x²⟩⟨p²⟩ ≫ ħ² is *not invariant under canonical transformations*; in the conformal variable it is never satisfied. "Horizon crossing writes information onto a boundary" is a statement about a chosen variable, not the state. Sasaki points to reheating/decoherence instead — a natural interface for the Kubo machinery.
- Uggla–Wainwright's factorized operator 𝕃 depends only on background geometry, so it is the clean insertion point for a nonlocal/Kubo deformation without touching the gauge-invariance construction.

---

## 4. Missing sources (14) — acquire

| Source | Why it is needed |
|---|---|
| **Bardeen, Carter & Hawking 1973**, CMP 31, 161 | The four laws. Cited by nearly every L5 paper; present only via a student seminar's paraphrase |
| **Haldane 1991** PRL 67, 937 · **Wu 1994** PRL 73, 922 | Fractional exclusion statistics — the Jewel distribution's own comparison anchor is absent |
| **Petz & Hasegawa** LMP 38, 221 · **Lashkari & Van Raamsdonk** JHEP 04 (2016) 153 | BKM = ∂²(relative entropy). G_I's positivity rests on this and nothing in the corpus proves it |
| **Ashtekar & Krishnan** Living Rev. Rel. 7, 10 · **Hayward** PRD 49, 6467 | Dynamical horizons, MOTS area-balance law. Required the moment finding 02 forces an evolving leaf |
| **Jaynes 1957 Part II**, Phys. Rev. 108, 171 | Density-matrix MaxEnt — the version needed since f = ⟨E_acc⟩ is an operator expectation |
| **Leaver 1985**, Proc. R. Soc. A 402, 285 | Source of the (2,2,0) benchmark pole; the thing to compare Mori's continued fraction against |
| **Hollands & Sanders**; **Sewell** Phys. Lett. A 79, 23 | Curved-spacetime Bisognano–Wichmann — licenses the modular-flow transfer to a horizon |
| **Hawking 1967**, Proc. R. Soc. A 300, 187 | The singularity theorem proper (the file with that shape is Clarke 1975) |
| **Wald 1993** PRD 48, R3427 · **Iyer & Wald 1994** PRD 50, 846 | Entropy as Noether charge — covariance route to the 1/4, companion to Jacobson |
| **Faulkner, Lewkowycz & Maldacena** JHEP 11 (2013) 074 · **Jacobson 2016** PRL 116, 201101 | First law of entanglement → linearized Einstein; entanglement equilibrium |
| **Bousso et al., quantum focusing / QNEC** PRD 93, 064044 | Proved successors to the covariant bound; right home for the energy-condition input |
| **Damour 1979**; **Price & Thorne 1986** PRD 33, 915 | Membrane-paradigm primaries — the frequency-dependent response STU's δ-kernel lacks |
| **Bardeen, Steinhardt & Turner 1983** PRD 28, 679 | Conservation of ζ |
| **Lifshitz 1946** J. Phys. USSR 10, 116 | Origin of cosmological perturbation theory; referenced by every L8 paper, present in none |

Also: **re-extract von Neumann** past p. 12 (need Ch. II §11 Trace, Ch. V §2 Thermodynamic Considerations, Ch. VI Measuring Process — 2018 edition pp. 114, 234, 274).

---

## 5. Excluded set (11) — do not enter the bibliography

| Work | Tier | Grounds |
|---|---|---|
| Shimizu, *Information Flux Theory* (Zenodo) | T4 | Born rule "proved" by assuming it; κ defined as the mass ratio then "predicted," giving χ² ≈ 10⁻²⁰ from a tautology; β = 0 claimed while mistaking the 2-to-3-loop difference for the total measured running of α_s; Clay problem "solved" by assuming the area law |
| Seshavatharam & Lakshminarayana, Athens J. Sci. 6, 211 | T4 | Four asserted relations, no derivation; authors ask readers "not to show more focus on" the key equations; recombination off by ×19; superluminal expansion unremarked |
| Meitei et al., East Eur. J. Phys. 1, 14 (2026) | T4 | ρ−p written as (W−1)ρ and ρ+3p as (W+3)ρ; SEC/DEC conclusions come out backwards and contradict the paper's own acceleration; no Ġ/G bound |
| Bin Li, *Chronon Phase Transition Cosmology* (Preprints.org) | T4 | The one load-bearing derivation gets an exponential then asserts it "is well approximated by" a power law at large radius; horizon problem "solved" by a sub-horizon correlation length |
| Socolovsky, *Theor. Phys.* 6, 9 (ISP) | T4 | Predatory venue; eq. (34) fails the paper's own Raychaudhuri equation. For the Θ = nḞ/F oscillator form cite Kar & Sengupta (Pramana 69, 49) or Tipler (JDE 30, 165) |
| Meyer, *Black Holes, Entropy and the Third Law* (self-published) | T4 | Inner-horizon-as-negentropy asserted; mass-inflation instability unmentioned; private framework. Not the BCH paper |
| Albanay, *Black Hole Entropy* (Leipzig seminar) | T4 | Unrefereed student report with derivation errors and the false claim that Hawking radiation violates energy conservation. Index to primaries only |
| Kazlauskas, *VP Cosmological Model* (self-published) | T3 | Competent dimensional work, exemplary falsification list — but the trajectory is prescribed and the potential reconstructed to match, and the promised MCMC was never run. Use its bibliography |
| Kumar et al., Finsler–Randers/Brans–Dicke (SSRN) | T3 | Real group, sound geometry, near-zero physical content; Λ = ±3K is empty notation; ansatz violates its own weak-anisotropy condition at large t; abstract and conclusion disagree. Use its bibliography |
| Marozau, *Closed-System Quantum-Gravitational Mechanism* (TechRxiv) | T3 | The most honest of the set — but L_ent is never written down and T^ent is probably double-counted against ⟨T̂⟩. Cite Faulkner/Lashkari/Van Raamsdonk and Jacobson instead |
| Gorard, *Wolfram Model Systems* (HAL) | **T2 — retained** | Rigorous and repeatedly self-limiting. Cite for the discrete/continuum obstruction analysis (singularities may be undefinable when all curvature projections are finite; trapped surfaces need a priori coordinate information; Poisson sprinkling breaks spherical symmetry at finite density) — **not** for a "discrete singularity theorem." Attribute the convergence-to-GR premise as an assumption |

---

## 6. Housekeeping

- **Mis-filed:** "Relativistic Cosmology I" = Raychaudhuri 1955, belongs in L4.
- **Mis-titled:** "Singularities in Globally Hyperbolic Space-Time" = Clarke 1975 (extendibility), not a Hawking singularity theorem. Do not cite it as one.
- **Duplicate:** two copies of Jaynes 1957 Part I; the second scan is cleaner for Appendix A (the uniqueness argument) but truncates before §3. Don't count as independent support.
- **Image-only scans, equations unverified:** Unruh 1976, Kubo 1957 I, Kubo–Yokota–Nakajima 1957 II, Jeans 1902. Re-check any equation lifted from these before it enters the formalism.
- Rendered review with the full 71-row register: `Foundational Docs/IHD_Corpus_Map_Rev3_review.html`.

### Verification log

Quotes checked verbatim against the extracted text before this doc was written:

| Claim | Status |
|---|---|
| Jacobson: "not necessary that the horizon be a black hole event horizon" | verified |
| Jacobson: local equilibrium condition is "vanishing expansion and shear at p" | verified |
| Bousso: "marginally outer trapped and possesses three light-sheets" | verified |
| Aharony et al.: "…proportional to the area (and also to the volume)" | verified, **full sentence** — an earlier draft of this doc truncated it before the parenthetical |
| Chung et al.: ζ "freezes out after its horizon exit, after which it can be effectively treated as a gauge mode" | verified |
| Bekenstein: f(α) = (½ln2)ħ⁻¹α ⟹ η = ln2/8π | verified |
| Callen & Welton: E(ω,T) is "the mean energy at the temperature T of an oscillator of natural frequency ω" | verified (OCR partially garbled, sense intact) |
