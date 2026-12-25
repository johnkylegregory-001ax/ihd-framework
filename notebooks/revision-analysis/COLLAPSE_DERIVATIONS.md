# Derivations for the staged-collapse / information-mass element

Working note, third-analyst audit. It carries out the derivations the collapse
review (IHD collapse review, 18 October 2026) needs and marks checkable, plus the
two corrections that review makes to the earlier working notes. Everything here
is reproduced numerically in `notebooks/collapse-derivations.Rmd`.

Baseline: IHD Revisions 16, 16.1, read with 9.2 for the information-mass language.
Standard GR / semiclassical results are marked **standard**; IHD constructions
**IHD**; open items **open**. The review's own verdict is kept: the stellar bulk
information-pressure law is **open**, so none of the pressure results below is a
demonstrated outward force that halts a core.

## 0. Two corrections to the earlier notes (the review is right; we defer)

1. **First film vs no-return boundary.** `STAGED_COLLAPSE.md` said the boundary
   of no return is passed at the first film. Corrected: the outermost film is the
   first IHD *response* level, outside the horizon; signals can in principle
   scatter back out from it. The **event horizon** — a global causal boundary
   requiring the full future geometry — is the no-return boundary, and it need
   not coincide with the trapping horizon in a dynamical spacetime (review §5).
2. **nats vs bits in the area density.** `LIGHT_AND_SOURCES.md` §9 (and, by
   inheritance, `STAGED_COLLAPSE.md` §0) printed `1/(4 l_P^2)` beside "bits/m^2".
   That expression is **nats**/m^2. The literal bit density is
   `N_BH/A = 1/(4 l_P^2 ln2) = 1.3807e69 bits/m^2`. One Planck-area cell carries
   1/4 nat = 1/(4 ln2) bit; a full bit is 4 ln2 = 2.77 cells (review §9). Both
   corrections are folded into the staged note.

---

## 1. Information-mass equivalence: the dimensional closure (review §8)

**The problem (standard dimensional analysis).** Revision 9.2 writes
`E = Mc^2`, `I = M ln2`, `E = (c^2/ln2) I`. In SI, `M` is kg but a literal
information count (bits or nats) is dimensionless, so `I = M ln2` cannot be a
literal count without a conversion rule. Two consistent readings:

**(a) Mass-weighted information coordinate.** Keep the early relation as an
*organizing proxy*, with units made explicit:

    I_m ≡ M ln2   [kg],        E = (c^2/ln2) I_m   [J].                     (1)

This is dimensionally consistent (both sides J once `I_m` is in kg) but `I_m` is
**not** a bit count; it is a mass carrying the `ln2` so that `E = Mc^2` is
reproduced. Verify: `(c^2/ln2)·(M ln2) = Mc^2`. ✓ (identity).

**(b) Literal count via an explicit reference mass m*.** If a true count is
intended, declare a reference mass `m*`:

    N* = M/m*   [bits],   I* = N* ln2   [nats],   E = m* c^2 N* = (m* c^2/ln2) I*.  (2)

The early relation fixes neither `m*` nor a universal number of physical bits per
kilogram. **Consequence (derived): there is no universal bit-mass.** The only
*intrinsic* count a black hole has is the horizon count, and it is nonlinear in M:

    N_BH = S_BH/(k_B ln2) = A/(4 l_P^2 ln2).                                 (3)

For Schwarzschild `A = 16 pi G^2 M^2/c^4`, so

    N_BH = 4 pi G M^2/(hbar c ln2),   N_BH/M ∝ M,   dN_BH/dM ∝ M.           (4)

A single universal `m*` (constant bits/kg) would require `N_BH ∝ M`, which (4)
contradicts. **So "bits per kilogram" is not an invariant; it grows linearly
with M.** This is the precise sense in which the object must be read by its
surface information, not a fixed mass-to-bit ratio.

**The honest local exchange rate (standard — the first law).** The rate at which
adding energy adds horizon bits is set by the first law, not by any `m*`:

    d(Mc^2) = T_H k_B ln2 · dN_BH + Omega_H dJ,                              (5)

so at fixed spin

    dE/dN_BH = k_B T_H ln2   [J per bit],                                    (6)

which **changes with mass through T_H** (lighter/hotter holes pay more energy per
bit). The Smarr companion is `Mc^2 = 2 T_H S_BH + 2 Omega_H J`. These are exact
ledgers; they do not show information replacing matter stress-energy in collapse.

**Reconciliation with the invariant.** Info per *area* is universal
(`1/(4 l_P^2 ln2)`, §3 below); info per *mass* is not (grows as M). Both follow
from (3)-(4): fixed density on a surface whose area grows as M^2 gives a count
growing as M^2, hence per-mass as M. The two statements are the same fact read
per-area vs per-mass.

---

## 2. The near-horizon sheet pressure and the quarter (review §10, Rev 16.1 §6)

**Setup (standard).** A stationary observer at proper height `ell` above a
nonextremal horizon sees lapse `alpha ≈ kappa_g ell` and local temperature

    T_loc ≈ hbar c/(2 pi k_B ell)   [K]       (Unruh/Tolman, blueshifted T_H).  (7)

[Caveat, 24 Oct 2026: (7) is standard without spin, where the Hartle–Hawking state exists.
On Kerr no stationary state regular on the horizon exists (Kay and Wald 1991, §6.4), so
with spin (7) is an IHD assumption for the co-rotating region just outside the horizon, not a
theorem. The Hawking temperature of radiation from collapse is unaffected.]

The membrane/surface stress of the stretched horizon is

    p_s,loc ≈ c^4/(8 pi G ell)   [N m^-1]   (two-dimensional sheet stress).    (8)

**The ratio is the area law (derived).** Divide (8) by (7):

    p_s,loc / T_loc = [c^4/(8 pi G ell)] / [hbar c/(2 pi k_B ell)]
                    = c^3 k_B/(4 G hbar) = k_B/(4 l_P^2).                      (9)

The `ell` cancels: the ratio is **height-independent**, and equals the
Bekenstein-Hawking entropy per unit area `s/k_B = 1/(4 l_P^2)` (nats/area). This
is exactly Rev 16.1 eq. 4 read as a pressure/temperature ratio: the quarter is
`2 pi / 8 pi`, the surface-gravity temperature over Einstein's equation surface
pressure. It is the **floor quarter** (¼ nat per Planck cell) in sheet-stress
form — the same single fact, not a new input (Rev 16.1 D16.1-3).

**Numbers at the floor (`ell = l_P`).** `T_loc ≈ 2.25e31 K` (= T_P/2π) and
`p_s,loc ≈ 2.98e77 N m^-1`. (Review §10.)

**What this does NOT establish (review §10, kept).** `p_s` is a 2-D sheet stress
(N/m), not a 3-D volume pressure (Pa); the cosmological `p_I` (J/m^3 via
`p_I = -rho_I - (1/3) drho_I/dln a`) is an expansion-background pressure, not a
stellar radial EOS. The desired **bulk stellar information pressure
`p_bulk,I`** — which would decide halt vs bounce — requires `eps_I, p_r,I, p_t,I`
and a covariant action/EOS, and is **open**. If a local anisotropic stress is
supplied, the static test equation is

    dp_r/dr = -(eps+p_r)(m+4 pi r^3 p_r)/[r(r-2m)] + 2(p_t-p_r)/r,           (10)

with `dm/dr = 4 pi r^2 eps`, a conservation law, boundary data, and a causal
time-dependent evolution. None of that is in the baseline.

---

## 3. The log-space binary ladder and the level count (review §6)

**The binary positions (derived).** Near a stationary horizon the local mode
energy scales inversely with lapse, `E_loc = E_inf/alpha`, `alpha ≈ kappa_g h`.
In the log-energy coordinate

    Z = ln(E_loc/E_inf) = -ln alpha ≈ -ln(kappa_g h),                        (11)

equal steps of one bit, `|Delta ln E| = ln2`, correspond to fixed height ratios:

    Z_{j+1} - Z_j = ln2  =>  h_{j+1}/h_j = 2  =>  h_j = 2^j l_P.             (12)

So the binary layer positions are a **consequence** of "one bit per log-energy
step," not an assumption about film thickness. The floor is `j=0` at `h_0 = l_P`
(since `2^0 = 1`).

**The level count (derived, Rev 16.1).** Films exist while the sky quantum, once
blueshifted, stays below the top of the band. With the ħ-band top at the Planck
energy and `omega_c = kappa_t`,

    N_levels = max{0, ceil(log2[k_B T_sky/(hbar kappa_t)])},                 (13)
    L_log = ln(T_P/T_gamma) = 73.028468 ± 0.000209.                          (14)

A hole has films only while it is colder than the sky by more than the band
factor. The nonspinning mass at which today's sky first reaches the band
(review §12):

    M_band = hbar c^3/(4 G k_B T_sky) ≈ 2.83e23 kg ≈ 1.42e-7 M_sun.          (15)

This is a model response boundary (Tsky = 2.72548 K, zero spin), **not** a TOV
stability limit or a black-hole formation threshold.

**GW250114 remnant (review §11, cross-checked to repo).** M = 62.7 M_sun,
a* = 0.68, z = 0.09: floor depth 134.31 binary steps; 30 levels indexed
j = 0..29 (ħ band); outermost proper height `2^29 l_P ≈ 8.68e-27 m` (a location,
not a width); neighbouring round-trip `2 ln2/kappa_t ≈ 2.02 ms` source, 2.20 ms
detector; first echo onset 231.6 ms detector (a prediction, not an observation).

**Index-audit flag (review §6, §12; for RESURRECTION_WATCH).** The ħ-band count
is 30 (j = 0..29); the published response code used 28 with the √(2π) band. A
floor-coincident dissipative sheet (`j = 0`) still deserves a separate amplitude
audit — whether it contributes separately to the 30-level calculation. Logged as
an open index-audit item.

---

## 4. Four meanings of "thickness" (review §7) — kept distinct

| Object | Definition | Status |
|---|---|---|
| Horizon | null causal boundary | no assigned material thickness in GR |
| Floor offset | `h_0 = l_P` above the stationary horizon | IHD location postulate, not a sheet width |
| Normal film width | finite physical width of one response film | **open**; modelled as delta-like sheets |
| Proper gap | `Delta h_j = 2^j l_P` | set by the binary grid |
| Optical gap | `Delta r_* = ln2/kappa_g = 2 r_s ln2` | radius/spin dependent |
| Round-trip | `Delta t = 2 ln2/kappa_t = 4 r_s ln2/c` | radius/spin dependent |

The proper grid does not grow with M; the Schwarzschild radius `r_s = 2GM/c^2`
sets the map into coordinate radius and optical time, so a larger hole has longer
echo spacing and (logarithmically) more levels. **Normal film width is open** —
the delta-sheet model gives locations, not widths; turning them into a physical
thickness prediction is a needed derivation (review §12).

---

## 5. What remains open (review §12, §14) — the derivation program

These are the pieces that would turn the conditional IHD response into a collapse
prediction. None is inserted as ad hoc stellar support.

1. **Covariant stellar information stress + EOS** → decides halt/bounce. Requires
   an IHD action `A_I[g, matter, quantum state]`, its metric-variation stress
   `T_mu_nu^(I) = -2(-g)^{-1/2} delta A_I/delta g^{mu nu}`, conservation
   `nabla_mu(T^{mu nu}_matter + T^{mu nu}_I) = 0`, and radial/tangential
   pressures for (10).
2. **Finite normal response profile** → delta-sheets to physical widths.
3. **Microscopic state count and absolute y0** → shape to amplitude.
4. **Map from W -> 0 to a GR horizon** → whether accessibility and causal
   boundaries coincide in solutions.
5. **Source wave entering the horizon + Kerr phase** → decisive echo amplitude.
6. **Index audit** of the floor-coincident sheet (§3 flag).

Separately, the cosmological **PSD gate** and **floor-mode friction** remain open
(tracked in `PSD_GATE_AUDIT.md` and the Jewel/PSD bridge); the review correctly
does not insert them as stellar support.
