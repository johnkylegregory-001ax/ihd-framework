# The bulk stellar information pressure: how far the derivation goes, and where it stops

Working note, third-analyst audit. The collapse review (18 October 2026) §10,
§14 marks the stellar bulk information-pressure law `p_bulk,I` as **open**: it is
the one object that would decide whether a collapsing core halts, bounces, or
continues, and the current baseline does not supply it. This note carries the
covariant-stress derivation as far as it honestly goes from the existing corpus,
and states precisely the single undetermined function that blocks a halt/bounce
prediction. It does **not** manufacture an outward pressure.

Standard GR is marked **standard**; IHD constructions **IHD**; the gap **open**.
Checked where checkable in `notebooks/bulk-information-pressure.Rmd`.

## 1. What a halting pressure must be (the requirement)

**standard** A static self-gravitating sphere with anisotropic stress obeys the
generalized TOV equation (review eq. 10):

    dp_r/dr = -(eps + p_r)(m + 4 pi r^3 p_r)/[r(r - 2m)] + 2(p_t - p_r)/r,    (1)
    dm/dr   = 4 pi r^2 eps,                                                   (2)

with `eps` the energy density, `p_r` radial and `p_t` tangential pressure. For an
IHD information stress to **halt** a core, it must contribute a positive radial
pressure `p_r,I` (or an anisotropy `p_t - p_r`) that enters a **conserved**
stress tensor and the geometry — not an outward term pasted onto (1) after the
fact. Three hard requirements (review §3, §14):

1. It must come from a covariant stress tensor `T^{mu nu}_I` with
   `nabla_mu(T^{mu nu}_matter + T^{mu nu}_I) = 0`.
2. It must have a definite `eps_I, p_r,I, p_t,I` from an equation of state or an
   action, not a single scalar appended to the gradient.
3. For collapse (not just equilibrium) it must drive a **causal, stable,
   time-dependent** Einstein-matter evolution with initial data.

None of (1)-(3) is supplied by the response stack alone, which lives outside the
horizon and acts on already-redshifted modes.

## 2. The covariant chain (what IHD would have to populate)

**IHD** The only consistent route (review §14) is an IHD action over the metric,
matter, and the accessibility/quantum state, with its stress by metric variation:

    T^{mu nu}_I = -2 (-g)^{-1/2} delta A_I / delta g_{mu nu},
    nabla_mu (T^{mu nu}_matter + T^{mu nu}_I) = 0.                            (3)

The chain that must be populated, step by step, before (1) can carry an IHD term:

| Step | Object needed | Status in corpus |
|---|---|---|
| S1 state | Hilbert space, density matrix rho(x), dynamics, accessible-subsystem rule | partial: `f = Tr(rho P_acc)`, `D_I = -ln f` defined; no bulk stellar rho(x) |
| S2 energy | Hamiltonian / action with a dimensionally closed info-mass map | **open**: info-mass map closed only as a proxy (see §3); no bulk H |
| S3 stress | covariant `T^{mu nu}_I`, conserved; radial `p_r,I`, tangential `p_t,I` | **open**: only an exterior sheet stress `p_s` (N/m) exists |
| S4 evolve | initial data + causal stable fluid/field evolution beyond static TOV | **open** |
| S5 test | horizon position, layer response, waveform, a parameter-fixed observable | **open** |

The present corpus populates S1 partially and leaves S2-S5 open. That is the
exact location of the gap.

## 3. What IS available, and why it does not halt a core

**IHD + standard** Three pressures exist in the corpus; none is `p_bulk,I`
(review §10):

1. **Cosmological `p_I`** (J/m^3), from `d(rho_I a^3) = -p_I d(a^3)`:
   `p_I = -rho_I - (1/3) drho_I/dln a` (Rev 9.2). This is a *homogeneous
   expansion-background* pressure. Putting a homogeneous negative `p_I` into a
   *contracting, inhomogeneous* stellar TOV profile is not licensed — it is a
   different (cosmological) solution, and (1) needs a local radial `p_r(r)`.
2. **Horizon membrane sheet stress `p_s`** (N/m), at proper height `ell`:
   `p_s,loc = c^4/(8 pi G ell)`, with `p_s,loc/T_loc = k_B/(4 l_P^2)` (the
   area-law quarter; derived in `COLLAPSE_DERIVATIONS.md` §2). This is a
   *two-dimensional surface* stress of the stretched horizon, an exterior
   construction. A sheet stress in N/m is not a volume pressure in Pa and does
   not enter (1) as `p_r`.
3. **Floor/film response** — dissipative, acts on infalling radiation; it
   scatters and stores, it does not push outward on the bulk.

So the corpus has an exterior surface stress and a cosmological background
pressure, and **neither is a demonstrated outward force on an imploding core**
(review §10, kept verbatim as the verdict).

**The dimensional reason the naive route fails (derived).** Even the
information-mass relation that might seem to supply an energy density is only a
*proxy*: `I_m = M ln2 [kg]` is mass-weighted, not a literal count, and the
horizon count `N_BH proportional M^2` forbids a universal bits/kg (see
`COLLAPSE_DERIVATIONS.md` §1). So one cannot convert a local information density
into a local mass-energy density `eps_I(r)` without an explicit reference
mass/state-count rule — which is step S2, open.

## 4. The one undetermined function

**open** Strip the chain to its minimal content. Suppose IHD supplies a local
accessibility field `D_I(r)` in the collapsing interior and a constitutive map to
an energy density `eps_I(r) = g[D_I(r), ...]`. Then (3) + spherical symmetry
would give radial and tangential pressures of the schematic form

    p_r,I(r) = w_r(r) eps_I(r),   p_t,I(r) = w_t(r) eps_I(r),                 (4)

and the halt/bounce question reduces to the **sign and magnitude of the
anisotropy term** `2(p_t,I - p_r,I)/r` and of `p_r,I` in (1). The single
undetermined object is the **constitutive map `g` (equivalently the equation of
state `w_r, w_t`)** relating the accessibility field to a covariant stress.
Everything else in (1) is standard GR. Until `g` is derived from an action (S2-S3),
`p_bulk,I` has no sign, so:

- no halt threshold,
- no bounce condition,
- no modification of the Oppenheimer-Snyder / LTB endpoint.

This is a sharp statement: the collapse-prediction gap is *exactly one
constitutive function*, not a diffuse "more work needed." A future revision that
writes `A_I` and varies it supplies `g`; nothing less does.

## 5. A falsifiable toy, clearly labelled as NOT a corpus result

**proposal (illustrative only).** To show what *would* decide the question, take
a one-parameter anisotropic ansatz `p_t,I - p_r,I = xi * eps_I`, `p_r,I = 0`, and
ask what `xi` would be needed to balance gravity at the stability turning point
of a TOV core. This is **not** derived from IHD; it only maps the open function
onto one testable number. The notebook evaluates the anisotropy term's sign
dependence on `xi` so the author can see the target a real derivation must hit.
It is recorded as an illustration, with no standing, and must not be cited as an
IHD prediction (it fails requirement §1.2: `xi` is inserted, not derived).

## 6. Verdict

The bulk information pressure is **open**, and the gap is now localized to one
covariant constitutive map `g` (the IHD equation of state for the accessibility
stress). The corpus supplies: the generalized TOV equation it must enter (1); the
exterior sheet stress and the cosmological background pressure (neither usable as
`p_r`); the accessibility field `D_I` as a candidate source; and the dimensional
closure that forbids a shortcut via a universal bits/kg. It does not supply `g`,
the metric-variation stress, or a collapse evolution. Deriving `g` from an IHD
action is the next element (review §14 chain S2-S5); it is the only thing between
the current baseline and a halt/bounce prediction.
