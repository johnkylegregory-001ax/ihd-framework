# Corpus audit against the acquired literature — findings

2 Sep 2026. Audit of the Rev.13 → Rev.15.4 line against the 57 papers acquired
this session. **This is not a revision.** Rev.15.5 cannot be built yet; §1 says why.

---

## 1 · Blocker: two documents in the chain are missing

Neither is on disk in `Jewel Distribution Docs/`, and both are load-bearing.

### 1a · Revision 14.3 — three documents depend on it

| Depends how | Evidence |
|---|---|
| **Rev.14.4 accepts six results from it** | Front matter: *"Corrective consolidation of Revision 14.3 and the Revision 14.4 audit"* · *"Accepts — Revision 14.3 empirical-status ladder, covariance discipline, corrected Euler equation, FES-A gate, Q_I phase distinction, calibration residual split, and execution order."* |
| **The FES-A gate and the Q_I phase distinction appear nowhere else** | No other document in the line defines either. |
| **The convergence claim rests on it** | Rev.14.5 §1 scores *"Rev. 14.3 on 14.2 — 1 major / 3 medium / 0 minor / 4 total."* The headline major-defect sequence 6 → 2 → 1 → **1** → 0 → 0 has an unreadable term. |
| **The corrected Euler equation** | C-31 (the duplicated w′/(1+w) friction term, up to 97% of the friction at z = 0 because 1+w_I is O(10⁻³)) is *proposed* in 14.2 and *adopted* in 14.3. The adopted final form is not readable. |

### 1b · Revision 15.1 — eleven references, and it governs an append-only matrix

`IHD_Revision_15.pdf` is Revision 15, a different document. The chain is
**Rev.15 → [15.1 missing] → 15.2 → 15.3 → 15.4.**

- Rev.15.2 is *"Corrective continuation of Revision 15.1"* and accepts its circularity finding, full-variance closure-pair repair, H₀-dependence rule, Roman card repair, standing-decision release gate, and DESI provenance cautions.
- Rev.15.3 *"Preserves … Revision 15.1 in full."*
- Rev.15.4 accepts *"Revision 15.1 closure-pair governance"* and reports dispositions for **D15.1-1 through D15.1-8** in its compliance matrix.

That matrix is **append-only by D15.3-7**: *"rows may be added and dispositions may
change, but no standing row may disappear."* A revision that rebuilds it without
being able to read the D15.1-x rows would violate the rule it inherits. That is
the hard blocker, not a convenience.

### 1c · Also noted

- **`IHD_Revision_14_8_..._Qualification-1.pdf` is a byte-identical duplicate** of the un-suffixed file (same md5). No content difference; safe to delete one.
- No Revision 15.5 exists on disk. If one was produced in another session it is not in this folder either.

---

## 2 · What the acquired literature changes — independent of the missing documents

### 2a · C-22b, and a narrowing of the statistics-sector novelty claim

Rev.14.2 already made the honest reduction: the Jewel occupancy law *is*
Haldane–Wu with a state-dependent exclusion parameter, leaving the IHD-specific
content as `B = λg₀(1−g₀)`. Reading the acquired Anghel papers sharpens where the
remaining novelty sits.

**Anghel 2007** (*J. Phys. A* **40**, F1013) proves that Haldane's FES is
thermodynamically **inconsistent** when mutual exclusion acts between subspecies,
and that consistency requires exclusion parameters proportional to the dimension of
the Hilbert subspace they act on. **Anghel 2009** (*EPL* **87**, 60009) generalizes:
the parameters *must change* when a species is subdivided. **Anghel 2008**
(*Phys. Lett. A* **372**, 5745) shows interacting systems are ideal FES gases whose
extracted parameters already obey this.

Two consequences, and they pull in opposite directions:

- **Support.** That a constant `g` is untenable is now an independently published
  result, not an IHD assumption. The move to a state-dependent exclusion parameter
  is licensed by the FES literature itself.
- **Narrowing.** The *fact* of state-dependence is therefore anticipated. What
  remains unanticipated on this evidence is the specific law
  `g_I = 1 − e^{−D_I}` and the amplitude closure `B = λg₀(1−g₀)`. Any priority
  statement should claim those, not state-dependence as such.

**Distinction that must be stated precisely, and is not yet:** Anghel's result
concerns *mutual* parameters α̃_ij between subspecies. IHD's `g_I` is a
single-channel accessibility burden. These are structurally analogous but not the
same object, and the corpus should say which it is claiming. Note also that
Anghel's subdivision requirement is formally close to **D12** channel-indexing —
worth stating as a convergence rather than leaving a reader to find it.

**Still outstanding:** Haldane 1991 itself, and the **Wu erratum** (*PRL* **74**,
3906). Rev.13 §"Fork A/B" already flags an *"inconsistency in Wu's eqs. (4)/(6)"* —
the erratum bears directly on that line and has not been read. Since the corpus's
own equivalence claim is stated against Wu 1994, and what is held is the *preprint*
(cond-mat/9402008, which predates the erratum), that claim rests on an uncorrected
version. This is the one acquisition that could change a conclusion rather than
support one.

### 2b · The `G_I` citation in the C-8 repair is sourced to the wrong paper

Rev.13 §3(c) repairs C-8 as `det H_G = |Mω|⁴A_SE² det G_I ≥ 0`, which needs `G_I`
positive — i.e. BKM as the second derivative of relative entropy.

**Petz & Hasegawa, LMP 38, 221 does not contain that result.** It is real, but
treats α-entropy / Wigner–Yanase–Dyson monotone metrics. The correct source is
**Petz & Toth, LMP 27, 205 (1993)** — acquired this session. The C-8 repair itself
stands; only its citation was wrong.

### 2c · The curved-space Bisognano–Wichmann gap is wider than recorded

The corpus map assigns this to Hollands & Sanders. That work is a SpringerBriefs
monograph on entanglement measures and contains no BW theorem. The load falls to
**Sewell, Ann. Phys. 141, 201 (1982)** and **Kay & Wald, Phys. Rep. 207, 49 (1991)**.

Kay–Wald's hypothesis is a **bifurcate Killing horizon**. A MOTS leaf is not one.
So acquiring it does not close the gap — it makes precise that no theorem in the
literature licenses the modular-flow transfer IHD performs. That should be stated
as a limitation, not carried as a citation.

### 2d · The type-III₁ claim is now sourceable

The corpus asserts the horizon algebra is type III₁ with no trace — the premise for
rewriting `Tr(ρE_acc)` as `⟨Ψ|E_acc Ψ⟩` — and held no source. **Fredenhagen,
CMP 97, 79 (1985)** and **Buchholz–D'Antoni–Fredenhagen, CMP 111, 123 (1987)** are
now in hand.

### 2e · D7's prerequisite is discharged

Rev.13 D7 forces a dynamical leaf and makes Ashtekar–Krishnan / Hayward
prerequisites. Both are in hand, plus **Ashtekar–Krishnan PRD 68, 104030** (the
area-balance flux law, which the review does not carry) and
**Andersson–Mars–Simon** on MOTS existence and stability — the latter previously
unflagged, and needed because the corpus assumes the leaf exists and is stable
without a source. **T-B6 is unblocked.**

### 2f · Two negative results bearing on priority

Cosmology Rev.5 open item 9 requires a literature-comparison pass *before* any
formal novelty statement. That pass is now partly done:

- **Fractional exclusion statistics has apparently never been applied to superfluid He II.** Eight search framings, Anghel's complete publication list: no prior art. The nearest licensing precedents are Anghel 2008 and Iguchi–Sutherland 2000.
- **No closed-form Lambert-W solution of the Haldane–Wu occupancy equation exists** in the literature. The W literature covers MB/BE/FD only.

Both are absence claims from systematic search, not proof. Each should carry that
qualification wherever it is used to support priority.

---

## 3 · What a Rev.15.5 could contain once 14.3 and 15.1 are restored

Carried here so the work is not re-derived:

1. Bibliography repair closing **C-22a**: Takesaki LNM 128 replaces the Tomita–Takesaki ghost entries; Tomita's 1967 notes cited in prose as unpublished, never with volume/page.
2. **Petz–Toth** substituted for Petz–Hasegawa at the `G_I` positivity claim (§2b).
3. Hollands–Sanders struck; **Sewell 1982 + Kay–Wald 1991** inserted, with the bifurcate-Killing-horizon limitation stated explicitly (§2c).
4. **Fredenhagen / BDF** inserted at the type-III₁ assertion (§2d).
5. **Ashtekar–Krishnan PRD 68 + Andersson–Mars–Simon** inserted at D7; T-B6 status moved to unblocked (§2e).
6. Statistics-sector priority language narrowed per §2a, pending the Wu erratum.
7. The two negative results recorded with their qualification (§2f).
8. Duplicate 14.8 file removed.

None of this touches the compliance matrix or the D15.1-x rows, so all eight
survive whatever 15.1 turns out to say. They are not, however, a revision on their
own — items 1–8 are a bibliography and provenance pass, and labelling that
"Revision 15.5" would overstate it.
