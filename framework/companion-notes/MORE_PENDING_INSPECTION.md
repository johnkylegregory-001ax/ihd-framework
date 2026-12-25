# Inspection — `_pending/more pending/` (36 documents)

2 Sep 2026. Every file opened and identified from its own title page, not its filename.

**Headline: one of these overturns something I wrote into Revision 15.6.** See §2.

---

## 1 · Position

| | Count |
|---|---|
| `_pending/` root | 59 PDFs |
| `_pending/more pending/` | 36 PDFs |
| Register entries newly acquired here | **17** |
| Duplicates of files already held | 6 |
| **Not in the register at all — a new cluster** | **13** |
| Register entries still outstanding | **5** (+2 conditional) |

### 1a · Register entries closed by this batch

P0-07 Haldane 1991 · P0-09c **Wu Replies** · P0-13 Bardeen–Steinhardt–Turner 1983 ·
P1-20b Damour 1978 · P1-21 Price & Thorne 1986 · P1-25 Sewell 1982 · P1-26 Sewell 1980 ·
P1-27 Kay & Wald 1991 · P2-29 Hawking 1967 · P2-37 Lifshitz 1946 (GRG *Golden Oldie*
reprint — the right edition) · P3-41 Isakov 1994 · P3-47 Iguchi & Sutherland 2000 ·
P3-50 Bhaduri–Murthy–Srivastava 1996 · P3-52b Khare, *Fractional Statistics and Quantum
Theory*, 2nd ed. · P3-54 Valluri et al. 2009 · P3-56 Tanguay, Gil, Jeffrey & Valluri 2010 ·
P3-58 Petz 1986.

**P0-08 upgraded:** the published Wu 1994 (*PRL* **73**, 922) replaces the preprint. The
C-22 statistics block is now complete apart from the Erratum.

### 1b · Still outstanding

| ID | Item | Note |
|---|---|---|
| ~~P0-09~~ | ~~Wu, Erratum~~ | **ACQUIRED — see §2d.** It was in the `_pending` root under a mangled filename; I twice reported it absent in error |
| P0-02 | Petz & Hasegawa, *LMP* **38**, 221 (1996) | Needed for Rev.14.3 §7 monotone metrics |
| P0-14 | Takesaki, LNM **128** (1970) | Book; replaces the Tomita ghost citation |
| P2-38 | Lifshitz & Khalatnikov, *Adv. Phys.* **12**, 185 (1963) | Companion to P2-37 |
| P3-53 | Corless et al., "On the Lambert W function" (1996) | Definitional reference for $W$ |
| P3-55 | Valluri, Jeffrey & Corless, *Can. J. Phys.* **78**, 823 (2000) | |
| *P1-20a* | Damour thèse d'État (1979) | Skippable; MG2 1982 substitutes |
| *P1-21b* | Thorne, Price & Macdonald, *Black Holes: The Membrane Paradigm* (Yale, 1986) | The batch has Thorne's **proceedings review** *"The Membrane Paradigm for Black-Hole Astrophysics"*, which is a useful companion but not the book |

---

## 2 · The Wu Reply overturns part of Revision 15.6

`WuReplies.pdf` is *PRL* **104**, 198902 (2010). I had it as conditional background on the
strength of the Comment conceding the diagonal case. Read in full, it does not read that way.

### 2a · What Wu actually argues

Wu does not concede. He calls Anghel's claim **"unfounded"** and **"seriously flawed,"** on
three specific grounds:

1. **An unchecked consistency condition.** Under subdivision of species 1 into 1a and 1b, the total statistical weight is a product over all subspecies. Wu: *"how to guarantee that the total statistical weight … is unchanged by subdividing some species. This is needed for consistency so as not to disturb the thermodynamics of the system. Both Refs. [4,5] failed to address these key issues."*
2. **A misconception about what subdivision requires.** *"In standard state counting, there is a separate statistical weight factor for each species. If one liked to split a species into subspecies, the number of weight factors should increase, one for each subspecies. This was not done."* On Wu's reading, Anghel did not subdivide anything — he rewrote a parameter as a sum of terms, which is *"arbitrary and unnecessary, trivially not changing state counting and thermodynamics, and cannot always be done."*
3. **Counterevidence.** Numerical tests on two-dimensional FQHE systems (Su, Yang & Wu, *PRL* **77**, 3423 (1996); Isakov, Canright & Johnson, *PRB* **55**, 6727 (1997)) support **constant, $G_i$-independent** mutual FES parameters — explicit exceptions to Anghel's conjectured rules. And the parameters in Wu 1994 are not arbitrary: they descend from the Bethe ansatz via Bernard & Wu.

Wu also notes Anghel himself (arXiv:0909.0030) verified that his result agrees with Wu's for
1D exactly solvable models.

**The dispute is live and unresolved.** Neither party withdrew.

### 2b · The error this puts in Revision 15.6

D15.6-7 as written reads:

> *"It does not claim state-dependence of $g$, which Anghel (2007, 2009) establishes independently as a consistency requirement."*

**That is wrong on two counts, and I wrote it.**

- **"Establishes" is too strong.** Wu rebutted it in PRL with a specific technical objection and numerical counterevidence. It is contested, not established.
- **Wrong object.** Anghel's argument concerns *mutual* parameters $\tilde\alpha_{ij}$, $i\neq j$. IHD's $g_I$ is a *diagonal* accessibility burden. Even granting Anghel entirely, nothing in his argument forces a diagonal $g$ to be state-dependent.

So the narrowing I claimed in §5.1 of 15.6 does not hold. **I gave away novelty that was not
Anghel's to take.** The state-dependence of the diagonal $g_I$ is not anticipated by the
Anghel line, and the priority claim can be broader than 15.6 says.

**D15.6-7 must be amended when revisions resume.** Suggested replacement:

> Anghel (2007, 2009) argues that *mutual* exclusion parameters cannot be constant; Wu (*PRL*
> **104**, 198902) rebuts on state-counting grounds and cites FQHE numerics supporting constant
> mutual parameters. The question is unresolved in the literature. It concerns off-diagonal
> parameters and therefore does not bear on the state-dependence of IHD's diagonal $g_I$,
> which remains unanticipated.

### 2c · What it does *not* change — and what it strengthens

The diagonal case is **uncontested by both parties**. Anghel concedes Wu there explicitly;
Wu's whole defence is that the diagonal treatment was right. So:

- **If IHD is diagonal in channel space, FES-A closes and neither side of the dispute touches the statistics sector.** Unchanged, and now doubly supported.
- **If IHD carries mutual channel exclusion, the position is worse than 15.6 implies.** The alternative is not "adopt Anghel's corrected parameters" — it is *entering an unresolved PRL dispute and having to defend a side*, against a rebuttal that names an unperformed consistency check and cites numerical counterevidence.

The practical recommendation therefore hardens: **proving the diagonal limit is now
considerably more valuable than it looked yesterday.** D15.6-5 stands; its stakes are higher.

### 2d · The Wu Erratum — read, and it closes D15.6-6

**Acquired.** *PRL* **74**, 3906 (8 May 1995), one page, filed as
`P0-09_Wu-1995-ERRATUM-to-PRL73-922.pdf`. It was in the `_pending` root the whole time under a
filename that had picked up a line from the library sheet; I reported it missing twice — once
from a filename grep, once from a content grep that searched for "erratum" while the document
is headed **ERRATA**.

**Full content:**

> *"The signs in front of $n_-$ and $n_+$ in the first equation of Eq. (33) were both misprinted.
> Equation (33) should read $\alpha_{+-}=\alpha_{-+}=1/m$, $\alpha_{++}=2-1/m$."*

**Where Eq. (33) sits.** Page 924, in the fractional-quantum-Hall worked example. Wu's own
surrounding text: *"appropriate for hard-core quasielectrons"* and *"we apply the formulas
(10)–(13) to this case with the values (33) for $\alpha_{ij}$."* So Eq. (33) supplies the
**input parameter values for one worked example**. It is downstream of the distribution
itself.

\
**Three consequences, and they are clean.**

1. **D15.6-6 CLOSES, rather than needing amendment.** The $\lambda\to0$ benchmark rests on Wu's distribution formulas, Eqs. (10)–(13). The Erratum does not touch them. The benchmark is not provisional and never was — it is unaffected.

2. **The Erratum is *not* what Rev.13 flagged.** Rev.13's Fork A/B section records an *"inconsistency in Wu's eqs. (4)/(6)."* Eqs. (4) and (6) are the $W$ and $Z$ expressions, and they are exactly what Anghel's Comment attacks — and exactly what Wu's Reply defends. So the corpus's independent observation coincides with **Anghel's contested objection**, not with anything Wu conceded. My earlier phrasing left that ambiguous; this resolves it. The corpus spotted the disputed point, and the dispute is unresolved.

3. **The corrected quantities are the mutual, off-diagonal parameters** $\alpha_{+-},\alpha_{-+},\alpha_{++}$ — the same FQHE systems Wu's Reply cites as evidence for constant mutual parameters. So these values matter to IHD **only in the off-diagonal case**. In the diagonal case they are irrelevant.

That is the third independent reason in this batch pointing the same way: **if IHD can be shown
diagonal in channel space, the entire Anghel–Wu dispute, the Erratum, and the FQHE
counterevidence all fall outside the statistics sector.**

---

## 3 · A new cluster: 13 QNM / Kerr-perturbation papers

None of these is in the register. Together they form a coherent block bearing on the horizon
sector's open items — which is more than an accident of collection.

| Paper | Bears on |
|---|---|
| **Cardoso, Kimura, Maselli, Berti, Macedo & McManus**, "Parametrized black hole quasinormal ringdown: decoupled equations for nonrotating black holes," *PRD* **99**, 104077 (2019) | **The most valuable item here.** ParSpec is the standard basis for parametrized QNM deviations from GR. IHD's first perturbative pole-shift formula should be expressed in, or compared against, this framework — otherwise the horizon-response programme has no common language with the ringdown-test literature |
| **Zhang, Berti & Cardoso**, "Quasinormal ringing of Kerr black holes. II. Excitation by particles falling radially," *PRD* **88**, 044018 (2013) | **C-36 directly.** Rev.14.8 held that a root of $F$ is a candidate pole, not an observable mode — residue $N(\omega_k)/F'(\omega_k)$ *and* source overlap $S(\omega_k)$ are both required. This paper is the excitation-factor half |
| **Berti & Klein**, "Mixing of spherical and spheroidal modes in perturbed Kerr black holes," *PRD* **90**, 064012 (2014) | **C-5′b.** The representation mismatch — $R^{\rm op}_H$ pointwise on the leaf vs $B_\sigma$ $\ell m$-diagonal — is the same spherical/spheroidal decomposition problem |
| **Pani, Berti & Gualtieri**, "Gravitoelectromagnetic perturbations of Kerr–Newman: stability and isospectrality in the slow-rotation limit," *PRL* **110**, 241103 (2013) | Rev.14.7 **retracted** its claim that GR breaks isospectrality at $a\neq0$. This is the paper that settles what GR actually does |
| **Cook & Zalutskiy**, "Gravitational perturbations of the Kerr geometry: high-accuracy study," *PRD* **90**, 124021 (2014) | High-precision QNM data; an independent check on the benchmark pole alongside Berti's tables |
| **Yang, Zimmerman, Zenginoğlu, Zhang, Berti & Chen**, "QNM of nearly extremal Kerr: spectrum bifurcation and power-law ringdown," *PRD* **88**, 044047 (2013), and **Yang et al.**, "Branching of QNM for nearly extremal Kerr," *PRD* **87**, 041502(R) (2013) | Spectrum structure; relevant to the Kerr gate **K-HR** opened in Rev.14.8 |
| **Dias, Godazgar & Santos**, "Linear mode stability of the Kerr–Newman black hole and its quasinormal modes," *PRL* **114**, 151101 (2015) | Stability of the background the response programme assumes |
| **Berti, Cardoso & Will**, "Gravitational-wave spectroscopy of massive black holes with LISA," *PRD* **73**, 064030 (2006) | The observational side; what detectability actually requires |
| **Pani, Cardoso, Gualtieri, Berti & Ishibashi**, "Black-hole bombs and photon-mass bounds," *PRL* **109**, 131102 (2012); and "Perturbations of slowly rotating black holes: massive vector fields in Kerr," *PRD* **86**, 104017 (2012) | Superradiance and slow-rotation perturbation technique; peripheral to IHD's current programme |
| **de Santi & Santarelli**, "Mass evolution of Schwarzschild black holes," *Braz. J. Phys.* **49**, 897 (2019) | Evaporation; possibly relevant to the $t_E$ capacity clock |
| **Thorne**, "The Membrane Paradigm for Black-Hole Astrophysics" (proceedings review) | Companion to P1-21; not the Yale book |

**Assessment.** Two of these do real work on named open items — ParSpec for the pole-shift
programme, and Kerr ringing II for C-36's missing excitation half. Berti–Klein is the natural
tool for C-5′b. The Kerr-Newman and superradiance papers are further from the current
programme and should be tiered accordingly rather than absorbed wholesale.

---

## 4 · Suggested register actions

1. Mark the 18 entries acquired (17 here plus P0-09 in the root); upgrade P0-08 to the published version.
2. Add the 13 QNM/Kerr papers as a new register section, tiered — ParSpec and Kerr ringing II as P1 (they close named items), Berti–Klein as P1, the rest P2/P3.
3. **Amend D15.6-7** per §2b when revisions resume. Until then the statistics-sector priority language in 15.6 understates what IHD can claim.
4. **Close D15.6-6** per §2d. The Erratum does not touch the $\lambda\to0$ benchmark.
5. Five items remain outstanding: P0-02, P0-14, P2-38, P3-53, P3-55. None is on the critical path; the two Lambert-$W$ items matter only if the Path B result goes to print, and P0-14 is a bibliographic replacement rather than a physics input.

**The statistics sector's literature is now complete** — Haldane, Wu (published), the Erratum,
the Comment, the Reply, all five Anghel papers, Isakov, Iguchi–Sutherland, Bhaduri et al.,
Murthy–Shankar, Nayak–Wilczek, Bernard–Wu, Ha, and Khare. Nothing further is needed to settle
FES-A; what remains is the structural statement about IHD itself.
