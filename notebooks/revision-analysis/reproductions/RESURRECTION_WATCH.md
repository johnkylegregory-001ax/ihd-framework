# Resurrection watch: retired branches that may return in a new form

Auditor ledger. In this corpus a result is sometimes **retired** and then returns
"roaring back in a different form" — the same mathematical object re-enters under
a new name, a new clock, or a new status (law -> input -> theorem). When that
happens the author resurrects the branch and watches it closely. This file tracks
every retirement so the third analyst can tell a **reformulation** (resurrect and
watch) from a genuine **refutation** (stays dead), and flag the moment a dormant
branch re-enters.

Three dispositions are distinguished:
- **DORMANT** — retired in one role, mathematics explicitly kept. High
  resurrection risk; watch for the object under a new name.
- **RESURRECTED** — already returned in a new form; record both forms.
- **DEAD** — tested and failed as physics, not merely relabeled. Low risk, but
  record what would have to change for it to return.

| Branch | Original form / where retired | New form / status now | Disposition | What to watch |
|---|---|---|---|---|
| Log scrambling law | `t_scr ~ t_R·ln I_H` as a universal law; retired Horizon Rev3 §21 ("survives only in a derived projected sector without the exterior continuum") | Returned as the **echo delay / round-trip to the floor**: `t_scr = ln(I_H)/κ`, with κ = 2πT_H the chaos-bound clock (LEAF_FILM_STACK §14; HORIZON_DEFINITION §3). The stack's own kernel *is* that projected sector. | **RESURRECTED** | Whether a future rev derives the exterior (power-law-tail) correction that Rev3 said would spoil the law outside the stack. If so the law's domain changes again. |
| Rev2 eq.123 threshold | `ε ~ 1/I_H` carried as an **unexplained input** through Rev2 and later | **Derived** in Rev 16.1 §6 as `(κℓ_P)² = 2π r_+ κ²/I_H = (π/4)/I_H` (no spin), the lapse-ratio weight for how position survives. | **RESURRECTED** (input -> theorem) | The spin-dependent prefactor (only the electric/no-spin case was checked numerically); a future rev doing the magnetic/rotating case. |
| Pole-shift signatures CS-11, CS-11a, CS-11b | Horizon-response observables (memory index η=0.0371, kernel mode, pole map) retired **as observables** by Rev16 D16-12 | "Their mathematics is retained" (D16-12). The affine response coefficient D and the parity factor survive and feed the film model. | **DORMANT** | Any future rev that gives the response a *support outside the leaf* with a measurable handle, or a Kerr map (K-HR) that revives a pole observable. The math is parked, not gone. |
| Three-mode relation | Horizon Rev3 §30–33 (220/330/440 closure, α_432) retired "with the pole shifts" (Rev16/16.1 matrices) | Mathematics retained; retired only as an observable under thin films. | **DORMANT** | Same trigger as the pole shifts: a support/excitation model that makes a mode relation observable again. |
| BEV de-ancestry leg | Rev 15.2 made the Background Expectation Value a second de-ancestry route; **retired** by Rev 15.3 §4 (D15.2-1/2/4 retired as routes; the algebra kept "as a consistency relation only") | One-leg programme; `S_L = H²` is a theorem. | **DORMANT** | If a candidate BEV with `(a,b) ≠ (1,0)` in `S_L = H²(a − b·ε_H)` is ever proposed (Rev 15.3 D15.3-4 keeps the door open), the second leg returns and must be watched. |
| Frozen E* / χ*=0 | Rev 14.10 froze E* at its z=0 value, χ*=0; **withdrawn** by Rev 14.11 (D14.11-4; the §§6–8 numbers "prohibited for active inference") | Running `E*²(z)=4ℏ²H0²(α_I+E²)`. | **DEAD** (as a value) but the *algebraic* gate-5 structure was kept. | The CSV/JSON are barred from active use; watch that no future rev silently reuses a frozen-E* number. The structure (nested S⊂A⊂N, gate 5) is the live remnant. |
| Rev 7.1 curvature/shear coupling, running tensor mass (eqs. 13, 179, 181) | Tensor sector terms **retired as physics** by Rev16 D16-13/14; "tested and failed" (PB1_CLOSURE §6–7, author 2026-10-10) | Tensor speed = 1, no friction; conserved P-B1 closure μ=Σ=γ_slip=1. | **DEAD** | Low risk. Would only return if a conserved causal closure that *needs* a curvature/shear term appeared — the opposite of what Rev16 found. Record the exclusion basis (clustering + Mercury ranging). |
| √6 and 12/5 floor coefficients | Candidate CL-ε constants; **dropped** by Rev 16.1 D16.1-10 ("the author has no reason for √6") | Registered form is CL-ε at the one-bit crossing, K=1.396±0.007 from data (not derived). | **DORMANT** | A derivation of K (execution-order step 1: reproduce γ=13.16 H_γ or retire the closure) could resurrect a specific coefficient — or kill CL-ε. This is the live convergence gate. |
| Lambert-W global non-equivalence (Jewel) | V2 claimed the pure-exponential proved global Jewel≠Haldane–Wu; **downgraded** by Foundations Rev9 §5.3 to "a diagnostic of non-automatic equivalence" (fails the Fermi clamp) | Diagnostic only; the minimal local kernel (V3) closed the endpoint problem instead. | **DEAD** (as a proof) | The diagnostic value is kept; watch only if a kernel that *does* satisfy both clamps revives a global-inequivalence claim. |
| Minimal-kernel sign mechanism (Jewel) | V3 identified λ with the second projector-overlap cumulant; Rev9 §11.2 found it "predicts the wrong sign" | λ sign now conditional on λ>0; amplitude closure λ=D′(0)/g₀=J_I/g₀ (Closure Rev4) supplies λ instead. | **DORMANT** | If a microscopic derivation of λ from the projector algebra (Rev9 §10.6 open item) comes back with the right sign, the cumulant mechanism resurrects. |

## How to use this ledger

1. When a new revision arrives, check its "Retires" and "Resurrects/Accepts" lines
   against this table. A line that touches a **DORMANT** row is the signal to
   resurrect that branch and audit it closely — the retirement may have been a
   reformulation reaching maturity.
2. When auditing a notebook, if a check reproduces a quantity that appears in a
   **DORMANT** or **RESURRECTED** row, note which *form* it is in (old vs new),
   so a value is never quoted in its retired role.
3. A **DEAD** row returning is the most important event of all: it means a
   refuted branch found a new route past what killed it. Record the original
   exclusion basis in the table so the resurrection can be tested against it
   directly.
