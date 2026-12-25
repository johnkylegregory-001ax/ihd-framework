# OCR recovery note — the four image-only scans

Companion to `claude/corpus-map-rev3-review.md`. That doc's §6 lists four papers as image-only with unverified citations. **All four have since been recovered** (pdftoppm at 200 dpi + tesseract, run on the local machine; text now in scratch, not committed anywhere). This note supersedes that bullet.

| Paper | Recovered | Citation confirmed at source |
|---|---|---|
| Unruh, *Notes on black-hole evaporation* | 14,628 words | **Phys. Rev. D 14, No. 4, p. 870, 15 August 1976.** W. G. Unruh, Miller Institute / UC Berkeley and McMaster. Abstract confirms the 2D model, fermion-boson cancellation on the stress tensor, and "replacing the collapse by boundary conditions on the past horizon." Unruh temperature appears as "temperature a/2π in flat spacetime" |
| Kubo, *Statistical-Mechanical Theory of Irreversible Processes. I* | 9,775 words | **J. Phys. Soc. Jpn. Vol. 12, No. 6, June 1957.** Ryogo Kubo, Department of Physics, University of Tokyo; received 2 March 1957. Abstract confirms: "A general type of fluctuation-dissipation theorem… response, relaxation, and correlation functions are defined in quantum-mechanical way and their relations are investigated" |
| Kubo, Yokota & Nakajima, *…II. Response to Thermal Disturbance* | 4,964 words | Same journal and volume; PDF title metadata confirms the subtitle |
| Jeans, *The Stability of a Spherical Nebula* | 21,759 words | **Phil. Trans. R. Soc. A**, paper "I." of the volume (hence pp. 1–53). J. H. Jeans, B.A., Fellow of Trinity College and Isaac Newton Student, Cambridge. Communicated by Prof. G. H. Darwin, F.R.S. Received 15 June, read 20 June 1901; revised 28 February 1902. Opens by quoting Darwin: "The principal question involved in the nebular hypothesis…" |

**Residual caveat, unchanged.** OCR recovers the prose well and the typeset mathematics badly — 1957 and 1902 equation glyphs come through garbled. The bodies are now searchable, which is what makes them useful for locating a result, but **any equation lifted from these four must still be read off the PDF itself** before it enters the formalism. That applies in particular to the Kubo formula and the canonical-correlation (Kubo–Mori) inner product, which the L1 layer treats as load-bearing for R_H(ω) and G_I.

**Method note for future sessions.** Backgrounded jobs do not survive a `device_bash` call — each call is its own process group and anything left running is killed when it returns. OCR must be run synchronously in chunks sized to the ~45 s limit: at 200 dpi grayscale, budget roughly 0.2 s/page for `pdftoppm` and 1.9 s/page for `tesseract --psm 6`, so about 18 pages per call.
