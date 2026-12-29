# Contributing to Information Horizon Dynamics (`ihd-framework`)

Thank you for your interest in testing, critiquing, replicating, or advancing the **Information Horizon Dynamics (IHD)** research program!

## How You Can Contribute

1. **Independent Replications & Audits:** Reproduce any published calculation or notebook in Python, R/Quarto, Julia, or Wolfram and open an Issue or Pull Request with your findings—confirmations, narrower bounds, bug catches, and refutations are all equally valued.
2. **Open-Gate Research:** Pick an open gate from [An Introduction to IHD for Researchers](docs/INTRODUCTION_TO_IHD_FOR_RESEARCHERS.md) (e.g., `PSD-3`/`PSD-8`, `N1` $y_0$ lower bound, `N2`/`N12` SXS/Kerr horizon extraction, `CL-ε` floor friction, covariant S/I action, or Euclid 2027 confrontation).
3. **Observational & Statistical Cross-Checks:** Confront the frozen background or registered theory branch against public survey catalogs with full covariances and explicit selection functions.
4. **Documentation & Errata:** Flag typos, unclear derivations, broken notebook links, or stale conventions (check [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) first).

## Scientific & Pull-Request Standards

- **Source first, reproducible by default:** Include runnable code/notebooks, software versions, explicit assumptions, and SHA-256 checksums for generated artifacts.
- **Label evidence classes honestly:** Tag claims using `(I)` Identity, `(C)` Conditional, `(N)` Numerical control, `(D)` Empirical diagnostic, or `(O)` Open, and keep predeclared vs. post-run limits distinct.
- **Respect data rights:** Never commit proprietary, embargoed, or copyrighted third-party datasets or papers; reference public archives by official URI or DOI.
- **Work on a topic branch:** Open a Pull Request against `main` describing the finite scientific question, verification steps, and pass/fail checks. The Principal Investigator approves scientific status promotions and merges into `main`.

## Conduct

The [code of conduct](CODE_OF_CONDUCT.md) applies to everyone. It also says how to report a problem in private.

## Licensing of Contributions

By submitting a contribution to `ihd-framework`, you agree that code and notebook contributions are licensed under the repository's [MIT License](LICENSE) and documentation/figure contributions are licensed under [CC BY 4.0](LICENSE-docs).
