# NIST Prime Curves: Higher-Degree Covers, Modular Towers & Pure-IC Cover-Transfer Audit (Volume II)

Standalone reproducible workspace for Leads 1–3 across all five NIST FIPS 186-4 prime curves (`P-192`, `P-224`, `P-256`, `P-384`, `P-521`):

- **Lead 1 (`scripts/compute_lead1_covers.gp` -> `data/lead1_covers_44_55.json`)**:
  - Universal $\mathbb{F}_p$-rational primitive $(4,4)$-split genus-2 covers $C_{2,\deg 4}: Y^2 = F_6(X) \to E$ (5/5 certified at $s \in \{0, 2\}$, $\mathrm{SL}_2$-verified Mestre–Igusa invariants, small-prime companion Frobenius certification).
  - Polynomial-map degree-4 locus governed by $\psi_3(u) = 0$ (4 covers on P-224, 1 on P-256).
  - Complete $\psi_2, \psi_3, \psi_4^*, \psi_5, \Phi_5(X,j)$ splitting signatures, exact $\mathbb{F}_p$-rational 5-isogeny kernels & Vélu codomains on P-192/P-256/P-521, and cyclic degree-5 tangent covers $C_{7,\deg 5}$.
- **Lead 2 (`scripts/compute_lead2_towers.gp` -> `data/lead2_towers.json`, `data/lead2_factordb.json`)**:
  - Live FactorDB provenance for $|\Delta_\pi| = 4p - t_p^2$ (`2026-12-21`).
  - Complete $\ell \le 97$ Elkies/Atkin/Ramified/Volcano spectrum (exposing P-224's unique height-1 3-isogeny volcano, $v_3(\Delta_\pi) = 3$).
  - 4-step non-backtracking $X_0(\ell^k)$ modular tower chains and certified ramified 2-cycle involutions.
- **Lead 3 (`bench/run_pure_ic_cover_bench.py` -> `data/lead3_pure_ic_cover_bench.json`)**:
  - 12-rule-compliant coordinate-only empirical benchmark comparing negation-aware Pollard $\rho$, direct Semaev $m=2$ on $E$, and degree-3 Kuhn–Frey–Kani Cantor cover-transfer IC across 10-, 12-, and 14-bit NIST-form prime curves (24/24 SHA-256 pre-solve commitments verified, 6/6 exceptional-branch checks passing).
  - Verdict: `DOMINATED_MECHANISM / SCOPED_NEGATIVE` (exact generic genus-2 smoothness $0.83\times$–$1.09\times$ of $2B^2/p^2$; dominated by Pollard $\rho$ by $715\times \to 17{,}467\times$).
- **Independent Verification (`scripts/verify_all.py` -> `data/verification_certificate.json`)**:
  - `139/139` PARI/GP algebraic & modular-tower checks PASS (`0` failures), `70/70` solved ECDLP scalars replayed & verified, output-root SHA-256 verified.
- **Volume II Monograph (`report/nist_prime_covers_vol2_monograph.typ` -> `report/nist_prime_covers_vol2_monograph.pdf`)**:
  - 7-page compiled Typst monograph with vector SVG plots (`report/figures/cost_scaling.svg`, `report/figures/volcano_towers.svg`).
