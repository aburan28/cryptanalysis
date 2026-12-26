# Pre-Registered Predictions (`EXP-PSEA-001`)

All predictions below are frozen prior to implementation and measurement. Every quantitative expectation is tagged `[pcc:unverified]`.

- **P1 (Panel 1 — Positive Control A: Exact $\Phi_2, \Phi_3$ Splitting & Vélu Trace Recovery):**
  - Across all `24` ordinary prime-order curves (`12..20b`), `Phi_2(X, j(E))` yields `0` $\mathbb{F}_p$-roots on `24/24` (`100.0%`), matching `(D_pi / 2) = -1` (since $D_\pi \equiv 5 \pmod 8$ for every odd prime-order curve); `Phi_3(X, j(E))` yields `24/24` (`100.0%`) exact root-count parity across Atkin (`0`), ramified $3 \parallel D_\pi$ (`1`), and $3$-volcano crater $9 \mid D_\pi$ (`4`); and `psi_5(x)` kernel-factor extraction yields `24/24` (`100.0%`) exact parity across `5`-Elkies (`2`), `5`-Atkin (`0`), and `5`-ramified (`1`) `[pcc:unverified]`.
  - Across all `12` ordinary SEA cofactor controls (`12..20b`), `6/6` true `3`-Elkies curves yield exact `2` distinct $\mathbb{F}_p$-roots of `Phi_3(X, j(E))`, and `6/6` even-order curves yield exact non-zero `Phi_2(X, j(E))` roots with `100.0%` $\Phi_2(j(E'), j(E)) \equiv 0 \pmod p$ `[pcc:unverified]`.
  - On `100.0%` of constructed Vélu $3$- and $5$-isogenies across Panels 1A–1B, $\Phi_3(j(E'), j(E)) \equiv 0 \pmod p$ (for $\ell = 3$) and the recovered Elkies Frobenius eigenvalue satisfies $\lambda + p \lambda^{-1} \equiv t \pmod \ell$ (`100.0%` match with `#E(F_p) = p + 1 - t`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any splitting parity mismatch, any $\Phi_\ell(j(E'), j(E)) \not\equiv 0 \pmod p$, or any eigenvalue trace mismatch `[pcc:unverified]`.

- **P2 (Panel 2 — Positive Control B: Live `4`-Hop Vélu `3`-Isogeny Chains & Dual Composition):**
  - Across all `24` prime-order crater curves (`12..20b`), `4`-hop horizontal Vélu $3$-isogeny chains $E_0 \to E_1 \to E_2 \to E_3 \to E_4$ verify:
    - `2,400/2,400` (`100.0%`) exact scalar preservation $\phi^{(4)}([k]G) == [k]\phi^{(4)}(G)`;
    - `2,400/2,400` (`100.0%`) exact dual-isogeny composition $\hat{\phi}_1(\phi_1(P)) == [3]P$;
    - `96/96` (`100.0%`) exact modular-polynomial transitions $\Phi_3(j(E_m), j(E_{m+1})) \equiv 0 \pmod p$;
    - `120/120` (`100.0%`) exact Tate order invariance `#E_m(F_p) == #E_0(F_p) = N` `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed pushforward, dual composition, or order check `[pcc:unverified]`.

- **P3 (Panel 3A — Exact Tate Isogeny-Class Invariance Wall on `28` Cold Curves):**
  - Across `28` unbiased cold prime-order curves (`12..18b`), `100.0%` of rational $3$- and $5$-isogeny neighbors $E' = \phi(E)$ have identical prime order $N$, identical trace $t$, identical discriminant $D_\pi = t^2 - 4p$, and identical embedding degree $\mathrm{ord}_N(p)$ (`0/28` curves escape to supersingular, anomalous, smooth-order, or small-embedding-degree curves) `[pcc:unverified]`.
  - Unbiased empirical Chebotarev Elkies fraction across the first `30` odd primes $\ell \in \{3, \dots, 127\}$ (`840` pairs) lies in `[0.44, 0.56]` (matching `0.50`), and $\Phi_\ell(X, j(E))$ is `100.0%` invariant across all `28,000` cold targets $Q$ `[pcc:unverified]`.

- **P4 (Panel 3B — Cold Elkies Kernel-Polynomial & Pushforward Coordinate Independence Wall):**
  - Across all `28` cold prime-order curves (`28,000` targets $Q = [k]G$), `0/28` curves leak $k$ from kernel polynomial $f_\ell(x(Q)) \bmod p$, kernel Legendre symbol, or pushforward coordinates $(x(\phi(Q)), y(\phi(Q)))$: mean ROC-AUC in `[0.48, 0.52]`, mean $\mathrm{MI}_{\mathrm{bc}} < 0.005$ bits, `max |Z| < 3.5` (or `0` Bonferroni-significant curves at $\alpha = 0.01$), and `0/28` cold solves `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* Any curve with reproducible Bonferroni-significant scalar leakage (`|Z| >= 4.0` across independent seeds) or any cold sub-rho solve `[pcc:unverified]`.

- **P5 (Panel 4 — E2E Head-to-Head Benchmarks):**
  - `pollard_rho_w16_neg` on original $E$ achieves `112/112` (`100.0%`) verified solves with OLS `ops30` slope in `[0.44, 0.56]` (`~0.50`) and `O(1)` RAM `[pcc:unverified]`.
  - `pollard_rho_w16_neg_iso` on Vélu-isogenous $E' = \phi(E)$ achieves `100.0%` verified solves across all rational-isogeny cold curves with OLS `ops30` slope in `[0.44, 0.56]` (`~0.50`) and paired Welch `|Z| < 2.0` vs original $E$, confirming exact isogeny-class hardness invariance `[pcc:unverified]`.
  - `sea_trace_control` recovers $t \bmod \ell$ in $O(\log p)$ ops (`0/28` ECDLP solves) and `elkies_kernel_probe` achieves `0/28` solves `[pcc:unverified]`.

- **P6 (Panel 5 — Core Lean 4 Formalization):**
  - `lean/ModularPolyAtkinElkiesSeaEcWall.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 150` public constructive theorems, `0 sorry`, zero external dependencies, and standard axioms `[propext, Quot.sound]` only, certifying coprime isogeny automorphisms, Tate invariance, Elkies quadratic-residue splitting, prime-order $\ell \in \{2, 3\}$ restrictions, random-self-reducibility across isogeny classes, and `secp256k1` certification `[pcc:unverified]`.
