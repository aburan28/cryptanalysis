# Pre-Registered Predictions (`PRIME-ARCHIMEDEAN-AGM-COMPLEX-TORUS-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Controls 1A, 1B, 1C — Exact `E(R)` Homomorphism, `E(Q)` `O(1)` Recovery & `37a1` Decoupling):**
  - Control 1A achieves `4,800/4,800` (`100.0%`) exact real additive homomorphism (`circle_dist < 1e-11`) across all `12` curves (both $\Delta < 0$ and $\Delta > 0$) with Gauss AGM vs Carlson `R_F` period agreement `< 1e-13` (`[pcc:unverified]`).
  - Control 1B achieves `60/60` (`100.0%`) exact additive phase agreement (`< 1e-11`) and `60/60` (`100.0%`) exact `O(1)` scalar recovery on `37a1`, `43a1`, and `53a1` (`m = 1..20`) (`[pcc:unverified]`).
  - Control 1C on `37a1` reduced mod `16` primes shows exact `0.000` (`< 1e-12`) lift error for `100%` of integral multiples ($d([m]P_0) = 1$) and instantaneous $O(1)$ noise (`mean error > 0.05`) on fractional multiples ($d([m]P_0) > 1$) (`[pcc:unverified]`).
  - *Instrument failure threshold:* Any failed Control 1A/1B check or any integral point error `>= 1e-11` in Control 1C `[pcc:unverified]`.

- **P2 (Panel 2A — Complete Homomorphism Destruction on Prime-Order `E(F_p)`):** Across all `24` prime-order curves (`12..20b`, `24,576` point pairs per scheme) and all `3` real-lift schemes (`centered`, `positive`, `normalized`), exact homomorphism preservation collapses from `100.0%` to `< 0.05%` (`~0.00%`), circular homomorphism correlation `r_circ(u(P+Q), u(P)+u(Q))` is consistent with zero (`|pooled Z| < 2.0`), and rank-uniformized circle defect $\Delta_{\text{rank}}(P, Q)$ is uniform on $[0, 1)$ (Rayleigh `|pooled Z| < 2.0`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If any lift scheme achieved `> 1%` homomorphism preservation or `|pooled Z| >= 3.0` on circular homomorphism correlation `[pcc:unverified]`.

- **P3 (Panel 2B — Null Discrete-Log & Spectral Correlation Across All `3` Lift Schemes):** Across all `24` curves and all `3` lift schemes, circular correlation `r_circ(u([k]G), k)`, mutual information `MI(u([k]G), k)`, and `512`-pt FWHT peak of `u([k]G)` are indistinguishable from `200`-perm nulls, with `max |pooled Z| < 2.0` across all `9` metric-scheme combinations (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If any metric-scheme combination achieved `|pooled Z| >= 3.0` (Bonferroni-significant over `9` tests) `[pcc:unverified]`.

- **P4 (Panel 3A — Zero Small-Arc `m = 2` Relation-Yield Boost):** Across `16` prime-order curves (`12..18b`, `65,536` target trials), the small-arc Archimedean factor base $B_{\text{agm}} = \{ P : u(P) < \tau \}$ yields an `m = 2` relation rate indistinguishable from matched-size random factor bases $B_{\text{rand}}$ (`yield_ratio` in `[0.95, 1.05]`, `|pooled Z| < 2.0`) (`[pcc:unverified]`).
  - *Falsification of obstruction / positive lead:* If `B_agm` achieved a pooled relation-yield boost `> 1.10x` with `pooled Z >= 3.0` `[pcc:unverified]`.

- **P5 (Panel 3B — Cold Solve `Omega(sqrt(N))` Preservation & Strict Loss to Matched `W = 16` Pollard $\rho$):** Across `64/64` verified cold solves (`16` curves `12..18b`, `4` targets/curve), both `agm_arc_m2_ic` and `pollard_rho_w16` verify `64/64` (`100%`) `[k_rec]G == Q` and scale at OLS `ops30` slopes in `[0.45, 0.56]` ($\Omega(\sqrt{N})$), with `agm_arc_m2_ic` strictly slower than `pollard_rho_w16` in BOTH `ops30` and `wall_ms` on all `16/16` curves while using $O(\sqrt{N})$ memory vs $O(1)$ (`< 2 KiB`) for Pollard $\rho$ (`[pcc:unverified]`).

- **P6 (Panel 4 — Zero-Dependency Core Lean 4 Formalization):** `lean/ArchimedeanAgmTorus.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive theorems, `0 sorry`, and standard axioms only, certifying torus `O(1)` recovery, rational denominator-inversion jump, chord-slope wraparound destruction, and small-arc birthday / $\Omega(\sqrt{N})$ preservation (`[pcc:unverified]`).
