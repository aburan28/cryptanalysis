# Pre-Registered Predictions (`BIN-PRIME-ORBIT-FLAT-DECOMP-AUDIT-20261225`)

All thresholds, hypotheses, and falsification criteria below are frozen in Commit 1 prior to code implementation and measurement (`[pcc:unverified]`).

- **P1 (Binary Factor-Base Coverage Null & SAT vs Exact MITM Dominance — `LEAD-ICB-kic-golden-base-exact-decomp`):**
  - Across all 5 prime binary degrees `n in {13, 17, 19, 23, 29}`, comparing matched-cardinality factor bases (linear subspace `V`, `E_a`-pure affine 2-flat union, and `tau`-orbit-canonical abscissa pool) against `16` size-matched random factor bases yields `|Z| < 2.0` on mean `m = 2` and `m = 3` relation coverage (no structural coverage gain beyond `tau`-orbit deduplication) (`[pcc:unverified]`).
  - Across `36` live `cadical 2.1.3` flat SAT solves (`n in {13, 17, 19}`, `12` instances per `n`), SAT and exact orbit-canonical MITM lookup achieve `100%` (`36/36`) exact SAT/UNSAT and `[±P_1 ± P_2 == Q]` witness parity, while `cadical 2.1.3` is strictly slower than exact MITM on `100%` (`36/36`) of instances (median SAT / MITM wall-time ratio `>= 10x`) (`[pcc:unverified]`).
  - *Falsification of obstruction:* If affine 2-flat or subspace bases achieve reproducible `Z >= 3.0` coverage gain over matched random bases across `>= 3` degrees `n`, OR if live `cadical 2.1.3` strictly beats exact MITM lookup in wall time (`SAT / MITM < 1.0`) with `100%` solution parity (`[pcc:unverified]`).

- **P2 (Unsound Fixed-Target `tau`-Symmetry Breaking — `LEAD-ICB-frobenius-search-symmetry` Panel 2A):**
  - Every standard polynomial-basis subspace `V_k` (`1 < k < n - 1`) across `n in {13, 17, 19, 23, 29}` satisfies `tau(V_k) != V_k` (`[pcc:unverified]`).
  - Adding fixed-target `tau`-canonical symmetry-breaking constraints (`x_1 = x_canon(x_1)`) drops genuine valid decompositions on every degree `n`, producing `false UNSAT rate > 50%` (theoretically `~1 - 1/n`, i.e., `~85%..97%` on uniquely-decomposable planted instances) in BOTH live `cadical 2.1.3` (`n in {13, 17, 19}`, `36` paired solves) and exhaustive verification (`n in {13, 17, 19, 23, 29}`, `320` planted instances) (`[pcc:unverified]`).
  - *Instrument validity gate:* Unfiltered SAT and exhaustive search must recover `100%` of planted witnesses (`0%` false UNSAT) (`[pcc:unverified]`).

- **P3 (Proposition T Conjugate Equivalence & Charged Cost — Panel 2B):**
  - Across `n in {13, 17, 19, 23, 29}` (`256` targets per `n`), `tau^j(Q) in V + V` holds if and only if `Q in tau^{-j}(V) + tau^{-j}(V)` with `100%` (`0` mismatches) exact bit-for-bit witness bijection across all `n` shifts (`[pcc:unverified]`).
  - When charged honestly across all `n` conjugate attempts, the per-attempt cost ratio against `n` independent random bases is `>= 0.95x` (`~1.00x`), confirming zero free `n`-fold per-attempt speedup (`[pcc:unverified]`).

- **P4 (Positive Controls — `tau`-Orbit Quotient LA & `sqrt(2n)` Koblitz Rho — Panel 2C):**
  - Quotienting the `m = 2, 3` IC relation matrix by `tau`-orbits compresses matrix column dimension by exact factor `n` (`13.0x, 17.0x, 19.0x`), collapses conjugate relation rows (`tau(rel) = lambda_tau * rel` with `0` rank gain), and achieves `100%` (`36/36`) exact discrete-log recovery `[k_rec]G == Q` (`[pcc:unverified]`).
  - Live `<-1, tau>`-quotiented Pollard rho recovers `100%` (`80/80`) of seeded discrete logs across `n in {13, 17, 19, 23, 29}` (`[k_rec]G == Q`), achieving empirical speedup within `[0.75, 1.35] * sqrt(2n)` against matched plain rho (`80/80` verified solves), and strictly beating IC total work across `n in {17, 19, 23, 29}` (`[pcc:unverified]`).

- **P5 (Prime-Field `E(F_p)` Analog & `sqrt(|Aut|)` Ceiling — Panel 3):**
  - Across `24` prime-field curves (`12..18b`: `8` `j = 0`, `8` `j = 1728`, `8` generic), both AP flat bases and `Aut(E)`-orbit-canonical bases match random `m = 2` yield (`mean |Z| < 2.0` per family; no systematic `|Z| >= 3.0` advantage) (`[pcc:unverified]`).
  - `Aut(E)`-orbit LA quotienting achieves exact dimension compression `3.0x` (`j = 0`), `2.0x` (`j = 1728`), and `1.0x` (generic) across `24/24` curves with `96/96` verified `[k_rec]G == Q` IC solves (`[pcc:unverified]`).
  - Across `96/96` live `Aut(E)`-quotiented Pollard rho solves (`[k_rec]G == Q`) vs `96/96` matched plain rho solves, family-mean speedups track `sqrt(6) ≈ 2.45x` (`j = 0`), `sqrt(4) = 2.00x` (`j = 1728`), and `sqrt(2) ≈ 1.41x` (generic) (within `[0.80, 1.25]` of `sqrt(|Aut|)`), with `0` sub-rho routes (`[pcc:unverified]`).

- **P6 (Core Lean 4 Formalization — Panel 4):**
  - `lean/BinPrimeOrbitFlatDecomp.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 55` constructive proved theorems, `0 sorry`, `0 axiom`, `0 native_decide`, and standard axioms only (`[pcc:unverified]`).
