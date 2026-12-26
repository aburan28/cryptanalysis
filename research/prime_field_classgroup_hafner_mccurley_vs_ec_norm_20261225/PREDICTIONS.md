# Pre-Registered Predictions (`PRIME-CLASSGROUP-HAFNER-MCCURLEY-VS-EC-NORM-20261225`)

All thresholds and expected ranges below are frozen before implementation and measurement (`[pcc:unverified]`).

- **P1 (Positive Control A — Exact `Cl(Delta)` Arithmetic & Live Sub-Rho Hafner–McCurley IC, `16b..36b`):**
  Across all `16` prime-class-number fundamental discriminants (`16b..36b`, `ord(g) ~ 9b..21b`), `3,200/3,200` (`100.0%`) group-law triples verify exact associativity/commutativity/inverses/discriminant invariance, `51,200/51,200` (`100.0%`) `B`-smooth reduced forms verify exact prime-form recomposition `prod P_i^{+-e_i} == f`, and `64/64` (`100.0%`) cold Hafner–McCurley IC solves + `64/64` matched `<-1>`-inversion `W = 16` Pollard $\rho$ solves verify `g^{k_rec} == h`. Hafner–McCurley achieves a genuine sub-rho OLS scaling exponent `alpha_HM < 0.38` (vs `alpha_rho` in `[0.45, 0.56]`, `~0.50`) and beats `Cl(Delta)` Pollard $\rho$ cleanly in BOTH group ops AND wall-clock time at upper bit-sizes (`30b..36b`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any failed group-law/factorization/DLP verification, or `alpha_HM >= 0.38`, or failure to beat `Cl(Delta)` rho in ops and wall time at `34b..36b` `[pcc:unverified]`.

- **P2 (Positive Control B — Exact `End(E) = O_K` Principal-Ideal Commutativity on `E(F_p)`):**
  Across all `16` prime-order CM curves (`Delta_K in {-3, -4, -11, -19}`, `14b..20b`) and `1,280` principal-ideal target evaluations (`16 * 10 * 8`), `100.0%` satisfy exact commutativity `alpha(Q) == [k] alpha(P) == [lambda_alpha] Q` and exact linear-system **`rank_gain == 0`** (`0` independent equations for `k`) `[pcc:unverified]`.
  - *Instrument failure threshold:* Any single commutativity violation or nonzero `rank_gain` `[pcc:unverified]`.

- **P3 (Multiplicative Norm Homomorphism Decoupling — `Cl(Delta)` vs `E(F_p)`):**
  Comparing `51,200` `B`-smooth reduced forms in `Cl(Delta)` against `51,200` `B`-smooth `x`-coordinate points across `32` prime-order `E(F_p)` curves (`12b..20b`):
  - `Cl(Delta)` achieves **`100.0%`** exact prime-form factorization match (`51,200/51,200`);
  - `E(F_p)` `x([k]G)` obeys Dickman smoothness density **`~1.00x`** (`[0.95, 1.05]`, pooled `|Z| < 2.5`) relative to uniform integers in `[1, p-1]`, yet canonical multiplicative-to-additive homomorphism match rate is **`~0.0%`** (`< 0.05%`, consistent with uniform `1/N` accidental collision rate);
  - Filtering for `B`-smooth `x`-coordinates yields **`~1.00x`** null enrichment (`[0.97, 1.03]`, pooled `|Z| < 2.0`) on `S_3` 2-split relations vs non-smooth `x`-coordinates (`51,200` vs `51,200` probes) `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If `E(F_p)` smooth-`x` points achieved `> 1%` multiplicative-to-additive homomorphism match or `>= 1.08x` (`Z > 3.5`) `S_3` 2-split relation enrichment `[pcc:unverified]`.

- **P4 (Live Head-to-Head End-to-End `E(F_p)` Benchmark — `<-1>`-Rho vs `m = 2` `S_3` IC):**
  Across all `32` prime-order `E(F_p)` curves (`12b..20b`), `128/128` (`100.0%`) `<-1>`-inversion `W = 16` Pollard $\rho$ solves and `32/32` (`100.0%`) full cold `m = 2` Semaev `S_3` IC solves verify `[k_rec]G == Q` (with `100.0%` `S_3(x_1, x_2, x_R) == 0` relation certification). `E(F_p)` `<-1>`-rho scales with OLS group-ops slope in `[0.45, 0.56]` (`~0.50`), whereas `E(F_p)` `m = 2` `S_3` IC scales with OLS group-ops slope `>= 0.63` (expected `[0.65, 0.78]` matching `O(N^{2/3})`, strictly `>> 0.50`) and loses on **`32/32` (`100.0%`)** curves to `E(F_p)` `<-1>`-rho in BOTH group ops AND wall-clock time `[pcc:unverified]`.
  - *Falsification of obstruction / positive lead:* If `E(F_p)` `m = 2` `S_3` IC achieved OLS slope `< 0.55` or beat `E(F_p)` `<-1>`-rho on `>= 3` curves at `18b..20b` `[pcc:unverified]`.

- **P5 (Zero-Dependency Core Lean 4 Formalization):**
  `lean/ClassGroupHafnerMcCurleyVsEcNorm.lean` compiles cleanly under `leanprover/lean4:v4.34.1` in `< 15 s` with `>= 80` constructive theorems, `0 sorry`, zero external dependencies, and standard axioms only (`propext`, `Quot.sound`, `Classical.choice` at most) `[pcc:unverified]`.
