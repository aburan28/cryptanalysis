# PROTOCOL — PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225

- **Study ID:** `PRIME-QUATERNION-DEURING-DISTORTION-VS-ORDINARY-FP-20261225`
- **Experiment Spec ID:** `EXP-PQDD-001`
- **Branch:** `research/prime-quaternion-deuring-distortion-20261225`
- **Date:** `2026-12-25`
- **Status:** Preregistered before code/execution (Commit 1)

## 1. Research Objective

Rigorous, methodical scientific audit contrasting **Supersingular Non-Commutative Quaternion Endomorphism Rings `End(E_0) subset B_{p, infinity}`** (exact `iota o pi = -pi o iota` anti-commutativity, KLPT/Cornacchia rank-`4` smooth-norm equations `a^2 + b^2 + p(c^2 + d^2) = M`, and distortion-map self-pairing MOV collapse) against **Cold Ordinary Prime-Order `E(F_p)`** (commutative rank-`2` `End(E) = O_K`, minimum non-scalar degree `>= |D_E|/4 = Omega(p)`, and alternating self-pairing annihilation `e_N(P, [lambda]P) == 1`), certified by a zero-dep Rust probe and a `>= 80`-theorem zero-dep core Lean 4 (`v4.34.1`) formalization `[pcc:unverified]`.

1. **Panel 1 (Live Positive Control A) — Exact Supersingular `E_0: y^2 = x^3 + x` (`p == 3 mod 4`) Non-Commutative Quaternion Subring `Z<1, i, pi, i*pi> subset B_{p, infinity}` & Distortion Self-Pairing (`12b..20b`):**
   - Generate `20` deterministic supersingular curves `E_0: y^2 = x^3 + x` (`4` curves per subgroup bit rung `b in {12, 14, 16, 18, 20}`) with `p = 4 * k * N - 1` prime (`p == 3 mod 4`), `N` exact `b`-bit prime subgroup order (`#E_0(F_p) = p + 1 = 4 k N`, `#E_0(F_{p^2}) = (p + 1)^2`), and minimal cofactor `4 k` `[pcc:unverified]`.
   - Implement exact `E_0(F_{p^2})` arithmetic (`i_0^2 = -1`), distortion endomorphism `iota(x, y) = (-x, i_0 * y)`, and Frobenius `pi(x, y) = (x^p, y^p)`. Verify `100%` exact quaternion identities across `128` deterministic points per curve (`2,560` points): `iota^2(P) == -P`, `pi^2(P) == [-p]P`, strict anti-commutativity `(iota o pi)(P) == -(pi o iota)(P)` with `(iota o pi)(P) != (pi o iota)(P)`, and exact Euler 4-square norm action `(alpha_bar o alpha)(P) == [a^2 + b^2 + p(c^2 + d^2)]P` for `alpha = a + b*iota + c*pi + d*iota*pi` (plus `32` points per curve on `E_0(F_{p^3}) \ E_0(F_p)` verifying non-vacuous `pi^2(P) == [-p]P != P`) `[pcc:unverified]`.
   - Using an exact Miller/Weil pairing engine on `E_0(F_{p^2})`, verify `100%` non-degenerate distortion self-pairing `e_N(P, iota(P)) != 1`, `e_N(P, iota(P))^N == 1`, exact bilinearity `e_N(aP, b*iota(P)) == e_N(P, iota(P))^{ab}`, and scalar annihilation `e_N(P, [lambda]P) == 1` across `64` checks per curve (`1,280` checks) `[pcc:unverified]`.
   - Execute live distortion-map `Z[i]` MOV index calculus (`80` targets, `4` per curve across `12b..20b`) via 2D Gauss reduction on `F_{p^2}^* / F_p^*` and Gaussian prime factorization mod `N` vs matched `W = 16` `<-1>`-Pollard rho on `E_0(F_p)[N]` (`80` targets), verifying `100%` `[k_rec]G == Q` and sub-rho scaling `alpha_mov < 0.35 << 0.50` beating `E_0` rho `[pcc:unverified]`.

2. **Panel 2 (Live Positive Control B) — Exact KLPT-Style Rank-`4` Quaternary Norm Solver (`a^2 + b^2 + p(c^2 + d^2) = M` via Cornacchia) (`12b..24b`):**
   - Across `28` deterministic supersingular primes `p == 3 mod 4` (`4` primes per rung `b in {12, 14, 16, 18, 20, 22, 24}`), solve `4` smooth norm equations per prime (`112` total: `2` power-of-two targets `M = 2^e > 128 p` and `2` `{2,3,5}`-smooth targets `M > 128 p`, `4 | M`) via zero-dep Cornacchia's algorithm on `r = M - p(c^2 + d^2)` `[pcc:unverified]`.
   - Verify `100%` (`112/112`) solvability in `O(polylog(p))` trials (`<= 50` `(c, d)` pairs per equation), `100%` exact `a^2 + b^2 + p(c^2 + d^2) == M`, and `100%` live endomorphism degree verification `(alpha_bar o alpha)(P) == [M]P` across `8` `E_0(F_{p^2})` points per solution (`896/896` checks) `[pcc:unverified]`.

3. **Panel 3 (Core Cold Ordinary Prime-Order `E(F_p)` Audit) — Commutative Rank-`2` `End(E) = O_K` Rigidity, Minimum Non-Scalar Degree `Omega(p)`, Self-Pairing Collapse, & Live 4-Arm ECDLP Benchmarks (`12b..20b`):**
   - Generate `40` unfiltered cold ordinary prime-order `E(F_p)` curves (`8` curves per rung `b in {12, 14, 16, 18, 20}`, `#E(F_p) = N` prime, `N != p`, `t_E != 0`, `j not in {0, 1728}`, embedding degree `k > 6`) `[pcc:unverified]`.
   - **Part 3A — Rank-`2` Non-Scalar Endomorphism Degree Wall:** Compute exact `|D_E| = 4 p - t_E^2`, fundamental discriminant `|d_K|`, and conductor `f` (`|D_E| = f^2 |d_K|`); verify `|D_E| = Theta(p)` (`OLS log_2 |D_E|` vs `log_2 p` slope `~ 1.00`, mean `|D_E|/p ~ 3.0` matching Sato–Tate `E[4 sin^2 theta] = 3.0`, alongside exact NIST `P-256` / `secp256k1` reference checks where `|D_E|/p > 3.98`). Exhaustively search `4 M = u^2 + |D_E| v^2` (`v != 0`) over all `M < |D_E| / 4` verifying exact **`0`** non-scalar endomorphisms below `|D_E|/4` (`100%` exact lower bound), and compare rank-`2` smooth-target `M = 2^e in [128 p, 512 p]` hit rate against rank-`4` `100%` Cornacchia solvability `[pcc:unverified]`.
   - **Part 3B — Self-Pairing Annihilation & Zero Distortion Map:** Verify `100%` `Frob_p(P) == P` across `64` points per curve (`2,560/2,560`), `0/40` non-trivial `F_p`-rational distortion maps, and `100%` exact alternating self-pairing collapse `e_N(P, [lambda]P) == 1` across `32` `(P, lambda)` pairs per curve (`1,280/1,280` checks using the exact same Miller/Weil engine verified non-degenerate on `E_0`) `[pcc:unverified]`.
   - **Part 3C — Live 4-Arm End-to-End ECDLP Benchmarks (`12b..20b`):** Run live `W = 16` `<-1>`-Pollard rho on all `40` ordinary curves (`4` targets/curve = `160` verified solves, `O(1)` RAM) and live `m = 2` Semaev `S_3` index calculus on `20` ordinary curves (`4` per rung x `2` targets = `40` verified solves, `100%` `S_3 == 0` verified per relation, exact sparse linear algebra mod `N`), juxtaposing all four live arms `[pcc:unverified]`:
     1. Supersingular `E_0` distortion `Z[i]` MOV IC (`alpha_mov < 0.35`, beats `E_0` rho),
     2. Supersingular `E_0` `W = 16` `<-1>`-rho (`alpha_ss_rho ~ 0.50`),
     3. Cold ordinary `E(F_p)` `W = 16` `<-1>`-rho (`alpha_ord_rho ~ 0.50`, `O(1)` RAM),
     4. Cold ordinary `E(F_p)` `m = 2` `S_3` IC (`alpha_ord_ic >= 0.65`, loses `100%` to cold `<-1>`-rho) `[pcc:unverified]`.

4. **Panel 4 (Core Lean 4 `v4.34.1` Formalization, `>= 80` Constructive `0-sorry` Theorems, Zero External Deps):**
   - Pure core Lean 4 (`leanprover/lean4:v4.34.1`, zero external deps, `< 15 s` build, `0 sorry`, `0 axiom`, `0 native_decide`, standard axioms only) formalizing:
     - Exact quaternion algebra `B_{p, infinity}` over `Int` (`Quat p` with `i^2 = -1`, `j^2 = -p`, `i*j = -j*i`), associativity, distributivity, strict anti-commutativity, conjugate anti-homomorphism `conj(u*v) = conj(v)*conj(u)`, and **Euler's Four-Square Norm Multiplicativity** `N_p(u*v) = N_p(u) * N_p(v)` for `N_p(a,b,c,d) = a^2 + b^2 + p(c^2 + d^2)`;
     - Exact ordinary rank-`2` quadratic order `Z[pi]` commutativity, norm multiplicativity, and **Minimum Non-Scalar Degree Lower Bound** (`u^2 + D*v^2 >= D` for `v != 0`, `D > 0`, hence `deg(alpha) >= |D_E|/4 = Omega(p)` under Hasse);
     - Exact **Alternating Self-Pairing Collapse Theorem** (`e(P, [lambda]P) = 1`) vs **Anti-Commutative Distortion Escape** (`pi(iota(P)) = -iota(P)`, non-degenerate MOV transfer);
     - Exact `m = 2` `S_3` IC AM-GM lower bound (`Omega(N^{2/3}) >> Omega(N^{1/2})`) `[pcc:unverified]`.

## 2. Deterministic Seed Governance

All PRNG streams are fixed in immutable `SEEDS.json` (`splitmix64-v1`, master seed `202612257903`) prior to code implementation or measurement. No seed tuning, curve cherry-picking, or post-hoc filtering of cold ordinary discriminants is permitted.

## 3. Instrumentation & Invalidation Criteria

Every solver records exact deterministic operation counts (`ops`, `fmul`, `la_muls`), peak memory (`ram_bytes`), wall-clock time (`wall_ns`), and `100%` cryptographic verification (`[k_rec]G == Q`). The study is invalidated if:
- Any primality, curve order, trace, quaternion identity, Cornacchia norm, or pairing check fails;
- Any ECDLP recovery across all four arms fails `[k_rec]G == Q` or any `S_3` IC relation fails `S_3 == 0 mod p`;
- Any ordinary curve exhibits a non-scalar `Z[pi]` endomorphism of degree `< |D_E|/4` or a non-trivial self-pairing `e_N(P, [lambda]P) != 1`;
- Lean 4 theorem count `< 80` or any use of `sorry`, `axiom`, or `native_decide`.
