# Protocol: Wave 99C — RFC-9380 Simplified-SWU Hash-to-Curve Oblivious Sampling & Prime-Field `E(F_p)` Discrete-Log Rigidity (`PRIME-HASH-TO-CURVE-SWU-OBLIVIOUS-SAMPLING-DLOG-RIGIDITY-20261225`)

- **Study ID:** `PRIME-HASH-TO-CURVE-SWU-OBLIVIOUS-SAMPLING-DLOG-RIGIDITY-20261225`
- **Experiment ID:** `EXP-PHRO-001`
- **Date Frozen:** `2026-12-25`
- **Seed Manifest:** `research/prime_field_swu_hash_to_curve_oblivious_dlog_20261225/SEEDS.json` (immutable after Commit 1)

## 1. Scientific Objective

Methodically test whether **RFC-9380 Simplified Shallue–van de Woestijne–Ulas (`SWU`) Hash-to-Curve** — an explicit `O(log p)` algebraic map `SWU : F_p -> E(F_p)` possessing an explicit `O(log p)` algebraic inverse `SWU^{-1}(P) -> {u in F_p : SWU(u) = P}` of bounded fiber cardinality `<= 4` — reveals ANY discrete-logarithm relation (`dlog_G(SWU(u))`), Pedersen-commitment opening shortcut, or sub-rho (`< O(sqrt(N))`) ECDLP algorithm on cold prime-order `E(F_p)` short Weierstrass curves (`y^2 = x^3 + a*x + b`, `a != 0`, `b != 0`) [pcc:unverified].

The experiment is structured into five panels:

1. **Panel 1 (Positive Control A — Live RFC-9380 Simplified-SWU & Exact `O(log p)` Algebraic Inverse `SWU^{-1}`):**
   - Implement exact RFC-9380 Simplified-SWU and its exact algebraic inverse `SWU^{-1}` in zero-dep `#![forbid(unsafe_code)]` Rust across `24` prime-order curves (`12..20b`, `a != 0`, `b != 0`) and `24,000` inputs (`1,000` per curve) [pcc:unverified].
   - Verify `24,000/24,000` (`100.0%`) on-curve landings in `O(log p)` (`OLS << 0.50`), `24,000/24,000` (`100.0%`) exact round-trip soundness (`u in SWU^{-1}(SWU(u))` and every `u_rec in SWU^{-1}(SWU(u))` satisfies `SWU(u_rec) == SWU(u)`), and `|#SWU^{-1}(P)| <= 4` (`0` fibers `> 4`) [pcc:unverified].
2. **Panel 2 (Positive Control B — Trapdoor / Non-Oblivious Hash-to-Curve `H_trap(u) = [c*u + d]G` & Pedersen Opening Collapse):**
   - On the same `24` prime-order curves (`12..20b`), construct non-oblivious scalar-derived `H_trap(u) = [(c*u + d) mod N]G` [pcc:unverified].
   - Verify `24/24` (`100.0%`) immediate `O(1)` discrete-log recovery (`OLS ~ 0.00 << 0.50`) and `240/240` (`100.0%`, `10` per curve) exact Pedersen commitment equivocation `[m_1]G + [r_1]H == [m_2]G + [r_2]H` plus reverse `dlog_G(H)` extraction from colliding openings [pcc:unverified].
3. **Panel 3A (Cold `E(F_p)` `SWU^{-1}` Preimage-vs-Scalar Independence Wall):**
   - Across `28` cold prime-order `E(F_p)` curves (`12..18b`, `7` per bit size `{12, 14, 16, 18}`, `a != 0, b != 0`) and `28,000` cold targets `Q = [k]G` (`1,000` per curve), run exact `SWU^{-1}(Q)` and minimal-shift `SWU^{-1}(Q + [c]G)` (`c >= 0` smallest shift yielding a preimage) [pcc:unverified].
   - Audit six `SWU^{-1}` invariants against `k`: preimage existence `|#SWU^{-1}(Q)| > 0`, fiber cardinality `|#SWU^{-1}(Q)| in {0, 2, 4}`, minimal shift `c`, preimage parity `u_min mod 2`, Legendre symbol `(u_min / p)`, and shifted preimage difference `(u_min(Q + G) - u_min(Q)) mod p` using `AUC`, Miller–Madow bias-corrected `MI_bc`, Pearson `|r|`, and `|Z|` [pcc:unverified].
4. **Panel 3B (`SWU` Brier–Coron Image Coverage, Non-Homomorphism, & Cold Relation-Finding Wall):**
   - Exhaustively enumerate `SWU(u)` over all `u in F_p` on `16` small prime-order curves (`p in [151, 509]`, `a != 0, b != 0`): verify exact fiber histogram `{0, 1, 2, 3, 4}` (mean image coverage `~ 3/8..1/2`, zero fibers `> 4`, `100.0%` agreement with `SWU^{-1}`), exact `p^2` and sampled `16*N` two-call `SWU(u_1) + SWU(u_2)` Brier–Coron indifferentiability uniformity (`100.0%` coverage, small `TVD`, `chi^2 / (N - 1)` consistent with uniform `E(F_p)`), and non-homomorphism rate `~ 1/N` [pcc:unverified].
   - On all `28` cold curves (`12..18b`), run `256` algebraic `SWU^{-1}` / linear-combination / Pedersen-opening probes per curve against `H = SWU(u_0)` and `C = [m]G + [r]H`; verify `0/28` cold discrete-log recoveries and `0/28` cold Pedersen equivocations [pcc:unverified].
5. **Panel 4 (E2E Head-to-Head Benchmarks):**
   - Benchmark `W = 16` negation Pollard rho on `112` cold `SWU` targets (`4` per curve across the `28` `12..18b` curves, `100.0%` `[k_rec]G == Q` verified, `O(1)` RAM, `OLS ~ 0.50`) head-to-head against `O(1)` trapdoor `H_trap` (`24/24` broken on control, `0/28` on cold `SWU` targets) and cold `SWU^{-1}` algebraic inversion probes (`0/28` solves) [pcc:unverified].
6. **Panel 5 (Core Lean 4 Formalization):**
   - Formalize `lean/SwuHashToCurveObliviousDlogWall.lean` in pure Core Lean 4 (`leanprover/lean4:v4.34.1`, zero dependencies, `0 sorry`, standard axioms `[propext, Quot.sound]` only, `lake build < 15 s`) with `>= 140` public constructive theorems [pcc:unverified].

## 2. Exact Mathematical Specification of RFC-9380 Simplified-SWU & `SWU^{-1}`

For a prime-order short Weierstrass curve `E / F_p : y^2 = g(x) = x^3 + a*x + b` (`p > 3`, `a != 0`, `b != 0`, `4a^3 + 27b^2 != 0 mod p`):

### 2.1 Deterministic `Z` Selection
Choose `Z in F_p` as the first element of `{-2, -3, -4, ...}` (i.e., `p - 2, p - 3, ...`) satisfying:
1. `Z` is a non-square in `F_p` (`Z^{(p-1)/2} = -1 mod p`),
2. `Z != -1 mod p`,
3. `g(b / (Z * a))` is a square in `F_p` (RFC-9380 exceptional-case soundness), and
4. `(1 - 3*Z) / (1 + Z)` is a non-square in `F_p` (guarantees `x_exc = b / (Z * a)` has zero non-exceptional B1/B2 preimages, locking `|#SWU^{-1}(P)| <= 4` globally for every `P in E(F_p)`).

### 2.2 Forward Map `SWU(u)`
Given `u in F_p`:
1. `t = Z * u^2 mod p`, `tv2 = t^2 + t mod p`.
2. If `tv2 == 0`: set `x_1 = b / (Z * a) mod p` (so `g(x_1)` is a square by condition 3).
   Else: set `x_1 = -(b / a) * (1 + tv2^{-1}) mod p`.
3. Compute `gx1 = g(x_1)` and `x_2 = t * x_1 mod p`, `gx2 = g(x_2) = t^3 * gx1 mod p`.
4. If `gx1` is a square in `F_p`: `x = x_1`, `y_0 = sqrt_tonelli_shanks(gx1)`.
   Else (`gx2` is guaranteed to be a square): `x = x_2`, `y_0 = sqrt_tonelli_shanks(gx2)`.
5. Align sign (`sgn0(y) == sgn0(u)` where `sgn0(v) = v mod 2`): if `y_0 != 0` and `(y_0 & 1) != (u & 1)`, set `y = p - y_0`, else `y = y_0`.
6. Return `(x, y) in E(F_p)`.

### 2.3 Exact `O(log p)` Algebraic Inverse `SWU^{-1}(x, y)`
Given `P = (x, y) in E(F_p)`:
1. **Exceptional check (`x == b / (Z * a)`):** check `u = 0` and (if `-1/Z` is a square) `u = ±sqrt(-1/Z)` for `SWU(u) == P`.
2. **Reciprocal-quadratic solve (`x != b / (Z * a)`):**
   - Branch B1 (`x_1(u) = x`): solve `(a*x + b) * t^2 + (a*x + b) * t + b = 0 mod p` (if `a*x + b != 0`, discriminant `Delta = 1 - 4*b/(a*x + b)`).
   - Branch B2 (`x_2(u) = x`): solve `b * t^2 + (a*x + b) * t + (a*x + b) = 0 mod p` (exact reciprocal roots `1/t` of B1!).
   - For every root `t` of B1 or B2 with `t != 0, -1`: if `t / Z` is a square in `F_p`, compute `±sqrt(t / Z)` and retain every candidate `u` verifying `SWU(u) == P` (deduplicated, sorted).
3. **Fiber Bound:** Because prime-order `N > 2` has no 2-torsion (`y != 0`), each root `t` contributes at most `1` sign-aligned `u`, yielding `|#SWU^{-1}(P)| in {0, 2, 4}` for non-exceptional `P` and `<= 2` for `x_exc`, hence `<= 4` globally [pcc:unverified].

## 3. Panel 5 Core Lean 4 Formalization Scope

- File: `research/prime_field_swu_hash_to_curve_oblivious_dlog_20261225/lean/SwuHashToCurveObliviousDlogWall.lean`
- Toolchain: `leanprover/lean4:v4.34.1`, zero external packages, `0 sorry`, no custom `axiom`, no `native_decide`, standard axioms `[propext, Quot.sound]` only.
- Target: `>= 140` public constructive theorems covering:
  1. Exact Simplified-SWU cleared-denominator ring identity `g(t * x_1) - t^3 * g(x_1) = (1 - t) * (a*x_1*(t^2 + t) + b*(t^2 + t + 1))`, modular consequence `g(x_2) ≡ (Z*u^2)^3 * g(x_1) [MOD p]`, quadratic-residuosity dichotomy (at least one of `g(x_1), g(x_2)` is a square when `Z` is non-square), and odd symmetry `SWU(-u) = -SWU(u)`.
  2. Exact reciprocal-quadratic inverse theorems (B1 <-> B2 via `t <-> t^{-1}`), prime-field degree-2 root bound (`<= 2` roots), square-root sign uniqueness, and the `<= 4`-to-`1` Brier–Coron fiber bound.
  3. Exact Pedersen commitment hiding/trapdoor equivocation and binding <-> ECDLP extraction equivalence `t_rec = (m_1 - m_2) * (r_2 - r_1)^{-1} mod N`.
  4. Non-homomorphism obstruction: `gcd(N, p) = 1 =>` zero nontrivial homomorphisms `(F_p, +) -> E(F_p)`, and `gcd(N, p - 1) = 1 =>` zero nontrivial homomorphisms `(F_p^*, *) -> E(F_p)`.
  5. Concrete `NIST P-256` (`Z = -10` non-square mod `P256_P`, `gcd(N, P) = 1`, `gcd(N, P-1) = 1`) and `secp256k1` (`gcd(N, P) = 1`, `gcd(N, P-1) = 1`) certifications and `2^{128}` obliviousness / Pedersen-binding security wall [pcc:unverified].

## 4. Invalidation & Epistemic Hygiene Rules

- `SEEDS.json` is immutable after Commit 1.
- Any off-curve `SWU(u)` output, any failed round-trip `u not in SWU^{-1}(SWU(u))` or `SWU(u_rec) != SWU(u)`, any fiber `> 4`, any failed trapdoor/Pedersen control (`< 24/24` or `< 240/240`), or any unverified `[k_rec]G != Q` Pollard-rho solve invalidates the run.
- Every empirical metric, ratio, slope, count, or timing claim across all `.md`, `.yaml`, and PR prose carries `[pcc:unverified]`, and zero `PCC-*` IDs are minted.
