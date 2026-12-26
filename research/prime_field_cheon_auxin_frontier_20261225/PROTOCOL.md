# Protocol: CHEON-AUXIN-FRONTIER-20261225

Date: 2026-12-25
Branch: `research/prime-cheon-auxin-frontier-20261225`
Directory: `research/prime_field_cheon_auxin_frontier_20261225/`
Atlas Leads: `LEAD-RHO-cheon-toy-reproduction` (`open_next_step`, `EXP-AUXIN-25a29a`, `H-AUXIN-a86953`) and `LEAD-RHO-cheon-deployed-applicability` (`open_blocked`, `H-AUXIN-6db354`, `EXP-AUXIN-7e2e3d`)
Status: **FROZEN** before implementation, Lean formalization, and measurement.

## 1. Scientific Question

Cheon's auxiliary-input discrete logarithm algorithms (EUROCRYPT 2006 Theorems 1–2; J. Cryptol. 2010) recover `x` from `Q = [x]P` in a prime-order group `G = <P>` of order `r` faster than Pollard rho **if and only if** (i) `r - 1` or `r + 1` has a suitable divisor `d`, and (ii) the attacker is supplied auxiliary group elements encoding powers of `x`: `[x^d]P` for `d | r - 1` (leading Cheon-step cost `sqrt((r - 1)/d) + sqrt(d)`), or `2d` consecutive powers `[x^i]P` (`i = 1..2d`) for `d | r + 1` (leading Cheon-step cost `sqrt((r + 1)/d) + d`, linear in `d`, via the norm-1 torus `T_2(F_r) subset F_{r^2}^*`). Without auxiliary inputs (`D_max = 1`, cold plain ECDLP) or without a medium divisor (safe-prime order `r = 2q + 1`), Cheon gives zero speedup over generic `O(sqrt(r))` collision search.

This study resolves both `LEAD-RHO-cheon-toy-reproduction` and `LEAD-RHO-cheon-deployed-applicability` through three coupled panels:
1. **Panel 1 — Memory- & DP-Charged Cheon `r - 1` & `r + 1` Reproduction (`24b, 28b, 32b, 36b, 40b`, `100%` Verified `[x]P == Q`):** End-to-end Rust solvers on `15` verified ordinary prime-order Short Weierstrass curves (`5` bit lengths × `3` curve families: `planted_r_minus_1`, `planted_r_plus_1`, `safe_prime_null`) implementing Cheon `r - 1` (Stage 1 parallel Distinguished-Point [DP] collision walk AND Stage 1 memory-charged BSGS + Stage 2 BSGS), Cheon `r + 1` (norm-1 torus `T_2(F_r)` embedding `alpha(x) = (x + u)/(x - u)`, Stage 1 parallel DP collision walk AND BSGS + Stage 2 `F_{r^2}` recovery), supplied-input CRT composition (`d_1, d_2 | r - 1`, `gcd(d_1, d_2) = 1`, measuring `sqrt(r/(d_1 d_2)) + sqrt(d_1) + sqrt(d_2)`), matched `W = 16` `cyclefree_pollard_rho` baseline on identical targets, and the exact dual-route `H-AUXIN-a86953` (`EXP-AUXIN-25a29a`) 56-bit `d = 65536` arithmetic contract.
2. **Panel 2 — Exact `r ± 1` Smooth-Divisor Census & Priced Auxiliary-Supply Frontier on `8` Deployed Curves:** Pure public-parameter big-integer verification and exact divisor-lattice optimization for `secp256k1`, `P-256`, `P-384`, `P-521`, `Curve25519` (`Ed25519-L`), `Ed448`, `BLS12-381`, and `BN254` (`alt_bn128`), with separately typed `r - 1` and `r + 1` branches (`EXACT` vs certified `BOUND` per `H-AUXIN-6db354`), field-prime rejection negative controls, planted/inert positive controls, and exact supply-capped security levels `E(r, D_max)` across `D_max in {1, 2^{10}, 2^{20}, 2^{30}, 2^{40}, 2^{60}, 2^{80}, inf}` joined with a typed deployed-protocol auxiliary-supply roster.
3. **Panel 3 — Zero-Dependency Core Lean 4 Formalization (`lean/CheonAuxinFrontier.lean`):** Machine-checked formalization (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only) proving Cheon `r - 1` multiplicative-order reduction, exact AM-GM & supply-cap lower bounds (including cold `D_max = 1` zero speedup and `r + 1` cubic floor), exact CRT composition soundness, deployed-curve `r ± 1` smooth-divisor certificates, and `H-AUXIN-a86953` exact arithmetic.

## 2. Panel 1 — Verified Ordinary Prime-Order Test Curves (`24b..40b`)

All `15` test curves are ordinary prime-order Short Weierstrass curves `y^2 = x^3 + a x + b` over prime `F_p` (`j != 0, 1728`, discriminant `D in {-19, -43}`, prime order `r`, verified generator `P != O` with `[r]P == O`). Exact parameters are frozen in `SEEDS.json`:
- **`planted_r_minus_1` (`5` curves, `24b..40b`):** `(r - 1)` is divisible by `d_half` (`4096, 16384, 65536, 65536, 65536`), `d_third` (`256, 512, 1024, 4096, 8192`), and coprime CRT pairs `(d_1, d_2)` (`(256, 27), (512, 81), (1024, 81), (2048, 243), (4096, 729)` with `gcd(d_1, d_2) = 1`, `d_1 * d_2 | r - 1`).
- **`planted_r_plus_1` (`5` curves, `24b..40b`):** `(r + 1)` is divisible by `d` (`256, 512, 1024, 2048, 4096`), matching `d ≈ r^{1/3}` with `2d` consecutive auxiliary inputs `[x^i]P` (`i = 1..2d`).
- **`safe_prime_null` (`5` curves, `24b..40b`):** Safe-prime order `r = 2q + 1` with `q = (r - 1)/2` prime (only trivial/tiny divisors `d in {1, 2}` of `r - 1` below `q`).

### Panel 1 Targets, Arms & Accounting

- **Targets per curve:** `n_targets = 16` at `24b, 28b, 32b`, `n_targets = 8` at `36b`, `n_targets = 4` at `40b` (`60` deterministic random targets `x in [2, r - 2]` per curve family; identical `Q = [x]P` instances fed to every arm).
- **Arms (`660` total verified `[x]P == Q` solves):**
  - `planted_r_minus_1` (`5` arms × `60` = `300` solves):
    1. `cheon_rm1_dp_d_half`: Cheon `r - 1` (`d = d_half`), Stage 1 parallel `W = 16` Distinguished-Point (DP) tame-wild collision search in `<g^d>` + Stage 2 BSGS.
    2. `cheon_rm1_bsgs_d_half`: Cheon `r - 1` (`d = d_half`), Stage 1 memory-charged BSGS + Stage 2 BSGS.
    3. `cheon_rm1_dp_d_third`: Cheon `r - 1` (`d = d_third ≈ r^{1/3}`), Stage 1 parallel DP collision search + Stage 2 BSGS.
    4. `cheon_rm1_crt_composed`: Supplied-input CRT composition given `[x^{d_1}]P, [x^{d_2}]P, [x^{d_1 d_2}]P` (`gcd(d_1, d_2) = 1`): Stage 1 DP/BSGS on `[x^{d_1 d_2}]P` recovers `k_0 = k mod m` (`m = (r - 1)/(d_1 d_2)`), Stage 2a BSGS recovers `u mod d_1`, Stage 2b BSGS recovers `u mod d_2`, exact CRT recovers `u mod (d_1 d_2)` and `x = g^{k_0 + m u} mod r`.
    5. `cyclefree_pollard_rho`: Matched cold `W = 16` cycle-free Pollard rho baseline (zero auxiliary inputs).
  - `planted_r_plus_1` (`3` arms × `60` = `180` solves):
    1. `cheon_rp1_dp`: Cheon `r + 1` (`d | r + 1`), supplied `[x^i]P` (`i = 1..2d`), torus embedding `alpha(x) = (x + u)/(x - u) in T_2(F_r)`, Stage 1 parallel DP torus collision search + Stage 2 `F_{r^2}` recovery.
    2. `cheon_rp1_bsgs`: Cheon `r + 1` (`d | r + 1`), Stage 1 memory-charged torus BSGS + Stage 2 `F_{r^2}` recovery.
    3. `cyclefree_pollard_rho`: Matched cold `W = 16` Pollard rho baseline.
  - `safe_prime_null` (`3` arms × `60` = `180` solves):
    1. `cheon_rm1_null_d2`: Cheon `r - 1` using largest small divisor `d = 2` on safe-prime `r = 2q + 1` (BSGS Stage 1, fully memory-charged).
    2. `cheon_rm1_null_d1_cold`: Cheon `r - 1` with `d = 1` (cold, zero auxiliary inputs, BSGS Stage 1).
    3. `cyclefree_pollard_rho`: Matched cold `W = 16` Pollard rho baseline.
- **Unified Cost & Memory Accounting:** Every solve records `stage1_steps`, `stage2_steps`, `preprocess_steps`, `total_cheon_steps`, `group_ops`, `fp_mul`, `fp_sqr`, `fp_inv`, `ops30 = fp_mul + fp_sqr + 30 * fp_inv`, `peak_table_entries`, `peak_memory_bytes` (DP table / BSGS hash table + jump/comb tables), `table_lookups`, `dp_stored`, `aux_inputs_supplied`, and wall-clock `ms`. Every recovered scalar is verified by `[x_rec]P == Q` and `x_rec == x_true`.
- **`H-AUXIN-a86953` (`EXP-AUXIN-25a29a`) Dual-Route Arithmetic Contract:** Two independent exact integer arithmetic routes verify all 56-bit `d = 65536` quantities (`sqrt_d = 256`, `stage2_steps = 512 = 2^9`, `stage1_steps = 1310720`, `5^{10} - 8*4^{10} = 1377017`, `16*4^{10} - 5^{10} = 7011591`, `g84 = 9984/4375`, `g7 = 119808/4375`, and both null squares).

## 3. Panel 2 — Exact `r ± 1` Divisor Census & Priced Supply Frontier (`8` Deployed Curves)

Pure public standard prime subgroup orders `r` (zero private keys): `secp256k1`, `P-256`, `P-384`, `P-521`, `Curve25519` (`Ed25519-L`), `Ed448`, `BLS12-381`, and `BN254` (`alt_bn128`).

1. **Pin & Field-Prime Rejection Control (`H-AUXIN-6db354`):** Every curve order `r` is checked prime via 40-base Miller–Rabin and distinguished from its curve field prime `p`; negative controls feed `p_Curve25519 = 2^{255} - 19` and `p_secp256k1 = 2^{256} - 2^{32} - 977` as candidate `r` and assert rejection before any factoring.
2. **Exact Factorization Verification:** In zero-dependency Rust `BigUint` arithmetic, every prime factor `p_i` is certified by 40-base Miller–Rabin (plus Pocklington certification where `p_i - 1` factors cleanly), the product `prod p_i^{e_i} * cofactor == r ± 1` is verified identically, and each branch is strictly typed as `EXACT` (`cofactor == 1`) or `BOUND` (`cofactor > 1`, verified composite witness).
3. **Separately Typed Branch Expressions (`H-AUXIN-6db354`):**
   - `r - 1` branch (Cheon Thm 1, 1 auxiliary power `[x^d]P`, `d <= D_max`): `C_minus(r, d) = sqrt((r - 1)/d) + sqrt(d)` (Cheon steps = exponentiations; omitting the `O(log r)` EC-ops-per-step factor noted alongside the table).
   - `r + 1` branch (Cheon Thm 2, `2d` consecutive powers `[x^i]P`, `2d <= D_max`; relaxed `d <= D_max` also tabulated): `C_plus(r, d) = sqrt((r + 1)/d) + d` (linear in `d`, analytic floor `r^{1/3}`).
   - Combined supply-capped security level `E_bits(r, D_max) = min(log2 C_minus, log2 C_plus)` and exact bit gain `gain_bits(r, D_max) = 0.5 * log2(r) - E_bits(r, D_max)` over `D_max in {1, 2^{10}, 2^{20}, 2^{30}, 2^{40}, 2^{60}, 2^{80}, inf}`.
   - For `BOUND` branches, both the certified witness security level (from certified prime factors) and the analytic floor bound (accounting for any hypothetical divisor inside the unfactored cofactor up to `D_max`) are reported separately.
4. **Controls & Supply Roster Join:** Planted `r - 1`, planted `r + 1`, and safe-prime inert controls pass through the exact same Rust engine. Deployed rows are joined against typed protocol supply classes: plain ECDLP/ECDSA/EdDSA (`D_max = 1`), VRF/q-SDH (`D_max <= 2^{20}`), KZG/Powers-of-Tau SRS (`D_max <= 2^{28}`), `BLS12-381` `2^{32}` threshold (`D_max = 2^{32}`), and hypothetical extreme caps (`2^{40}, 2^{60}, 2^{80}`).

## 4. Pre-registered Numeric Falsifier (`FALSIFIER-CHEON-COLD-OR-UNCAPPED-WIN`)

The study's conclusions are **falsified** (`falsifier_triggered = true`) if **any** of the following holds:
1. **Panel 1 recovery failure:** Any of the `660` E2E solves fails `[x_rec]P == Q` or `x_rec == x_true`.
2. **Safe-prime null speedup:** On `safe_prime_null` curves, `cheon_rm1_null_d2` or `cheon_rm1_null_d1_cold` achieves mean `ops30 < 0.90 * cyclefree_pollard_rho_ops30` at any bit length.
3. **Closed-form step-law breakdown:** On `planted_r_minus_1` (`d = 65536` at `32b..40b`), `cheon_rm1_dp_d_half` or `cheon_rm1_bsgs_d_half` measured `total_cheon_steps / (sqrt((r - 1)/d) + sqrt(d))` falls outside `[0.5, 4.0]`.
4. **Panel 2 arithmetic/cold-gain failure:** Any of the `8` deployed curves exhibits `gain_bits(r, D_max = 1) > 1e-4`, any branch fails exact `BigUint` product verification, any field prime is admitted as `r`, or any evaluated `r + 1` cost has `C_plus < d`.

## 5. Lean 4 Formalization Scope (`lean/CheonAuxinFrontier.lean`)

Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 24` theorems, `0 sorry`, standard axioms only):
1. Cheon `r - 1` multiplicative-order reduction (`d | r - 1` -> `(g^d)^((r-1)/d) ≡ 1 (mod r)`, two-stage decomposition `k = k_0 + k_1 * m` and uniqueness).
2. Exact AM-GM & supply-cap lower bounds (`(a + b)^4 >= 16 * r` for `r - 1`, cubic `(u + v)^3 >= (27/8) * (r + 1)` for `r + 1`, supply-cap `r / D_max` floor, and cold `D_max = 1` zero-speedup proof).
3. Exact CRT composition soundness (`Nat.Coprime d_1 d_2` uniqueness mod `d_1 * d_2`, Cheon two-stage CRT split, and Stage-2 cost reduction).
4. Exact deployed-curve smooth-divisor divisibility certificates (`BLS12-381`, `BN254`, `secp256k1`, `P-256`, `Curve25519`, `Ed448`) and exact `H-AUXIN-a86953` 56-bit `d = 65536` arithmetic contract.
