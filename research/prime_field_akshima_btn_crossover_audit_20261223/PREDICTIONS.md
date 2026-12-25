# Predictions: AKSHIMA-BTN-CROSSOVER-AUDIT-20261223

All quantitative predictions are frozen in Commit 1 prior to implementing any Rust benchmark harness or Lean 4 formalization code.

- **P1 (Panel 1 — Hashed-FB Algebraic Soundness, Planted `tw = 2` Positive Control, & Linear BTN Treewidth Wall on `10b..18b`):**
  - `hashed_fb_sumset_m2` will achieve **`30 / 30` (`100.0%`)** externally verified `[x_rec]P == Q` discrete-log recoveries across `10, 12, 14, 16, 18` bits (and `hashed_fb_sumset_m3` will achieve **`18 / 18` (`100.0%`)** across `10, 12, 14` bits), with `0` wrong answers.
  - `btn_planted_chain_posctrl` will achieve **`30 / 30` (`100.0%`)** live exact contraction recoveries (`count == 1`), exact induced treewidth `tw == 2`, and `O(b)` exact contraction FLOPs (`<= 32 * b`). On all `6 / 6` small calibration primes (`4b..5b`), live exact contraction of `btn_ec_add_circuit` will match brute-force curve-addition counts `100.0%`.
  - Both `cyclefree_pollard_rho` (`W = 16`) and `rho_aa_control` will solve `30 / 30` (`100.0%`) instances with OLS group-op exponent `alpha_rho in [0.42, 0.58]` and A/A median ratio in `[0.75, 1.33]`.
  - On `btn_ec_add_circuit`, exact induced min-fill contraction treewidth `tw_mf(b)` will grow linearly in `b` across `10b..18b` with OLS slope **`>= 0.85`** (expected `~ 1.0–2.5`), causing exact BTN contraction (both raw FLOPs and normalized `ops30`, even for a single relation call and a fortiori across `B` relation calls) to lag `W = 16` `cyclefree_pollard_rho` by **`>> 10^3x`** at `16b` and `18b` (expected `> 10^4x` at `18b`).

- **P2 (Panel 2 — Theorem 3 Fourier Multiplier BTN Gadget Bounds & Partial-Contraction Non-Advantage):**
  - Across all five bit-widths `d in {8, 12, 16, 24, 32}`, our independent two-stage Fourier/NTT multiplier BTN gadget over `Z / (2^J + 1) Z` will satisfy:
    - Exact edge count `E(d) < 1100 * (d + 1)` (`5 / 5` pass);
    - Exact maximum local tensor degree `deg(d) < 136 * (d + 1)^{3/4}` verified in exact integer arithmetic `deg(d)^4 < 136^4 * (d + 1)^3` (`5 / 5` pass);
    - Exact integer multiplication parity against `u64`/`u128` on **`445 / 445` (`100.0%`)** boundary and deterministic `SplitMix64` random input pairs (`0` mismatches).
  - Across all six sizes `b in {16, 32, 64, 128, 256, 521}`, optimizing hybrid guess-and-contract (`g in [0, b]`, `m in [2, 10]`) under either exact treewidth contraction or conditional asymptotic `2^{c * s_res / sqrt(log2 s_res)}` contraction will yield **zero** sub-rho configurations: every minimized bit-cost prefix stays strictly above `b / 2`.

- **P3 (Panel 3 — Exact Deployed-Curve Concrete Lower Bounds & Astronomical Asymptotic Crossover `b*`):**
  - Deployed curves under Akshima Theorem 4 + OpenAI D.1 / Anthropic `Cla26` remain strictly above Pollard `rho` (`b_r / 2`):
    - `Curve25519` (`b_p = 255, b_r = 252, c = 8`, `rho = 126` bits): conservative expected contraction-call prefix **`>= 149` bits** and dense Gaussian elimination (`omega = 3.0`) **`>= 412` bits** (sparse `omega = 2.0` `>= 262` bits, CW `omega = 2.371552` `>= 310` bits).
    - `secp256k1` & `P-256` (`256b`, `rho = 128` bits): call prefix `>= 149` bits, dense LA `>= 412` bits, sparse LA `>= 266` bits.
    - `P-384` (`384b`, `rho = 192` bits): call prefix `>= 214` bits, dense LA `>= 606` bits, sparse LA `>= 395` bits.
    - `P-521` (`521b`, `rho = 260.5` bits): call prefix `>= 283` bits, dense LA `>= 813` bits, sparse LA `>= 533` bits.
  - Asymptotic crossover `b*`:
    - Published recursion-admission degree-cap threshold `u = floor(ceil(log2 s) / 2^{17}) >= 1` requires `s >= 2^{2^{17}} = 2^{131072}` edges (`log2 b* > 131,000` bits).
    - Even under optimistic unit constants `(c = 1, C_edge = 1)` without the recursion threshold, the LA and relation-call floors enforce `m >= 3` (`b* > 2^{34}` bits ignoring LA), `m >= 5` for sparse `omega = 2` (`b* > 2^{97}` bits), and `m >= 7` for dense `omega = 3` (`b* > 2^{193}` bits) — proving `b* >> 2^{16}` in every valid parameter tuple.

- **P4 (Core Zero-Dependency Lean 4 Formalization):**
  - `lean/AkshimaBtnCrossover.lean` (`leanprover/lean4:v4.34.1`, zero external dependencies) will compile cleanly under `lake build` with **`>= 24` proved theorems**, **`0 sorry`**, and standard axioms only, formally certifying (a) hashed-FB `m`-summand index-calculus algebraic soundness over `Z / N Z`, (b) linear-algebra floor & minimum-arity inequalities (`m >= 5` for `omega = 2`, `m >= 7` for `omega = 3`), and (c) exact arithmetic crossover & deployed-curve concrete dominance (`T_BTN(b) > 2^{b/2}` for `b in {256, 384, 521, 1024, 4096, 65536}`).
