# PAIRING-RECOST-K36-20261222 — Protocol

- **Experiment ID:** `PAIRING-RECOST-K36-20261222`
- **Lead:** `LEAD-TRF-pairing-target-field-recost`
- **Branch:** `research/prime-pairing-recost-k36-20261222`
- **Directory:** `research/prime_field_pairing_recost_k36_20261222/`
- **Claim tagging:** Every empirical number and claim in Markdown files and PR body is tagged `[pcc:unverified]`. Zero `PCC-*` IDs are minted.

## 1. Scientific Question
Can a small embedding-degree (`k in {3, 4, 6}`) Tate-pairing transfer into `mu_r subset F_{p^k}^*` followed by smooth-element index calculus over `Z[x]/(f(x))` with Schirokauer maps beat `cyclefree_pollard_rho` on `E(F_p)` at toy subgroup order `r >= 10^4`, and what is the exact leading-term exTNFS/STNFS `L_{p^k}[1/3, c]` target-field security margin relative to `sqrt(r)` Pollard rho for deployed pairing-friendly curves (`BN254`, `BLS12-381`, `BLS12-377`, `BW6-761`, `MNT4-298`, `MNT6-298`) and generic prime-order `P-256`?

## 2. Part A — Empirical `k in {3, 4, 6}` Tate Transfer Blind DLP
For each embedding degree `k in {3, 4, 6}`, construct an ordinary elliptic curve `E/F_p` with prime subgroup order `r | #E(F_p)`, `r >= 10^4`, and exact embedding degree `k = ord_r(p)`:
1. **`k = 3` (CM `D = 3`, `E: y^2 = x^3 + b`):** Cocks–Pinch curve with `r = 10069`, `p = 184146577`, irreducible `f(x) = x^3 - 2` over `F_p` (wait: verified during implementation; if `x^3 - 2` is reducible mod `p`, select the smallest `c >= 2` such that `f(x) = x^3 - c` is irreducible mod `p` and deterministic).
2. **`k = 4` (MNT4 family, `E: y^2 = x^3 + ax + b`):** `x = 149` or smallest `x` yielding `r >= 10^4`, `p = x^2 + x + 1` prime, `r = (x^2 + 1)/2` prime (or Cocks–Pinch `D = 1`, `r = 10169`, `p = 129941821` if no tiny MNT4 curve exists in the search window; deterministic construction recorded in output JSON).
3. **`k = 6` (MNT6 family, `E: y^2 = x^3 + ax + b`):** `x = 60`, `p = 14401`, `r = 14281` (`t = 121`, `rho ~ 1.00`).

For each curve and each frozen seed in `SEEDS.json`:
- Sample a blind secret scalar `s in [1, r - 1]` (hidden from both solvers).
- Set `Q = [s]G`.
- Choose a linearly independent point `S in E(F_{p^k})` not in `<G>` (with `e_T(G, S) != 1`).
- **Tate-pairing transfer solver (`tate_ic`):**
  - Compute exact reduced Tate pairings `g = e_T(G, S)` and `h = e_T(Q, S)` in `mu_r subset F_{p^k}^*` (charging every `F_p` mul of the Miller loop and final exponentiation).
  - Verify non-degeneracy (`g != 1`, `g^r == 1`, `h^r == 1`) and exact bilinearity (`e_T([m]G, S) == e_T(G, S)^m` for test multiplier `m`).
  - Solve `g^s = h` blindly via `Z[x]/(f(x))` smooth-element index calculus using degree-1 prime ideals of norm `<= B` plus `k`-coordinate Schirokauer map `(alpha^eps - 1)/r mod r`, short lattice/centered lifts of `g^u * h^v` mod `p`, and exact `F_r` left-nullspace Gaussian elimination.
  - Charge ALL `F_p`-mul-equivalent work: Miller loop + final exponentiation + relation collection (including failed smoothness trials, norm evaluation, and trial division) + `F_r` linear algebra.
  - Verify recovered `s_hat` blindly via `g^{s_hat} == h` in `F_{p^k}^*` (and outside solver against `Q == [s_hat]G`).
- **Baseline solver (`cyclefree_pollard_rho`):**
  - Run `cyclefree_pollard_rho` (r-adding random walk with cycle-free Brent/Floyd collision detection, zero oracle) on `E(F_p)` from `G, Q` to recover `s_hat` blindly.
  - Charge exact `F_p` muls (and inversions converted at documented `inv_cost_muls` or exact modular ops).
- **A/A control:** Run `cyclefree_pollard_rho` twice with identical seed/curve/target and verify bit-identical `s_hat` and `F_p`-mul counts.

## 3. Part B — Analytical exTNFS/STNFS Target-Field Recost Audit
Compute leading-term `L_Q[1/3, c] = exp(c * (ln Q)^(1/3) * (ln ln Q)^(2/3))` in base-2 bits (`log2 L_Q`) for:
- `c_STNFS = (48/9)^(1/3)` (~`1.747161`, Kim–Barbulescu / STNFS target-field constant),
- `c_GNFS  = (64/9)^(1/3)` (~`1.922999`, classical GNFS constant),
- `c_KB    = (32/9)^(1/3)` (~`1.526286`, aggressive Kim–Barbulescu lower-bound sensitivity),
compared against `sqrt(r)` Pollard rho (`r_bits / 2`) for:
`BN254`, `BLS12-381`, `BLS12-377`, `BW6-761`, `MNT4-298`, `MNT6-298`, and generic prime-order `P-256` (`k ~ r - 1 >> 10^76`).

## 4. Pre-registered Falsifier
The pairing-transfer attack hypothesis is **FALSIFIED** (for this concrete regime) if:
- **F1 (Empirical):** For any `k in {3, 4, 6}` at `r >= 10^4`, empirical pairing-transfer DLP (`Miller loop + final exp + relation collection + F_r LA` in `F_p` muls) fails to beat `cyclefree_pollard_rho` on `E(F_p)`.
- **F2 (Analytical):** Any audited curve's exTNFS target-field `L_Q[1/3]` estimate drops below `80` bits under `c = (48/9)^(1/3)`.

## 5. Formal Verification Scope
- Zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`) file `lean/PairingBilinearTransfer.lean` proving bilinearity-induced DLP transfer `e([k]G, S) = e(G, S)^k` and exact exponent recovery modulo group order, with `0 sorry` and standard axioms only.
- Zero-dependency `#![forbid(unsafe_code)]` Rust crate in `native/` passing `cargo test --release` and `cargo clippy --all-targets -- -D warnings`.
