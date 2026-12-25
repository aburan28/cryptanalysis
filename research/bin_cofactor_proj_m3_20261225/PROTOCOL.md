# Protocol: `BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225`

**Study ID:** `BIN-COFACTOR-PROJECTION-M3-AUDIT-20261225`
**Date frozen:** 2026-12-25 (Commit 1, prior to any native implementation or benchmark execution)
**Leads resolved:**
- `LEAD-ICB-cofactor-projected-ladder-base` (binary `[h]P` cofactor-projected factor base at `m = 2` and `m = 3`)
- `LEAD-ICB-cofactor-torsion-quotients` (`HOLD-O` / `H-BINSTD-b1006d` / `H-CERTBIN-151be9`: 2-torsion translation-invariant subspace emptiness, Sylow coprimality, `E/2E -> E/4E` coset-label capacity, and 2-torsion quotient-chain census)

## 1. Scientific Questions

1. **Q1 (`LEAD-ICB-cofactor-projected-ladder-base`, `m = 2` & `m = 3`):** Does replacing each raw binary factor-base point `P` by its cofactor-projected subgroup image `[h]P` (Arm B) deliver an exact `<= h`-fold relation-yield ceiling and genuine end-to-end cold `S = GAE / sqrt(r)` reduction on BOTH `m = 2` and the previously unmeasured `m = 3` three-summand negation-folded MITM walks across `f2m15 (h = 2)`, `f2m21 (h = 2)`, `f2m27 (h = 6)`, and higher-cofactor `h in {4, 8}` binary curves—while staying strictly constant-factor (`<= h`, never sub-rho) against matched 8-walk negation-quotiented Pollard rho, dominating Arm C (subgroup-filtered via trace or `[r]P`) at `h >= 4`, and collapsing to exact `1.0000x` (`transfers_to_prime_field_fp: false`) on prime-order `h = 1` `E(F_p)` [pcc:unverified]?
2. **Q2 (`LEAD-ICB-cofactor-torsion-quotients` / `HOLD-O`):** On ordinary binary curves `y^2 + xy = x^3 + a x^2 + b` over `F_{2^n}`, is the 2-torsion translation involution `iota(x) = sqrt(b)/x` strictly empty of nontrivial `F_2`-subspaces (`1 < d < n`) at EVERY prime degree `n in {13, 17, 19, 23, 29, 31, 113, 131, 163, 233, 283, 409, 571}` (vs nonempty `V_d = b^{1/4} F_{2^d}` on composite positive controls `n in {12, 16, 20}`), and does Sylow coprimality `gcd(h, r) = 1` cap sum-compatible cofactor filter entropy at `<= log2(h) <= 2` bits on `E` and `0` bits inside `<G>` (`0` additional subgroup relations from `HOLD-O` `E -> E/2E -> E/4E` 2-torsion quotient chains on `n in {15, 17, 19, 21, 23}`) [pcc:unverified]?
3. **Q3 (Core Lean 4 Formalization):** Can the exact `h`-fold (not `h^m`-fold) yield ceiling for every arity `m >= 2`, Sylow coprimality homomorphism collapse (`gcd(h, r) = 1 => Hom(Z/rZ, Z/hZ) = {0}`), prime-degree subfield emptiness via Hua's characteristic-2 identity and odd-involution fixed-point parity, and the constant-factor `Omega(sqrt(r))` barrier all be proved in zero-dependency core Lean 4 (`leanprover/lean4:v4.34.1`, `>= 32` theorems, `0 sorry`, standard axioms only) [pcc:unverified]?

## 2. Experimental Design

### Panel 1 — Binary `[h]P` Cofactor-Projected `m = 2` & `m = 3` IC Ladder vs Matched Negation Rho
- **Instances (9 total, frozen in `SEEDS.json`):**
  - Exact random-binary ladder replication: `f2m15` (`n=15, h=2, r=16319`), `f2m21` (`n=21, h=2, r=1047281`), `f2m27` (`n=27, h=6, r=22367531`), plus `f2m18` (`n=18, h=8, r=32719`) and `f2m24` (`n=24, h=8, r=2097533`).
  - Synthetic odd-degree higher-cofactor controls (full coset span `h_eff = h`): `synth_f2m17_h4` (`n=17, h=4`), `synth_f2m19_h8` (`n=19, h=8`), `synth_f2m23_h4` (`n=23, h=4`).
  - Prime-order negative control (`h = 1`): `fp24` (`icv1-fp24-t1577-77336155`, `p=10935329, r=10933753, h=1`).
- **Three Factor-Base Arms (identical curve, identical 20 planted targets per curve, identical walk seeds):**
  - **Arm A (`raw`, admissibility-free `A'`):** Scanned raw abscissae in standard low-subspace order without diagnostic `[r]P` overhead (matching the fair `A'` baseline of LEAD-19 so every measured speedup is pure algorithmic lever, zero accounting artifact [pcc:unverified]).
  - **Arm B (`projected`):** Each raw abscissa point `P` replaced by `[h]P` (deduplicated by abscissa, dropping identity), with exact double-and-add group operations of `[h]P` charged to the base phase.
  - **Arm C (`subgroup`):** Scanned in the same abscissa order keeping only subgroup points until reaching the same `|F|`; membership via Kosters-Yeo trace parity `Tr(x) = Tr(a)` at `h = 2` (native parity priced across the §5a band `w in {0.0, 0.1, 1.0}` GAE/test) and via charged `[r]P = O` at `h > 2`.
- **Two Summand Arities:**
  - **`m = 2`:** Negation-folded pair table of `P_i +/- P_j` probed by walked subgroup targets `T_t = [a_t]G + [b_t]Q` (1 group addition + 1 hash lookup per trial).
  - **`m = 3`:** Negation-folded pair table of `P_i +/- P_j` probed by shifted walked targets `T_t - P_k` (`k = 0..|F|-1`, 1 group addition + 1 hash lookup per probe, rejecting trivial cancellations and breaking on the first valid relation per target to avoid duplicate target correlation).
- **Matched Baseline:** 8 independent negation-quotiented `W = 16` r-adding Pollard rho walks per target on the exact same 20 targets per curve, verifying `[k_rec]G == Q` on 100% of solves.
- **Metrics & Statistics:** Cold end-to-end `S = total_gae / sqrt(r)` (base + pair table + relation walk), exact class-zero fractions for pairs (`m=2`) and triples (`m=3`), pooled yield ratio `yield(B)/yield(A)`, paired per-repeat geometric-mean `S(A)/S(B)` and `S(A)/S(C)` with `10,000`-resample `95%` paired bootstrap confidence intervals (frozen seed in `SEEDS.json`), exact gap `S(B)/S(rho)`, and `§5a` sensitivity band `w in {0.0, 0.1, 1.0}`.

### Panel 2 — `LEAD-ICB-cofactor-torsion-quotients` (`HOLD-O`) Audit
1. **2-Torsion Translation-Invariant Subspace Theorem (`V_d = b^{1/4} F_{2^d}`):**
   - Exhaustive check of ALL `2^n - 2` non-`F_2` elements for `n in {12, 13, 16, 17, 19}` plus exact algebraic divisor-emptiness and `1024`-sample `GF(2^n)` Frobenius-orbit / `iota`-closure verification across ALL 13 prime degrees `n in {13, 17, 19, 23, 29, 31, 113, 131, 163, 233, 283, 409, 571}` and ALL 3 composite positive controls `n in {12, 16, 20}`.
   - Explicit construction and element-wise `iota(x) = sqrt(b)/x` invariance check of every nontrivial `V_d` on `n in {12, 16, 20}`.
2. **Sylow Coprimality & Standardized Curve Coset-Label Capacity:**
   - Exact verification of `gcd(h, r) = 1`, `E/2E`, `E/4E` coset capacities `<= log2(h) <= 2` bits on `ECC2K-130`, `K-163`, `B-163`, `K-233`, `B-233`, `K-283`, `B-283`, `K-409`, `B-409`, `K-571`, `B-571`, and `0` bits inside `<G>`.
3. **`HOLD-O` 2-Torsion Quotient-Chain & Translation Census (`n in {15, 17, 19, 21, 23}`):**
   - Concrete curves at every degree `n in {15, 17, 19, 21, 23}` (both `h = 2` and `h = 4` pairs), measuring exact coset Shannon entropy on `E` (`= log2(h)`) vs `<G>` (`= 0.0`), 2-torsion translation collision under `[h]P`, and net new subgroup relations from `E -> E/2E -> E/4E` quotient chains beyond `[h]P` projection (`= 0`).

### Panel 3 — Zero-Dependency Core Lean 4 Formalization
- `research/bin_cofactor_proj_m3_20261225/lean/BinCofactorProjectionM3.lean` using `leanprover/lean4:v4.34.1`, zero external dependencies, `>= 32` theorems, `0 sorry`, standard axioms only, `lake build < 5 s`.

## 3. Verification & Invalidation Gates

The run is **invalidated** if ANY of the following occur:
1. Any ECDLP solve (Arm A, Arm B, Arm C, or matched Pollard rho) fails `[k_rec]G == Q` verification.
2. Prime-order `fp24` (`h = 1`) fails bit-identical counter equality across Arms A, B, C (`S(A)/S(B) != 1.000000`).
3. Any composite control (`n in {12, 16, 20}`) fails to exhibit its exact nontrivial `V_d = b^{1/4} F_{2^d}` subspaces, or any prime degree exhibits a nontrivial `iota`-invariant subspace.
4. `cargo test --release`, `cargo clippy --all-targets -- -D warnings`, `lake build`, `benchrec.py`, `otto audit --reverify`, `otto lint-prose`, or `prepush_research_gate.py --base origin/main` returns non-zero.
