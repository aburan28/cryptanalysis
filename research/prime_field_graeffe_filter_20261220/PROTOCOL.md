# Protocol: Graeffe Numeric Membership Pre-Filter (`GRAEFFE-FILTER-20261220`)

- **Study ID:** `GRAEFFE-FILTER-20261220`
- **Branch:** `research/prime-graeffe-filter-20261220`
- **Origin:** `LEAD-ICP-shared-coefficient-membership` follow-up to PR #2884 (`prime_field_graeffe_membership_20261214`) and PR #2794 (`prime_field_qrs_tower_split_20261213`), addressing draft PR #2995 and registry item `GRAEFFE-FILTER`.
- **Standing:** Public synthetic toy curves only (`p <= 40961`, `m <= 4`, `t <= 6`). Every empirical count, ratio, or saving carries `[pcc:unverified]`. No `PCC-*` identifier is minted (this component study builds no coordinate-input ECDLP solver).

## 1. Research question

Does testing candidate degree-`m` monic quotient polynomials `C(x) in F_p[x]` with a numeric membership pre-filter — comparing (a) standard Graeffe (`graeffe_std`, `(m+1)^2` muls/step), (b) symmetric Graeffe (`graeffe_sym`, `(m+1) + floor(m^2/4)` muls/step, the supplementary winner of PR #2884), and (c) quotient-ring tower (`qring`, `(3m^2 - m)/2` muls/step) — before Cantor-Zassenhaus root-finding (`cz`) cut charged `F_p` operations per relation at `m in {3, 4}`, `t in {4, 5, 6}` on Kummer (`K1 p = 12289`, `K3 p = 40961`) and Dickson (`D1 p = 8191`) towers? `[pcc:unverified]`

## 2. Frozen instances and panel

All three instances are public synthetic toy fixtures reused verbatim from PR #2884 and PR #2794:

- **`K1` (Kummer):** `p = 12289`, `y^2 = x^3 + 3x + 9`, prime group order `r = 12143` (`p - 1 = 3 * 2^12`, admissible for `t <= 12`).
- **`K3` (Kummer hold-out):** `p = 40961`, `y^2 = x^3 + 3x + 39`, prime group order `r = 40699` (`p - 1 = 5 * 2^13`, admissible for `t <= 13`).
- **`D1` (Dickson):** `p = 8191`, `y^2 = x^3 + 3x + 2`, prime group order `r = 8219` (`p + 1 = 2^13`, admissible for `t <= 13`).

Factor base `V = {x in F_p : M_t(x) = c_top}` (`|V| = 2^t` exactly), where `M_0(x) = x`, `M_{k+1} = M_k^2` (Kummer) or `M_{k+1} = M_k^2 - 2` (Dickson), with `c_top` chosen by the deterministic on-curve-abscissae ranking rule of PR #2884.

**Panel:** `3` instances (`K1`, `K3`, `D1`) x `2` degrees (`m in {3, 4}`) x `3` depths (`t in {4, 5, 6}`) = `18` cells.

## 3. Candidate streams (shared across arms)

Each cell is evaluated on two realistic UNSAT:SAT candidate streams and one edge-case control stream, each duplicated across two independent seed sets (`seed_set in {0, 1}`) for an A/A control. All four arms consume byte-identical candidate polynomials in the same order:

1. **`ratio_1_20` (1:20 SAT:UNSAT):** `20` SAT squarefree polynomials (distinct roots drawn without replacement from `V`) + `400` UNSAT polynomials (`300` uniform random monic degree-`m` polynomials over `F_p` rejecting any accidental SAT, plus `100` one-violator polynomials with `m - 1` distinct roots in `V` and `1` root in `F_p \ V`), interleaved deterministically (`420` candidates per cell per seed set).
2. **`ratio_1_200` (1:200 SAT:UNSAT):** `10` SAT squarefree polynomials + `2000` UNSAT polynomials (`1500` uniform random monic + `500` one-violator), interleaved deterministically (`2010` candidates per cell per seed set).
3. **`sat_repeated` (edge-case control):** `20` polynomials per cell per seed set with a repeated root in `V` (`r_1, r_1, r_2, ...` with distinct `r_i in V`), used to verify the repeated-root discriminator (not mixed into the squarefree relation streams).

## 4. Arms and exact dense accounting

Every arm runs in the same standalone Rust binary (`#![forbid(unsafe_code)]`, pure `std`) through a single counted `Fp` type (`mul`, `add`, `inv`; `inv` charges both `inv += 1` and all internal Fermat squarings/multiplications to `mul`, matching PR #2884). Dense counting is enforced: no routine inspects coefficient values to skip arithmetic.

1. **`cz_unfiltered` (baseline):** Runs Cantor-Zassenhaus root-finding (`gcd(C, x^p - x)`, CZ equal-degree splitting with an arm-private PRNG stream, linear-factor exhaustion, and per-root tower check `M_t(r) = c_top`) on every candidate `C(x)`.
2. **`graeffe_std_cz`:** Runs standard Graeffe (`t` full-convolution steps of `C(x) C(-x)` at `(m + 1)^2` muls/step, plus Dickson Taylor shift `x -> x + 2` at `m(m + 1)/2` muls/step for `D1`, plus cold per-call target `(x - c_top)^m` at `m(m + 1)/2` muls); invokes CZ root-finding iff the pre-filter accepts.
3. **`graeffe_sym_cz`:** Runs symmetric Graeffe (`t` symmetric-recurrence steps at `(m + 1) + floor(m^2 / 4)` muls/step, plus Dickson Taylor shift `m(m + 1)/2` muls/step for `D1`, plus cold per-call target `(x - c_top)^m` at `m(m + 1)/2` muls); invokes CZ root-finding iff the pre-filter accepts.
4. **`qring_cz`:** Runs the quotient-ring tower (`R^(k+1) = (R^(k))^2 (- 2) mod C` for `t` steps at `(3m^2 - m)/2` muls/step, testing `R^(t) == c_top`); invokes CZ root-finding iff the pre-filter accepts.

## 5. Metrics and controls

- **Primary metric:** `mul_per_relation` (total charged `F_p` multiplications across the stream divided by accepted relations found) and `saving_pct = 100 * (1 - mul_arm / mul_cz_unfiltered)` `[pcc:unverified]`.
- **Secondary metrics:** `ops_per_relation` (`mul + add`), `inv_per_relation`, and wall-clock time (exploratory only).
- **Controls:**
  - Exact bijection: `0` verdict or recovered-root-set mismatches across all four arms on all squarefree candidates.
  - Bit-identical Graeffe parity: `graeffe_sym` and `graeffe_std` agree on 100% of candidates including `sat_repeated`.
  - Repeated-root discriminator: on `sat_repeated`, `graeffe_std_cz`, `graeffe_sym_cz`, and `cz_unfiltered` accept 100% while `qring_cz` rejects 100%.
  - A/A control: relative gap between `seed_set = 0` and `seed_set = 1` in `mul_per_relation` is `<= 5%` in every cell.
  - Closed-form per-step multiplication assertions in unit tests.

## 6. Decision rule

- **Positive component result:** P1, P2, and P3 all hold with all controls passing; `graeffe_sym_cz` is confirmed as the cheapest numeric membership pre-filter on Kummer towers at `m in {3, 4}`, `t in {4, 5, 6}`.
- **Falsifier fired:** Any cell has `saving_pct < 5%` for `graeffe_sym_cz`, or any squarefree bijection mismatch occurs.
- **Lean obligation:** Reuses the zero-`sorry` core Lean 4 Graeffe identity formalization of PR #2884 (`research/prime_field_graeffe_membership_20261214/lean/GraeffeMembership.lean`).
