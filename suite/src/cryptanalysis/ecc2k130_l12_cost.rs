//! Section 8 cost/program assembly helpers and ECC2K-130 parameter bounds.

use num_bigint::BigUint;
use num_traits::{One, Zero};

use crate::cryptanalysis::ecc2k130_l12_digits::{ecc2k130_formal_schedule, FormalSchedule};
use crate::cryptanalysis::ecc2k130_l12_phase::phase_cost;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Budget {
    pub n: u64,
    pub d: u64,
    pub b_radix: u64,
    pub s0: u64,
    pub h_n_floor: u64,
    pub u_expansion: BigUint,
    pub phase_cost_bound: BigUint,
}

/// Mirror the Lean `Degree.netBudget` and `Degree.order` degree bounds for
/// the ECC2K-130 formal schedule.  Returns `(net_budget, order_bound)`.
///
/// Structural decomposition (Lean `ECSolve.QuotientHalve.common`): see
/// [`ecc2k130_degree_budget_structure`].
pub fn ecc2k130_degree_order_bound() -> (BigUint, BigUint) {
    let s = ecc2k130_formal_schedule();
    let b = BigUint::from(s.b);
    let d = s.d;
    let n = 3 * d - 1;
    let radius = BigUint::from(100u64)
        * BigUint::from(d + 1).pow(3)
        * &b
        * &b;
    let cap = BigUint::from(16u8).pow((4 * n + 6 + 1) as u32);
    let short_factor = BigUint::from(13u8) * BigUint::from(3u8).pow((n - 1) as u32);
    let h = &radius + BigUint::one();
    // The Lean budget uses the cap as its first, `d`-like parameter:
    // `budget (cap (4n+6)) n H = 2*cap(4n+6)*(13*3^(n-1))*(8*H^2)`.
    let net_budget = BigUint::from(2u8)
        * &cap
        * short_factor
        * BigUint::from(8u8)
        * &h
        * &h;
    let exponent = BigUint::from(4 * d) + BigUint::from(d) * &b * &b;
    let order = (&net_budget + BigUint::one()) * exponent;
    (net_budget, order)
}

/// Route-(b) mirror: the same budget with the explicit-degree `Delta`
/// short-index bound (Lean `Degree.netBudget_bdd`, `ECSolve/HeightControl.lean`,
/// via `Family.Data.common_bdd` / `Positions.low_bdd`) in place of the cap
/// tower.  For the ECC2K-130 schedule (`d = 4`, short index `4*n+6 = 50 >= 5`)
/// this is strictly smaller than the cap budget — `Delta n < cap n` from
/// `n = 5` onward, by the factor `cap(50)/Delta(50)`.
pub fn ecc2k130_degree_order_bound_bdd() -> (BigUint, BigUint) {
    let s = ecc2k130_formal_schedule();
    let b = BigUint::from(s.b);
    let d = s.d;
    let n = 3 * d - 1;
    let radius = BigUint::from(100u64)
        * BigUint::from(d + 1).pow(3)
        * &b
        * &b;
    let delta = delta_degree((4 * n + 6) as u32);
    let short_factor = BigUint::from(13u8) * BigUint::from(3u8).pow((n - 1) as u32);
    let h = &radius + BigUint::one();
    // Lean: netBudget_bdd B d = QuotientHalve.budget (Delta (4*n+6)) n (radius+1)
    //         = 2*Delta(4*n+6)*(13*3^(n-1))*(8*H^2).
    let net_budget_bdd = BigUint::from(2u8)
        * &delta
        * short_factor
        * BigUint::from(8u8)
        * &h
        * &h;
    let exponent = BigUint::from(4 * d) + BigUint::from(d) * &b * &b;
    let order_bdd = (&net_budget_bdd + BigUint::one()) * exponent;
    (net_budget_bdd, order_bdd)
}

/// Structural decomposition of the Lean `Degree.netBudget` certificate
/// (`ECSolve.QuotientHalve.common` / `common_powers`): the recovered
/// denominator is `D = D0^(8*H^2)` where `D0` is the common denominator of
/// the `13 * 3^(r-1)` *short* net values (one axis in `[-6, 6]`, the other
/// axes in `[-1, 1]`, `r = 3*d - 1`), whose degree bound
/// `2 * cap(4*r + 6) * 13 * 3^(r-1)` is independent of the radius `H`.
/// Returns `(short_count, d0_degree_bound, power, net_budget, order_bound)`
/// and satisfies `net_budget == d0_degree_bound * power`.
pub fn ecc2k130_degree_budget_structure() -> (BigUint, BigUint, BigUint, BigUint, BigUint) {
    let s = ecc2k130_formal_schedule();
    let b = BigUint::from(s.b);
    let d = s.d;
    let r = 3 * d - 1;
    let radius = BigUint::from(100u64)
        * BigUint::from(d + 1).pow(3)
        * &b
        * &b;
    let cap = BigUint::from(16u8).pow((4 * r + 6 + 1) as u32);
    let short_count = BigUint::from(13u8) * BigUint::from(3u8).pow((r - 1) as u32);
    let h = &radius + BigUint::one();
    let power = BigUint::from(8u8) * &h * &h;
    let d0_degree_bound = BigUint::from(2u8) * &cap * &short_count;
    let net_budget = &d0_degree_bound * &power;
    let exponent = BigUint::from(4 * d) + BigUint::from(d) * &b * &b;
    let order = (&net_budget + BigUint::one()) * exponent;
    (short_count, d0_degree_bound, power, net_budget, order)
}

/// Per-operand pair-step degree sum (Lean `pair_step_degree_of`): the exact
/// degree one Ward pair step accumulates from operand denominator degrees
/// `(dhp, dhp1, dhp2, dhq, dhq1, dhq2)` and pivot degree `dn`.
pub fn pair_step_degree_sum(
    dhp: u64,
    dhp1: u64,
    dhp2: u64,
    dhq: u64,
    dhq1: u64,
    dhq2: u64,
    dn: u64,
) -> BigUint {
    BigUint::from(dhp1)
        + BigUint::from(dhp2)
        + BigUint::from(2u8) * BigUint::from(dhp)
        + BigUint::from(dhq1)
        + BigUint::from(dhq2)
        + BigUint::from(2u8) * BigUint::from(dhq)
        + BigUint::from(dn)
}

/// Per-operand Ward-step degree sum (Lean `ward_step_degree_of`): the exact
/// degree one Ward step accumulates from eight operand denominator degrees
/// and the three pivot degrees `dn`, `de`, `df`.
pub fn ward_step_degree_sum(
    da: u64,
    db: u64,
    dc: u64,
    dd: u64,
    du: u64,
    dv: u64,
    dw: u64,
    dx: u64,
    dn: u64,
    de: u64,
    df: u64,
) -> BigUint {
    BigUint::from(da)
        + BigUint::from(db)
        + BigUint::from(dc)
        + BigUint::from(dd)
        + BigUint::from(du)
        + BigUint::from(dv)
        + BigUint::from(dw)
        + BigUint::from(dx)
        + BigUint::from(dn)
        + BigUint::from(de)
        + BigUint::from(df)
}

/// Mirror of the Lean `ECSolve.Height` step-degree accumulations
/// (`kzoacn-math` `ECSolve/NetHeight.lean`): one Ward pair step combines
/// seven operands with denominator degrees `(dhp, dhp1, dhp2, dhq, dhq1,
/// dhq2)` and a pivot of degree `dn` into the exact sum
/// `dhp1 + dhp2 + 2*dhp + dhq1 + dhq2 + 2*dhq + dn` (Lean
/// `pair_step_degree_of`); one Ward step sums eight operand degrees and the
/// three pivot degrees `dn + de + df` (Lean `ward_step_degree_of`). The
/// uniform `Cost` instance — every operand at the bound `cap m = 16^(m+1)` —
/// recovers `9 * cap m` and `11 * cap m`. Returns the pair and Ward uniform
/// accumulations at index `m`; the per-operand mechanism is what route (b)
/// instantiates with actual chart-factor degrees instead of `cap m`.
pub fn step_degree_uniform_accumulations(m: u32) -> (BigUint, BigUint) {
    let cap = BigUint::from(16u8).pow(m + 1);
    (BigUint::from(9u8) * &cap, BigUint::from(11u8) * &cap)
}

/// Axis denominator-degree bound `9^k` (Lean `ECSolve.Height.Anchor.axis_bdd_pow_nat`
/// in `kzoacn-math` `ECSolve/NetHeight.lean`): the axis value `W(k•e)` has
/// denominator degree at most `9^k`, replacing the worst-case `cap k = 16^(k+1)`
/// carried by `Cost`.  The bound is proved by strong induction: for `k ≥ 5` a
/// Ward pair step splits `k = i + j` with every operand index at most `k-1`, so
/// raising each operand to the uniform bound `9^(k-1)` makes the accumulated
/// degree `9 * 9^(k-1) = 9^k`; the base values `W(0)=0`, `W(e)=1`, `W(2e)=a`,
/// `W(3e)=s·a²`, `W(4e)=a⁴(rs-a)` have degree `≤ 7 ≤ 9^k`.  Returns the exact
/// bound `9^k` for the axis index `k`.
pub fn axis_bdd_pow_degree(k: u32) -> BigUint {
    BigUint::from(9u8).pow(k)
}

/// Explicit degree bound `Delta n = 161 * 9^n` (Lean `ECSolve.Height.Delta`
/// in `kzoacn-math` `ECSolve/BlockHeight.lean`): the explicit per-operand
/// degree bound replacing the worst-case `cap` tower in the block-height
/// recursion (Lean `block_bdd` / `Positions.low_bdd`).  The closed form
/// dominates the axis values `9^k` and both step accumulations
/// (`6*Delta m + 80 <= Delta (m+1)` — the extend step; `8*Delta m + 16 <=
/// Delta (m+1)` — the row pair step), and beats `cap n = 16^(n+1)` by a
/// factor ~ `(16/9)^n` from `n = 5` onward.
pub fn delta_degree(n: u32) -> BigUint {
    BigUint::from(161u32) * BigUint::from(9u8).pow(n)
}

/// Worst-case cap tower `cap n = 16^(n+1)` (Lean `ECSolve.Height.cap`).
pub fn cap_degree(n: u32) -> BigUint {
    BigUint::from(16u8).pow(n + 1)
}

/// Assemble the Section 8.2/8.3 finite parameters for ECC2K-130.
pub fn ecc2k130_budget() -> Budget {
    let s: FormalSchedule = ecc2k130_formal_schedule();
    let s0 = 3 * s.d - 1;
    let h_n_floor = s.n / s.log2_n;
    // U = B + (d+1)^{d+1}; for d=4 this is B + 5^5 = B + 3125.
    let u_expansion = BigUint::from(s.b)
        + BigUint::from(s.d + 1).pow((s.d + 1) as u32);
    // A uniform upper bound for phase resource (D=s0, L ~ B, M ~ ..., T* symbolic).
    // Use Section 8.3's explicit formula with d=4 and the exact schedule:
    let d_arg = s0;
    let l_arg = s.b;
    let m_arg = s.b;
    let t_arg = 2 * s0;
    let pc = phase_cost(d_arg, l_arg, m_arg, t_arg);
    Budget {
        n: s.n,
        d: s.d,
        b_radix: s.b,
        s0,
        h_n_floor,
        u_expansion,
        phase_cost_bound: pc,
    }
}

/// Section 8.3 single-tape stack transition bound
/// `(42n+25)^a + 24U + (42n+3U+32)^k`, with explicit chosen exponents for a
/// conservative finite assembly (the theorem's k is existential; callers
/// can pass their own exponents).
pub fn stack_transition_bound(budget: &Budget, a: u32, k: u32) -> BigUint {
    let n42 = BigUint::from(42u64 * budget.n);
    let term1 = (n42.clone() + BigUint::from(25u8)).pow(a);
    let term2 = BigUint::from(24u8) * &budget.u_expansion;
    let base3 = n42 + BigUint::from(3u8) * &budget.u_expansion + BigUint::from(32u8);
    term1 + term2 + base3.pow(k)
}

/// Section 8.1 rate check: `(ln 2)X / L(q) -> 1`, represented by the exact
/// per-bit ratio for a finite `q` (for documentation/tests).
pub fn normalized_log_ratio(q_log2: u64) -> f64 {
    let n = 3 + q_log2;
    let x = ((n as f64) * ((n as f64).log2())).sqrt();
    let lq = ((q_log2 as f64) * 2.0_f64.ln() * ((q_log2 as f64) * 2.0_f64.ln()).ln()).sqrt();
    2.0_f64.ln() * x / lq
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_assembly_is_exact() {
        let b = ecc2k130_budget();
        assert_eq!(b.n, 134);
        assert_eq!(b.d, 4);
        assert_eq!(b.b_radix, 17_179_869_185);
        assert_eq!(b.s0, 11);
        assert_eq!(b.h_n_floor, 134 / 8);
        assert_eq!(b.u_expansion, BigUint::from(17_179_869_185u64 + 3125));
        assert!(!b.phase_cost_bound.is_zero());
        let t = stack_transition_bound(&b, 2, 1);
        assert!(t > BigUint::one());
        // Rate approaches 1 at large bit length.
        let r = normalized_log_ratio(131);
        assert!((r - 1.0).abs() < 0.1, "finite ratio {r}");
        let (net_budget, order) = ecc2k130_degree_order_bound();
        assert_eq!(net_budget.bits(), 391);
        assert_eq!(order.bits(), 461);
        assert!(order > net_budget);
    }

    #[test]
    fn degree_budget_structure_decomposes_certificate() {
        let (short_count, d0_bound, power, net_budget, order) =
            ecc2k130_degree_budget_structure();
        // Lean `QuotientHalve.budget d r H = 2*d*(13*3^(r-1))*(8*H^2)` with
        // `d = cap(4*r+6)`: the certificate degree factors as
        // D0-degree-bound * (8*H^2).
        assert_eq!(net_budget, &d0_bound * &power);
        // Consistency with the flat mirror of `Degree.netBudget`/`Degree.order`.
        let (flat_net, flat_order) = ecc2k130_degree_order_bound();
        assert_eq!(net_budget, flat_net);
        assert_eq!(order, flat_order);
        // short_count = 13 * 3^10 = 767637 for d = 4.
        assert_eq!(short_count, BigUint::from(767637u64));
        // power = 8 * (100*(d+1)^3*B^2 + 1)^2 with B = 2^34 + 1.
        let b = BigUint::from(17_179_869_185u64);
        let h = BigUint::from(100u64) * BigUint::from(5u64).pow(3) * &b * &b
            + BigUint::one();
        assert_eq!(power, BigUint::from(8u8) * &h * &h);
        assert_eq!(net_budget.bits(), 391);
        assert_eq!(order.bits(), 461);
    }

    #[test]
    fn step_degree_accumulations_match_lean_net_height() {
        // Per-operand pair step (Lean `pair_step_degree_of`): on the exact
        // sum of operand and pivot degrees.
        assert_eq!(
            pair_step_degree_sum(3, 5, 7, 11, 13, 17, 19),
            BigUint::from(5u32 + 7u32 + 2u32 * 3u32 + 13u32 + 17u32 + 2u32 * 11u32 + 19u32)
        );
        // Per-operand Ward step (Lean `ward_step_degree_of`).
        assert_eq!(
            ward_step_degree_sum(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11),
            BigUint::from(1u32 + 2u32 + 3u32 + 4u32 + 5u32 + 6u32 + 7u32 + 8u32 + 9u32 + 10u32 + 11u32)
        );
        // Uniform `Cost` instance: every operand at `cap m = 16^(m+1)`
        // recovers `9 * cap m` (pair) and `11 * cap m` (Ward).
        for m in 0..5u32 {
            let cap = BigUint::from(16u8).pow(m + 1);
            let (pair_acc, ward_acc) = step_degree_uniform_accumulations(m);
            assert_eq!(pair_acc, BigUint::from(9u8) * &cap);
            assert_eq!(ward_acc, BigUint::from(11u8) * &cap);
            let cap_u64: u64 = 16u64.pow(m + 1); // exact: m + 1 <= 5
            assert_eq!(
                pair_step_degree_sum(
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64
                ),
                pair_acc
            );
            assert_eq!(
                ward_step_degree_sum(
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64,
                    cap_u64
                ),
                ward_acc
            );
        }
    }

    #[test]
    fn axis_bdd_pow_matches_lean_net_height() {
        // Lean `Anchor.axis_bdd_pow_nat`: the axis value `W(k•e)` has
        // denominator degree at most `9^k`.
        for k in 0..8u32 {
            assert_eq!(axis_bdd_pow_degree(k), BigUint::from(9u8).pow(k));
        }
        // Core induction step (k >= 5): every pair-step operand index is at
        // most k-1, so raising each operand to the uniform bound `9^(k-1)` and
        // accumulating the exact per-operand degree sum recovers `9^k`.
        for k in 5..8u32 {
            let operand = BigUint::from(9u8).pow(k - 1);
            let operand_u64: u64 = {
                // exact: 9^(k-1) <= 9^6 = 531441 for k <= 7
                let mut acc: u64 = 1;
                for _ in 0..(k - 1) {
                    acc *= 9;
                }
                acc
            };
            let accumulated = pair_step_degree_sum(
                operand_u64,
                operand_u64,
                operand_u64,
                operand_u64,
                operand_u64,
                operand_u64,
                operand_u64,
            );
            let accumulated = BigUint::from(accumulated);
            assert_eq!(
                accumulated,
                BigUint::from(9u8) * &operand,
                "pair step at uniform operand bound must equal 9^k for k={k}"
            );
            assert_eq!(accumulated, axis_bdd_pow_degree(k));
        }
        // The bound beats the worst-case `cap k = 16^(k+1)` carried by `Cost`
        // by a factor growing like 2^k: 9^k < 16^(k+1) for every k.
        for k in 0..12u32 {
            let cap = BigUint::from(16u8).pow(k + 1);
            assert!(
                axis_bdd_pow_degree(k) < cap,
                "9^k must be below cap k = 16^(k+1) for k={k}"
            );
        }
    }

    /// Rust mirror of the Lean route-(b) Delta machinery
    /// (`ECSolve/BlockHeight.lean`: `Delta`, `Delta_ward`, `Delta_pair_row`,
    /// `block_bdd`, and `SmallColumns.lean`'s `Positions.low_bdd`): the closed
    /// form `Delta n = 161*9^n` dominates the axis bound `9^k` (the `block_bdd`
    /// base case), satisfies both step accumulations, and beats the cap tower
    /// from index 5 onward — the improvement range the short-index bound
    /// `4*card ι+6` lives in.
    #[test]
    fn delta_bound_matches_lean_block_height() {
        // Delta dominates the axis bound 9^k (block_bdd nil-list base case).
        for k in 0..40u32 {
            assert!(
                axis_bdd_pow_degree(k) <= delta_degree(k),
                "Delta k = 161*9^k must dominate 9^k for k={k}"
            );
        }
        // Step accumulations: Delta_ward (extend step) and Delta_pair_row
        // (row pair step).
        for m in 0..40u32 {
            let dm = delta_degree(m);
            let dm1 = delta_degree(m + 1);
            assert!(
                BigUint::from(6u8) * &dm + BigUint::from(80u8) <= dm1,
                "6*Delta m + 80 <= Delta (m+1) must hold for m={m}"
            );
            assert!(
                BigUint::from(8u8) * &dm + BigUint::from(16u8) <= dm1,
                "8*Delta m + 16 <= Delta (m+1) must hold for m={m}"
            );
        }
        // Delta beats cap from index 5 onward (the improvement range).
        for n in 5..60u32 {
            assert!(
                delta_degree(n) < cap_degree(n),
                "Delta n must be below cap n = 16^(n+1) for n={n}"
            );
        }
        // The short-index bound index 4*card+6 (card >= 1) is in the
        // improvement range; at card = 131 the ratio is astronomical.
        for card in 1..20u32 {
            let idx = 4 * card + 6;
            assert!(delta_degree(idx) < cap_degree(idx));
        }
        let d524 = delta_degree(524);
        let c524 = cap_degree(524);
        assert!(c524 > d524);
        // cap(524)/Delta(524) = (16/9)^524 * 16/161 ~ 10^130: the quotient has
        // at least 100 digits (digit-count difference of the two bounds).
        let quotient_digits = {
            let cd = c524.to_str_radix(10).len();
            let dd = d524.to_str_radix(10).len();
            cd.saturating_sub(dd)
        };
        assert!(
            quotient_digits >= 100,
            "cap(524)/Delta(524) must have at least 100 digits, got {quotient_digits}"
        );
    }

    /// Lean `Degree.netBudget_bdd` (route (b)) beats the cap-tower
    /// `Degree.netBudget` on the real ECC2K-130 schedule, and the precision /
    /// pool mirrors `Bounds.precision_bdd = 2*order(netBudget_bdd)` and
    /// `Bounds.poolSize_bdd` keep the same shape.
    #[test]
    fn delta_budget_beats_cap_on_real_schedule() {
        let (net_cap, order_cap) = ecc2k130_degree_order_bound();
        let (net_bdd, order_bdd) = ecc2k130_degree_order_bound_bdd();
        // The Delta short-index bound is strictly smaller at the real
        // schedule's index (d = 4 => 4*(3*d-1)+6 = 50 >= 5).
        assert!(
            net_bdd < net_cap,
            "route-(b) Delta budget must beat the cap-tower budget"
        );
        assert!(order_bdd < order_cap, "order bound must shrink too");
        // Exact formula identity (pins the Lean budget formula):
        // netBudget_bdd = 2 * Delta(50) * 13 * 3^(n-1) * 8 * H^2 with
        // n = 3*d-1 = 11, H = radius+1.
        let s = ecc2k130_formal_schedule();
        let n = 3 * s.d - 1;
        let radius = BigUint::from(100u64)
            * BigUint::from(s.d + 1).pow(3)
            * BigUint::from(s.b)
            * BigUint::from(s.b);
        let h = &radius + BigUint::one();
        let expected = BigUint::from(2u8)
            * delta_degree((4 * n + 6) as u32)
            * BigUint::from(13u8)
            * BigUint::from(3u8).pow((n - 1) as u32)
            * BigUint::from(8u8)
            * &h
            * &h;
        assert_eq!(net_bdd, expected, "netBudget_bdd formula identity");
        // Bounds.precision_bdd = 2 * order(netBudget_bdd); the pool bound
        // poolSize_bdd = max(edgeScan(precision_bdd), 6*d+2) dominates the
        // seed requirement 6*d+2 = 26 at d = 4.
        let precision_bdd = BigUint::from(2u8) * &order_bdd;
        assert!(precision_bdd >= BigUint::from(6u32 * 4 + 2));
        // Improvement factor at the real index: cap(50)/Delta(50) =
        // 16*(16/9)^50/161 ~ 10^11.5, i.e. a dozen digits of improvement.
        let ratio_digits = {
            let cd = cap_degree(50).to_str_radix(10).len();
            let dd = delta_degree(50).to_str_radix(10).len();
            cd.saturating_sub(dd)
        };
        assert!(
            ratio_digits >= 10,
            "cap(50)/Delta(50) should have >= 10 digits, got {ratio_digits}"
        );
    }
}
