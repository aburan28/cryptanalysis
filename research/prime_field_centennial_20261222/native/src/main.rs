#![forbid(unsafe_code)]

//! Zero-dependency consistency checker for PRIME-FIELD-CENTENNIAL-20261222.
//! Checks exact rational exponent ordering, secp256k1 W-threshold inequality,
//! completing-the-square hybrid penalty, and campaign PR accounting invariants.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rat {
    num: u128,
    den: u128,
}

impl Rat {
    const fn new(num: u128, den: u128) -> Self {
        assert!(den > 0);
        Self { num, den }
    }

    const fn lt(self, other: Self) -> bool {
        self.num * other.den < other.num * self.den
    }
}

/// Checks whether step_ratio = r_num/r_den beats baseline at batch width `w`:
/// r_num * (a_k * w + b) < r_den * (a_1 * w + b).
const fn beats_at_w(r_num: u128, r_den: u128, a_1: u128, a_k: u128, b: u128, w: u128) -> bool {
    r_num * (a_k * w + b) < r_den * (a_1 * w + b)
}

/// Exact integer completing-the-square identity:
/// 2 * (x^2 + y^2) == (x + y)^2 + (x - y)^2.
const fn cts_identity(x: i128, y: i128) -> bool {
    2 * (x * x + y * y) == (x + y) * (x + y) + (x - y) * (x - y)
}

/// Total hybrid step penalty: splitting budget (x, y) with lookup overhead c > 0.
const fn hybrid_exceeds_pure(x: i128, y: i128, c: i128) -> bool {
    assert!(c > 0);
    (x - y) * (x - y) + c > 0
}

fn check_campaign_invariants() -> Result<(), String> {
    // 1. Exponent hierarchy: 1/2 < 3/5 < 2/3 < 1
    let rho = Rat::new(1, 2);
    let m5_tbl = Rat::new(3, 5);
    let ciani = Rat::new(2, 3);
    let linear = Rat::new(1, 1);

    if !(rho.lt(m5_tbl) && m5_tbl.lt(ciani) && ciani.lt(linear)) {
        return Err("exponent hierarchy violated".to_string());
    }

    // 2. secp256k1 k=2 W-threshold check using exact measured ns/step from #3368 (scaled x100):
    //    t_inv = 3920.00 ns -> b = 392000
    //    glv6_only non-inv = 326.60 - 3920/16 = 81.60 ns -> a_1 = 8160
    //    glv6_bestof2_fused_1mul non-inv = 352.53 - 3920/16 = 107.53 ns -> a_k = 10753
    //    step_ratio #3364 = 0.9149 -> 9149 / 10000
    let (r_num, r_den) = (9149_u128, 10000_u128);
    let (a_1, a_k, b) = (8160_u128, 10753_u128, 392000_u128);
    if !beats_at_w(r_num, r_den, a_1, a_k, b, 16) {
        return Err("expected k=2 to win at W=16 under scaled model".to_string());
    }
    if beats_at_w(r_num, r_den, a_1, a_k, b, 256) {
        return Err("expected k=2 to lose at W=256 under scaled model".to_string());
    }
    if beats_at_w(r_num, r_den, a_1, a_k, b, 1024) {
        return Err("expected k=2 to lose at W=1024 under scaled model".to_string());
    }

    // 3. Completing-the-square identity and strict penalty for c > 0
    for x in 0..=8_i128 {
        for y in 0..=8_i128 {
            if !cts_identity(x, y) {
                return Err(format!("CTS identity failed for ({x}, {y})"));
            }
            if !hybrid_exceeds_pure(x, y, 1) {
                return Err(format!("hybrid penalty failed for ({x}, {y})"));
            }
        }
    }

    // 4. Campaign PR accounting (#3135..#3374)
    let prior_span_3135_3360: u64 = 226;
    let prior_synthesis_3361: u64 = 1;
    let ext_3362_3374: u64 = 13;
    if prior_span_3135_3360 + prior_synthesis_3361 + ext_3362_3374 != 240 {
        return Err("combined PR span mismatch".to_string());
    }

    let detail_3350_3374_research: u64 = 22;
    let detail_3350_3374_other: u64 = 3; // #3353, #3365, #3373
    if detail_3350_3374_research + detail_3350_3374_other != 25 {
        return Err("detail PR span mismatch".to_string());
    }

    let lean_sum: u64 = [
        6, 9, 11, 9, 7, 12, 8, 9, 8, 21, 8, 23, 10, 7, 10, 7, 12, 7,
    ]
    .iter()
    .sum();
    if lean_sum != 184 {
        return Err(format!("lean theorem sum mismatch: {lean_sum}"));
    }

    Ok(())
}

fn main() {
    match check_campaign_invariants() {
        Ok(()) => println!("CENTENNIAL_CHECK: OK (exponents, W-threshold, CTS, PR accounting)"),
        Err(e) => {
            eprintln!("CENTENNIAL_CHECK: FAIL ({e})");
            std::process::exit(1);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_exponent_hierarchy() {
        assert!(Rat::new(1, 2).lt(Rat::new(3, 5)));
        assert!(Rat::new(3, 5).lt(Rat::new(2, 3)));
        assert!(Rat::new(2, 3).lt(Rat::new(1, 1)));
    }

    #[test]
    fn test_w_threshold_reversal() {
        assert!(beats_at_w(9149, 10000, 8160, 10753, 392000, 16));
        assert!(!beats_at_w(9149, 10000, 8160, 10753, 392000, 256));
        assert!(!beats_at_w(9149, 10000, 8160, 10753, 392000, 1024));
    }

    #[test]
    fn test_cts_penalty() {
        assert!(cts_identity(3, 7));
        assert!(cts_identity(12, 5));
        assert!(hybrid_exceeds_pure(5, 5, 1));
    }

    #[test]
    fn test_all_invariants() {
        assert!(check_campaign_invariants().is_ok());
    }
}
