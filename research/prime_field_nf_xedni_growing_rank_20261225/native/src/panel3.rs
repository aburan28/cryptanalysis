//! Panel 3 — Concrete 256-Bit Silverman–Suzuki Rank-Growth Margin Audit (`r = 2..32`).
//!
//! Evaluates:
//! 1. Theorem 1 `C_sharp` and `C_lean` 256-bit security margins with Mazur `T = 16`
//!    (reproducing Closure Note checker values `+114.8..-149.5` at `r = 2..9` and extending to `r = 32`).
//! 2. Theorem 2 unconditional Petsche 2006 Thm 2 constant vs required Lang constant `c_req(r)`.
//! 3. Prop 4 Silverman–Suzuki packing threshold `R_min(s) = ((2^{124/s} - 1)/2)^2` with exact
//!    `u128` verification of `16 * (1 + 2 * B)^s` vs `2^{128}`, paired with the Weierstrass
//!    5-coefficient (`s - 5`) and plane-cubic 9-parameter (`s - 9`) linear-fit overdetermination.

#[derive(Clone, Debug)]
pub struct Panel3Row {
    pub r: usize,
    pub rho_used: f64,
    pub log2_c_sharp_t16: f64,
    pub margin_sharp_t16_bits: f64,
    pub margin_lean_t16_bits: f64,
    pub ss_sqrt_r_min: f64,
    pub ss_r_min: f64,
    pub ss_log2_r_min: f64,
    pub ss_u128_floor_b: u64,
    pub ss_u128_ceil_b: u64,
    pub weierstrass_overdet: usize,
    pub plane_cubic_overdet: usize,
    pub petsche_sigma1_c: f64,
    pub req_lang_c_est: f64,
    pub petsche_gap_factor: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub target_bits: u32,
    pub mazur_t: u64,
    pub s_star_256: usize,
    pub s32_weierstrass_overdet: usize,
    pub s32_cubic_overdet: usize,
    pub s32_r_min: f64,
    pub s9_r_min: f64,
    pub r2_margin_bits: f64,
    pub r6_margin_bits: f64,
    pub r7_margin_bits: f64,
    pub r9_margin_bits: f64,
    pub r32_margin_bits: f64,
    pub min_petsche_gap_r_ge_7: f64,
    pub falsifier_triggered: bool,
    pub rows: Vec<Panel3Row>,
}

/// Solve for `log2(C_sharp)` where `C_sharp = 2 * N` and `N` is the least real/integer root of
/// `(2N + 1)^r > T * (1 + 2 * r * N * sqrt(rho))^{r - 1}`.
fn compute_log2_c_sharp(r: usize, t: f64, rho: f64) -> f64 {
    let rf = r as f64;
    let sr = rho.sqrt();
    // Asymptotic closed form gives exact upper-side initial bracket:
    // (2N)^r = T * (2 r N sqrt(rho))^{r-1}  =>  2N = T * (r * sqrt(rho))^{r-1}
    let asymp_log2_2n = t.log2() + (rf - 1.0) * (rf * sr).log2();
    // Exact integer search when 2N <= 10^15, else exact log-domain Newton refinement on
    // f(x) = r * log2(2^x + 1) - log2(T) - (r - 1) * log2(1 + r * 2^x * sqrt(rho)) = 0
    // where 2^x = 2N = C_sharp.
    if asymp_log2_2n < 46.0 {
        // Binary search exact integer N >= 1
        let mut lo: u128 = 1;
        let mut hi: u128 = 1u128 << ((asymp_log2_2n.ceil().max(1.0) as u32) + 2);
        let lhs_gt = |n: u128| -> bool {
            let nf = n as f64;
            let lhs = rf * (2.0 * nf + 1.0).log2();
            let rhs = t.log2() + (rf - 1.0) * (1.0 + 2.0 * rf * nf * sr).log2();
            lhs > rhs
        };
        while !lhs_gt(hi) && hi < (1u128 << 60) {
            hi <<= 1;
        }
        for _ in 0..80 {
            if lo >= hi {
                break;
            }
            let mid = lo + (hi - lo) / 2;
            if lhs_gt(mid) {
                hi = mid;
            } else {
                lo = mid + 1;
            }
        }
        (2.0 * (lo as f64)).log2()
    } else {
        // Large N: 1/(2N) < 2^{-46}, so log2(2N+1) - log2(2N) < 1e-13
        let mut x = asymp_log2_2n;
        for _ in 0..30 {
            let inv_2n = 2.0f64.powf(-x);
            let f = rf * (x + (1.0 + inv_2n).log2())
                - t.log2()
                - (rf - 1.0) * (x + (rf * sr).log2() + (1.0 + inv_2n / (rf * sr)).log2());
            x -= f;
        }
        x
    }
}

fn compute_log2_c_lean(r: usize, t: f64, rho: f64) -> f64 {
    let rf = r as f64;
    let base = (1.0 + 2.0 * rf * rho.sqrt()).ceil();
    t.log2() + (rf - 1.0) * base.log2()
}

/// Exact `u128` check of `16 * (1 + 2 * b)^s >= 2^128` via `u128` saturating arithmetic.
fn ss_packing_reaches_2_128(s: usize, b: u64) -> bool {
    let base = 1u128 + 2u128 * u128::from(b);
    // Check 16 * base^s >= 2^128  <=>  base^s >= 2^124
    let target: u128 = 1u128 << 124;
    let mut acc: u128 = 1;
    for _ in 0..s {
        match acc.checked_mul(base) {
            Some(v) => acc = v,
            None => return true,
        }
    }
    acc >= target
}

pub fn run_panel3() -> Panel3Result {
    let target_bits = 256u32;
    let mazur_t = 16u64;
    let tf = mazur_t as f64;
    let half_b = f64::from(target_bits) / 2.0; // 128.0

    // Closure Note bounds.md cell-median rho_G for r = 2..9 (and 1.065 extrapolated for r >= 7)
    let rho_table = [1.109, 1.141, 1.148, 1.118, 1.065, 1.065, 1.065, 1.065];
    // Petsche 2006 Thm 2 best-case (sigma = 1) constant: 1 / (10^15 * ln^2(104613))
    let petsche_c1 = 1.0 / (1e15 * (104613.0f64.ln()).powi(2));

    let mut rows = Vec::with_capacity(31);
    for r in 2..=32 {
        let rho_used = if r <= 9 { rho_table[r - 2] } else { 1.065 };
        let log2_c_sharp = compute_log2_c_sharp(r, tf, rho_used);
        let log2_c_lean = compute_log2_c_lean(r, tf, rho_used);

        // Theorem 1: E[#trials] >= q / ((2C + 1)^r - 1) => log2(margin vs sqrt(q)) = 128 - r * log2(2C + 1)
        let log2_2c_sharp = if log2_c_sharp < 40.0 {
            (2.0 * 2.0f64.powf(log2_c_sharp) + 1.0).log2()
        } else {
            log2_c_sharp + 1.0
        };
        let log2_2c_lean = if log2_c_lean < 40.0 {
            (2.0 * 2.0f64.powf(log2_c_lean) + 1.0).log2()
        } else {
            log2_c_lean + 1.0
        };

        // Theorem 1(ii) conservative margin vs sqrt(q) = 2^128 (without +- halving, matching Closure Note checker):
        // E[#trials] >= q / (2 * (2C + 1)^r)  =>  margin = 127 - r * log2(2C + 1)
        let margin_sharp = (half_b - 1.0) - (r as f64) * log2_2c_sharp;
        let margin_lean = (half_b - 1.0) - (r as f64) * log2_2c_lean;

        // Silverman-Suzuki Prop 4: 16 * (1 + 2 * sqrt(X/lambda))^r >= 2^128
        // <=> sqrt(X/lambda) >= (2^{124 / r} - 1) / 2
        let ss_sqrt_r_min = (2.0f64.powf(124.0 / (r as f64)) - 1.0) / 2.0;
        let ss_r_min = ss_sqrt_r_min * ss_sqrt_r_min;
        let ss_log2_r_min = ss_r_min.log2();

        // Exact u128 integer bracket [floor_b, ceil_b] for 16*(1 + 2*B)^r vs 2^128 when B < 2^62
        let (ss_u128_floor_b, ss_u128_ceil_b) = if ss_sqrt_r_min < (1u64 << 61) as f64 {
            let mut fl = ss_sqrt_r_min.floor() as u64;
            while fl > 0 && ss_packing_reaches_2_128(r, fl) {
                fl -= 1;
            }
            let mut cl = fl + 1;
            while !ss_packing_reaches_2_128(r, cl) && cl < u64::MAX - 1 {
                cl += 1;
            }
            (fl, cl)
        } else {
            (u64::MAX, u64::MAX)
        };

        // Required Lang constant estimate c_req(r) = (H(256) / rho_max(r)) / log|Delta|(256)
        // Using Closure Note linear scaling: H(256)/log|Delta|(256) ~ 0.0068 for O-origin (r<=8)
        // and ~0.0042 for tangent-origin (r>=9), divided by Lemma 3H threshold rho_0(r).
        // Lemma 3H threshold scales so r * log2(2*C_3H(r)) = 128 -> rho_0(r) ~ (2^{124/r} / (2*r))^2
        let h_over_log_delta = if r <= 6 {
            0.0366
        } else if r <= 8 {
            0.0067
        } else {
            0.0042
        };
        let rho_0_approx = match r {
            7 => 32.6,
            8 => 10.8,
            9 => 4.94,
            2..=6 => (2.0f64.powf(124.0 / (r as f64)) / (2.0 * (r as f64))).powi(2),
            _ => {
                // For r >= 10, Lemma 3H threshold decays strictly below 4.94 (floored at 1.0)
                (4.94 * (9.0 / (r as f64)).powi(2)).max(1.0)
            }
        };
        let req_lang_c_est = h_over_log_delta / rho_0_approx;
        let petsche_gap_factor = req_lang_c_est / petsche_c1;

        rows.push(Panel3Row {
            r,
            rho_used,
            log2_c_sharp_t16: log2_c_sharp,
            margin_sharp_t16_bits: margin_sharp,
            margin_lean_t16_bits: margin_lean,
            ss_sqrt_r_min,
            ss_r_min,
            ss_log2_r_min,
            ss_u128_floor_b,
            ss_u128_ceil_b,
            weierstrass_overdet: r.saturating_sub(5),
            plane_cubic_overdet: r.saturating_sub(9),
            petsche_sigma1_c: petsche_c1,
            req_lang_c_est,
            petsche_gap_factor,
        });
    }

    let get = |r: usize| &rows[r - 2];
    let min_petsche_gap_r_ge_7 = rows
        .iter()
        .filter(|row| row.r >= 7)
        .map(|row| row.petsche_gap_factor)
        .fold(f64::INFINITY, f64::min);

    // Falsifier check: any s <= 9 reaching 2^128 with R <= 10^4, or s=32 not overdetermined
    let s_le9_breach = rows
        .iter()
        .filter(|row| row.r <= 9)
        .any(|row| row.ss_r_min <= 1e4);
    let s32_overdet_fail = get(32).plane_cubic_overdet == 0 || get(32).weierstrass_overdet == 0;

    Panel3Result {
        target_bits,
        mazur_t,
        s_star_256: 32,
        s32_weierstrass_overdet: get(32).weierstrass_overdet,
        s32_cubic_overdet: get(32).plane_cubic_overdet,
        s32_r_min: get(32).ss_r_min,
        s9_r_min: get(9).ss_r_min,
        r2_margin_bits: get(2).margin_sharp_t16_bits,
        r6_margin_bits: get(6).margin_sharp_t16_bits,
        r7_margin_bits: get(7).margin_sharp_t16_bits,
        r9_margin_bits: get(9).margin_sharp_t16_bits,
        r32_margin_bits: get(32).margin_sharp_t16_bits,
        min_petsche_gap_r_ge_7,
        falsifier_triggered: s_le9_breach || s32_overdet_fail,
        rows,
    }
}
