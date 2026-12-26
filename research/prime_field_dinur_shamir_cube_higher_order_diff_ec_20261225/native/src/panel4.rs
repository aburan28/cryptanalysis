//! Panel 4 (E2E Head-to-Head Benchmarks):
//! Matched W=16 negation Pollard rho on all 28 cold prime-order E(F_p) curves
//! (12..18b, 4 targets per curve = 112 cold solves, O(1) RAM).

use crate::ec::{Curve, Point};
use crate::prng::{add_mod, inv_mod, mul_mod, ols_slope_r2, sub_mod, SplitMix64};

#[derive(Clone, Debug)]
pub struct RhoCurveRow {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub n: u64,
    pub trials: usize,
    pub verified: usize,
    pub mean_steps: f64,
    pub mean_s_over_sqrt_n: f64,
    pub restarts: usize,
}

#[derive(Clone, Debug)]
pub struct Panel4Result {
    pub rho_rows: Vec<RhoCurveRow>,
    pub total_rho_trials: usize,
    pub total_rho_verified: usize,
    pub rho_ols_slope: f64,
    pub rho_ols_r2: f64,
    pub rho_mean_s: f64,
    pub rho_ram_bytes: usize,
}

#[inline]
fn canon_neg_flag(curve: &Curve, pt: Point, a: u64, b: u64) -> (Point, u64, u64, bool) {
    match pt {
        Point::Infinity => (Point::Infinity, a, b, false),
        Point::Affine(x, y) => {
            if y > curve.p / 2 {
                let na = if a == 0 { 0 } else { curve.n - a };
                let nb = if b == 0 { 0 } else { curve.n - b };
                (Point::Affine(x, curve.p - y), na, nb, true)
            } else {
                (pt, a, b, false)
            }
        }
    }
}

/// Stateless cycle-free W=16 negation Pollard rho with Floyd cycle detection.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    q: Point,
    rng: &mut SplitMix64,
) -> (Option<u64>, u64, usize) {
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    let mut r_pt = [Point::Infinity; 16];
    for w in 0..16 {
        r_a[w] = rng.gen_range_inclusive(1, curve.n - 1);
        r_b[w] = rng.gen_range_inclusive(1, curve.n - 1);
        r_pt[w] = curve.add(curve.mul(r_a[w], curve.g), curve.mul(r_b[w], q));
    }

    let mut total_steps = 0u64;
    let max_iter = 24 * ((curve.n as f64).sqrt() as u64 + 64);

    for attempt in 0..32usize {
        let salt = (attempt as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        let branch_of = |pt: Point| -> usize {
            let x = Curve::x_or_zero(pt) ^ salt;
            ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize
        };

        // Stateless cycle-free W=16 negation walk (14 additive + 2 doubling/mixed branches
        // with 2-cycle guard; salt rotates on rare fruitless cycle restart).
        let step = |pt: Point, a: u64, b: u64| -> (Point, u64, u64) {
            let mut h = branch_of(pt);
            for _ in 0..16 {
                let (raw, na, nb) = if h == 15 {
                    (
                        curve.add(pt, pt),
                        add_mod(a, a, curve.n),
                        add_mod(b, b, curve.n),
                    )
                } else {
                    (
                        curve.add(pt, r_pt[h]),
                        add_mod(a, r_a[h], curve.n),
                        add_mod(b, r_b[h], curve.n),
                    )
                };
                let (cand, ca, cb, negated) = canon_neg_flag(curve, raw, na, nb);
                if h != 15 && negated && branch_of(cand) == h {
                    h = (h + 1) & 15;
                    continue;
                }
                return (cand, ca, cb);
            }
            let raw = curve.add(pt, r_pt[0]);
            let (cand, ca, cb, _) = canon_neg_flag(
                curve,
                raw,
                add_mod(a, r_a[0], curve.n),
                add_mod(b, r_b[0], curve.n),
            );
            (cand, ca, cb)
        };

        let a0 = rng.gen_range_inclusive(1, curve.n - 1);
        let b0 = rng.gen_range_inclusive(1, curve.n - 1);
        let p0 = curve.add(curve.mul(a0, curve.g), curve.mul(b0, q));
        let (p0, a0, b0, _) = canon_neg_flag(curve, p0, a0, b0);
        let (mut pt_t, mut at, mut bt) = (p0, a0, b0);
        let (mut pt_h, mut ah, mut bh) = (p0, a0, b0);

        for _ in 0..max_iter {
            (pt_t, at, bt) = step(pt_t, at, bt);
            (pt_h, ah, bh) = step(pt_h, ah, bh);
            (pt_h, ah, bh) = step(pt_h, ah, bh);
            total_steps += 3;
            if pt_t == pt_h {
                let db = sub_mod(bh, bt, curve.n);
                if db != 0 {
                    let da = sub_mod(at, ah, curve.n);
                    if let Some(inv_db) = inv_mod(db, curve.n) {
                        let k_rec = mul_mod(da, inv_db, curve.n);
                        if curve.mul(k_rec, curve.g) == q {
                            return (Some(k_rec), total_steps, attempt);
                        }
                    }
                }
                let db2 = add_mod(bt, bh, curve.n);
                if db2 != 0 {
                    let da2 = sub_mod(0, add_mod(at, ah, curve.n), curve.n);
                    if let Some(inv_db2) = inv_mod(db2, curve.n) {
                        let k_rec = mul_mod(da2, inv_db2, curve.n);
                        if curve.mul(k_rec, curve.g) == q {
                            return (Some(k_rec), total_steps, attempt);
                        }
                    }
                }
                break;
            }
        }
    }
    (None, total_steps, 32)
}

pub fn run_panel4(curves: &[Curve], seed_rho: u64) -> Panel4Result {
    let mut rng = SplitMix64::new(seed_rho);
    let cold_bits: [u32; 28] = [
        12, 12, 12, 12, 13, 13, 13, 13, 14, 14, 14, 14, 15, 15, 15, 15, 16, 16, 16, 16, 17, 17, 17,
        17, 18, 18, 18, 18,
    ];
    let mut rho_rows = Vec::with_capacity(curves.len());
    let mut total_trials = 0usize;
    let mut total_verified = 0usize;

    for (curve_idx, curve) in curves.iter().enumerate() {
        let mut step_sum = 0u64;
        let mut verified = 0usize;
        let mut restarts = 0usize;
        for _ in 0..4 {
            let k_true = rng.gen_range_inclusive(1, curve.n - 1);
            let q = curve.mul(k_true, curve.g);
            let (rec, steps, r_cnt) = pollard_rho_w16_neg(curve, q, &mut rng);
            total_trials += 1;
            step_sum += steps;
            restarts += r_cnt;
            if rec == Some(k_true) && curve.mul(rec.unwrap(), curve.g) == q {
                verified += 1;
                total_verified += 1;
            }
        }
        let mean_steps = (step_sum as f64) / 4.0;
        let mean_s = mean_steps / (curve.n as f64).sqrt();
        rho_rows.push(RhoCurveRow {
            curve_idx,
            bits: cold_bits[curve_idx],
            p: curve.p,
            n: curve.n,
            trials: 4,
            verified,
            mean_steps,
            mean_s_over_sqrt_n: mean_s,
            restarts,
        });
    }

    let xs: Vec<f64> = rho_rows.iter().map(|r| (r.n as f64).log2()).collect();
    let ys: Vec<f64> = rho_rows.iter().map(|r| r.mean_steps.log2()).collect();
    let (slope, _, r2) = ols_slope_r2(&xs, &ys);
    let mean_s = rho_rows.iter().map(|r| r.mean_s_over_sqrt_n).sum::<f64>()
        / (rho_rows.len() as f64);

    // O(1) RAM: 16 branch entries * (Point(16B) + a(8B) + b(8B)) + tortoise/hare(64B) = 576 B
    let rho_ram_bytes = 16 * 32 + 64;

    Panel4Result {
        rho_rows,
        total_rho_trials: total_trials,
        total_rho_verified: total_verified,
        rho_ols_slope: slope,
        rho_ols_r2: r2,
        rho_mean_s: mean_s,
        rho_ram_bytes,
    }
}
