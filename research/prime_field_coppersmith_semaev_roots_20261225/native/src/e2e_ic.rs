//! Panel 2B: Verified End-to-End `14..20b` `S_3^sym` index calculus (using an idealized 1-op
//! small-root oracle lower bound + exact modular Gaussian elimination + `[x_rec]P == Q`
//! verification) compared against matched `W = 16` cycle-free Pollard rho.

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{mod_add, mod_inv, mod_mul, mod_sub, Curve, Point};
use crate::poly_fq::SplitMix64;

#[derive(Clone, Debug)]
pub struct IcE2eResult {
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub delta: f64,
    pub x_bound: u64,
    pub fb_size: usize,
    pub relations_used: usize,
    pub first_cycle_calls: u64,
    pub oracle_calls: u64,
    pub verified: bool,
    pub wall_us: u64,
}

/// Incremental Gaussian elimination mod prime `n` with `num_vars = fb_size + 1` columns
/// where the LAST column (`fb_size`) is `log_P(Q)` and column `fb_size + 1` is RHS.
/// The instant a row reduces to `[0, ..., 0, coeff_q != 0 | rhs]`, we immediately extract `log_P(Q)`!
struct IncrementalElim {
    n: u64,
    ncols: usize, // fb_size + 1
    pivots: Vec<Option<Vec<u64>>>,
}

impl IncrementalElim {
    fn new(n: u64, fb_size: usize) -> Self {
        let ncols = fb_size + 1;
        Self {
            n,
            ncols,
            pivots: vec![None; ncols],
        }
    }

    /// Insert relation row (length `ncols + 1`, last entry is RHS).
    /// Returns `Some(log_q)` as soon as `log_P(Q)` is uniquely determined.
    fn insert(&mut self, mut row: Vec<u64>) -> Option<u64> {
        let n = self.n;
        let q_col = self.ncols - 1;
        for c in 0..self.ncols {
            let val = row[c];
            if val == 0 {
                continue;
            }
            if let Some(ref piv_row) = self.pivots[c] {
                for j in c..=self.ncols {
                    let sub_v = mod_mul(val, piv_row[j], n);
                    row[j] = mod_sub(row[j], sub_v, n);
                }
            } else {
                let inv = mod_inv(val, n)?;
                for cell in &mut row[c..=self.ncols] {
                    *cell = mod_mul(*cell, inv, n);
                }
                if c == q_col {
                    return Some(row[self.ncols]);
                }
                self.pivots[c] = Some(row);
                return None;
            }
        }
        None
    }
}

/// Run genuine end-to-end `m = 2` index calculus on `E(F_p)` with factor base
/// `B = { P : 1 <= x(P) <= floor(p^delta), y(P) <= (p-1)/2 }`, using an idealized 1-op
/// small-root oracle (strict lower bound on ANY Coppersmith / algebraic `S_3` solver at radius `delta`).
pub fn solve_ic_e2e_ideal_oracle(
    curve: &Curve,
    q_target: Point,
    delta: f64,
    rng: &mut SplitMix64,
) -> IcE2eResult {
    let t0 = Instant::now();
    let p = curve.p;
    let n = curve.order;
    let p_gen = curve.generator;
    let x_bound = ((p as f64).powf(delta).floor() as u64).max(6);

    // Build canonical factor base B with y <= (p-1)/2
    let mut fb: Vec<Point> = Vec::new();
    for x in 1..=x_bound {
        if let Some(pt) = curve.lift_x(x) {
            fb.push(pt);
        }
    }
    let fb_size = fb.len();
    assert!(fb_size >= 2, "factor base must have at least 2 points");

    // Precompute exact 1-op S_3 small-root oracle table: x(R) -> (i, j, sign_i, sign_j, y_R)
    // representing R = sign_i * P_i + sign_j * P_j with i <= j.
    let mut oracle: HashMap<u64, (usize, usize, i8, i8, u64)> =
        HashMap::with_capacity(fb_size * fb_size + 16);
    for i in 0..fb_size {
        for j in i..fb_size {
            if let Point::Affine(rx, ry) = curve.add(fb[i], fb[j]) {
                oracle.entry(rx).or_insert((i, j, 1, 1, ry));
            }
            if i != j {
                if let Point::Affine(rx, ry) = curve.add(fb[i], curve.neg(fb[j])) {
                    oracle.entry(rx).or_insert((i, j, 1, -1, ry));
                }
            }
        }
    }

    let mut elim = IncrementalElim::new(n, fb_size);
    let mut oracle_calls = 0u64;
    let mut relations_used = 0usize;
    let max_calls = (10 * p).max(500_000);

    // Incremental random walk: pick random step S = [da]P + [db]Q, walk Q_r = Q_{r-1} + S
    // so each trial is 1 curve addition (and independent uniformly distributed in E(F_p)).
    let mut cur_a = 1 + rng.next_range(n - 1);
    let mut cur_b = 1 + rng.next_range(n - 1);
    let mut cur_pt = curve.add(curve.mul(p_gen, cur_a), curve.mul(q_target, cur_b));

    // Use 8 precomputed random steps to prevent short-step bias
    let mut steps = Vec::with_capacity(8);
    for _ in 0..8 {
        let sa = 1 + rng.next_range(n - 1);
        let sb = 1 + rng.next_range(n - 1);
        let sp = curve.add(curve.mul(p_gen, sa), curve.mul(q_target, sb));
        steps.push((sa, sb, sp));
    }

    let mut recovered_k: Option<u64> = None;
    let mut first_cycle_calls = 0u64;
    let target_rels = fb_size;
    while oracle_calls < max_calls {
        oracle_calls += 1;
        if let Point::Affine(qx, qy) = cur_pt {
            if let Some(&(i, j, si, sj, ry)) = oracle.get(&qx) {
                // Q_r = sign_flip * (si * P_i + sj * P_j)
                let flip: i8 = if qy == ry { 1 } else { -1 };
                let ci = (flip * si) as i64;
                let cj = (flip * sj) as i64;

                // Relation: ci * log(P_i) + cj * log(P_j) - cur_b * log(Q) = cur_a (mod n)
                let mut row = vec![0u64; fb_size + 2];
                let ci_mod = if ci >= 0 {
                    (ci as u64) % n
                } else {
                    n - ((-ci) as u64 % n)
                };
                let cj_mod = if cj >= 0 {
                    (cj as u64) % n
                } else {
                    n - ((-cj) as u64 % n)
                };
                row[i] = mod_add(row[i], ci_mod, n);
                row[j] = mod_add(row[j], cj_mod, n);
                row[fb_size] = mod_sub(0, cur_b, n);
                row[fb_size + 1] = cur_a;
                relations_used += 1;

                if recovered_k.is_none() {
                    if let Some(k_cand) = elim.insert(row) {
                        if curve.mul(p_gen, k_cand) == q_target {
                            recovered_k = Some(k_cand);
                            first_cycle_calls = oracle_calls;
                        }
                    }
                }
                if recovered_k.is_some() && relations_used >= target_rels {
                    break;
                }
            }
        }
        let idx = (rng.next_u64() & 7) as usize;
        let (sa, sb, sp) = steps[idx];
        cur_a = mod_add(cur_a, sa, n);
        cur_b = mod_add(cur_b, sb, n);
        cur_pt = curve.add(cur_pt, sp);
    }

    IcE2eResult {
        bits: curve.bits,
        p,
        order: n,
        delta,
        x_bound,
        fb_size,
        relations_used,
        first_cycle_calls,
        oracle_calls,
        verified: recovered_k.is_some(),
        wall_us: t0.elapsed().as_micros() as u64,
    }
}

/// Ordinary least squares linear regression `y = intercept + slope * x`.
pub fn ols_slope_intercept(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    if xs.len() < 2 {
        return (0.0, 0.0);
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ec::generate_prime_order_curve;

    #[test]
    fn e2e_ic_verifies_exact_dlog() {
        let mut rng = SplitMix64::new(909);
        let curve = generate_prime_order_curve(14, false, &mut rng);
        let secret = 4321 % curve.order;
        let q = curve.mul(curve.generator, secret);
        let res = solve_ic_e2e_ideal_oracle(&curve, q, 0.30, &mut rng);
        assert!(res.verified, "E2E S_3 IC must verify [x_rec]P == Q");
        assert!(res.oracle_calls > 0);
    }
}
