//! Panel 2 (Positive Control B):
//! Live quadratic Delta^1 (2-eval) and cubic Delta^2 (3-eval) F_p^+ map collapse
//! vs matched generic birthday walk across 24 primes (12..20b).

use crate::prng::{add_mod, gen_prime_bits, inv_mod, mul_mod, ols_slope_r2, sub_mod, SplitMix64};

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub prime_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub quad_recovered: bool,
    pub quad_evals: u64,
    pub cubic_recovered: bool,
    pub cubic_evals: u64,
    pub birthday_verified: usize,
    pub birthday_mean_steps: f64,
    pub quad_speedup: f64,
    pub cubic_speedup: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub rows: Vec<Panel2Row>,
    pub total_primes: usize,
    pub quad_recovered_count: usize,
    pub cubic_recovered_count: usize,
    pub birthday_total_trials: usize,
    pub birthday_verified_count: usize,
    pub ols_quad: f64,
    pub ols_cubic: f64,
    pub ols_birthday: f64,
    pub speedup_20b_quad: f64,
    pub speedup_20b_cubic: f64,
}

/// Generic W=16 Pollard-rho additive walk over (Z/pZ, +) finding k from target q = k * g mod p
/// without using algebraic differencing (pure O(sqrt(p)) birthday collision).
fn generic_birthday_walk_fp(p: u64, g: u64, target: u64, rng: &mut SplitMix64) -> (Option<u64>, u64) {
    let mut r_a = [0u64; 16];
    let mut r_b = [0u64; 16];
    let mut r_val = [0u64; 16];
    for w in 0..16 {
        r_a[w] = rng.gen_range_inclusive(1, p - 1);
        r_b[w] = rng.gen_range_inclusive(1, p - 1);
        r_val[w] = add_mod(mul_mod(r_a[w], g, p), mul_mod(r_b[w], target, p), p);
    }

    let step = |x: u64, a: u64, b: u64| -> (u64, u64, u64) {
        let h = ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> 60) as usize;
        (
            add_mod(x, r_val[h], p),
            add_mod(a, r_a[h], p),
            add_mod(b, r_b[h], p),
        )
    };

    let mut total_steps = 0u64;
    for _ in 0..16 {
        let a0 = rng.gen_range_inclusive(1, p - 1);
        let b0 = rng.gen_range_inclusive(1, p - 1);
        let x0 = add_mod(mul_mod(a0, g, p), mul_mod(b0, target, p), p);
        let (mut xt, mut at, mut bt) = (x0, a0, b0);
        let (mut xh, mut ah, mut bh) = (x0, a0, b0);
        let max_iter = 20 * ((p as f64).sqrt() as u64 + 32);
        for _ in 0..max_iter {
            (xt, at, bt) = step(xt, at, bt);
            (xh, ah, bh) = step(xh, ah, bh);
            (xh, ah, bh) = step(xh, ah, bh);
            total_steps += 3;
            if xt == xh {
                let db = sub_mod(bh, bt, p);
                if db != 0 {
                    let da = sub_mod(at, ah, p);
                    if let Some(inv_db) = inv_mod(db, p) {
                        let k_rec = mul_mod(da, inv_db, p);
                        if mul_mod(k_rec, g, p) == target {
                            return (Some(k_rec), total_steps);
                        }
                    }
                }
                break;
            }
        }
    }
    (None, total_steps)
}

pub fn run_panel2(seed_poly: u64, seed_walk: u64) -> Panel2Result {
    let mut rng_p = SplitMix64::new(seed_poly);
    let mut rng_w = SplitMix64::new(seed_walk);
    let prime_bits: [u32; 24] = [
        12, 12, 12, 13, 13, 13, 14, 14, 14, 15, 15, 15, 16, 16, 16, 17, 17, 17, 18, 18, 19, 19, 20,
        20,
    ];

    let mut used_primes = Vec::new();
    let mut rows = Vec::with_capacity(24);
    let mut quad_recovered_count = 0usize;
    let mut cubic_recovered_count = 0usize;
    let mut birthday_total_trials = 0usize;
    let mut birthday_verified_count = 0usize;

    for (prime_idx, &bits) in prime_bits.iter().enumerate() {
        let p = gen_prime_bits(&mut rng_p, bits, &used_primes);
        used_primes.push(p);

        // Quadratic: f(k) = a*k^2 + b*k + c mod p
        let qa = rng_p.gen_range_inclusive(1, p - 1);
        let qb = rng_p.gen_range(p);
        let qc = rng_p.gen_range(p);
        let qk = rng_p.gen_range_inclusive(1, p - 1);
        let eval_q = |x: u64| {
            let x2 = mul_mod(x, x, p);
            add_mod(add_mod(mul_mod(qa, x2, p), mul_mod(qb, x, p), p), qc, p)
        };
        // Exact 2-evaluation Delta^1 recovery: f(k+1) - f(k) = 2*a*k + (a + b) mod p
        let y0 = eval_q(qk);
        let y1 = eval_q(add_mod(qk, 1, p));
        let d1 = sub_mod(y1, y0, p);
        let qk_rec = mul_mod(
            sub_mod(d1, add_mod(qa, qb, p), p),
            inv_mod(mul_mod(2, qa, p), p).unwrap(),
            p,
        );
        let quad_ok = qk_rec == qk;
        if quad_ok {
            quad_recovered_count += 1;
        }

        // Cubic: g(k) = a*k^3 + b*k^2 + c*k + d mod p
        let ca = rng_p.gen_range_inclusive(1, p - 1);
        let cb = rng_p.gen_range(p);
        let cc = rng_p.gen_range(p);
        let cd = rng_p.gen_range(p);
        let ck = rng_p.gen_range_inclusive(1, p - 1);
        let eval_c = |x: u64| {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            add_mod(
                add_mod(mul_mod(ca, x3, p), mul_mod(cb, x2, p), p),
                add_mod(mul_mod(cc, x, p), cd, p),
                p,
            )
        };
        // Exact 3-evaluation Delta^2 recovery: g(k+2) - 2g(k+1) + g(k) = 6*a*k + (6a + 2b) mod p
        let g0 = eval_c(ck);
        let g1 = eval_c(add_mod(ck, 1, p));
        let g2 = eval_c(add_mod(ck, 2, p));
        let d2 = add_mod(sub_mod(g2, mul_mod(2, g1, p), p), g0, p);
        let c_const = add_mod(mul_mod(6, ca, p), mul_mod(2, cb, p), p);
        let ck_rec = mul_mod(
            sub_mod(d2, c_const, p),
            inv_mod(mul_mod(6, ca, p), p).unwrap(),
            p,
        );
        let cubic_ok = ck_rec == ck;
        if cubic_ok {
            cubic_recovered_count += 1;
        }

        // Matched generic birthday walk (4 replicates per prime)
        let mut step_sum = 0u64;
        let mut b_ver = 0usize;
        for _ in 0..4 {
            let g_gen = rng_w.gen_range_inclusive(1, p - 1);
            let k_true = rng_w.gen_range_inclusive(1, p - 1);
            let target = mul_mod(k_true, g_gen, p);
            let (rec, steps) = generic_birthday_walk_fp(p, g_gen, target, &mut rng_w);
            birthday_total_trials += 1;
            if rec == Some(k_true) {
                b_ver += 1;
                birthday_verified_count += 1;
            }
            step_sum += steps;
        }
        let mean_steps = (step_sum as f64) / 4.0;
        let quad_speedup = mean_steps / 2.0;
        let cubic_speedup = mean_steps / 3.0;

        rows.push(Panel2Row {
            prime_idx,
            bits,
            p,
            quad_recovered: quad_ok,
            quad_evals: 2,
            cubic_recovered: cubic_ok,
            cubic_evals: 3,
            birthday_verified: b_ver,
            birthday_mean_steps: mean_steps,
            quad_speedup,
            cubic_speedup,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| (r.p as f64).log2()).collect();
    let ys_q: Vec<f64> = rows.iter().map(|r| (r.quad_evals as f64).log2()).collect();
    let ys_c: Vec<f64> = rows.iter().map(|r| (r.cubic_evals as f64).log2()).collect();
    let ys_b: Vec<f64> = rows.iter().map(|r| r.birthday_mean_steps.log2()).collect();

    let (ols_quad, _, _) = ols_slope_r2(&xs, &ys_q);
    let (ols_cubic, _, _) = ols_slope_r2(&xs, &ys_c);
    let (ols_birthday, _, _) = ols_slope_r2(&xs, &ys_b);

    let rows_20b: Vec<&Panel2Row> = rows.iter().filter(|r| r.bits == 20).collect();
    let speedup_20b_quad =
        rows_20b.iter().map(|r| r.quad_speedup).sum::<f64>() / (rows_20b.len() as f64);
    let speedup_20b_cubic =
        rows_20b.iter().map(|r| r.cubic_speedup).sum::<f64>() / (rows_20b.len() as f64);

    Panel2Result {
        total_primes: rows.len(),
        rows,
        quad_recovered_count,
        cubic_recovered_count,
        birthday_total_trials,
        birthday_verified_count,
        ols_quad,
        ols_cubic,
        ols_birthday,
        speedup_20b_quad,
        speedup_20b_cubic,
    }
}
