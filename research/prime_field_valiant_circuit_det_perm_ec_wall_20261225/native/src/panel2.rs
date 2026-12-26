//! Panel 2 (Positive Control B): Exact O(log N) forward E(F_p) double-and-add &
//! Brier-Joye Montgomery-ladder SLP + O(1) Baur-Strassen / Mobius & F_p^+ circuit inversion.

use crate::ec::{generate_prime_order_curve, Curve, Point};
use crate::fp::{
    add_mod, c_inv, c_mul, c_sub, inv_mod, mul_mod, sub_mod, OpsCounter, SplitMix64,
};
use crate::stats::{ols_fit, OlsFit};

#[derive(Clone, Debug)]
pub struct Panel2CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub log2_order: f64,
    pub slp_trials: usize,
    pub slp_exact_matches: usize,
    pub daa_mean_ops30: f64,
    pub daa_mean_steps: f64,
    pub mont_mean_ops30: f64,
    pub mont_mean_steps: f64,
    pub mobius_trials: usize,
    pub mobius_recovered: usize,
    pub mobius_jacobian_exact: usize,
    pub mobius_inv_mean_ops30: f64,
    pub additive_trials: usize,
    pub additive_recovered: usize,
    pub additive_inv_mean_ops30: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub rows: Vec<Panel2CurveRow>,
    pub curves_count: usize,
    pub total_slp_trials: usize,
    pub total_slp_matches: usize,
    pub total_mobius_trials: usize,
    pub total_mobius_recovered: usize,
    pub total_mobius_jacobian_exact: usize,
    pub total_additive_trials: usize,
    pub total_additive_recovered: usize,
    pub daa_ols: OlsFit,
    pub mont_ols: OlsFit,
    pub mobius_inv_ols: OlsFit,
    pub additive_inv_ols: OlsFit,
}

/// Evaluate Mobius circuit y = (a*k + b)/(c*k + d) mod p with reverse-mode Baur-Strassen
/// gradient dy/dk, and invert algebraically in O(1) to recover k.
fn mobius_forward_ad_and_invert(
    k: u64,
    a: u64,
    b: u64,
    c: u64,
    d: u64,
    p: u64,
) -> (u64, u64, u64, u64, OpsCounter) {
    // Forward SLP: u = a*k + b, v = c*k + d, w = 1/v, y = u*w
    let u = add_mod(mul_mod(a, k, p), b, p);
    let v = add_mod(mul_mod(c, k, p), d, p);
    let w = inv_mod(v, p).expect("c*k + d != 0");
    let y = mul_mod(u, w, p);

    // Reverse-mode Baur-Strassen AD:
    // dy/du = w, dy/dw = u, dw/dv = -w^2, dy/dk = (dy/du)*a + (dy/dw)*(dw/dv)*c = a*w - u*w^2*c
    let w2 = mul_mod(w, w, p);
    let ad_grad = sub_mod(mul_mod(a, w, p), mul_mod(mul_mod(u, w2, p), c, p), p);
    // Analytic Jacobian: (a*d - b*c) / (c*k + d)^2
    let det = sub_mod(mul_mod(a, d, p), mul_mod(b, c, p), p);
    let analytic_grad = mul_mod(det, w2, p);

    // O(1) algebraic inversion: k = (d*y - b) / (a - c*y) mod p
    let mut inv_ops = OpsCounter::default();
    let dy = c_mul(d, y, p, &mut inv_ops);
    let num = c_sub(dy, b, p, &mut inv_ops);
    let cy = c_mul(c, y, p, &mut inv_ops);
    let den = c_sub(a, cy, p, &mut inv_ops);
    let inv_den = c_inv(den, p, &mut inv_ops).expect("a - c*y != 0 since det != 0");
    let k_rec = c_mul(num, inv_den, p, &mut inv_ops);

    (y, k_rec, ad_grad, analytic_grad, inv_ops)
}

pub fn run_panel2(
    curve_bits: &[u32],
    scalars_per_curve: usize,
    mobius_trials_per_prime: usize,
    seed_curves: u64,
    seed_scalars: u64,
    seed_mobius: u64,
) -> (Panel2Output, Vec<Curve>) {
    let mut rng_curves = SplitMix64::new(seed_curves);
    let mut rng_scalars = SplitMix64::new(seed_scalars);
    let mut rng_mobius = SplitMix64::new(seed_mobius);

    let mut curves = Vec::with_capacity(curve_bits.len());
    let mut rows = Vec::with_capacity(curve_bits.len());

    let mut total_slp_trials = 0usize;
    let mut total_slp_matches = 0usize;
    let mut total_mobius_trials = 0usize;
    let mut total_mobius_recovered = 0usize;
    let mut total_mobius_jacobian_exact = 0usize;
    let mut total_additive_trials = 0usize;
    let mut total_additive_recovered = 0usize;

    for &bits in curve_bits {
        let curve = generate_prime_order_curve(bits, &mut rng_curves);
        curves.push(curve);

        let mut slp_matches = 0usize;
        let mut daa_ops_sum = 0.0;
        let mut daa_steps_sum = 0.0;
        let mut mont_ops_sum = 0.0;
        let mut mont_steps_sum = 0.0;

        for t in 0..scalars_per_curve {
            let k = match t {
                0 => 1,
                1 => 2,
                2 => curve.order - 1,
                3 => (curve.order - 1) / 2,
                _ => 1 + rng_scalars.gen_range(curve.order - 1),
            };
            let (pt_daa, ops_daa, dbls, adds, _) = curve.scalar_mul_daa(k, curve.gen);
            let (x_mont, ops_mont, m_steps, _) = curve.scalar_mul_montgomery_xonly(k, curve.gen);
            if let Point::Affine { x: x_daa, .. } = pt_daa {
                if x_daa == x_mont && curve.is_on_curve(pt_daa) {
                    slp_matches += 1;
                }
            }
            daa_ops_sum += ops_daa.ops30() as f64;
            daa_steps_sum += (dbls + adds) as f64;
            mont_ops_sum += ops_mont.ops30() as f64;
            mont_steps_sum += m_steps as f64;
        }

        // Mobius rational circuit & F_p^+ additive circuit inversion positive controls
        let p = curve.p;
        let mut mobius_rec = 0usize;
        let mut mobius_jac = 0usize;
        let mut mobius_inv_ops_sum = 0.0;
        let mut add_rec = 0usize;
        let mut add_inv_ops_sum = 0.0;

        for _ in 0..mobius_trials_per_prime {
            // Sample invertible (a, b, c, d) with ad - bc != 0 and c*k + d != 0
            let (k, a, b, c, d) = loop {
                let k = 1 + rng_mobius.gen_range(p - 1);
                let a = 1 + rng_mobius.gen_range(p - 1);
                let b = rng_mobius.gen_range(p);
                let c = 1 + rng_mobius.gen_range(p - 1);
                let d = rng_mobius.gen_range(p);
                let det = sub_mod(mul_mod(a, d, p), mul_mod(b, c, p), p);
                let den = add_mod(mul_mod(c, k, p), d, p);
                if det != 0 && den != 0 {
                    break (k, a, b, c, d);
                }
            };
            let (_, k_rec, ad_grad, analytic_grad, inv_ops) =
                mobius_forward_ad_and_invert(k, a, b, c, d, p);
            if k_rec == k {
                mobius_rec += 1;
            }
            if ad_grad == analytic_grad {
                mobius_jac += 1;
            }
            mobius_inv_ops_sum += inv_ops.ops30() as f64;

            // Additive F_p^+ circuit y = k * g mod p -> O(1) inverse k = y * g^-1 mod p
            let g = 1 + rng_mobius.gen_range(p - 1);
            let k_add = 1 + rng_mobius.gen_range(p - 1);
            let y_add = mul_mod(k_add, g, p);
            let mut aops = OpsCounter::default();
            let inv_g = c_inv(g, p, &mut aops).unwrap();
            let k_add_rec = c_mul(y_add, inv_g, p, &mut aops);
            if k_add_rec == k_add {
                add_rec += 1;
            }
            add_inv_ops_sum += aops.ops30() as f64;
        }

        total_slp_trials += scalars_per_curve;
        total_slp_matches += slp_matches;
        total_mobius_trials += mobius_trials_per_prime;
        total_mobius_recovered += mobius_rec;
        total_mobius_jacobian_exact += mobius_jac;
        total_additive_trials += mobius_trials_per_prime;
        total_additive_recovered += add_rec;

        let spc = scalars_per_curve as f64;
        let mtp = mobius_trials_per_prime as f64;
        rows.push(Panel2CurveRow {
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            log2_order: (curve.order as f64).log2(),
            slp_trials: scalars_per_curve,
            slp_exact_matches: slp_matches,
            daa_mean_ops30: daa_ops_sum / spc,
            daa_mean_steps: daa_steps_sum / spc,
            mont_mean_ops30: mont_ops_sum / spc,
            mont_mean_steps: mont_steps_sum / spc,
            mobius_trials: mobius_trials_per_prime,
            mobius_recovered: mobius_rec,
            mobius_jacobian_exact: mobius_jac,
            mobius_inv_mean_ops30: mobius_inv_ops_sum / mtp,
            additive_trials: mobius_trials_per_prime,
            additive_recovered: add_rec,
            additive_inv_mean_ops30: add_inv_ops_sum / mtp,
        });
    }

    let xs: Vec<f64> = rows.iter().map(|r| r.log2_order).collect();
    let daa_ys: Vec<f64> = rows.iter().map(|r| r.daa_mean_ops30.log2()).collect();
    let mont_ys: Vec<f64> = rows.iter().map(|r| r.mont_mean_ops30.log2()).collect();
    let mob_ys: Vec<f64> = rows.iter().map(|r| r.mobius_inv_mean_ops30.log2()).collect();
    let add_ys: Vec<f64> = rows.iter().map(|r| r.additive_inv_mean_ops30.log2()).collect();

    let out = Panel2Output {
        curves_count: rows.len(),
        rows,
        total_slp_trials,
        total_slp_matches,
        total_mobius_trials,
        total_mobius_recovered,
        total_mobius_jacobian_exact,
        total_additive_trials,
        total_additive_recovered,
        daa_ols: ols_fit(&xs, &daa_ys),
        mont_ols: ols_fit(&xs, &mont_ys),
        mobius_inv_ols: ols_fit(&xs, &mob_ys),
        additive_inv_ols: ols_fit(&xs, &add_ys),
    };
    (out, curves)
}
