#![forbid(unsafe_code)]

pub mod bigint;
pub mod ec;
pub mod infra;

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub se_slope: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.7062,
        2 => 4.3027,
        3 => 3.1824,
        4 => 2.7764,
        5 => 2.5706,
        6 => 2.4469,
        7 => 2.3646,
        8 => 2.3060,
        9 => 2.2622,
        10 => 2.2281,
        11 => 2.2010,
        12 => 2.1788,
        13 => 2.1604,
        14 => 2.1448,
        15 => 2.1314,
        16 => 2.1199,
        17 => 2.1098,
        18 => 2.1009,
        19 => 2.0930,
        20 => 2.0860,
        21 => 2.0796,
        22 => 2.0739,
        23 => 2.0687,
        24 => 2.0639,
        25 => 2.0595,
        26 => 2.0555,
        27..=30 => 2.0452,
        31..=60 => 2.0003,
        _ => 1.9600,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len();
    assert!(n >= 3);
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = xs[i] - mx;
        let dy = ys[i] - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for i in 0..n {
        let res = ys[i] - (intercept + slope * xs[i]);
        sse += res * res;
    }
    let r2 = if syy > 0.0 { 1.0 - sse / syy } else { 1.0 };
    let df = n - 2;
    let se_slope = (sse / (df as f64) / sxx).sqrt();
    let t = t_crit_95(df);
    OlsFit {
        slope,
        intercept,
        r2,
        se_slope,
        ci95_lo: slope - t * se_slope,
        ci95_hi: slope + t * se_slope,
        n,
    }
}

#[cfg(test)]
mod tests {
    use crate::bigint::BigInt;
    use crate::ec::{
        probe_ec_smooth_x_ic, probe_panel3_curve, sample_cold_curve, solve_ec_pollard_rho_w16_neg,
        FieldCounters, RhoPartition,
    };
    use crate::infra::{
        compose_reduce, disc_of, is_reduced, solve_infra_bsgs, solve_infra_ic, walk_pell_cycle,
        InfraExp, SplitMix64,
    };

    #[test]
    fn test_bigint_basic_and_div() {
        let a = BigInt::from_i64(1_000_000_007).mul(&BigInt::from_i64(998_244_353));
        let b = BigInt::from_i64(123_456_789);
        let (q, r) = a.div_rem_euclid(&b);
        assert_eq!(q.mul(&b).add(&r), a);
        assert!(!r.is_neg() && r < b);
        let neg_a = a.neg();
        let (qn, rn) = neg_a.div_rem_euclid(&b);
        assert_eq!(qn.mul(&b).add(&rn), neg_a);
        assert!(!rn.is_neg() && rn < b);
    }

    #[test]
    fn test_pell_cycle_small_discriminants() {
        for &d in &[3u64, 7, 11, 19, 23, 31, 43, 67, 103, 199] {
            let res = walk_pell_cycle(d, 50_000);
            assert!(res.pell_verified, "Pell failed for D={d}");
            assert!(
                res.r_abs_err < 1e-9,
                "Regulator err {} too large for D={d}",
                res.r_abs_err
            );
            assert!(res.all_reduced_norm_compressed);
            assert!(res.all_steps_strictly_monotone);
        }
    }

    #[test]
    fn test_compose_reduce_exact_distance_additivity() {
        let d = 199u64;
        let delta = (d * 4) as i64;
        let s = crate::infra::isqrt_u64(delta as u64) as i64;
        let sqrt_d = (delta as f64).sqrt();
        let cyc = walk_pell_cycle(d, 50_000);
        let mut rng = SplitMix64::new(42);
        let ln_d = (delta as f64).ln();
        for _ in 0..50 {
            let i = rng.gen_range(cyc.forms.len() as u64) as usize;
            let j = rng.gen_range(cyc.forms.len() as u64) as usize;
            let (f1, d1) = cyc.forms[i];
            let (f2, d2) = cyc.forms[j];
            let (prod, dd, _, g) = compose_reduce(&f1, &f2, delta, s, sqrt_d, 1024);
            assert!(is_reduced(&prod, s));
            assert_eq!(disc_of(&prod), delta as i128);
            assert!(g >= 1);
            assert!(dd.abs() <= ln_d + 1.0);
            let true_d = cyc
                .forms
                .iter()
                .find(|(f, _)| *f == prod)
                .map(|(_, d)| *d)
                .expect("product must be in principal cycle");
            let pred_d = (d1 + d2 + dd).rem_euclid(cyc.r_cycle);
            let mut err = (true_d - pred_d).abs();
            if err > cyc.r_cycle / 2.0 {
                err = (cyc.r_cycle - err).abs();
            }
            assert!(err < 1e-8, "distance err={err}");
        }
    }

    #[test]
    fn test_infra_ic_vs_bsgs_exact_recovery() {
        let mut rng = SplitMix64::new(987654321);
        for &d in &[1019u64, 8191, 65539] {
            let delta = (d * 4) as i64;
            let exp = InfraExp::new(delta, 1e6, 1024);
            let (target, _, _, _) = exp.jump_near(150.0 + (rng.gen_range(200) as f64), None);
            let ic = solve_infra_ic(d, target, 14, 6, 200_000, 1024, &mut rng);
            assert!(ic.regulator_verified, "IC regulator failed for D={d}");
            assert!(ic.target_verified, "IC target failed for D={d}");
            let bsgs = solve_infra_bsgs(d, target, 200_000, 1024);
            assert!(bsgs.target_verified, "BSGS target failed for D={d}");
        }
    }

    #[test]
    fn test_cold_ec_rho_and_probes() {
        let mut rng = SplitMix64::new(20261225);
        let mut used = Vec::new();
        let curve = sample_cold_curve(&mut rng, 13, &mut used);
        let mut c = FieldCounters::default();
        let k = 1 + rng.gen_range(curve.order - 1);
        let q = curve.scalar_mul(k, curve.gen, &mut c);
        let r1 = solve_ec_pollard_rho_w16_neg(&curve, q, RhoPartition::Bitwise, 111);
        assert!(r1.verified && r1.recovered_k == k);
        let r2 = solve_ec_pollard_rho_w16_neg(&curve, q, RhoPartition::Cfrac { depth: 4 }, 222);
        assert!(r2.verified && r2.recovered_k == k && r2.cfrac_divs > 0);
        let p3 = probe_panel3_curve(&curve, 200, 200, 4, &mut rng);
        assert_eq!(p3.exact_int_mult_hits, 0);
        let p4 = probe_ec_smooth_x_ic(&curve, q, 47, 6, &mut rng);
        assert!(!p4.recovered);
    }
}
