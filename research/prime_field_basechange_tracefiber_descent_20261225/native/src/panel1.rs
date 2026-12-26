#![forbid(unsafe_code)]

use crate::curve::{generate_prime_order_curve, CurveFp, PtFp, PtFp2, PtFp3};
use crate::field::OpCounter;
use crate::prng::{SeedsConfig, SplitMix64};
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct Panel1CurveResult {
    pub idx: usize,
    pub family: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_n: u64,
    pub trace_t: i64,
    pub fp2_d: u64,
    pub fp3_c0: u64,
    pub t2_order_formula: u128,
    pub t2_order_twist_count: u64,
    pub t3_order_formula: u128,
    pub f2_id_points: usize,
    pub f2_id_pass: usize,
    pub f3_id_points: usize,
    pub f3_id_pass: usize,
    pub f2_m2_tuples: usize,
    pub f2_m2_checks: usize,
    pub f2_m2_true_true: usize,
    pub f2_m2_false_false: usize,
    pub f2_m2_counterexamples: usize,
    pub f2_m3_tuples: usize,
    pub f2_m3_checks: usize,
    pub f2_m3_true_true: usize,
    pub f2_m3_false_false: usize,
    pub f2_m3_counterexamples: usize,
    pub f3_m2_tuples: usize,
    pub f3_m2_checks: usize,
    pub f3_m2_true_true: usize,
    pub f3_m2_false_false: usize,
    pub f3_m2_counterexamples: usize,
    pub f3_m3_tuples: usize,
    pub f3_m3_checks: usize,
    pub f3_m3_true_true: usize,
    pub f3_m3_false_false: usize,
    pub f3_m3_counterexamples: usize,
    pub f2_line_raw_len: usize,
    pub f2_line_distinct_tr_x: usize,
    pub f3_line_raw_len: usize,
    pub f3_line_distinct_tr_x: usize,
    pub yield_fb_size: usize,
    pub yield_targets: usize,
    pub yield_proj_tr2: u64,
    pub yield_proj_tr3: u64,
    pub yield_fp_interval: u64,
    pub yield_fp_random: u64,
}

#[derive(Clone, Debug)]
pub struct Panel1Output {
    pub curves: Vec<CurveFp>,
    pub rows: Vec<Panel1CurveResult>,
    pub total_curves: usize,
    pub total_id_points: usize,
    pub total_id_failures: usize,
    pub twist_order_matches: usize,
    pub total_conservation_tuples: usize,
    pub total_conservation_checks: usize,
    pub total_conservation_true_true: usize,
    pub total_conservation_false_false: usize,
    pub total_conservation_counterexamples: usize,
    pub total_yield_proj_tr2: u64,
    pub total_yield_proj_tr3: u64,
    pub total_yield_fp_interval: u64,
    pub total_yield_fp_random: u64,
    pub z_tr2_vs_interval: f64,
    pub z_tr2_vs_random: f64,
    pub z_tr3_vs_interval: f64,
    pub z_tr3_vs_random: f64,
}

fn poisson_z(c1: u64, c2: u64) -> f64 {
    let denom = ((c1 + c2) as f64).sqrt();
    if denom == 0.0 {
        0.0
    } else {
        ((c1 as f64) - (c2 as f64)) / denom
    }
}

/// Count exact m=2 relations (unordered pairs i <= j, +-P_i +- P_j = T_s) over `targets`.
fn count_m2_relations_fp(curve: &CurveFp, fb: &[PtFp], targets: &[PtFp]) -> u64 {
    let mut c = OpCounter::default();
    let mut target_mult: HashMap<u64, u64> = HashMap::with_capacity(targets.len() * 2);
    for &t in targets {
        if let PtFp::Aff(x, _) = t {
            *target_mult.entry(x).or_insert(0) += 1;
        }
    }
    let mut hits = 0u64;
    let b = fb.len();
    for i in 0..b {
        // i == j: 2*P_i
        if let PtFp::Aff(x, _) = curve.add_fp(fb[i], fb[i], &mut c) {
            if let Some(&m) = target_mult.get(&x) {
                hits += m;
            }
        }
        for j in (i + 1)..b {
            if let PtFp::Aff(x, _) = curve.add_fp(fb[i], fb[j], &mut c) {
                if let Some(&m) = target_mult.get(&x) {
                    hits += m;
                }
            }
            let neg_j = curve.neg_fp(fb[j]);
            if let PtFp::Aff(x, _) = curve.add_fp(fb[i], neg_j, &mut c) {
                if let Some(&m) = target_mult.get(&x) {
                    hits += m;
                }
            }
        }
    }
    hits
}

/// Build an E(F_p) factor base of exact size `target_size` by projecting an F_{p^2} line base
/// (skipping trace=Inf or duplicate trace x-coordinates).
fn projected_tr2_fb(curve: &CurveFp, c_line: u64, target_size: usize) -> Vec<PtFp> {
    let mut out = Vec::with_capacity(target_size);
    let mut seen = HashSet::with_capacity(target_size * 2);
    let mut d = OpCounter::default();
    let half = (curve.p - 1) / 2;
    for t in 1..=half {
        let x = [c_line % curve.p, t];
        let x2 = curve.fp2.sqr(x, &mut d);
        let x3 = curve.fp2.mul(x2, x, &mut d);
        let ax = curve.fp2.mul(curve.fp2.embed_fp(curve.a), x, &mut d);
        let rhs = curve.fp2.add(
            curve.fp2.add(x3, ax, &mut d),
            curve.fp2.embed_fp(curve.b),
            &mut d,
        );
        if let Some(y) = curve.fp2.sqrt(rhs) {
            let pt = PtFp2::Aff(x, curve.fp2.canonical_sign(y));
            let tr = curve.trace2(pt, &mut d);
            if let Some(PtFp::Aff(tx, ty)) = curve.down_fp2_to_fp(tr) {
                if seen.insert(tx) {
                    let yc = if ty <= half { ty } else { curve.p - ty };
                    out.push(PtFp::Aff(tx, yc));
                    if out.len() >= target_size {
                        break;
                    }
                }
            }
        }
    }
    out
}

/// Build an E(F_p) factor base of exact size `target_size` by projecting an F_{p^3} line base.
fn projected_tr3_fb(curve: &CurveFp, c_line: u64, target_size: usize) -> Vec<PtFp> {
    let mut out = Vec::with_capacity(target_size);
    let mut seen = HashSet::with_capacity(target_size * 2);
    let mut d = OpCounter::default();
    let half = (curve.p - 1) / 2;
    for t in 1..curve.p {
        let x = [c_line % curve.p, t, 0];
        let x2 = curve.fp3.sqr(x, &mut d);
        let x3 = curve.fp3.mul(x2, x, &mut d);
        let ax = curve.fp3.mul(curve.fp3.embed_fp(curve.a), x, &mut d);
        let rhs = curve.fp3.add(
            curve.fp3.add(x3, ax, &mut d),
            curve.fp3.embed_fp(curve.b),
            &mut d,
        );
        if let Some(y) = curve.fp3.sqrt(rhs) {
            let pt = PtFp3::Aff(x, curve.fp3.canonical_sign(y));
            let tr = curve.trace3(pt, &mut d);
            if let Some(PtFp::Aff(tx, ty)) = curve.down_fp3_to_fp(tr) {
                if seen.insert(tx) {
                    let yc = if ty <= half { ty } else { curve.p - ty };
                    out.push(PtFp::Aff(tx, yc));
                    if out.len() >= target_size {
                        break;
                    }
                }
            }
        }
    }
    out
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Output {
    let mut rng_gen = SplitMix64::new(cfg.stream_curve_gen_generic);
    let mut rng_j0 = SplitMix64::new(cfg.stream_curve_gen_j0);
    let mut used_primes = HashSet::new();

    let mut curves = Vec::new();
    for &b in &cfg.schedule_generic {
        curves.push(generate_prime_order_curve(b, false, &mut rng_gen, &mut used_primes));
    }
    for &b in &cfg.schedule_j0 {
        curves.push(generate_prime_order_curve(b, true, &mut rng_j0, &mut used_primes));
    }
    // Sort deterministically by (bits, family, p)
    curves.sort_by_key(|c| (c.bits, c.family, c.p));

    let mut rng_id = SplitMix64::new(cfg.stream_trace_id_points);
    let mut rng_fb = SplitMix64::new(cfg.stream_conservation_line_fb);
    let mut rng_trip = SplitMix64::new(cfg.stream_conservation_triples);
    let mut rng_tgt = SplitMix64::new(cfg.stream_conservation_targets);
    let mut rng_yfb = SplitMix64::new(cfg.stream_yield_random_fb);
    let mut rng_ytgt = SplitMix64::new(cfg.stream_yield_targets);

    let mut rows = Vec::with_capacity(curves.len());
    let mut total_id_points = 0usize;
    let mut total_id_failures = 0usize;
    let mut twist_order_matches = 0usize;
    let mut total_conservation_tuples = 0usize;
    let mut total_conservation_checks = 0usize;
    let mut total_conservation_true_true = 0usize;
    let mut total_conservation_false_false = 0usize;
    let mut total_conservation_counterexamples = 0usize;
    let mut total_yield_proj_tr2 = 0u64;
    let mut total_yield_proj_tr3 = 0u64;
    let mut total_yield_fp_interval = 0u64;
    let mut total_yield_fp_random = 0u64;

    let mut op = OpCounter::default();

    for (idx, curve) in curves.iter().enumerate() {
        let t2_ord = curve.t2_order();
        let t2_twist = curve.count_twist_exact();
        let t3_ord = curve.t3_order();
        if t2_ord == t2_twist as u128 {
            twist_order_matches += 1;
        }

        // 1. Exact trace-homomorphism & order identities across random extension points
        let n_pts = cfg.trace_id_random_points_per_curve;
        let mut f2_pass = 0usize;
        let mut prev_r2 = curve.random_point_fp2(&mut rng_id);
        let mut prev_tr2 = curve.trace2(prev_r2, &mut op);
        for _ in 0..n_pts {
            let r = curve.random_point_fp2(&mut rng_id);
            let tr = curve.trace2(r, &mut op);
            let tr_fp = curve.down_fp2_to_fp(tr);
            let ok_in_fp = tr_fp.is_some_and(|pt| curve.is_on_curve_fp(pt));

            // Homomorphism: Tr_2(r + prev) == Tr_2(r) + Tr_2(prev)
            let sum = curve.add_fp2(r, prev_r2, &mut op);
            let tr_sum = curve.trace2(sum, &mut op);
            let sum_tr = curve.add_fp2(tr, prev_tr2, &mut op);
            let ok_hom = tr_sum == sum_tr;

            // Fixed-point scaling on base point P = [k]G: Tr_2(P) == [2]P
            let k = 1 + rng_id.next_range(curve.order_n - 1);
            let p_base = curve.mul_fp(k, curve.gen, &mut op);
            let tr_p = curve.trace2(curve.lift_fp_to_fp2(p_base), &mut op);
            let two_p = curve.lift_fp_to_fp2(curve.add_fp(p_base, p_base, &mut op));
            let ok_fix = tr_p == two_p;

            // Trace-zero kernel & exact Lagrange order: Z = R - pi(R) => Tr_2(Z)=O & [|T_2|]Z=O
            let pi_r = curve.frobenius_fp2(r);
            let z = curve.add_fp2(r, curve.neg_fp2(pi_r), &mut op);
            let ok_ker = curve.trace2(z, &mut op) == PtFp2::Inf
                && curve.mul_fp2(t2_ord, z, &mut op) == PtFp2::Inf;

            if ok_in_fp && ok_hom && ok_fix && ok_ker {
                f2_pass += 1;
            }
            prev_r2 = r;
            prev_tr2 = tr;
        }

        let mut f3_pass = 0usize;
        let mut prev_r3 = curve.random_point_fp3(&mut rng_id);
        let mut prev_tr3 = curve.trace3(prev_r3, &mut op);
        for _ in 0..n_pts {
            let r = curve.random_point_fp3(&mut rng_id);
            let tr = curve.trace3(r, &mut op);
            let tr_fp = curve.down_fp3_to_fp(tr);
            let ok_in_fp = tr_fp.is_some_and(|pt| curve.is_on_curve_fp(pt));

            let sum = curve.add_fp3(r, prev_r3, &mut op);
            let tr_sum = curve.trace3(sum, &mut op);
            let sum_tr = curve.add_fp3(tr, prev_tr3, &mut op);
            let ok_hom = tr_sum == sum_tr;

            let k = 1 + rng_id.next_range(curve.order_n - 1);
            let p_base = curve.mul_fp(k, curve.gen, &mut op);
            let tr_p = curve.trace3(curve.lift_fp_to_fp3(p_base), &mut op);
            let three_p = curve.lift_fp_to_fp3(curve.mul_fp(3, p_base, &mut op));
            let ok_fix = tr_p == three_p;

            let pi_r = curve.frobenius_fp3(r, &mut op);
            let z = curve.add_fp3(r, curve.neg_fp3(pi_r), &mut op);
            let ok_ker = curve.trace3(z, &mut op) == PtFp3::Inf
                && curve.mul_fp3(t3_ord, z, &mut op) == PtFp3::Inf;

            if ok_in_fp && ok_hom && ok_fix && ok_ker {
                f3_pass += 1;
            }
            prev_r3 = r;
            prev_tr3 = tr;
        }
        total_id_points += 2 * n_pts;
        total_id_failures += (n_pts - f2_pass) + (n_pts - f3_pass);

        // 2. Two-way trace-fiber conservation across m=2 and m=3 line-base tuples
        let c_line = 1 + rng_fb.next_range(curve.p - 1);
        let fb2 = curve.line_fb_fp2(c_line, cfg.conservation_fb_size);
        let fb3 = curve.line_fb_fp3(c_line, cfg.conservation_fb_size);
        let tr_fb2: Vec<PtFp> = fb2
            .iter()
            .map(|&(_, r)| {
                curve
                    .down_fp2_to_fp(curve.trace2(r, &mut op))
                    .expect("trace2 must lie in E(F_p)")
            })
            .collect();
        let tr_fb3: Vec<PtFp> = fb3
            .iter()
            .map(|&(_, r)| {
                curve
                    .down_fp3_to_fp(curve.trace3(r, &mut op))
                    .expect("trace3 must lie in E(F_p)")
            })
            .collect();

        let distinct_tr2: HashSet<u64> = tr_fb2
            .iter()
            .filter_map(|pt| match *pt {
                PtFp::Aff(x, _) => Some(x),
                PtFp::Inf => None,
            })
            .collect();
        let distinct_tr3: HashSet<u64> = tr_fb3
            .iter()
            .filter_map(|pt| match *pt {
                PtFp::Aff(x, _) => Some(x),
                PtFp::Inf => None,
            })
            .collect();

        let inv2_n = crate::field::mod_inv(2, curve.order_n).unwrap();
        let inv3_n = crate::field::mod_inv(3, curve.order_n).unwrap();

        // Build targets for F_{p^2} m=2 and m=3 (planted-hit + random)
        let mut f2_m2_pairs = Vec::with_capacity(fb2.len() * (fb2.len() + 1) / 2);
        for i in 0..fb2.len() {
            for j in i..fb2.len() {
                let s_ext = curve.add_fp2(fb2[i].1, fb2[j].1, &mut op);
                let s_tr = curve.add_fp(tr_fb2[i], tr_fb2[j], &mut op);
                f2_m2_pairs.push((s_ext, s_tr));
            }
        }
        let mut tgts_f2_m2: Vec<(PtFp2, PtFp)> = Vec::new();
        for p_idx in 0..cfg.conservation_planted_targets {
            let pick = (p_idx * 137 + 19) % f2_m2_pairs.len();
            let s_tr = f2_m2_pairs[pick].1;
            let q_fp = curve.mul_fp(inv2_n, s_tr, &mut op);
            let two_q = curve.add_fp(q_fp, q_fp, &mut op);
            tgts_f2_m2.push((curve.lift_fp_to_fp2(q_fp), two_q));
        }
        for _ in 0..cfg.conservation_random_targets {
            let k = 1 + rng_tgt.next_range(curve.order_n - 1);
            let q_fp = curve.mul_fp(k, curve.gen, &mut op);
            let two_q = curve.add_fp(q_fp, q_fp, &mut op);
            tgts_f2_m2.push((curve.lift_fp_to_fp2(q_fp), two_q));
        }
        let (mut f2_m2_tt, mut f2_m2_ff, mut f2_m2_ce) = (0usize, 0usize, 0usize);
        for &(s_ext, s_tr) in &f2_m2_pairs {
            for &(q_ext, two_q) in &tgts_f2_m2 {
                let diff = curve.add_fp2(s_ext, curve.neg_fp2(q_ext), &mut op);
                let lhs = curve.trace2(diff, &mut op) == PtFp2::Inf;
                let rhs = s_tr == two_q;
                match (lhs, rhs) {
                    (true, true) => f2_m2_tt += 1,
                    (false, false) => f2_m2_ff += 1,
                    _ => f2_m2_ce += 1,
                }
            }
        }

        // F_{p^2} m=3 triples
        let n_m3 = cfg.conservation_m3_triples_per_curve;
        let mut f2_m3_triples = Vec::with_capacity(n_m3);
        for _ in 0..n_m3 {
            let i = rng_trip.next_range(fb2.len() as u64) as usize;
            let j = rng_trip.next_range(fb2.len() as u64) as usize;
            let k = rng_trip.next_range(fb2.len() as u64) as usize;
            let s_ext = curve.add_fp2(curve.add_fp2(fb2[i].1, fb2[j].1, &mut op), fb2[k].1, &mut op);
            let s_tr = curve.add_fp(curve.add_fp(tr_fb2[i], tr_fb2[j], &mut op), tr_fb2[k], &mut op);
            f2_m3_triples.push((s_ext, s_tr));
        }
        let mut tgts_f2_m3: Vec<(PtFp2, PtFp)> = Vec::new();
        for p_idx in 0..cfg.conservation_planted_targets {
            let pick = (p_idx * 251 + 7) % f2_m3_triples.len();
            let s_tr = f2_m3_triples[pick].1;
            let q_fp = curve.mul_fp(inv2_n, s_tr, &mut op);
            let two_q = curve.add_fp(q_fp, q_fp, &mut op);
            tgts_f2_m3.push((curve.lift_fp_to_fp2(q_fp), two_q));
        }
        for _ in 0..cfg.conservation_random_targets {
            let k = 1 + rng_tgt.next_range(curve.order_n - 1);
            let q_fp = curve.mul_fp(k, curve.gen, &mut op);
            let two_q = curve.add_fp(q_fp, q_fp, &mut op);
            tgts_f2_m3.push((curve.lift_fp_to_fp2(q_fp), two_q));
        }
        let (mut f2_m3_tt, mut f2_m3_ff, mut f2_m3_ce) = (0usize, 0usize, 0usize);
        for &(s_ext, s_tr) in &f2_m3_triples {
            for &(q_ext, two_q) in &tgts_f2_m3 {
                let diff = curve.add_fp2(s_ext, curve.neg_fp2(q_ext), &mut op);
                let lhs = curve.trace2(diff, &mut op) == PtFp2::Inf;
                let rhs = s_tr == two_q;
                match (lhs, rhs) {
                    (true, true) => f2_m3_tt += 1,
                    (false, false) => f2_m3_ff += 1,
                    _ => f2_m3_ce += 1,
                }
            }
        }

        // F_{p^3} m=2 pairs
        let mut f3_m2_pairs = Vec::with_capacity(fb3.len() * (fb3.len() + 1) / 2);
        for i in 0..fb3.len() {
            for j in i..fb3.len() {
                let s_ext = curve.add_fp3(fb3[i].1, fb3[j].1, &mut op);
                let s_tr = curve.add_fp(tr_fb3[i], tr_fb3[j], &mut op);
                f3_m2_pairs.push((s_ext, s_tr));
            }
        }
        let mut tgts_f3_m2: Vec<(PtFp3, PtFp)> = Vec::new();
        for p_idx in 0..cfg.conservation_planted_targets {
            let pick = (p_idx * 173 + 23) % f3_m2_pairs.len();
            let s_tr = f3_m2_pairs[pick].1;
            let q_fp = curve.mul_fp(inv3_n, s_tr, &mut op);
            let three_q = curve.mul_fp(3, q_fp, &mut op);
            tgts_f3_m2.push((curve.lift_fp_to_fp3(q_fp), three_q));
        }
        for _ in 0..cfg.conservation_random_targets {
            let k = 1 + rng_tgt.next_range(curve.order_n - 1);
            let q_fp = curve.mul_fp(k, curve.gen, &mut op);
            let three_q = curve.mul_fp(3, q_fp, &mut op);
            tgts_f3_m2.push((curve.lift_fp_to_fp3(q_fp), three_q));
        }
        let (mut f3_m2_tt, mut f3_m2_ff, mut f3_m2_ce) = (0usize, 0usize, 0usize);
        for &(s_ext, s_tr) in &f3_m2_pairs {
            for &(q_ext, three_q) in &tgts_f3_m2 {
                let diff = curve.add_fp3(s_ext, curve.neg_fp3(q_ext), &mut op);
                let lhs = curve.trace3(diff, &mut op) == PtFp3::Inf;
                let rhs = s_tr == three_q;
                match (lhs, rhs) {
                    (true, true) => f3_m2_tt += 1,
                    (false, false) => f3_m2_ff += 1,
                    _ => f3_m2_ce += 1,
                }
            }
        }

        // F_{p^3} m=3 triples
        let mut f3_m3_triples = Vec::with_capacity(n_m3);
        for _ in 0..n_m3 {
            let i = rng_trip.next_range(fb3.len() as u64) as usize;
            let j = rng_trip.next_range(fb3.len() as u64) as usize;
            let k = rng_trip.next_range(fb3.len() as u64) as usize;
            let s_ext = curve.add_fp3(curve.add_fp3(fb3[i].1, fb3[j].1, &mut op), fb3[k].1, &mut op);
            let s_tr = curve.add_fp(curve.add_fp(tr_fb3[i], tr_fb3[j], &mut op), tr_fb3[k], &mut op);
            f3_m3_triples.push((s_ext, s_tr));
        }
        let mut tgts_f3_m3: Vec<(PtFp3, PtFp)> = Vec::new();
        for p_idx in 0..cfg.conservation_planted_targets {
            let pick = (p_idx * 293 + 11) % f3_m3_triples.len();
            let s_tr = f3_m3_triples[pick].1;
            let q_fp = curve.mul_fp(inv3_n, s_tr, &mut op);
            let three_q = curve.mul_fp(3, q_fp, &mut op);
            tgts_f3_m3.push((curve.lift_fp_to_fp3(q_fp), three_q));
        }
        for _ in 0..cfg.conservation_random_targets {
            let k = 1 + rng_tgt.next_range(curve.order_n - 1);
            let q_fp = curve.mul_fp(k, curve.gen, &mut op);
            let three_q = curve.mul_fp(3, q_fp, &mut op);
            tgts_f3_m3.push((curve.lift_fp_to_fp3(q_fp), three_q));
        }
        let (mut f3_m3_tt, mut f3_m3_ff, mut f3_m3_ce) = (0usize, 0usize, 0usize);
        for &(s_ext, s_tr) in &f3_m3_triples {
            for &(q_ext, three_q) in &tgts_f3_m3 {
                let diff = curve.add_fp3(s_ext, curve.neg_fp3(q_ext), &mut op);
                let lhs = curve.trace3(diff, &mut op) == PtFp3::Inf;
                let rhs = s_tr == three_q;
                match (lhs, rhs) {
                    (true, true) => f3_m3_tt += 1,
                    (false, false) => f3_m3_ff += 1,
                    _ => f3_m3_ce += 1,
                }
            }
        }

        let curve_tuples =
            f2_m2_pairs.len() + f2_m3_triples.len() + f3_m2_pairs.len() + f3_m3_triples.len();
        let f2_m2_chk = f2_m2_tt + f2_m2_ff + f2_m2_ce;
        let f2_m3_chk = f2_m3_tt + f2_m3_ff + f2_m3_ce;
        let f3_m2_chk = f3_m2_tt + f3_m2_ff + f3_m2_ce;
        let f3_m3_chk = f3_m3_tt + f3_m3_ff + f3_m3_ce;

        total_conservation_tuples += curve_tuples;
        total_conservation_checks += f2_m2_chk + f2_m3_chk + f3_m2_chk + f3_m3_chk;
        total_conservation_true_true += f2_m2_tt + f2_m3_tt + f3_m2_tt + f3_m3_tt;
        total_conservation_false_false += f2_m2_ff + f2_m3_ff + f3_m2_ff + f3_m3_ff;
        total_conservation_counterexamples += f2_m2_ce + f2_m3_ce + f3_m2_ce + f3_m3_ce;

        // 3. Projected Tr_r(F_ext) relation yield vs plain E(F_p) x-interval and random bases
        let y_fb_size = if curve.bits <= 15 {
            cfg.yield_fb_size_small
        } else {
            cfg.yield_fb_size_large
        };
        let fb_proj2 = projected_tr2_fb(curve, c_line, y_fb_size);
        let fb_proj3 = projected_tr3_fb(curve, c_line, y_fb_size);
        let eff_b = fb_proj2.len().min(fb_proj3.len()).min(y_fb_size);
        let fb_proj2 = &fb_proj2[..eff_b];
        let fb_proj3 = &fb_proj3[..eff_b];
        let fb_int = curve.fp_interval_fb(eff_b);
        let fb_rnd = curve.fp_random_fb(eff_b, &mut rng_yfb);

        let mut targets = Vec::with_capacity(cfg.yield_targets_per_curve);
        for _ in 0..cfg.yield_targets_per_curve {
            let k = 1 + rng_ytgt.next_range(curve.order_n - 1);
            targets.push(curve.mul_fp(k, curve.gen, &mut op));
        }

        let y_tr2 = count_m2_relations_fp(curve, fb_proj2, &targets);
        let y_tr3 = count_m2_relations_fp(curve, fb_proj3, &targets);
        let y_int = count_m2_relations_fp(curve, &fb_int, &targets);
        let y_rnd = count_m2_relations_fp(curve, &fb_rnd, &targets);

        total_yield_proj_tr2 += y_tr2;
        total_yield_proj_tr3 += y_tr3;
        total_yield_fp_interval += y_int;
        total_yield_fp_random += y_rnd;

        rows.push(Panel1CurveResult {
            idx,
            family: curve.family,
            bits: curve.bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order_n: curve.order_n,
            trace_t: curve.trace_t,
            fp2_d: curve.fp2.d,
            fp3_c0: curve.fp3.c0,
            t2_order_formula: t2_ord,
            t2_order_twist_count: t2_twist,
            t3_order_formula: t3_ord,
            f2_id_points: n_pts,
            f2_id_pass: f2_pass,
            f3_id_points: n_pts,
            f3_id_pass: f3_pass,
            f2_m2_tuples: f2_m2_pairs.len(),
            f2_m2_checks: f2_m2_chk,
            f2_m2_true_true: f2_m2_tt,
            f2_m2_false_false: f2_m2_ff,
            f2_m2_counterexamples: f2_m2_ce,
            f2_m3_tuples: f2_m3_triples.len(),
            f2_m3_checks: f2_m3_chk,
            f2_m3_true_true: f2_m3_tt,
            f2_m3_false_false: f2_m3_ff,
            f2_m3_counterexamples: f2_m3_ce,
            f3_m2_tuples: f3_m2_pairs.len(),
            f3_m2_checks: f3_m2_chk,
            f3_m2_true_true: f3_m2_tt,
            f3_m2_false_false: f3_m2_ff,
            f3_m2_counterexamples: f3_m2_ce,
            f3_m3_tuples: f3_m3_triples.len(),
            f3_m3_checks: f3_m3_chk,
            f3_m3_true_true: f3_m3_tt,
            f3_m3_false_false: f3_m3_ff,
            f3_m3_counterexamples: f3_m3_ce,
            f2_line_raw_len: fb2.len(),
            f2_line_distinct_tr_x: distinct_tr2.len(),
            f3_line_raw_len: fb3.len(),
            f3_line_distinct_tr_x: distinct_tr3.len(),
            yield_fb_size: eff_b,
            yield_targets: targets.len(),
            yield_proj_tr2: y_tr2,
            yield_proj_tr3: y_tr3,
            yield_fp_interval: y_int,
            yield_fp_random: y_rnd,
        });
    }

    let z_tr2_vs_interval = poisson_z(total_yield_proj_tr2, total_yield_fp_interval);
    let z_tr2_vs_random = poisson_z(total_yield_proj_tr2, total_yield_fp_random);
    let z_tr3_vs_interval = poisson_z(total_yield_proj_tr3, total_yield_fp_interval);
    let z_tr3_vs_random = poisson_z(total_yield_proj_tr3, total_yield_fp_random);

    Panel1Output {
        total_curves: curves.len(),
        curves,
        rows,
        total_id_points,
        total_id_failures,
        twist_order_matches,
        total_conservation_tuples,
        total_conservation_checks,
        total_conservation_true_true,
        total_conservation_false_false,
        total_conservation_counterexamples,
        total_yield_proj_tr2,
        total_yield_proj_tr3,
        total_yield_fp_interval,
        total_yield_fp_random,
        z_tr2_vs_interval,
        z_tr2_vs_random,
        z_tr3_vs_interval,
        z_tr3_vs_random,
    }
}
