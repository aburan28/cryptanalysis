#![forbid(unsafe_code)]

use crate::curve::{
    generate_prime_order_curve_for_prime, CurveFp, CurveFp3Ext, PtFp, PtFp2, PtFp3,
};
use crate::field::{fp_add, fp_mul, fp_sub, mod_inv, Fp3, OpCounter};
use crate::poly::{
    fb_vanishing_poly, run_msolve, s3_fp, s3_fp2_weil, s3_fp3_weil, s4_sym_fp3_weil, MPoly,
};
use crate::prng::{SeedsConfig, SplitMix64};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct PosControlRow {
    pub p: u64,
    pub target_idx: usize,
    pub curve_order_fp3: u64,
    pub v_size: usize,
    pub j_inv: Fp3,
    pub d_f4: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub ideal_deg: i64,
    pub elapsed_s: f64,
    pub msolve_decomps: usize,
    pub exhaustive_decomps: usize,
    pub parity_exact: bool,
}

#[derive(Clone, Debug)]
pub struct BaseChangeMsolveRow {
    pub p: u64,
    pub order_n: u64,
    pub fb_size: usize,
    pub exhaustive_pairs: usize,
    // Direct E(F_p) S_3
    pub direct_d_f4: usize,
    pub direct_rows: usize,
    pub direct_cols: usize,
    pub direct_cells: u64,
    pub direct_elapsed_s: f64,
    pub direct_sol_pairs: usize,
    pub direct_parity: bool,
    // Base-changed F_{p^2} free-fiber Weil descent (w0, w1, t1, t2)
    pub ext_f2_d_f4: usize,
    pub ext_f2_rows: usize,
    pub ext_f2_cols: usize,
    pub ext_f2_cells: u64,
    pub ext_f2_elapsed_s: f64,
    pub ext_f2_sol_pairs: usize,
    pub ext_f2_parity: bool,
    pub f2_cell_inflation: f64,
    // Base-changed F_{p^3} oracle-shifted Weil descent (t1, t2)
    pub ext_f3_oracle_d_f4: usize,
    pub ext_f3_oracle_rows: usize,
    pub ext_f3_oracle_cols: usize,
    pub ext_f3_oracle_cells: u64,
    pub ext_f3_oracle_elapsed_s: f64,
    pub ext_f3_oracle_sol_pairs: usize,
    pub ext_f3_oracle_exhaustive_pairs: usize,
    pub ext_f3_oracle_parity: bool,
}

#[derive(Clone, Debug)]
pub struct E2eMethodMetrics {
    pub verified: bool,
    pub k_true: u64,
    pub k_rec: u64,
    pub group_ops: u64,
    pub fp_muls: u64,
    pub fp_invs: u64,
    pub fp_ops: u64,
    pub trials: u64,
    pub relations: u64,
    pub restarts: u64,
    pub z_verified_count: u64,
}

#[derive(Clone, Debug)]
pub struct E2eCurveRow {
    pub curve_idx: usize,
    pub family: &'static str,
    pub bits: u32,
    pub p: u64,
    pub order_n: u64,
    pub fb_size: usize,
    pub rho: E2eMethodMetrics,
    pub direct_ic: E2eMethodMetrics,
    pub f2_ic: E2eMethodMetrics,
    pub f3_ic: E2eMethodMetrics,
}

#[derive(Clone, Debug)]
pub struct Panel2Output {
    pub pos_control_rows: Vec<PosControlRow>,
    pub basechange_msolve_rows: Vec<BaseChangeMsolveRow>,
    pub e2e_rows: Vec<E2eCurveRow>,
    pub pos_control_total: usize,
    pub pos_control_parity_ok: usize,
    pub pos_control_min_d_f4: usize,
    pub pos_control_max_d_f4: usize,
    pub pos_control_min_cells: u64,
    pub pos_control_max_cells: u64,
    pub basechange_cells_total: usize,
    pub basechange_direct_parity_ok: usize,
    pub basechange_f2_parity_ok: usize,
    pub basechange_f3_oracle_parity_ok: usize,
    pub basechange_min_f2_cell_inflation: f64,
    pub basechange_max_f2_cell_inflation: f64,
    pub e2e_total_solves: usize,
    pub e2e_verified_solves: usize,
    pub e2e_mean_f2_fp_ops_ratio: f64,
    pub e2e_mean_f3_fp_ops_ratio: f64,
    pub e2e_mean_f2_yield_ratio: f64,
    pub e2e_mean_f3_yield_ratio: f64,
    pub e2e_18b_rho_s_fp: f64,
    pub e2e_18b_direct_s_fp: f64,
    pub e2e_18b_f2_s_fp: f64,
    pub e2e_18b_f3_s_fp: f64,
}

/// Factor cubic T^3 - e1*T^2 + e2*T - e3 over F_p into sorted triple (x1 <= x2 <= x3) if it splits completely in F_p.
fn split_cubic_fp(e1: u64, e2: u64, e3: u64, p: u64) -> Option<[u64; 3]> {
    let mut roots = Vec::with_capacity(3);
    // Find all roots with multiplicities by synthetic division
    let eval = |x: u64| -> u64 {
        let t1 = fp_sub(x, e1, p);
        let t2 = fp_add(fp_mul(t1, x, p), e2, p);
        fp_sub(fp_mul(t2, x, p), e3, p)
    };
    let mut r1_opt = None;
    for x in 0..p {
        if eval(x) == 0 {
            r1_opt = Some(x);
            break;
        }
    }
    let r1 = r1_opt?;
    roots.push(r1);
    // Deflate T^3 - e1*T^2 + e2*T - e3 = (T - r1)*(T^2 + q1*T + q0)
    // q1 = r1 - e1, q0 = e2 + r1*q1
    let q1 = fp_sub(r1, e1, p);
    let q0 = fp_add(e2, fp_mul(r1, q1, p), p);
    let mut r2_opt = None;
    for x in 0..p {
        let v = fp_add(fp_add(fp_mul(x, x, p), fp_mul(q1, x, p), p), q0, p);
        if v == 0 {
            r2_opt = Some(x);
            break;
        }
    }
    let r2 = r2_opt?;
    roots.push(r2);
    // Remaining root r3 = -q1 - r2 = e1 - r1 - r2
    let r3 = fp_sub(fp_sub(e1, r1, p), r2, p);
    roots.push(r3);
    // Verify Vieta identities
    let s1 = fp_add(fp_add(roots[0], roots[1], p), roots[2], p);
    let s2 = fp_add(
        fp_add(fp_mul(roots[0], roots[1], p), fp_mul(roots[1], roots[2], p), p),
        fp_mul(roots[2], roots[0], p),
        p,
    );
    let s3 = fp_mul(fp_mul(roots[0], roots[1], p), roots[2], p);
    if s1 == e1 && s2 == e2 && s3 == e3 {
        roots.sort_unstable();
        Some([roots[0], roots[1], roots[2]])
    } else {
        None
    }
}

/// Panel 2A: Genuine non-subfield E_ext / F_{p^3} positive control (p in {11, 13, 17, 19}).
fn run_pos_control(cfg: &SeedsConfig) -> Result<Vec<PosControlRow>, String> {
    let mut rng_c = SplitMix64::new(cfg.stream_pos_control_curves);
    let mut rng_t = SplitMix64::new(cfg.stream_pos_control_targets);
    let mut rows = Vec::new();

    for &p in &cfg.pos_control_primes {
        let curve = CurveFp3Ext::generate_non_subfield(p, &mut rng_c);
        let order_fp3 = curve.count_points_exact();
        let v_base = curve.fp_abscissa_base();
        let v_map: HashMap<u64, PtFp3> = v_base.iter().copied().collect();

        // Precompute all unordered triples in V^3 with distinct x-coordinates for exhaustive oracle
        // (and allow repeated x too: check all 8 sign combos +-P1 +- P2 +- P3).
        let mut all_decomps_by_xq: HashMap<Fp3, BTreeSet<[u64; 3]>> = HashMap::new();
        let nv = v_base.len();
        for i in 0..nv {
            let (xi, pi) = v_base[i];
            let npi = curve.neg(pi);
            for j in i..nv {
                let (xj, pj) = v_base[j];
                let npj = curve.neg(pj);
                for &(xk, pk) in &v_base[j..nv] {
                    let npk = curve.neg(pk);
                    let mut tri = [xi, xj, xk];
                    tri.sort_unstable();
                    // Check the 4 sign classes up to global negation: (+,+,+), (+,+,-), (+,-,+), (-,+,+)
                    let s_pp = curve.add(pi, pj);
                    let s_pm = curve.add(pi, npj);
                    let s_mp = curve.add(npi, pj);
                    let cands = [
                        curve.add(s_pp, pk),
                        curve.add(s_pp, npk),
                        curve.add(s_pm, pk),
                        curve.add(s_mp, pk),
                    ];
                    for q_pt in cands {
                        if let PtFp3::Aff(xq, _) = q_pt {
                            // Restrict to genuine extension targets xq notin F_p so Weil descent is non-degenerate
                            if !curve.fp3.is_base(xq) {
                                all_decomps_by_xq.entry(xq).or_default().insert(tri);
                            }
                        }
                    }
                }
            }
        }

        let mut decomposable_xqs: Vec<Fp3> = all_decomps_by_xq.keys().copied().collect();
        decomposable_xqs.sort_unstable();

        // Pick targets: first (targets_per_prime - 1) genuinely decomposable, last 1 random non-subfield Q
        let mut chosen_xqs: Vec<Fp3> = Vec::with_capacity(cfg.pos_control_targets_per_prime);
        for t_idx in 0..cfg.pos_control_targets_per_prime {
            if t_idx + 1 < cfg.pos_control_targets_per_prime && !decomposable_xqs.is_empty() {
                let pick = rng_t.next_range(decomposable_xqs.len() as u64) as usize;
                chosen_xqs.push(decomposable_xqs[pick]);
            } else {
                // Random extension point Q on E_ext(F_{p^3}) with xq notin F_p
                let mut d = OpCounter::default();
                let mut found_xq = decomposable_xqs[0];
                for _ in 0..10_000 {
                    let xq = [
                        rng_t.next_range(p),
                        1 + rng_t.next_range(p - 1),
                        rng_t.next_range(p),
                    ];
                    let x2 = curve.fp3.sqr(xq, &mut d);
                    let x3 = curve.fp3.mul(x2, xq, &mut d);
                    let rhs = curve.fp3.add(
                        curve.fp3.add(x3, curve.fp3.mul(curve.a, xq, &mut d), &mut d),
                        curve.b,
                        &mut d,
                    );
                    if curve.fp3.sqrt(rhs).is_some() {
                        found_xq = xq;
                        break;
                    }
                }
                chosen_xqs.push(found_xq);
            }
        }

        for (t_idx, xq) in chosen_xqs.into_iter().enumerate() {
            let eqs = s4_sym_fp3_weil(xq, curve.a, curve.b, &curve.fp3);
            let res = run_msolve(&["e1", "e2", "e3"], p, &eqs)?;

            // Reconstruct all valid V^3 decompositions from msolve's (e1, e2, e3) roots
            let mut msolve_set: BTreeSet<[u64; 3]> = BTreeSet::new();
            for sol in &res.solutions {
                if let Some(tri) = split_cubic_fp(sol[0], sol[1], sol[2], p) {
                    if let (Some(&p1), Some(&p2), Some(&p3)) =
                        (v_map.get(&tri[0]), v_map.get(&tri[1]), v_map.get(&tri[2]))
                    {
                        let s_pp = curve.add(p1, p2);
                        let s_pm = curve.add(p1, curve.neg(p2));
                        let s_mp = curve.add(curve.neg(p1), p2);
                        let cands = [
                            curve.add(s_pp, p3),
                            curve.add(s_pp, curve.neg(p3)),
                            curve.add(s_pm, p3),
                            curve.add(s_mp, p3),
                        ];
                        let hits = cands
                            .iter()
                            .any(|pt| matches!(*pt, PtFp3::Aff(x, _) if x == xq));
                        if hits {
                            msolve_set.insert(tri);
                        }
                    }
                }
            }
            let exh_set = all_decomps_by_xq.get(&xq).cloned().unwrap_or_default();
            let parity_exact = msolve_set == exh_set;

            rows.push(PosControlRow {
                p,
                target_idx: t_idx,
                curve_order_fp3: order_fp3,
                v_size: v_base.len(),
                j_inv: curve.j_inv,
                d_f4: res.d_f4,
                peak_rows: res.peak_rows,
                peak_cols: res.peak_cols,
                peak_cells: res.peak_cells,
                ideal_deg: res.ideal_deg,
                elapsed_s: res.elapsed_s,
                msolve_decomps: msolve_set.len(),
                exhaustive_decomps: exh_set.len(),
                parity_exact,
            });
        }
    }
    Ok(rows)
}

/// Panel 2B: Base-changed E / F_p in F_{p^2} & F_{p^3} vs direct E(F_p) S_3 via live msolve 0.11.0.
fn run_basechange_msolve(cfg: &SeedsConfig) -> Result<Vec<BaseChangeMsolveRow>, String> {
    let mut rng_c = SplitMix64::new(cfg.stream_basechange_curves);
    let mut rng_t = SplitMix64::new(cfg.stream_basechange_targets);
    let mut rows = Vec::new();
    let mut op = OpCounter::default();

    for &p in &cfg.basechange_msolve_primes {
        let curve = generate_prime_order_curve_for_prime(p, &mut rng_c);
        let c_line = 1 + rng_t.next_range(p - 1);

        // Build extension line bases with injective trace x-coordinates
        let raw_fb2 = curve.line_fb_fp2(c_line, 32);
        let mut fb2: Vec<(u64, PtFp2, PtFp)> = Vec::new();
        let mut seen_tr2 = HashSet::new();
        for (t, r) in raw_fb2 {
            let tr = curve.down_fp2_to_fp(curve.trace2(r, &mut op)).unwrap();
            if let PtFp::Aff(tx, _) = tr {
                if seen_tr2.insert(tx) {
                    fb2.push((t, r, tr));
                }
            }
        }

        let raw_fb3 = curve.line_fb_fp3(c_line, 32);
        let mut fb3: Vec<(u64, PtFp3, PtFp)> = Vec::new();
        let mut seen_tr3 = HashSet::new();
        for (t, r) in raw_fb3 {
            let tr = curve.down_fp3_to_fp(curve.trace3(r, &mut op)).unwrap();
            if let PtFp::Aff(tx, _) = tr {
                if seen_tr3.insert(tx) {
                    fb3.push((t, r, tr));
                }
            }
        }

        let inv2_n = mod_inv(2, curve.order_n).unwrap();
        let inv3_n = mod_inv(3, curve.order_n).unwrap();

        for &fb_sz in &cfg.basechange_msolve_fb_sizes {
            let b2 = &fb2[..fb_sz];
            let t_roots2: Vec<u64> = b2.iter().map(|&(t, _, _)| t).collect();
            let tr_x_roots2: Vec<u64> = b2
                .iter()
                .map(|&(_, _, tr)| match tr {
                    PtFp::Aff(x, _) => x,
                    PtFp::Inf => unreachable!(),
                })
                .collect();
            let tr_x_to_t: HashMap<u64, u64> =
                tr_x_roots2.iter().copied().zip(t_roots2.iter().copied()).collect();

            // Pick a genuine target Q in E(F_p) that has at least one non-trivial trace-fiber decomposition
            // R(t_a) + R(t_b) in Q + T_2(E) with Z != O and t_a != t_b.
            let mut q_fp = PtFp::Inf;
            let mut two_q_x = 0u64;
            'pick_q: for a_i in 0..fb_sz {
                for b_i in (a_i + 1)..fb_sz {
                    let s_tr = curve.add_fp(b2[a_i].2, b2[b_i].2, &mut op);
                    if let PtFp::Aff(x2q, _) = s_tr {
                        let cand_q = curve.mul_fp(inv2_n, s_tr, &mut op);
                        let s_ext = curve.add_fp2(b2[a_i].1, b2[b_i].1, &mut op);
                        let z = curve.add_fp2(
                            s_ext,
                            curve.neg_fp2(curve.lift_fp_to_fp2(cand_q)),
                            &mut op,
                        );
                        if z != PtFp2::Inf && curve.trace2(z, &mut op) == PtFp2::Inf {
                            q_fp = cand_q;
                            two_q_x = x2q;
                            break 'pick_q;
                        }
                    }
                }
            }
            assert!(q_fp != PtFp::Inf, "failed to pick target Q for p={p}, |B|={fb_sz}");
            let two_q = curve.add_fp(q_fp, q_fp, &mut op);
            let q_ext2 = curve.lift_fp_to_fp2(q_fp);

            // Exhaustive B^2 oracle: ordered pairs (t1, t2) with t1 != t2 (or equal) satisfying
            // +-R(t1) +- R(t2) in +-(Q + T_2(E)) <=> S_3(x(Tr(R1)), x(Tr(R2)), x([2]Q)) == 0.
            let mut exh_pairs: BTreeSet<(u64, u64)> = BTreeSet::new();
            for i in 0..fb_sz {
                for j in 0..fb_sz {
                    let s_plus = curve.add_fp2(b2[i].1, b2[j].1, &mut op);
                    let s_minus = curve.add_fp2(b2[i].1, curve.neg_fp2(b2[j].1), &mut op);
                    let hit_ext = [s_plus, s_minus].iter().any(|&s| {
                        let d1 = curve.add_fp2(s, curve.neg_fp2(q_ext2), &mut op);
                        let d2 = curve.add_fp2(s, q_ext2, &mut op);
                        curve.trace2(d1, &mut op) == PtFp2::Inf
                            || curve.trace2(d2, &mut op) == PtFp2::Inf
                    });
                    let hit_tr = {
                        let tp = curve.add_fp(b2[i].2, b2[j].2, &mut op);
                        let tm = curve.add_fp(b2[i].2, curve.neg_fp(b2[j].2), &mut op);
                        tp == two_q
                            || tp == curve.neg_fp(two_q)
                            || tm == two_q
                            || tm == curve.neg_fp(two_q)
                    };
                    assert_eq!(hit_ext, hit_tr, "exhaustive trace-fiber conservation check");
                    if hit_ext {
                        exh_pairs.insert((b2[i].0, b2[j].0));
                    }
                }
            }

            // 1. Direct E(F_p) S_3 system: vars [x1, x2], eqs [g_B(x1), g_B(x2), S_3(x1, x2, two_q_x)]
            let vx1 = MPoly::var(0, p, 2);
            let vx2 = MPoly::var(1, p, 2);
            let eqs_dir = vec![
                fb_vanishing_poly(0, &tr_x_roots2, p, 2),
                fb_vanishing_poly(1, &tr_x_roots2, p, 2),
                s3_fp(&vx1, &vx2, &MPoly::constant(two_q_x, p, 2), curve.a, curve.b),
            ];
            let res_dir = run_msolve(&["x1", "x2"], p, &eqs_dir)?;
            let mut dir_pairs: BTreeSet<(u64, u64)> = BTreeSet::new();
            for sol in &res_dir.solutions {
                if let (Some(&t1), Some(&t2)) = (tr_x_to_t.get(&sol[0]), tr_x_to_t.get(&sol[1])) {
                    dir_pairs.insert((t1, t2));
                }
            }
            let direct_parity = dir_pairs == exh_pairs;

            // 2. Base-changed F_{p^2} free-fiber Weil-descended system:
            // vars [w0, w1, t1, t2], eqs [f_B(t1), f_B(t2), G0, G1, F_fiber(w0, w1)]
            let w0 = MPoly::var(0, p, 4);
            let w1 = MPoly::var(1, p, 4);
            let et1 = MPoly::var(2, p, 4);
            let et2 = MPoly::var(3, p, 4);
            let c_poly = MPoly::constant(c_line, p, 4);
            let px1 = [c_poly.clone(), et1.clone()];
            let px2 = [c_poly, et2.clone()];
            let px3 = [w0.clone(), w1.clone()];
            let [g0, g1] = s3_fp2_weil(&px1, &px2, &px3, curve.a, curve.b, &curve.fp2);
            // Pole-free trace-fiber equation: S_3(w0 + w1*u, w0 - w1*u, x([2]Q)) = 0
            let px3_conj = [w0, MPoly::zero(p, 4).sub(&w1)];
            let p2q = [MPoly::constant(two_q_x, p, 4), MPoly::zero(p, 4)];
            let [f_fib, f_fib_im] =
                s3_fp2_weil(&px3, &px3_conj, &p2q, curve.a, curve.b, &curve.fp2);
            assert!(
                f_fib_im.terms.is_empty(),
                "F_fiber imaginary part must vanish identically"
            );
            let eqs_f2 = vec![
                fb_vanishing_poly(2, &t_roots2, p, 4),
                fb_vanishing_poly(3, &t_roots2, p, 4),
                g0,
                g1,
                f_fib,
            ];
            let res_f2 = run_msolve(&["w0", "w1", "t1", "t2"], p, &eqs_f2)?;
            let mut f2_pairs: BTreeSet<(u64, u64)> = BTreeSet::new();
            for sol in &res_f2.solutions {
                f2_pairs.insert((sol[2], sol[3]));
            }
            let ext_f2_parity = f2_pairs == exh_pairs;

            // 3. Base-changed F_{p^3} oracle-shifted Weil descent:
            // Given a genuine trace-zero shift Z_0 in T_3(E) so R_a + R_b = Q_3 + Z_0,
            // solve S_3(c + t1*v, c + t2*v, x(Q_3 + Z_0)) = 0 (3 eqs) + f_B(t1) = f_B(t2) = 0.
            let b3 = &fb3[..fb_sz];
            let t_roots3: Vec<u64> = b3.iter().map(|&(t, _, _)| t).collect();
            let s_ext3 = curve.add_fp3(b3[0].1, b3[1].1, &mut op);
            let s_tr3 = curve.add_fp(b3[0].2, b3[1].2, &mut op);
            let q3_fp = curve.mul_fp(inv3_n, s_tr3, &mut op);
            let z0_3 = curve.add_fp3(
                s_ext3,
                curve.neg_fp3(curve.lift_fp_to_fp3(q3_fp)),
                &mut op,
            );
            assert!(curve.trace3(z0_3, &mut op) == PtFp3::Inf);
            let x_qz3 = match s_ext3 {
                PtFp3::Aff(x, _) => x,
                PtFp3::Inf => panic!("degenerate F_p3 sum"),
            };
            let mut exh_f3_oracle: BTreeSet<(u64, u64)> = BTreeSet::new();
            for i in 0..fb_sz {
                for j in 0..fb_sz {
                    let sp = curve.add_fp3(b3[i].1, b3[j].1, &mut op);
                    let sm = curve.add_fp3(b3[i].1, curve.neg_fp3(b3[j].1), &mut op);
                    let hit = [sp, sm]
                        .iter()
                        .any(|pt| matches!(*pt, PtFp3::Aff(x, _) if x == x_qz3));
                    if hit {
                        exh_f3_oracle.insert((b3[i].0, b3[j].0));
                    }
                }
            }
            let ft1 = MPoly::var(0, p, 2);
            let ft2 = MPoly::var(1, p, 2);
            let c_p3 = MPoly::constant(c_line, p, 2);
            let z_p3 = MPoly::zero(p, 2);
            let qx1 = [c_p3.clone(), ft1, z_p3.clone()];
            let qx2 = [c_p3, ft2, z_p3];
            let qx3 = [
                MPoly::constant(x_qz3[0], p, 2),
                MPoly::constant(x_qz3[1], p, 2),
                MPoly::constant(x_qz3[2], p, 2),
            ];
            let [h0, h1, h2] = s3_fp3_weil(&qx1, &qx2, &qx3, curve.a, curve.b, &curve.fp3);
            let eqs_f3 = vec![
                fb_vanishing_poly(0, &t_roots3, p, 2),
                fb_vanishing_poly(1, &t_roots3, p, 2),
                h0,
                h1,
                h2,
            ];
            let res_f3 = run_msolve(&["t1", "t2"], p, &eqs_f3)?;
            let mut f3_pairs: BTreeSet<(u64, u64)> = BTreeSet::new();
            for sol in &res_f3.solutions {
                f3_pairs.insert((sol[0], sol[1]));
            }
            let ext_f3_oracle_parity = f3_pairs == exh_f3_oracle;

            let f2_cell_inflation = if res_dir.peak_cells > 0 {
                (res_f2.peak_cells as f64) / (res_dir.peak_cells as f64)
            } else {
                0.0
            };

            rows.push(BaseChangeMsolveRow {
                p,
                order_n: curve.order_n,
                fb_size: fb_sz,
                exhaustive_pairs: exh_pairs.len(),
                direct_d_f4: res_dir.d_f4,
                direct_rows: res_dir.peak_rows,
                direct_cols: res_dir.peak_cols,
                direct_cells: res_dir.peak_cells,
                direct_elapsed_s: res_dir.elapsed_s,
                direct_sol_pairs: dir_pairs.len(),
                direct_parity,
                ext_f2_d_f4: res_f2.d_f4,
                ext_f2_rows: res_f2.peak_rows,
                ext_f2_cols: res_f2.peak_cols,
                ext_f2_cells: res_f2.peak_cells,
                ext_f2_elapsed_s: res_f2.elapsed_s,
                ext_f2_sol_pairs: f2_pairs.len(),
                ext_f2_parity,
                f2_cell_inflation,
                ext_f3_oracle_d_f4: res_f3.d_f4,
                ext_f3_oracle_rows: res_f3.peak_rows,
                ext_f3_oracle_cols: res_f3.peak_cols,
                ext_f3_oracle_cells: res_f3.peak_cells,
                ext_f3_oracle_elapsed_s: res_f3.elapsed_s,
                ext_f3_oracle_sol_pairs: f3_pairs.len(),
                ext_f3_oracle_exhaustive_pairs: exh_f3_oracle.len(),
                ext_f3_oracle_parity,
            });
        }
    }
    Ok(rows)
}

/// Matched W=16 cycle-free Teske Pollard rho with Brent cycle detection and deterministic restart.
pub fn solve_pollard_rho_w16(
    curve: &CurveFp,
    q: PtFp,
    k_true: u64,
    w: usize,
    rng: &mut SplitMix64,
) -> E2eMethodMetrics {
    let n = curve.order_n;
    let mut c = OpCounter::default();
    let mut restarts = 0u64;

    for attempt in 0..32u64 {
        // Precompute W random step points M_i = [u_i]G + [v_i]Q
        let mut steps_pt = Vec::with_capacity(w);
        let mut steps_u = Vec::with_capacity(w);
        let mut steps_v = Vec::with_capacity(w);
        for _ in 0..w {
            let u = 1 + rng.next_range(n - 1);
            let v = 1 + rng.next_range(n - 1);
            let p1 = curve.mul_fp(u, curve.gen, &mut c);
            let p2 = curve.mul_fp(v, q, &mut c);
            steps_pt.push(curve.add_fp(p1, p2, &mut c));
            steps_u.push(u);
            steps_v.push(v);
        }

        let step = |pt: PtFp, a: u64, b: u64, ctr: &mut OpCounter| -> (PtFp, u64, u64) {
            let h = match pt {
                PtFp::Inf => 0usize,
                PtFp::Aff(x, _) => ((x.wrapping_mul(0x9e37_79b9)) >> 8) as usize % w,
            };
            let npt = curve.add_fp(pt, steps_pt[h], ctr);
            let na = fp_add(a, steps_u[h], n);
            let nb = fp_add(b, steps_v[h], n);
            (npt, na, nb)
        };

        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let mut x = {
            let p1 = curve.mul_fp(a0, curve.gen, &mut c);
            let p2 = curve.mul_fp(b0, q, &mut c);
            curve.add_fp(p1, p2, &mut c)
        };
        let (mut ax, mut bx) = (a0, b0);
        let (mut y, mut ay, mut by) = (x, ax, bx);
        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (40.0 * (n as f64).sqrt()) as u64 + 1000;

        for total_steps in 1..=max_steps {
            if power == lam {
                y = x;
                ay = ax;
                by = bx;
                power <<= 1;
                lam = 0;
            }
            let nxt = step(x, ax, bx, &mut c);
            x = nxt.0;
            ax = nxt.1;
            bx = nxt.2;
            lam += 1;

            if x == y {
                let db = fp_sub(by, bx, n);
                let da = fp_sub(ax, ay, n);
                if db != 0 {
                    if let Some(inv_db) = mod_inv(db, n) {
                        let k_rec = fp_mul(da, inv_db, n);
                        let mut chk = OpCounter::default();
                        let ok = curve.mul_fp(k_rec, curve.gen, &mut chk) == q;
                        if ok {
                            return E2eMethodMetrics {
                                verified: true,
                                k_true,
                                k_rec,
                                group_ops: c.group_ops,
                                fp_muls: c.fp_muls,
                                fp_invs: c.fp_invs,
                                fp_ops: c.weighted_fp_ops(),
                                trials: total_steps,
                                relations: 1,
                                restarts,
                                z_verified_count: 0,
                            };
                        }
                    }
                }
                break;
            }
        }
        if attempt < 31 {
            restarts += 1;
        }
    }

    E2eMethodMetrics {
        verified: false,
        k_true,
        k_rec: 0,
        group_ops: c.group_ops,
        fp_muls: c.fp_muls,
        fp_invs: c.fp_invs,
        fp_ops: c.weighted_fp_ops(),
        trials: 0,
        relations: 0,
        restarts,
        z_verified_count: 0,
    }
}

/// Exact Gaussian elimination mod prime N on rows of equations:
///   sum_{j=0}^{b-1} coeff[j] * x_j + coeff_q * k = rhs (mod N)
/// Finds a linear combination of rows where all factor-base columns j < b vanish and coeff_q != 0,
/// returning k = rhs * coeff_q^{-1} (mod N).
fn solve_ic_linear_system(rows: &[Vec<u64>], b: usize, n: u64) -> Option<u64> {
    // Each row has length b + 2: [c_0, ..., c_{b-1}, c_q, rhs]
    let ncols = b + 2;
    let mut mat: Vec<Vec<u64>> = rows.to_vec();
    let nrows = mat.len();
    let mut piv_row = 0usize;

    for col in 0..b {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(piv_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(fr) = found else {
            continue;
        };
        mat.swap(piv_row, fr);
        let inv_p = mod_inv(mat[piv_row][col], n)?;
        for v in &mut mat[piv_row][col..ncols] {
            *v = fp_mul(*v, inv_p, n);
        }
        let piv_vals = mat[piv_row].clone();
        for (r, row) in mat.iter_mut().enumerate() {
            if r == piv_row || row[col] == 0 {
                continue;
            }
            let fac = row[col];
            for j in col..ncols {
                row[j] = fp_sub(row[j], fp_mul(fac, piv_vals[j], n), n);
            }
        }
        piv_row += 1;
        if piv_row >= nrows {
            break;
        }
    }

    // Any row with all factor-base columns == 0 and c_q != 0 solves k directly!
    for row in &mat {
        if row[..b].iter().all(|&v| v == 0) && row[b] != 0 {
            let inv_cq = mod_inv(row[b], n)?;
            return Some(fp_mul(row[b + 1], inv_cq, n));
        }
    }
    None
}

/// Direct E(F_p) m=2 index calculus solver (exact pair-table + mod-N linear algebra).
pub fn solve_direct_fp_m2_ic(
    curve: &CurveFp,
    q: PtFp,
    k_true: u64,
    fb_size: usize,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> E2eMethodMetrics {
    let n = curve.order_n;
    let mut c = OpCounter::default();
    let fb = curve.fp_interval_fb(fb_size);
    let b = fb.len();

    // Build pair table in E(F_p): key = x(P_i +- P_j), val = (i, j, sign_j, y_sum)
    let mut table: HashMap<u64, (usize, usize, i8, u64)> = HashMap::with_capacity(b * b + 16);
    for i in 0..b {
        let dbl = curve.add_fp(fb[i], fb[i], &mut c);
        if let PtFp::Aff(x, y) = dbl {
            table.entry(x).or_insert((i, i, 1, y));
        }
        for j in (i + 1)..b {
            let sp = curve.add_fp(fb[i], fb[j], &mut c);
            if let PtFp::Aff(x, y) = sp {
                table.entry(x).or_insert((i, j, 1, y));
            }
            let sm = curve.add_fp(fb[i], curve.neg_fp(fb[j]), &mut c);
            if let PtFp::Aff(x, y) = sm {
                table.entry(x).or_insert((i, j, -1, y));
            }
        }
    }

    let need_rels = b + extra_rels;
    let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(need_rels + 16);
    let mut trials = 0u64;
    let max_trials = (n * 4).max(200_000);

    // Random walk T_s = [a_s]G + [b_s]Q using step additions (1 group op per trial)
    let a_step = 1 + rng.next_range(n - 1);
    let b_step = 1 + rng.next_range(n - 1);
    let step_pt = {
        let p1 = curve.mul_fp(a_step, curve.gen, &mut c);
        let p2 = curve.mul_fp(b_step, q, &mut c);
        curve.add_fp(p1, p2, &mut c)
    };
    let mut cur_a = 1 + rng.next_range(n - 1);
    let mut cur_b = 1 + rng.next_range(n - 1);
    let mut cur_pt = {
        let p1 = curve.mul_fp(cur_a, curve.gen, &mut c);
        let p2 = curve.mul_fp(cur_b, q, &mut c);
        curve.add_fp(p1, p2, &mut c)
    };

    for _ in 0..max_trials {
        trials += 1;
        if let PtFp::Aff(tx, ty) = cur_pt {
            if let Some(&(i, j, sj, sy)) = table.get(&tx) {
                // If ty == sy:  P_i + sj*P_j = a*G + b*Q  => P_i + sj*P_j - b*Q = a*G
                // If ty != sy: -(P_i + sj*P_j) = a*G + b*Q => P_i + sj*P_j + b*Q = -a*G
                let mut row = vec![0u64; b + 2];
                row[i] = fp_add(row[i], 1, n);
                if sj > 0 {
                    row[j] = fp_add(row[j], 1, n);
                } else {
                    row[j] = fp_sub(row[j], 1, n);
                }
                if ty == sy {
                    row[b] = fp_sub(0, cur_b, n);
                    row[b + 1] = cur_a;
                } else {
                    row[b] = cur_b;
                    row[b + 1] = fp_sub(0, cur_a, n);
                }
                rel_rows.push(row);
                if rel_rows.len() >= need_rels {
                    if let Some(k_rec) = solve_ic_linear_system(&rel_rows, b, n) {
                        let mut chk = OpCounter::default();
                        let ok = curve.mul_fp(k_rec, curve.gen, &mut chk) == q;
                        if ok {
                            return E2eMethodMetrics {
                                verified: true,
                                k_true,
                                k_rec,
                                group_ops: c.group_ops,
                                fp_muls: c.fp_muls,
                                fp_invs: c.fp_invs,
                                fp_ops: c.weighted_fp_ops(),
                                trials,
                                relations: rel_rows.len() as u64,
                                restarts: 0,
                                z_verified_count: 0,
                            };
                        }
                    }
                }
            }
        }
        cur_pt = curve.add_fp(cur_pt, step_pt, &mut c);
        cur_a = fp_add(cur_a, a_step, n);
        cur_b = fp_add(cur_b, b_step, n);
    }

    E2eMethodMetrics {
        verified: false,
        k_true,
        k_rec: 0,
        group_ops: c.group_ops,
        fp_muls: c.fp_muls,
        fp_invs: c.fp_invs,
        fp_ops: c.weighted_fp_ops(),
        trials,
        relations: rel_rows.len() as u64,
        restarts: 0,
        z_verified_count: 0,
    }
}

/// Trace-fiber E(F_{p^2}) m=2 index calculus solver:
/// Builds pair table in E(F_{p^2}) from line factor base F_ext, indexes by trace-fiber
/// invariant Tr_2(R_i +- R_j), explicitly verifies Z in T_2(E) on every hit, and solves mod N!
pub fn solve_trace_fiber_f2_ic(
    curve: &CurveFp,
    q: PtFp,
    k_true: u64,
    fb_size: usize,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> E2eMethodMetrics {
    let n = curve.order_n;
    let mut c = OpCounter::default();
    let c_line = 1 + rng.next_range(curve.p - 1);

    // Collect fb_size line points with distinct trace x-coordinates
    let mut fb: Vec<PtFp2> = Vec::with_capacity(fb_size);
    let mut seen_tr = HashSet::with_capacity(fb_size * 2);
    let half = (curve.p - 1) / 2;
    for t in 1..=half {
        let x = [c_line, t];
        let x2 = curve.fp2.sqr(x, &mut c);
        let x3 = curve.fp2.mul(x2, x, &mut c);
        let ax = curve.fp2.mul(curve.fp2.embed_fp(curve.a), x, &mut c);
        let rhs = curve.fp2.add(
            curve.fp2.add(x3, ax, &mut c),
            curve.fp2.embed_fp(curve.b),
            &mut c,
        );
        if let Some(y) = curve.fp2.sqrt(rhs) {
            let pt = PtFp2::Aff(x, curve.fp2.canonical_sign(y));
            let tr = curve.trace2(pt, &mut c);
            if let Some(PtFp::Aff(tx, _)) = curve.down_fp2_to_fp(tr) {
                if seen_tr.insert(tx) {
                    fb.push(pt);
                    if fb.len() >= fb_size {
                        break;
                    }
                }
            }
        }
    }
    let b = fb.len();

    // Build pair table in E(F_{p^2}) keyed by x(Tr_2(R_i +- R_j))
    let mut table: HashMap<u64, (usize, usize, i8, u64, PtFp2)> = HashMap::with_capacity(b * b + 16);
    for i in 0..b {
        let s = curve.add_fp2(fb[i], fb[i], &mut c);
        let tr = curve.trace2(s, &mut c);
        if let Some(PtFp::Aff(tx, ty)) = curve.down_fp2_to_fp(tr) {
            table.entry(tx).or_insert((i, i, 1, ty, s));
        }
        for j in (i + 1)..b {
            let sp = curve.add_fp2(fb[i], fb[j], &mut c);
            let trp = curve.trace2(sp, &mut c);
            if let Some(PtFp::Aff(tx, ty)) = curve.down_fp2_to_fp(trp) {
                table.entry(tx).or_insert((i, j, 1, ty, sp));
            }
            let sm = curve.add_fp2(fb[i], curve.neg_fp2(fb[j]), &mut c);
            let trm = curve.trace2(sm, &mut c);
            if let Some(PtFp::Aff(tx, ty)) = curve.down_fp2_to_fp(trm) {
                table.entry(tx).or_insert((i, j, -1, ty, sm));
            }
        }
    }

    let need_rels = b + extra_rels;
    let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(need_rels + 16);
    let mut trials = 0u64;
    let mut z_verified = 0u64;
    let max_trials = (n * 4).max(200_000);

    let a_step = 1 + rng.next_range(n - 1);
    let b_step = 1 + rng.next_range(n - 1);
    let step_pt = {
        let p1 = curve.mul_fp(a_step, curve.gen, &mut c);
        let p2 = curve.mul_fp(b_step, q, &mut c);
        curve.add_fp(p1, p2, &mut c)
    };
    let mut cur_a = 1 + rng.next_range(n - 1);
    let mut cur_b = 1 + rng.next_range(n - 1);
    let mut cur_pt = {
        let p1 = curve.mul_fp(cur_a, curve.gen, &mut c);
        let p2 = curve.mul_fp(cur_b, q, &mut c);
        curve.add_fp(p1, p2, &mut c)
    };

    for _ in 0..max_trials {
        trials += 1;
        // Trace of T_s in E(F_{p^2}) is [2]T_s
        let two_t = curve.add_fp(cur_pt, cur_pt, &mut c);
        if let PtFp::Aff(tx, ty) = two_t {
            if let Some(&(i, j, sj, sy, s_ext)) = table.get(&tx) {
                // Explicitly verify Z = s_ext - (+-T_s) lies in T_2(E) = ker(Tr_2)
                let t_ext = curve.lift_fp_to_fp2(cur_pt);
                let z = if ty == sy {
                    curve.add_fp2(s_ext, curve.neg_fp2(t_ext), &mut c)
                } else {
                    curve.add_fp2(s_ext, t_ext, &mut c)
                };
                assert!(
                    curve.trace2(z, &mut c) == PtFp2::Inf,
                    "trace-fiber Z must lie in ker(Tr_2)"
                );
                z_verified += 1;

                // Relation in E(F_p): Tr(R_i) + sj*Tr(R_j) = +- [2](a*G + b*Q)
                let two_a = fp_add(cur_a, cur_a, n);
                let two_b = fp_add(cur_b, cur_b, n);
                let mut row = vec![0u64; b + 2];
                row[i] = fp_add(row[i], 1, n);
                if sj > 0 {
                    row[j] = fp_add(row[j], 1, n);
                } else {
                    row[j] = fp_sub(row[j], 1, n);
                }
                if ty == sy {
                    row[b] = fp_sub(0, two_b, n);
                    row[b + 1] = two_a;
                } else {
                    row[b] = two_b;
                    row[b + 1] = fp_sub(0, two_a, n);
                }
                rel_rows.push(row);
                if rel_rows.len() >= need_rels {
                    if let Some(k_rec) = solve_ic_linear_system(&rel_rows, b, n) {
                        let mut chk = OpCounter::default();
                        let ok = curve.mul_fp(k_rec, curve.gen, &mut chk) == q;
                        if ok {
                            return E2eMethodMetrics {
                                verified: true,
                                k_true,
                                k_rec,
                                group_ops: c.group_ops,
                                fp_muls: c.fp_muls,
                                fp_invs: c.fp_invs,
                                fp_ops: c.weighted_fp_ops(),
                                trials,
                                relations: rel_rows.len() as u64,
                                restarts: 0,
                                z_verified_count: z_verified,
                            };
                        }
                    }
                }
            }
        }
        cur_pt = curve.add_fp(cur_pt, step_pt, &mut c);
        cur_a = fp_add(cur_a, a_step, n);
        cur_b = fp_add(cur_b, b_step, n);
    }

    E2eMethodMetrics {
        verified: false,
        k_true,
        k_rec: 0,
        group_ops: c.group_ops,
        fp_muls: c.fp_muls,
        fp_invs: c.fp_invs,
        fp_ops: c.weighted_fp_ops(),
        trials,
        relations: rel_rows.len() as u64,
        restarts: 0,
        z_verified_count: z_verified,
    }
}

/// Trace-fiber E(F_{p^3}) m=2 index calculus solver:
/// Builds pair table in E(F_{p^3}) from line factor base F_ext, indexes by trace-fiber
/// invariant Tr_3(R_i +- R_j), explicitly verifies Z in T_3(E) on every hit, and solves mod N!
pub fn solve_trace_fiber_f3_ic(
    curve: &CurveFp,
    q: PtFp,
    k_true: u64,
    fb_size: usize,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> E2eMethodMetrics {
    let n = curve.order_n;
    let mut c = OpCounter::default();
    let c_line = 1 + rng.next_range(curve.p - 1);

    let mut fb: Vec<PtFp3> = Vec::with_capacity(fb_size);
    let mut seen_tr = HashSet::with_capacity(fb_size * 2);
    for t in 1..curve.p {
        let x = [c_line, t, 0];
        let x2 = curve.fp3.sqr(x, &mut c);
        let x3 = curve.fp3.mul(x2, x, &mut c);
        let ax = curve.fp3.mul(curve.fp3.embed_fp(curve.a), x, &mut c);
        let rhs = curve.fp3.add(
            curve.fp3.add(x3, ax, &mut c),
            curve.fp3.embed_fp(curve.b),
            &mut c,
        );
        if let Some(y) = curve.fp3.sqrt(rhs) {
            let pt = PtFp3::Aff(x, curve.fp3.canonical_sign(y));
            let tr = curve.trace3(pt, &mut c);
            if let Some(PtFp::Aff(tx, _)) = curve.down_fp3_to_fp(tr) {
                if seen_tr.insert(tx) {
                    fb.push(pt);
                    if fb.len() >= fb_size {
                        break;
                    }
                }
            }
        }
    }
    let b = fb.len();

    let mut table: HashMap<u64, (usize, usize, i8, u64, PtFp3)> = HashMap::with_capacity(b * b + 16);
    for i in 0..b {
        let s = curve.add_fp3(fb[i], fb[i], &mut c);
        let tr = curve.trace3(s, &mut c);
        if let Some(PtFp::Aff(tx, ty)) = curve.down_fp3_to_fp(tr) {
            table.entry(tx).or_insert((i, i, 1, ty, s));
        }
        for j in (i + 1)..b {
            let sp = curve.add_fp3(fb[i], fb[j], &mut c);
            let trp = curve.trace3(sp, &mut c);
            if let Some(PtFp::Aff(tx, ty)) = curve.down_fp3_to_fp(trp) {
                table.entry(tx).or_insert((i, j, 1, ty, sp));
            }
            let sm = curve.add_fp3(fb[i], curve.neg_fp3(fb[j]), &mut c);
            let trm = curve.trace3(sm, &mut c);
            if let Some(PtFp::Aff(tx, ty)) = curve.down_fp3_to_fp(trm) {
                table.entry(tx).or_insert((i, j, -1, ty, sm));
            }
        }
    }

    let need_rels = b + extra_rels;
    let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(need_rels + 16);
    let mut trials = 0u64;
    let mut z_verified = 0u64;
    let max_trials = (n * 4).max(200_000);

    let a_step = 1 + rng.next_range(n - 1);
    let b_step = 1 + rng.next_range(n - 1);
    let step_pt = {
        let p1 = curve.mul_fp(a_step, curve.gen, &mut c);
        let p2 = curve.mul_fp(b_step, q, &mut c);
        curve.add_fp(p1, p2, &mut c)
    };
    let mut cur_a = 1 + rng.next_range(n - 1);
    let mut cur_b = 1 + rng.next_range(n - 1);
    let mut cur_pt = {
        let p1 = curve.mul_fp(cur_a, curve.gen, &mut c);
        let p2 = curve.mul_fp(cur_b, q, &mut c);
        curve.add_fp(p1, p2, &mut c)
    };

    for _ in 0..max_trials {
        trials += 1;
        let two_t = curve.add_fp(cur_pt, cur_pt, &mut c);
        let three_t = curve.add_fp(two_t, cur_pt, &mut c);
        if let PtFp::Aff(tx, ty) = three_t {
            if let Some(&(i, j, sj, sy, s_ext)) = table.get(&tx) {
                let t_ext = curve.lift_fp_to_fp3(cur_pt);
                let z = if ty == sy {
                    curve.add_fp3(s_ext, curve.neg_fp3(t_ext), &mut c)
                } else {
                    curve.add_fp3(s_ext, t_ext, &mut c)
                };
                assert!(
                    curve.trace3(z, &mut c) == PtFp3::Inf,
                    "trace-fiber Z must lie in ker(Tr_3)"
                );
                z_verified += 1;

                let three_a = fp_mul(3, cur_a, n);
                let three_b = fp_mul(3, cur_b, n);
                let mut row = vec![0u64; b + 2];
                row[i] = fp_add(row[i], 1, n);
                if sj > 0 {
                    row[j] = fp_add(row[j], 1, n);
                } else {
                    row[j] = fp_sub(row[j], 1, n);
                }
                if ty == sy {
                    row[b] = fp_sub(0, three_b, n);
                    row[b + 1] = three_a;
                } else {
                    row[b] = three_b;
                    row[b + 1] = fp_sub(0, three_a, n);
                }
                rel_rows.push(row);
                if rel_rows.len() >= need_rels {
                    if let Some(k_rec) = solve_ic_linear_system(&rel_rows, b, n) {
                        let mut chk = OpCounter::default();
                        let ok = curve.mul_fp(k_rec, curve.gen, &mut chk) == q;
                        if ok {
                            return E2eMethodMetrics {
                                verified: true,
                                k_true,
                                k_rec,
                                group_ops: c.group_ops,
                                fp_muls: c.fp_muls,
                                fp_invs: c.fp_invs,
                                fp_ops: c.weighted_fp_ops(),
                                trials,
                                relations: rel_rows.len() as u64,
                                restarts: 0,
                                z_verified_count: z_verified,
                            };
                        }
                    }
                }
            }
        }
        cur_pt = curve.add_fp(cur_pt, step_pt, &mut c);
        cur_a = fp_add(cur_a, a_step, n);
        cur_b = fp_add(cur_b, b_step, n);
    }

    E2eMethodMetrics {
        verified: false,
        k_true,
        k_rec: 0,
        group_ops: c.group_ops,
        fp_muls: c.fp_muls,
        fp_invs: c.fp_invs,
        fp_ops: c.weighted_fp_ops(),
        trials,
        relations: rel_rows.len() as u64,
        restarts: 0,
        z_verified_count: z_verified,
    }
}

pub fn run_panel2(cfg: &SeedsConfig, panel1_curves: &[CurveFp]) -> Result<Panel2Output, String> {
    let pos_control_rows = run_pos_control(cfg)?;
    let basechange_msolve_rows = run_basechange_msolve(cfg)?;

    // Select 16 curves across 12..18b according to cfg.e2e_curves_per_bit
    let mut taken_by_bit: BTreeMap<u32, usize> = BTreeMap::new();
    let mut e2e_curves: Vec<(usize, &CurveFp)> = Vec::new();
    for (idx, curve) in panel1_curves.iter().enumerate() {
        let cap = cfg.e2e_curves_per_bit.get(&curve.bits).copied().unwrap_or(0);
        let cur = taken_by_bit.entry(curve.bits).or_insert(0);
        if *cur < cap {
            *cur += 1;
            e2e_curves.push((idx, curve));
        }
    }

    let mut rng_tgt = SplitMix64::new(cfg.stream_e2e_targets);
    let mut rng_walk = SplitMix64::new(cfg.stream_e2e_walks);
    let mut e2e_rows = Vec::with_capacity(e2e_curves.len());
    let mut dummy = OpCounter::default();

    for (curve_idx, curve) in e2e_curves {
        let k_true = 2 + rng_tgt.next_range(curve.order_n - 3);
        let q = curve.mul_fp(k_true, curve.gen, &mut dummy);
        let fb_size = (cfg.e2e_ic_fb_scale * (curve.order_n as f64).cbrt()).ceil() as usize;

        let rho = solve_pollard_rho_w16(curve, q, k_true, cfg.e2e_rho_walk_width, &mut rng_walk);
        let direct_ic = solve_direct_fp_m2_ic(
            curve,
            q,
            k_true,
            fb_size,
            cfg.e2e_ic_extra_relations,
            &mut rng_walk,
        );
        let f2_ic = solve_trace_fiber_f2_ic(
            curve,
            q,
            k_true,
            fb_size,
            cfg.e2e_ic_extra_relations,
            &mut rng_walk,
        );
        let f3_ic = solve_trace_fiber_f3_ic(
            curve,
            q,
            k_true,
            fb_size,
            cfg.e2e_ic_extra_relations,
            &mut rng_walk,
        );

        e2e_rows.push(E2eCurveRow {
            curve_idx,
            family: curve.family,
            bits: curve.bits,
            p: curve.p,
            order_n: curve.order_n,
            fb_size,
            rho,
            direct_ic,
            f2_ic,
            f3_ic,
        });
    }

    let pos_control_total = pos_control_rows.len();
    let pos_control_parity_ok = pos_control_rows.iter().filter(|r| r.parity_exact).count();
    let pos_control_min_d_f4 = pos_control_rows.iter().map(|r| r.d_f4).min().unwrap_or(0);
    let pos_control_max_d_f4 = pos_control_rows.iter().map(|r| r.d_f4).max().unwrap_or(0);
    let pos_control_min_cells = pos_control_rows
        .iter()
        .map(|r| r.peak_cells)
        .min()
        .unwrap_or(0);
    let pos_control_max_cells = pos_control_rows
        .iter()
        .map(|r| r.peak_cells)
        .max()
        .unwrap_or(0);

    let basechange_cells_total = basechange_msolve_rows.len();
    let basechange_direct_parity_ok = basechange_msolve_rows
        .iter()
        .filter(|r| r.direct_parity)
        .count();
    let basechange_f2_parity_ok = basechange_msolve_rows
        .iter()
        .filter(|r| r.ext_f2_parity)
        .count();
    let basechange_f3_oracle_parity_ok = basechange_msolve_rows
        .iter()
        .filter(|r| r.ext_f3_oracle_parity)
        .count();
    let basechange_min_f2_cell_inflation = basechange_msolve_rows
        .iter()
        .map(|r| r.f2_cell_inflation)
        .fold(f64::INFINITY, f64::min);
    let basechange_max_f2_cell_inflation = basechange_msolve_rows
        .iter()
        .map(|r| r.f2_cell_inflation)
        .fold(0.0, f64::max);

    let e2e_total_solves = e2e_rows.len() * 4;
    let e2e_verified_solves = e2e_rows
        .iter()
        .map(|r| {
            usize::from(r.rho.verified)
                + usize::from(r.direct_ic.verified)
                + usize::from(r.f2_ic.verified)
                + usize::from(r.f3_ic.verified)
        })
        .sum();

    let e2e_mean_f2_fp_ops_ratio = e2e_rows
        .iter()
        .map(|r| (r.f2_ic.fp_ops as f64) / (r.direct_ic.fp_ops.max(1) as f64))
        .sum::<f64>()
        / (e2e_rows.len().max(1) as f64);
    let e2e_mean_f3_fp_ops_ratio = e2e_rows
        .iter()
        .map(|r| (r.f3_ic.fp_ops as f64) / (r.direct_ic.fp_ops.max(1) as f64))
        .sum::<f64>()
        / (e2e_rows.len().max(1) as f64);

    let e2e_mean_f2_yield_ratio = e2e_rows
        .iter()
        .map(|r| {
            let y_dir = (r.direct_ic.relations as f64) / (r.direct_ic.trials.max(1) as f64);
            let y_f2 = (r.f2_ic.relations as f64) / (r.f2_ic.trials.max(1) as f64);
            y_f2 / y_dir.max(1e-12)
        })
        .sum::<f64>()
        / (e2e_rows.len().max(1) as f64);
    let e2e_mean_f3_yield_ratio = e2e_rows
        .iter()
        .map(|r| {
            let y_dir = (r.direct_ic.relations as f64) / (r.direct_ic.trials.max(1) as f64);
            let y_f3 = (r.f3_ic.relations as f64) / (r.f3_ic.trials.max(1) as f64);
            y_f3 / y_dir.max(1e-12)
        })
        .sum::<f64>()
        / (e2e_rows.len().max(1) as f64);

    let rows_18: Vec<&E2eCurveRow> = e2e_rows.iter().filter(|r| r.bits == 18).collect();
    let mean_s_fp = |f: fn(&E2eCurveRow) -> u64| -> f64 {
        if rows_18.is_empty() {
            return 0.0;
        }
        rows_18
            .iter()
            .map(|r| (f(r) as f64) / (r.order_n as f64).sqrt())
            .sum::<f64>()
            / (rows_18.len() as f64)
    };
    let e2e_18b_rho_s_fp = mean_s_fp(|r| r.rho.fp_ops);
    let e2e_18b_direct_s_fp = mean_s_fp(|r| r.direct_ic.fp_ops);
    let e2e_18b_f2_s_fp = mean_s_fp(|r| r.f2_ic.fp_ops);
    let e2e_18b_f3_s_fp = mean_s_fp(|r| r.f3_ic.fp_ops);

    Ok(Panel2Output {
        pos_control_rows,
        basechange_msolve_rows,
        e2e_rows,
        pos_control_total,
        pos_control_parity_ok,
        pos_control_min_d_f4,
        pos_control_max_d_f4,
        pos_control_min_cells,
        pos_control_max_cells,
        basechange_cells_total,
        basechange_direct_parity_ok,
        basechange_f2_parity_ok,
        basechange_f3_oracle_parity_ok,
        basechange_min_f2_cell_inflation,
        basechange_max_f2_cell_inflation,
        e2e_total_solves,
        e2e_verified_solves,
        e2e_mean_f2_fp_ops_ratio,
        e2e_mean_f3_fp_ops_ratio,
        e2e_mean_f2_yield_ratio,
        e2e_mean_f3_yield_ratio,
        e2e_18b_rho_s_fp,
        e2e_18b_direct_s_fp,
        e2e_18b_f2_s_fp,
        e2e_18b_f3_s_fp,
    })
}
