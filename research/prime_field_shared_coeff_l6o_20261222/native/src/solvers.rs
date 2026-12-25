use std::collections::HashMap;
use std::time::Instant;

use crate::field_ec::{
    fp_add, fp_batch_inv, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub, fr_inv, fr_mul, CosetBase,
    Curve, OpCounts, Pt, Rng,
};
use crate::msolve_f4::{expand_graeffe_system, run_msolve_system, MsolveStatus};
use crate::poly_circuits::{
    eval_graeffe_sym, eval_graeffe_sym_with_target, eval_quotient_mod_u, eval_quotient_mod_u_raw,
    expand_target_binom, plant_section_params, split_all_fp_roots, PolyFp, SectionEval,
};

#[derive(Clone, Debug)]
struct SparseRow {
    entries: Vec<(usize, u64)>, // sorted by col, entries[0].1 == 1
    c_g: u64,
    c_q: u64,
}

/// Exact sparse Gaussian echelon solver modulo prime group order `r`.
/// Maintains rows `sum_{(col, w)} w * log(P_col) + c_g + c_q * x == 0 (mod r)`.
pub struct SparseEchelon {
    pub r: u64,
    pivots: Vec<Option<SparseRow>>,
    pub pivot_count: usize,
    pub relations_inserted: usize,
}

impl SparseEchelon {
    pub fn new(num_cols: usize, r: u64) -> Self {
        Self {
            r,
            pivots: vec![None; num_cols],
            pivot_count: 0,
            relations_inserted: 0,
        }
    }

    pub fn insert_relation(
        &mut self,
        raw_cols: &[(usize, i64)],
        mut c_g: u64,
        mut c_q: u64,
        ops: &mut OpCounts,
    ) -> Option<u64> {
        let r = self.r;
        c_g %= r;
        c_q %= r;
        let mut entries: Vec<(usize, u64)> = Vec::with_capacity(raw_cols.len());
        for &(col, signed_w) in raw_cols {
            let w = if signed_w >= 0 {
                (signed_w as u64) % r
            } else {
                let mag = ((-signed_w) as u64) % r;
                if mag == 0 { 0 } else { r - mag }
            };
            if w != 0 {
                entries.push((col, w));
            }
        }
        entries.sort_unstable_by_key(|e| e.0);
        // Merge duplicate columns
        let mut merged: Vec<(usize, u64)> = Vec::with_capacity(entries.len());
        for (col, w) in entries {
            if let Some(last) = merged.last_mut() {
                if last.0 == col {
                    last.1 = fp_add(last.1, w, r);
                    if last.1 == 0 {
                        merged.pop();
                    }
                    continue;
                }
            }
            merged.push((col, w));
        }
        self.relations_inserted += 1;

        while let Some(&(piv_col, lead_w)) = merged.first() {
            if let Some(piv_row) = &self.pivots[piv_col] {
                // Subtract `lead_w * piv_row` from `(merged, c_g, c_q)`
                let mut next_entries = Vec::with_capacity(merged.len() + piv_row.entries.len());
                let (mut i, mut j) = (1usize, 1usize);
                while i < merged.len() && j < piv_row.entries.len() {
                    let (ca, wa) = merged[i];
                    let (cb, wb) = piv_row.entries[j];
                    if ca < cb {
                        next_entries.push((ca, wa));
                        i += 1;
                    } else if cb < ca {
                        let sub_w = fr_mul(lead_w, wb, r, ops);
                        let neg_w = if sub_w == 0 { 0 } else { r - sub_w };
                        if neg_w != 0 {
                            next_entries.push((cb, neg_w));
                        }
                        j += 1;
                    } else {
                        let sub_w = fr_mul(lead_w, wb, r, ops);
                        let diff = fp_sub(wa, sub_w, r);
                        if diff != 0 {
                            next_entries.push((ca, diff));
                        }
                        i += 1;
                        j += 1;
                    }
                }
                if i < merged.len() {
                    next_entries.extend_from_slice(&merged[i..]);
                }
                while j < piv_row.entries.len() {
                    let (cb, wb) = piv_row.entries[j];
                    let sub_w = fr_mul(lead_w, wb, r, ops);
                    if sub_w != 0 {
                        next_entries.push((cb, r - sub_w));
                    }
                    j += 1;
                }
                let sub_g = fr_mul(lead_w, piv_row.c_g, r, ops);
                let sub_q = fr_mul(lead_w, piv_row.c_q, r, ops);
                c_g = fp_sub(c_g, sub_g, r);
                c_q = fp_sub(c_q, sub_q, r);
                merged = next_entries;
            } else {
                // Normalize row by `lead_w^{-1} mod r` and install pivot
                let inv_lead = fr_inv(lead_w, r, ops).expect("nonzero mod prime r");
                merged[0].1 = 1;
                for item in merged.iter_mut().skip(1) {
                    item.1 = fr_mul(item.1, inv_lead, r, ops);
                }
                c_g = fr_mul(c_g, inv_lead, r, ops);
                c_q = fr_mul(c_q, inv_lead, r, ops);
                self.pivots[piv_col] = Some(SparseRow {
                    entries: merged,
                    c_g,
                    c_q,
                });
                self.pivot_count += 1;
                return None;
            }
        }

        // All factor-base unknowns eliminated: `c_g + c_q * x == 0 (mod r)`!
        if c_q != 0 {
            let inv_cq = fr_inv(c_q, r, ops).expect("c_q != 0 mod prime r");
            let neg_cg = if c_g == 0 { 0 } else { r - c_g };
            let x = fr_mul(neg_cg, inv_cq, r, ops);
            return Some(x);
        }
        None
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SharedDlpMode {
    PerRootPkm,
    QuotientModU,
    GraeffeTower,
}

#[derive(Clone, Debug)]
pub struct BlindSolveRecord {
    pub arm: &'static str,
    pub recovered_x: u64,
    pub verified: bool,
    pub abel_violations: u64,
    pub trials_or_steps: u64,
    pub full_relations: usize,
    pub repeated_root_relations: usize,
    pub echelon_pivots: usize,
    pub ops: OpCounts,
    pub ops30: u64,
    pub setup_ns: u64,
    pub search_ns: u64,
    pub total_ns: u64,
}

/// Cold blind ECDLP solver over `L(6O)` (`k = 5`, `deg A = 3, deg B <= 1`) using Hermite `[3]R_1 + R_2`
/// osculating sections (`deg U = 2`) filtered by `per_root_pkm`, `quotient_mod_u`, or `graeffe_tower`.
pub fn solve_l6o_shared_dlp(
    curve: &Curve,
    q_target: Pt,
    seed: u64,
    mode: SharedDlpMode,
) -> BlindSolveRecord {
    let arm_name = match mode {
        SharedDlpMode::PerRootPkm => "per_root_pkm_l6o_dlp",
        SharedDlpMode::QuotientModU => "quotient_mod_u_l6o_dlp",
        SharedDlpMode::GraeffeTower => "graeffe_tower_l6o_dlp",
    };
    let t_start = Instant::now();
    let mut ops = OpCounts::default();
    let p = curve.p;
    let r = curve.r;
    let t = curve.panel3_coset_t;
    let base = CosetBase::build(curve, t, &mut ops);
    let target_binom = expand_target_binom(2, base.c0, p, &mut ops);
    let setup_ns = t_start.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut rng = Rng::new(seed);
    let mut split_rng = Rng::new(seed ^ 0x7777_8888_9999_AAAA);
    let mut echelon = SparseEchelon::new(base.fb_pts.len(), r);

    // Initialize two running probe points R1 = [a1]G + [b1]Q and R2 = [a2]G + [b2]Q
    let mut a1 = rng.next_nonzero_mod(r);
    let mut b1 = rng.next_nonzero_mod(r);
    let mut r1 = curve.add(
        curve.scalar_mul(a1, curve.g, &mut ops),
        curve.scalar_mul(b1, q_target, &mut ops),
        &mut ops,
    );
    let mut a2 = rng.next_nonzero_mod(r);
    let mut b2 = rng.next_nonzero_mod(r);
    let mut r2 = curve.add(
        curve.scalar_mul(a2, curve.g, &mut ops),
        curve.scalar_mul(b2, q_target, &mut ops),
        &mut ops,
    );
    let g_plus_q = curve.add(curve.g, q_target, &mut ops);

    let mut trials = 0u64;
    let mut full_relations = 0usize;
    let mut repeated_root_relations = 0usize;
    let mut abel_violations = 0u64;
    let max_probe_pairs = 200_000usize;
    let sweep_per_pair = (p - 1).min(512) as usize;

    let mut recovered_x = None;
    for pair_step in 0..max_probe_pairs {
        if recovered_x.is_some() {
            break;
        }
        // Advance R1, R2 cleanly
        if pair_step > 0 {
            if (pair_step & 1) == 0 {
                r1 = curve.add(r1, curve.g, &mut ops);
                a1 = fp_add(a1, 1, r);
                r2 = curve.add(r2, g_plus_q, &mut ops);
                a2 = fp_add(a2, 1, r);
                b2 = fp_add(b2, 1, r);
            } else {
                r1 = curve.add(r1, q_target, &mut ops);
                b1 = fp_add(b1, 1, r);
                r2 = curve.add(r2, curve.g, &mut ops);
                a2 = fp_add(a2, 1, r);
            }
        }
        if r1.inf || r2.inf || r1.x == 0 || r2.x == 0 || r1.y == 0 || r1.x == r2.x {
            continue;
        }
        let (x1, y1) = (r1.x, r1.y);
        let (x2, y2) = (r2.x, r2.y);

        // Batch-invert `[2*y1, x1^3 * x2]` together in 1 inversion, then K0!
        let two_y1 = fp_add(y1, y1, p);
        let x1_2 = fp_sqr(x1, p, &mut ops);
        let x1_3 = fp_mul(x1_2, x1, p, &mut ops);
        let x1_3_x2 = fp_mul(x1_3, x2, p, &mut ops);
        let mut inv2 = [0u64; 2];
        fp_batch_inv(&[two_y1, x1_3_x2], &mut inv2, p, &mut ops);
        let inv_2y1 = inv2[0];
        let inv_x13_x2 = inv2[1];

        let three_x1_2 = fp_add(fp_add(x1_2, x1_2, p), x1_2, p);
        let c1 = fp_mul(fp_add(three_x1_2, curve.a, p), inv_2y1, p, &mut ops);
        let three_x1 = fp_add(fp_add(x1, x1, p), x1, p);
        let c1_2 = fp_sqr(c1, p, &mut ops);
        let c2 = fp_mul(fp_sub(three_x1, c1_2, p), inv_2y1, p, &mut ops);

        let dx = fp_sub(x2, x1, p);
        let dx2 = fp_sqr(dx, p, &mut ops);
        let dx3 = fp_mul(dx2, dx, p, &mut ops);
        let dy = fp_sub(y2, y1, p);
        let lin_rem = fp_sub(dy, fp_mul(c1, dx, p, &mut ops), p);
        let k0 = fp_sub(lin_rem, fp_mul(c2, dx2, p, &mut ops), p);
        if k0 == 0 {
            continue;
        }
        let inv_k0 = match fp_inv(k0, p, &mut ops) {
            Some(v) => v,
            None => continue,
        };
        let k1 = fp_mul(dx, lin_rem, p, &mut ops);
        // b0'(s) = alpha0 + alpha1 * s
        let alpha0 = fp_neg(fp_mul(dx3, inv_k0, p, &mut ops), p);
        let alpha1 = fp_neg(fp_mul(k1, inv_k0, p, &mut ops), p);

        // Precompute probe RHS in group order r: 3*(a1, b1) + (a2, b2)
        let cg_probe = (3 * (a1 as u128) + (a2 as u128)) % (r as u128);
        let cq_probe = (3 * (b1 as u128) + (b2 as u128)) % (r as u128);
        let three_x1_mod = three_x1;

        let s_start = rng.next_mod(p);
        let s_stride = 1 + (rng.next_mod(p - 1));

        for step_s in 0..sweep_per_pair {
            let s = ((s_start as u128 + (step_s as u128) * (s_stride as u128)) % (p as u128)) as u64;
            trials += 1;

            // b0' = alpha0 + alpha1 * s
            let b0p = fp_add(alpha0, fp_mul(alpha1, s, p, &mut ops), p);
            if s == 0 && b0p == 0 {
                continue;
            }
            // a0' = -b0' * y1; a1' = -b0'*c1 - s*y1; a2' = -b0'*c2 - s*c1
            let a0p = fp_neg(fp_mul(b0p, y1, p, &mut ops), p);
            let a1p = fp_neg(
                fp_add(fp_mul(b0p, c1, p, &mut ops), fp_mul(s, y1, p, &mut ops), p),
                p,
            );
            let a2p = fp_neg(
                fp_add(fp_mul(b0p, c2, p, &mut ops), fp_mul(s, c1, p, &mut ops), p),
                p,
            );

            // u1 = 2*a2' - s^2 - 3*x1 + x2
            let s2_sq = fp_sqr(s, p, &mut ops);
            let two_a2p = fp_add(a2p, a2p, p);
            let u1 = fp_add(fp_sub(fp_sub(two_a2p, s2_sq, p), three_x1_mod, p), x2, p);

            // Evaluate B(0) = b0' - s*x1 and A(0) = -x1^3 + a2'*x1^2 - a1'*x1 + a0'
            let b_at_0 = fp_sub(b0p, fp_mul(s, x1, p, &mut ops), p);
            let a_at_0 = fp_add(
                fp_sub(fp_mul(a2p, x1_2, p, &mut ops), x1_3, p),
                fp_sub(a0p, fp_mul(a1p, x1, p, &mut ops), p),
                p,
            );
            let norm_0 = fp_sub(
                fp_sqr(a_at_0, p, &mut ops),
                fp_mul(curve.b, fp_sqr(b_at_0, p, &mut ops), p, &mut ops),
                p,
            );
            let u0 = fp_mul(norm_0, inv_x13_x2, p, &mut ops);
            let u_coeffs = [u0, u1, 1u64];

            // Test membership via the selected circuit!
            let maybe_roots: Option<[u64; 2]> = match mode {
                SharedDlpMode::PerRootPkm => {
                    let u_poly = PolyFp::from_vec(u_coeffs.to_vec());
                    if let Some(rts) = split_all_fp_roots(&u_poly, p, &mut split_rng, &mut ops) {
                        if rts.len() == 2 {
                            let mut ok = true;
                            for &rx in &rts {
                                let mut v = rx;
                                for _ in 0..t {
                                    v = fp_sqr(v, p, &mut ops);
                                }
                                if v != base.c0 {
                                    ok = false;
                                    break;
                                }
                            }
                            if ok {
                                Some([rts[0], rts[1]])
                            } else {
                                None
                            }
                        } else {
                            None
                        }
                    } else {
                        None
                    }
                }
                SharedDlpMode::QuotientModU => {
                    if eval_quotient_mod_u_raw(&u_coeffs, t, base.c0, p, &mut ops) {
                        let u_poly = PolyFp::from_vec(u_coeffs.to_vec());
                        split_all_fp_roots(&u_poly, p, &mut split_rng, &mut ops)
                            .and_then(|v| if v.len() == 2 { Some([v[0], v[1]]) } else { None })
                    } else {
                        None
                    }
                }
                SharedDlpMode::GraeffeTower => {
                    if eval_graeffe_sym_with_target(&u_coeffs, t, &target_binom, p, &mut ops) {
                        let u_poly = PolyFp::from_vec(u_coeffs.to_vec());
                        split_all_fp_roots(&u_poly, p, &mut split_rng, &mut ops)
                            .and_then(|v| if v.len() == 2 { Some([v[0], v[1]]) } else { None })
                    } else {
                        None
                    }
                }
            };

            let roots = match maybe_roots {
                Some(r_pair) => r_pair,
                None => continue,
            };

            // Explicit coprimality check on (A_s, B_s):
            // In T = X - x1 coordinates, A(T) = T^3 + a2'*T^2 + a1'*T + a0', B(T) = s*T + b0'.
            if s != 0 {
                // Homogeneous resultant s^3 * A(-b0'/s) = -b0'^3 + a2'*b0'^2*s - a1'*b0'*s^2 + a0'*s^3 != 0
                let b0p2 = fp_sqr(b0p, p, &mut ops);
                let b0p3 = fp_mul(b0p2, b0p, p, &mut ops);
                let s3 = fp_mul(s2_sq, s, p, &mut ops);
                let res = fp_add(
                    fp_sub(fp_mul(a2p, fp_mul(b0p2, s, p, &mut ops), p, &mut ops), b0p3, p),
                    fp_sub(
                        fp_mul(a0p, s3, p, &mut ops),
                        fp_mul(a1p, fp_mul(b0p, s2_sq, p, &mut ops), p, &mut ops),
                        p,
                    ),
                    p,
                );
                if res == 0 {
                    continue;
                }
            } else if b0p == 0 {
                continue;
            }

            // Reject accidental collision with x1 or x2 so exact multiplicity at roots[0], roots[1] is clean
            if roots[0] == x1 || roots[0] == x2 || roots[1] == x1 || roots[1] == x2 {
                continue;
            }

            // Recover unique curve signs y_i = -A_s(r_i) / B_s(r_i) in O(1)!
            let mut rel_cols: Vec<(usize, i64)> = Vec::with_capacity(2);
            let mut q_recovered = Vec::with_capacity(2);
            let mut valid_hit = true;
            for &rx in &roots {
                let fb_idx = base.x_to_fb[rx as usize];
                if fb_idx == CosetBase::NO_FB {
                    valid_hit = false;
                    break;
                }
                let tr = fp_sub(rx, x1, p);
                let tr2 = fp_sqr(tr, p, &mut ops);
                let tr3 = fp_mul(tr2, tr, p, &mut ops);
                let aval = fp_add(
                    fp_add(tr3, fp_mul(a2p, tr2, p, &mut ops), p),
                    fp_add(fp_mul(a1p, tr, p, &mut ops), a0p, p),
                    p,
                );
                let bval = fp_add(fp_mul(s, tr, p, &mut ops), b0p, p);
                if bval == 0 {
                    valid_hit = false;
                    break;
                }
                let inv_b = fp_inv(bval, p, &mut ops).unwrap();
                let ry = fp_neg(fp_mul(aval, inv_b, p, &mut ops), p);
                let fb_pt = base.fb_pts[fb_idx as usize];
                let sign = if ry == fb_pt.y {
                    1i64
                } else if fp_add(ry, fb_pt.y, p) == 0 {
                    -1i64
                } else {
                    valid_hit = false;
                    break;
                };
                rel_cols.push((fb_idx as usize, sign));
                q_recovered.push(Pt::affine(rx, ry));
            }
            if !valid_hit {
                abel_violations += 1;
                continue;
            }

            // Exact Abel-sum verification: [3]R1 + R2 + Q5 + Q6 == O
            let r1_2 = curve.double(r1, &mut ops);
            let r1_3 = curve.add(r1_2, r1, &mut ops);
            let sum_probes = curve.add(r1_3, r2, &mut ops);
            let sum_q = curve.add(q_recovered[0], q_recovered[1], &mut ops);
            let total_abel = curve.add(sum_probes, sum_q, &mut ops);
            if !total_abel.inf {
                abel_violations += 1;
                continue;
            }

            full_relations += 1;
            if roots[0] == roots[1] {
                repeated_root_relations += 1;
            }
            if let Some(x_sol) =
                echelon.insert_relation(&rel_cols, cg_probe as u64, cq_probe as u64, &mut ops)
            {
                recovered_x = Some(x_sol);
                break;
            }
        }
    }

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_start.elapsed().as_nanos() as u64;
    let x = recovered_x.expect("L(6O) shared-circuit solver must converge within bounded cap");
    let mut verify_ops = OpCounts::default();
    let check_pt = curve.scalar_mul(x, curve.g, &mut verify_ops);
    let verified = check_pt == q_target;

    BlindSolveRecord {
        arm: arm_name,
        recovered_x: x,
        verified,
        abel_violations,
        trials_or_steps: trials,
        full_relations,
        repeated_root_relations,
        echelon_pivots: echelon.pivot_count,
        ops30: ops.ops30(),
        ops,
        setup_ns,
        search_ns,
        total_ns,
    }
}

/// Engineered asymmetric `(3+2)` `L(6O)` (`k = 5`) factor-base MITM cold blind ECDLP solver
/// (`a_setup = 2 < 5/2 = 2.5`), additionally cross-checking every discovered 6-point relation
/// on the full degree-5 `L(6O)` `graeffe_sym` and `quotient_mod_u` circuits!
pub fn solve_engineered_mitm_l6o_dlp(curve: &Curve, q_target: Pt, seed: u64) -> BlindSolveRecord {
    let t_start = Instant::now();
    let mut ops = OpCounts::default();
    let p = curve.p;
    let r = curve.r;
    let t = curve.mitm_t;
    let base = CosetBase::build(curve, t, &mut ops);
    let m_fb = base.fb_pts.len();
    assert!(m_fb >= 5, "coset factor base must contain >= 5 curve points");

    // Build signed factor-base list `[+P_0, -P_0, +P_1, -P_1, ...]`
    let mut signed_fb: Vec<(Pt, usize, i64)> = Vec::with_capacity(2 * m_fb);
    for (idx, &pt) in base.fb_pts.iter().enumerate() {
        signed_fb.push((pt, idx, 1));
        if pt.y != 0 {
            signed_fb.push((curve.neg(pt), idx, -1));
        }
    }
    let n_sfb = signed_fb.len();

    // Baby-step table of `- (Q_1 + Q_2)` (`i1 <= i2`, avoiding Q_2 == -Q_1), setup exponent a = 2 < 2.5!
    let mut baby_map: HashMap<(u64, u64), (usize, i64, usize, i64)> =
        HashMap::with_capacity(n_sfb * (n_sfb + 1) / 2);
    let mut lhs_b = Vec::new();
    let mut rhs_b = Vec::new();
    let mut meta_b = Vec::new();
    for i in 0..n_sfb {
        for j in i..n_sfb {
            if signed_fb[i].1 == signed_fb[j].1 && signed_fb[i].2 != signed_fb[j].2 {
                continue;
            }
            lhs_b.push(signed_fb[i].0);
            rhs_b.push(signed_fb[j].0);
            meta_b.push((signed_fb[i].1, signed_fb[i].2, signed_fb[j].1, signed_fb[j].2));
        }
    }
    let mut sum_b = vec![Pt::INF; lhs_b.len()];
    for chunk_start in (0..lhs_b.len()).step_by(64) {
        let end = (chunk_start + 64).min(lhs_b.len());
        curve.batch_add(
            &lhs_b[chunk_start..end],
            &rhs_b[chunk_start..end],
            &mut sum_b[chunk_start..end],
            &mut ops,
        );
    }
    for (idx, &pt) in sum_b.iter().enumerate() {
        if !pt.inf {
            let neg_pt = curve.neg(pt);
            ops.table_ops += 1;
            baby_map.entry((neg_pt.x, neg_pt.y)).or_insert(meta_b[idx]);
        }
    }

    // Precompute unordered 3-sums `Q_3 + Q_4 + Q_5`? No: to respect strict setup gate `a < 5/2 = 2.5`,
    // reusable setup MUST stay O(|B|^2) (`a = 2`), so 3-sums are evaluated per-probe on the fly
    // from the O(|B|^2) 2-sum array `sum_b`!
    let two_sums: Vec<(Pt, usize, i64, usize, i64)> = sum_b
        .into_iter()
        .zip(meta_b)
        .filter(|(pt, _)| !pt.inf)
        .map(|(pt, (c1, s1, c2, s2))| (pt, c1, s1, c2, s2))
        .collect();
    let setup_ns = t_start.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut rng = Rng::new(seed);
    let mut echelon = SparseEchelon::new(m_fb, r);
    let mut a_r = rng.next_nonzero_mod(r);
    let mut b_r = rng.next_nonzero_mod(r);
    let mut r_pt = curve.add(
        curve.scalar_mul(a_r, curve.g, &mut ops),
        curve.scalar_mul(b_r, q_target, &mut ops),
        &mut ops,
    );

    let mut trials = 0u64;
    let mut full_relations = 0usize;
    let mut repeated_root_relations = 0usize;
    let mut abel_violations = 0u64;
    let mut recovered_x = None;

    let batch_w = 64usize;
    let mut lhs_q = Vec::with_capacity(batch_w);
    let mut rhs_q = Vec::with_capacity(batch_w);
    let mut meta_q = Vec::with_capacity(batch_w);
    let mut out_q = vec![Pt::INF; batch_w];

    for probe_idx in 0..50_000usize {
        if recovered_x.is_some() {
            break;
        }
        if probe_idx > 0 {
            if (probe_idx & 1) == 0 {
                r_pt = curve.add(r_pt, curve.g, &mut ops);
                a_r = fp_add(a_r, 1, r);
            } else {
                r_pt = curve.add(r_pt, q_target, &mut ops);
                b_r = fp_add(b_r, 1, r);
            }
        }
        if r_pt.inf {
            continue;
        }
        // First batch-compute `R + Q_5` for all signed_fb `Q_5`
        let mut r_plus_q5 = vec![Pt::INF; n_sfb];
        let r_vec = vec![r_pt; n_sfb];
        let q5_pts: Vec<Pt> = signed_fb.iter().map(|e| e.0).collect();
        curve.batch_add(&r_vec, &q5_pts, &mut r_plus_q5, &mut ops);

        'probe_scan: for (idx5, &rq5) in r_plus_q5.iter().enumerate() {
            if rq5.inf {
                continue;
            }
            let (_, c5, s5) = signed_fb[idx5];
            // Scan 2-sums `(Q_3 + Q_4)` in chunks of 64
            let mut cursor = 0usize;
            while cursor < two_sums.len() {
                lhs_q.clear();
                rhs_q.clear();
                meta_q.clear();
                while cursor < two_sums.len() && lhs_q.len() < batch_w {
                    let (pt34, c3, s3, c4, s4) = two_sums[cursor];
                    cursor += 1;
                    // Avoid trivial internal P + (-P) cancellation
                    if (c5 == c3 && s5 != s3) || (c5 == c4 && s5 != s4) {
                        continue;
                    }
                    lhs_q.push(rq5);
                    rhs_q.push(pt34);
                    meta_q.push((c3, s3, c4, s4));
                }
                if lhs_q.is_empty() {
                    continue;
                }
                let cur_len = lhs_q.len();
                curve.batch_add(&lhs_q, &rhs_q, &mut out_q[..cur_len], &mut ops);
                trials += cur_len as u64;
                for k_i in 0..cur_len {
                    let cand = out_q[k_i];
                    if cand.inf {
                        continue;
                    }
                    ops.table_ops += 1;
                    if let Some(&(c1, s1, c2, s2)) = baby_map.get(&(cand.x, cand.y)) {
                        let (c3, s3, c4, s4) = meta_q[k_i];
                        let cols = [(c1, s1), (c2, s2), (c3, s3), (c4, s4), (c5, s5)];
                        // Reject any P + (-P) pair across baby & giant halves so section lives in exact L(6O) \ L(5O)
                        let mut has_opp = false;
                        for u in 0..5 {
                            for v in (u + 1)..5 {
                                if cols[u].0 == cols[v].0 && cols[u].1 != cols[v].1 {
                                    has_opp = true;
                                }
                            }
                        }
                        if has_opp {
                            continue;
                        }
                        let q_pts: Vec<Pt> = cols
                            .iter()
                            .map(|&(ci, si)| {
                                if si > 0 {
                                    base.fb_pts[ci]
                                } else {
                                    curve.neg(base.fb_pts[ci])
                                }
                            })
                            .collect();
                        if q_pts.iter().any(|&qp| qp.x == r_pt.x && qp.y != r_pt.y) {
                            continue;
                        }
                        // Cross-verify exact L(6O) (`k = 5`) section & Graeffe/Quotient circuits!
                        let mut check_ops = OpCounts::default();
                        if let Some(s_params) =
                            plant_section_params(curve, r_pt, &q_pts, &mut check_ops)
                        {
                            let sec = SectionEval::build(curve, r_pt, 5, &s_params, &mut check_ops);
                            if !eval_graeffe_sym(&sec, t, base.c0, p, &mut check_ops) {
                                abel_violations += 1;
                                continue;
                            }
                            let mut xs: Vec<u64> = q_pts.iter().map(|pt| pt.x).collect();
                            xs.sort_unstable();
                            let is_sqfr = xs.windows(2).all(|w| w[0] != w[1]);
                            if is_sqfr && !eval_quotient_mod_u(&sec, t, base.c0, p, &mut check_ops)
                            {
                                abel_violations += 1;
                                continue;
                            }
                            if !is_sqfr {
                                repeated_root_relations += 1;
                            }
                        }
                        full_relations += 1;
                        if let Some(x_sol) = echelon.insert_relation(&cols, a_r, b_r, &mut ops) {
                            recovered_x = Some(x_sol);
                            break 'probe_scan;
                        }
                        // Move to next independent probe R once one relation is extracted from this R
                        break 'probe_scan;
                    }
                }
            }
        }
    }

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_start.elapsed().as_nanos() as u64;
    let x = recovered_x.expect("engineered L(6O) MITM solver must converge");
    let mut verify_ops = OpCounts::default();
    let verified = curve.scalar_mul(x, curve.g, &mut verify_ops) == q_target;

    BlindSolveRecord {
        arm: "engineered_mitm_l6o_dlp",
        recovered_x: x,
        verified,
        abel_violations,
        trials_or_steps: trials,
        full_relations,
        repeated_root_relations,
        echelon_pivots: echelon.pivot_count,
        ops30: ops.ops30(),
        ops,
        setup_ns,
        search_ns,
        total_ns,
    }
}

/// Engineered `(2+1)` `L(4O)` (`k = 3`) MITM baseline for Sub-Panel 3b (`c12_3329`, `t = 3`).
pub fn solve_engineered_mitm_k3_dlp(curve: &Curve, q_target: Pt, seed: u64) -> BlindSolveRecord {
    let t_start = Instant::now();
    let mut ops = OpCounts::default();
    let r = curve.r;
    let base = CosetBase::build(curve, curve.mitm_t, &mut ops);
    let m_fb = base.fb_pts.len();
    let mut signed_fb: Vec<(Pt, usize, i64)> = Vec::with_capacity(2 * m_fb);
    for (idx, &pt) in base.fb_pts.iter().enumerate() {
        signed_fb.push((pt, idx, 1));
        if pt.y != 0 {
            signed_fb.push((curve.neg(pt), idx, -1));
        }
    }
    // Setup a = 1 < 3/2 = 1.5: baby-step table of `-Q_1`!
    let mut baby_map: HashMap<(u64, u64), (usize, i64)> = HashMap::with_capacity(signed_fb.len());
    for &(pt, c1, s1) in &signed_fb {
        let neg_pt = curve.neg(pt);
        ops.table_ops += 1;
        baby_map.insert((neg_pt.x, neg_pt.y), (c1, s1));
    }
    let setup_ns = t_start.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut rng = Rng::new(seed);
    let mut echelon = SparseEchelon::new(m_fb, r);
    let mut a_r = rng.next_nonzero_mod(r);
    let mut b_r = rng.next_nonzero_mod(r);
    let mut r_pt = curve.add(
        curve.scalar_mul(a_r, curve.g, &mut ops),
        curve.scalar_mul(b_r, q_target, &mut ops),
        &mut ops,
    );
    let mut trials = 0u64;
    let mut full_relations = 0usize;
    let mut recovered_x = None;

    for probe_idx in 0..20_000usize {
        if recovered_x.is_some() {
            break;
        }
        if probe_idx > 0 {
            if (probe_idx & 1) == 0 {
                r_pt = curve.add(r_pt, curve.g, &mut ops);
                a_r = fp_add(a_r, 1, r);
            } else {
                r_pt = curve.add(r_pt, q_target, &mut ops);
                b_r = fp_add(b_r, 1, r);
            }
        }
        if r_pt.inf {
            continue;
        }
        'scan: for i in 0..signed_fb.len() {
            let rq2 = curve.add(r_pt, signed_fb[i].0, &mut ops);
            for j in i..signed_fb.len() {
                if signed_fb[i].1 == signed_fb[j].1 && signed_fb[i].2 != signed_fb[j].2 {
                    continue;
                }
                let cand = curve.add(rq2, signed_fb[j].0, &mut ops);
                trials += 1;
                if cand.inf {
                    continue;
                }
                ops.table_ops += 1;
                if let Some(&(c1, s1)) = baby_map.get(&(cand.x, cand.y)) {
                    let cols = [
                        (c1, s1),
                        (signed_fb[i].1, signed_fb[i].2),
                        (signed_fb[j].1, signed_fb[j].2),
                    ];
                    full_relations += 1;
                    if let Some(x_sol) = echelon.insert_relation(&cols, a_r, b_r, &mut ops) {
                        recovered_x = Some(x_sol);
                        break 'scan;
                    }
                    break 'scan;
                }
            }
        }
    }
    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_start.elapsed().as_nanos() as u64;
    let x = recovered_x.expect("k=3 MITM must converge");
    let mut verify_ops = OpCounts::default();
    let verified = curve.scalar_mul(x, curve.g, &mut verify_ops) == q_target;

    BlindSolveRecord {
        arm: "engineered_mitm_k3_dlp",
        recovered_x: x,
        verified,
        abel_violations: 0,
        trials_or_steps: trials,
        full_relations,
        repeated_root_relations: 0,
        echelon_pivots: echelon.pivot_count,
        ops30: ops.ops30(),
        ops,
        setup_ns,
        search_ns,
        total_ns,
    }
}

/// Sub-Panel 3b: End-to-end `msolve` Gröbner F4 cold blind ECDLP solver (`k = 3`, `L(4O)`).
pub fn solve_msolve_f4_e2e_dlp(
    curve: &Curve,
    q_target: Pt,
    seed: u64,
    msolve_bin: &str,
    timeout_ms: u64,
) -> BlindSolveRecord {
    let t_start = Instant::now();
    let mut ops = OpCounts::default();
    let p = curve.p;
    let r = curve.r;
    let t = curve.mitm_t;
    let base = CosetBase::build(curve, t, &mut ops);
    let setup_ns = t_start.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let mut rng = Rng::new(seed);
    let mut split_rng = Rng::new(seed ^ 0x1357_9BDF_2468_ACE0);
    let mut echelon = SparseEchelon::new(base.fb_pts.len(), r);
    let mut trials = 0u64;
    let mut full_relations = 0usize;
    let mut repeated_root_relations = 0usize;
    let mut abel_violations = 0u64;
    let mut recovered_x = None;

    for probe_idx in 0..1_500usize {
        if recovered_x.is_some() {
            break;
        }
        let a_r = rng.next_nonzero_mod(r);
        let b_r = rng.next_nonzero_mod(r);
        let r_pt = curve.add(
            curve.scalar_mul(a_r, curve.g, &mut ops),
            curve.scalar_mul(b_r, q_target, &mut ops),
            &mut ops,
        );
        if r_pt.inf {
            continue;
        }
        trials += 1;
        let eqs = expand_graeffe_system(curve, r_pt, 3, t, base.c0);
        let res = run_msolve_system(
            msolve_bin,
            &eqs,
            2,
            p,
            timeout_ms,
            seed.wrapping_add(probe_idx as u64),
        );
        ops.f4_la_ops += res.f4_sparse_ops;
        if res.status != MsolveStatus::Solved || res.fp_solutions.is_empty() {
            continue;
        }
        for sol in &res.fp_solutions {
            let sec = SectionEval::build(curve, r_pt, 3, sol, &mut ops);
            if !sec.is_coprime(p, &mut ops) {
                continue;
            }
            let u_poly = PolyFp::from_vec(sec.u_coeffs.clone());
            let roots = match split_all_fp_roots(&u_poly, p, &mut split_rng, &mut ops) {
                Some(v) if v.len() == 3 => v,
                _ => continue,
            };
            let q_pts = match sec.recover_and_verify_abel(curve, r_pt, &roots, &mut ops) {
                Ok(pts) => pts,
                Err(_) => {
                    abel_violations += 1;
                    continue;
                }
            };
            let mut cols = Vec::with_capacity(3);
            let mut all_in_fb = true;
            for qp in &q_pts {
                let idx = base.x_to_fb[qp.x as usize];
                if idx == CosetBase::NO_FB {
                    all_in_fb = false;
                    break;
                }
                let fb_pt = base.fb_pts[idx as usize];
                let sign = if qp.y == fb_pt.y { 1i64 } else { -1i64 };
                cols.push((idx as usize, sign));
            }
            if !all_in_fb {
                abel_violations += 1;
                continue;
            }
            if roots.windows(2).any(|w| w[0] == w[1]) {
                repeated_root_relations += 1;
            }
            full_relations += 1;
            if let Some(x_sol) = echelon.insert_relation(&cols, a_r, b_r, &mut ops) {
                recovered_x = Some(x_sol);
                break;
            }
        }
    }

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_start.elapsed().as_nanos() as u64;
    let x = recovered_x.expect("msolve F4 E2E blind DLP solver must converge");
    let mut verify_ops = OpCounts::default();
    let verified = curve.scalar_mul(x, curve.g, &mut verify_ops) == q_target;

    BlindSolveRecord {
        arm: "msolve_f4_shared_dlp",
        recovered_x: x,
        verified,
        abel_violations,
        trials_or_steps: trials,
        full_relations,
        repeated_root_relations,
        echelon_pivots: echelon.pivot_count,
        ops30: ops.ops30(),
        ops,
        setup_ns,
        search_ns,
        total_ns,
    }
}

/// Cold blind Montgomery-batched (`W = 16`, `r_steps = 32`) distinguished-point cycle-free Pollard rho.
pub fn solve_cyclefree_pollard_rho(curve: &Curve, q_target: Pt, seed: u64) -> BlindSolveRecord {
    const W: usize = 16;
    const R_STEPS: usize = 32;

    let t_start = Instant::now();
    let mut ops = OpCounts::default();
    let r = curve.r;
    let mut rng = Rng::new(seed);

    // Precompute R_STEPS mixed random walk steps `M_j = [u_j]G + [v_j]Q`
    let mut step_pts = Vec::with_capacity(R_STEPS);
    let mut step_u = Vec::with_capacity(R_STEPS);
    let mut step_v = Vec::with_capacity(R_STEPS);
    for _ in 0..R_STEPS {
        let u = rng.next_nonzero_mod(r);
        let v = rng.next_nonzero_mod(r);
        let pt = curve.add(
            curve.scalar_mul(u, curve.g, &mut ops),
            curve.scalar_mul(v, q_target, &mut ops),
            &mut ops,
        );
        step_pts.push(pt);
        step_u.push(u);
        step_v.push(v);
    }

    // Initialize W parallel walks
    let mut walk_pts = vec![Pt::INF; W];
    let mut walk_a = [0u64; W];
    let mut walk_b = [0u64; W];
    for lane in 0..W {
        let a0 = rng.next_nonzero_mod(r);
        let b0 = rng.next_nonzero_mod(r);
        walk_pts[lane] = curve.add(
            curve.scalar_mul(a0, curve.g, &mut ops),
            curve.scalar_mul(b0, q_target, &mut ops),
            &mut ops,
        );
        walk_a[lane] = a0;
        walk_b[lane] = b0;
    }
    let setup_ns = t_start.elapsed().as_nanos() as u64;

    let t_search = Instant::now();
    let dp_mask = (1u64 << curve.dp_bits) - 1;
    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::with_capacity(1024);
    let mut rhs_pts = vec![Pt::INF; W];
    let mut next_pts = vec![Pt::INF; W];
    let mut step_idxs = [0usize; W];
    let mut total_steps = 0u64;
    let mut recovered_x = None;

    for round in 0..500_000usize {
        if recovered_x.is_some() {
            break;
        }
        for lane in 0..W {
            if walk_pts[lane].inf {
                let a0 = rng.next_nonzero_mod(r);
                let b0 = rng.next_nonzero_mod(r);
                walk_pts[lane] = curve.add(
                    curve.scalar_mul(a0, curve.g, &mut ops),
                    curve.scalar_mul(b0, q_target, &mut ops),
                    &mut ops,
                );
                walk_a[lane] = a0;
                walk_b[lane] = b0;
            }
            // Cycle-escape perturbation every 4096 rounds
            let idx = if round > 0 && (round & 4095) == 0 {
                (rng.next_u64() as usize) & (R_STEPS - 1)
            } else {
                ((walk_pts[lane].x.wrapping_mul(0x9E37_79B1)) as usize) & (R_STEPS - 1)
            };
            step_idxs[lane] = idx;
            rhs_pts[lane] = step_pts[idx];
        }
        curve.batch_add(&walk_pts, &rhs_pts, &mut next_pts, &mut ops);
        total_steps += W as u64;

        for lane in 0..W {
            let idx = step_idxs[lane];
            walk_pts[lane] = next_pts[lane];
            walk_a[lane] = fp_add(walk_a[lane], step_u[idx], r);
            walk_b[lane] = fp_add(walk_b[lane], step_v[idx], r);

            let pt = walk_pts[lane];
            if !pt.inf && (pt.x & dp_mask) == 0 {
                ops.table_ops += 1;
                if let Some(&(prev_a, prev_b)) = dp_table.get(&(pt.x, pt.y)) {
                    let db = fp_sub(walk_b[lane], prev_b, r);
                    if db != 0 {
                        let da = fp_sub(prev_a, walk_a[lane], r);
                        let inv_db = fr_inv(db, r, &mut ops).unwrap();
                        recovered_x = Some(fr_mul(da, inv_db, r, &mut ops));
                        break;
                    } else {
                        // Same scalar collision -> re-seed lane
                        walk_pts[lane] = Pt::INF;
                    }
                } else {
                    dp_table.insert((pt.x, pt.y), (walk_a[lane], walk_b[lane]));
                }
            }
        }
    }

    let search_ns = t_search.elapsed().as_nanos() as u64;
    let total_ns = t_start.elapsed().as_nanos() as u64;
    let x = recovered_x.expect("cyclefree_pollard_rho must converge");
    let mut verify_ops = OpCounts::default();
    let verified = curve.scalar_mul(x, curve.g, &mut verify_ops) == q_target;

    BlindSolveRecord {
        arm: "cyclefree_pollard_rho",
        recovered_x: x,
        verified,
        abel_violations: 0,
        trials_or_steps: total_steps,
        full_relations: 1,
        repeated_root_relations: 0,
        echelon_pivots: 0,
        ops30: ops.ops30(),
        ops,
        setup_ns,
        search_ns,
        total_ns,
    }
}
