#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::ec::{Curve, Point};
use crate::fp::{classify_monic_cubic, fp_add, fp_inv, fp_mul, fp_neg, fp_sub, CubicSplit};
use crate::prng::SplitMix64;
use crate::semaev::{elem_sym3, s3_sym, s4_sym_eval};

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub fmul: u64,
    pub retries: u64,
}

/// Live W=16 negation-map Pollard rho with O(1) Floyd cycle detection on E(F_p).
pub fn solve_rho_neg_w16(curve: &Curve, q: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut total_steps = 0u64;
    let mut fmul = 0u64;
    let mut retries = 0u64;

    loop {
        // Build W=16 independent random walk offsets using shared 2^k G, 2^k Q tables
        let mut g_pows = Vec::with_capacity(24);
        let mut q_pows = Vec::with_capacity(24);
        let mut cg = curve.gen;
        let mut cq = q;
        let nbits = 64 - n.leading_zeros();
        for _ in 0..nbits {
            g_pows.push(cg);
            q_pows.push(cq);
            cg = curve.add(cg, cg, &mut fmul);
            cq = curve.add(cq, cq, &mut fmul);
        }
        let mut step_pts = [Point::Infinity; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        for w in 0..W {
            let aw = 1 + rng.gen_range(n - 1);
            let bw = 1 + rng.gen_range(n - 1);
            let mut acc = Point::Infinity;
            for (bit, (&gp, &qp)) in g_pows.iter().zip(q_pows.iter()).enumerate() {
                if ((aw >> bit) & 1) == 1 {
                    acc = curve.add(acc, gp, &mut fmul);
                }
                if ((bw >> bit) & 1) == 1 {
                    acc = curve.add(acc, qp, &mut fmul);
                }
            }
            step_pts[w] = acc;
            step_a[w] = aw;
            step_b[w] = bw;
        }

        let part = |pt: Point| -> usize {
            match pt {
                Point::Infinity => 0usize,
                Point::Affine(x, _) => ((x.wrapping_mul(0x9e37_79b9)) as usize) & (W - 1),
            }
        };

        // Stateless cycle-free negation-map step (eliminates fruitless 2-cycles P <-> -P - S_i):
        // if canonical(P) + S_idx would flip sign AND land in the same partition `idx`, shift to (idx+1)%W.
        let canonical_step = |pt: Point, a: u64, b: u64, fm: &mut u64| -> (Point, u64, u64) {
            let (cpt, ca, cb) = match pt {
                Point::Infinity => (Point::Infinity, a, b),
                Point::Affine(x, y) => {
                    if y > curve.p - y {
                        (Point::Affine(x, curve.p - y), fp_neg(a, n), fp_neg(b, n))
                    } else {
                        (Point::Affine(x, y), a, b)
                    }
                }
            };
            let idx = part(cpt);
            let npt = curve.add(cpt, step_pts[idx], fm);
            if let Point::Affine(nx, ny) = npt {
                if ny > curve.p - ny && part(Point::Affine(nx, curve.p - ny)) == idx {
                    let idx2 = (idx + 1) & (W - 1);
                    let npt2 = curve.add(cpt, step_pts[idx2], fm);
                    return (
                        npt2,
                        fp_add(ca, step_a[idx2], n),
                        fp_add(cb, step_b[idx2], n),
                    );
                }
            }
            let na = fp_add(ca, step_a[idx], n);
            let nb = fp_add(cb, step_b[idx], n);
            (npt, na, nb)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(
            curve.mul_scalar(a0, curve.gen, &mut fmul),
            curve.mul_scalar(b0, q, &mut fmul),
            &mut fmul,
        );
        // O(1)-RAM Brent cycle detection (1 canonical EC step per iteration)
        let (mut save_x, mut save_a, mut save_b) = (p0, a0, b0);
        let (mut cur_x, mut cur_a, mut cur_b) = (p0, a0, b0);
        let mut power = 1u64;
        let mut lam = 0u64;

        let max_iter = 24 * ((n as f64).sqrt() as u64 + 64);
        for _ in 0..max_iter {
            let nxt = canonical_step(cur_x, cur_a, cur_b, &mut fmul);
            cur_x = nxt.0;
            cur_a = nxt.1;
            cur_b = nxt.2;
            total_steps += 1;

            let hit = match (cur_x, save_x) {
                (Point::Affine(x1, y1), Point::Affine(x2, y2)) if x1 == x2 => {
                    if y1 == y2 {
                        Some((fp_sub(cur_a, save_a, n), fp_sub(save_b, cur_b, n)))
                    } else {
                        Some((fp_neg(fp_add(cur_a, save_a, n), n), fp_add(cur_b, save_b, n)))
                    }
                }
                _ => None,
            };

            if let Some((num, den)) = hit {
                if let Some(inv_d) = fp_inv(den, n) {
                    let k_rec = fp_mul(num, inv_d, n);
                    let mut vmul = 0u64;
                    let verified = curve.mul_scalar(k_rec, curve.gen, &mut vmul) == q;
                    if verified {
                        return RhoResult {
                            recovered_k: k_rec,
                            verified: true,
                            steps: total_steps,
                            fmul,
                            retries,
                        };
                    }
                }
                break;
            }

            lam += 1;
            if lam == power {
                save_x = cur_x;
                save_a = cur_a;
                save_b = cur_b;
                power <<= 1;
                lam = 0;
            }
        }
        retries += 1;
    }
}

/// Sparse-to-dense exact linear solver mod prime N for the last variable `k` (index `nvars - 1`).
/// Rows are `(terms: Vec<(col, coeff_mod_n)>, rhs_mod_n)`.
fn solve_last_var_mod_n(
    rows: &[(Vec<(usize, u64)>, u64)],
    nvars: usize,
    n: u64,
    lin_ops: &mut u64,
) -> Option<u64> {
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|(terms, rhs)| {
            let mut row = vec![0u64; nvars + 1];
            for &(c, v) in terms {
                row[c] = fp_add(row[c], v % n, n);
            }
            row[nvars] = *rhs % n;
            row
        })
        .collect();

    let nrows = mat.len();
    let mut pivot_row = 0usize;
    let mut pivot_cols = Vec::new();
    for col in 0..nvars {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().take(nrows).skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r) = found else {
            continue;
        };
        mat.swap(pivot_row, r);
        let inv = fp_inv(mat[pivot_row][col], n)?;
        *lin_ops += 1;
        for val in mat[pivot_row].iter_mut().take(nvars + 1).skip(col) {
            if *val != 0 {
                *val = fp_mul(*val, inv, n);
                *lin_ops += 1;
            }
        }
        let piv = mat[pivot_row].clone();
        for (rr, row) in mat.iter_mut().enumerate().take(nrows) {
            if rr == pivot_row {
                continue;
            }
            let factor = row[col];
            if factor == 0 {
                continue;
            }
            for c in col..=nvars {
                if piv[c] != 0 {
                    let sub = fp_mul(factor, piv[c], n);
                    row[c] = fp_sub(row[c], sub, n);
                    *lin_ops += 1;
                }
            }
        }
        pivot_cols.push((pivot_row, col));
        pivot_row += 1;
        if pivot_row == nrows {
            break;
        }
    }

    // Check if last variable (col == nvars - 1) has an isolated unit row
    for &(r, c) in &pivot_cols {
        if c == nvars - 1 {
            // Verify all other variable entries in row r are 0
            let pure = (0..(nvars - 1)).all(|j| mat[r][j] == 0);
            if pure {
                return Some(mat[r][nvars]);
            }
        }
    }
    None
}

/// Perform 2-core pruning on factor-base columns (0..m_fb), keeping the secret column `m_fb`.
fn prune_two_core(rows: &[(Vec<(usize, u64)>, u64)], m_fb: usize) -> Vec<(Vec<(usize, u64)>, u64)> {
    let mut active = vec![true; rows.len()];
    loop {
        let mut deg = vec![0usize; m_fb];
        for (idx, (terms, _)) in rows.iter().enumerate() {
            if !active[idx] {
                continue;
            }
            for &(c, v) in terms {
                if c < m_fb && v != 0 {
                    deg[c] += 1;
                }
            }
        }
        let mut removed = false;
        for (idx, (terms, _)) in rows.iter().enumerate() {
            if !active[idx] {
                continue;
            }
            if terms.iter().any(|&(c, v)| c < m_fb && v != 0 && deg[c] == 1) {
                active[idx] = false;
                removed = true;
            }
        }
        if !removed {
            break;
        }
    }
    rows.iter()
        .enumerate()
        .filter(|(i, _)| active[*i])
        .map(|(_, r)| r.clone())
        .collect()
}

/// Build an x-interval factor base of `m_fb` curve points (lowest x-coordinates with y != 0).
fn build_factor_base(curve: &Curve, m_fb: usize, fmul: &mut u64) -> Vec<Point> {
    let mut fb = Vec::with_capacity(m_fb);
    for x in 1..curve.p {
        if let Some(pt) = curve.lift_x(x, fmul) {
            if let Point::Affine(_, y) = pt {
                if y != 0 {
                    fb.push(pt);
                    if fb.len() == m_fb {
                        break;
                    }
                }
            }
        }
    }
    fb
}

#[derive(Clone, Debug)]
pub struct VietaIcResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub fb_unsigned: usize,
    pub fb_signed: usize,
    pub relations_collected: usize,
    pub pruned_relations: usize,
    pub target_trials: u64,
    pub trials_per_rel: f64,
    pub expected_trials_per_rel: f64,
    pub s4_checks_passed: u64,
    pub vieta_cubic_checks_passed: u64,
    pub harvest_fmul: u64,
    pub vieta_verify_fmul: u64,
    pub linalg_ops: u64,
    pub total_fmul: u64,
}

/// Live m=3 index calculus solver (`vieta_s4_sym_ic`) at M = ceil(p^{1/4}) unsigned x-coords
/// (B = 2M signed points), verifying every harvested relation with exact S_4^{sym}(e1,e2,e3,x_R)==0
/// and live Vieta cubic factorization over F_p, followed by 2-core pruning and mod-N linear algebra.
pub fn solve_vieta_s4_sym_ic(
    curve: &Curve,
    q: Point,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> VietaIcResult {
    let p = curve.p;
    let n = curve.order;
    let mut harvest_fmul = 0u64;
    let mut verify_fmul = 0u64;

    let m_fb = ((p as f64).powf(0.25).ceil() as usize).max(6);
    let fb = build_factor_base(curve, m_fb, &mut harvest_fmul);
    let m_fb = fb.len();
    let b_signed = 2 * m_fb;

    // Signed factor base points: index 2*i => +fb[i], 2*i+1 => -fb[i]
    let mut spts = Vec::with_capacity(b_signed);
    for &pt in &fb {
        spts.push(pt);
        spts.push(curve.neg(pt));
    }

    // Precompute pair-sum map: Point -> (i, sign_i, j, sign_j) with i < j
    let mut pair_map: HashMap<Point, (usize, i8, usize, i8)> =
        HashMap::with_capacity(b_signed * b_signed / 2);
    for i in 0..m_fb {
        for j in (i + 1)..m_fb {
            for (si, pi) in [(1i8, fb[i]), (-1i8, curve.neg(fb[i]))] {
                for (sj, pj) in [(1i8, fb[j]), (-1i8, curve.neg(fb[j]))] {
                    let sum = curve.add(pi, pj, &mut harvest_fmul);
                    pair_map.entry(sum).or_insert((i, si, j, sj));
                }
            }
        }
    }

    let target_rels = m_fb + extra_rels;
    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::with_capacity(target_rels + 16);
    let mut target_trials = 0u64;
    let mut s4_ok = 0u64;
    let mut cubic_ok = 0u64;
    let mut linalg_ops = 0u64;

    loop {
        let a_j = 1 + rng.gen_range(n - 1);
        let b_j = 1 + rng.gen_range(n - 1);
        let r_pt = curve.add(
            curve.mul_scalar(a_j, curve.gen, &mut harvest_fmul),
            curve.mul_scalar(b_j, q, &mut harvest_fmul),
            &mut harvest_fmul,
        );
        target_trials += 1;

        let Point::Affine(xr, _) = r_pt else {
            continue;
        };

        // Check if R_j = s_i P_i + s_j P_j + s_k P_k for some k in 0..m_fb
        let mut found_rel = None;
        'scan: for (k, &pt_k) in fb.iter().enumerate() {
            for (sk, pk_neg) in [(1i8, curve.neg(pt_k)), (-1i8, pt_k)] {
                let rem = curve.add(r_pt, pk_neg, &mut harvest_fmul);
                if let Some(&(i, si, j, sj)) = pair_map.get(&rem) {
                    if i != k && j != k {
                        found_rel = Some((i, si, j, sj, k, sk));
                        break 'scan;
                    }
                }
            }
        }

        if let Some((i, si, j, sj, k, sk)) = found_rel {
            let (Point::Affine(x1, _), Point::Affine(x2, _), Point::Affine(x3, _)) =
                (fb[i], fb[j], fb[k])
            else {
                continue;
            };
            // Verify exact S_4^{sym}(e1, e2, e3, x_R) == 0 mod p
            let (e1, e2, e3) = elem_sym3(x1, x2, x3, p, &mut verify_fmul);
            let s4_val = s4_sym_eval(curve, e1, e2, e3, xr, &mut verify_fmul);
            assert_eq!(s4_val, 0, "S_4^sym must vanish on exact EC relation");
            s4_ok += 1;

            // Live Vieta cubic factorization t^3 - e1*t^2 + e2*t - e3 = 0 over F_p
            let (split, roots) =
                classify_monic_cubic(fp_neg(e3, p), e2, fp_neg(e1, p), p, rng, &mut verify_fmul);
            let mut expected_xs = vec![x1, x2, x3];
            expected_xs.sort_unstable();
            assert_eq!(split, CubicSplit::ThreeLinear);
            assert_eq!(roots, expected_xs);
            cubic_ok += 1;

            let s_to_mod = |s: i8| if s > 0 { 1u64 } else { n - 1 };
            let terms = vec![
                (i, s_to_mod(si)),
                (j, s_to_mod(sj)),
                (k, s_to_mod(sk)),
                (m_fb, fp_neg(b_j, n)),
            ];
            rows.push((terms, a_j));

            if rows.len() >= target_rels && (rows.len() - target_rels).is_multiple_of(4) {
                let pruned = prune_two_core(&rows, m_fb);
                let solve_rows = if pruned.len() > m_fb / 2 {
                    &pruned
                } else {
                    &rows
                };
                if let Some(k_rec) = solve_last_var_mod_n(solve_rows, m_fb + 1, n, &mut linalg_ops)
                {
                    let mut vmul = 0u64;
                    let verified = curve.mul_scalar(k_rec, curve.gen, &mut vmul) == q;
                    if verified {
                        let trials_per_rel = target_trials as f64 / rows.len() as f64;
                        let expected = (6.0 * n as f64) / (b_signed as f64).powi(3);
                        return VietaIcResult {
                            recovered_k: k_rec,
                            verified: true,
                            fb_unsigned: m_fb,
                            fb_signed: b_signed,
                            relations_collected: rows.len(),
                            pruned_relations: pruned.len(),
                            target_trials,
                            trials_per_rel,
                            expected_trials_per_rel: expected,
                            s4_checks_passed: s4_ok,
                            vieta_cubic_checks_passed: cubic_ok,
                            harvest_fmul,
                            vieta_verify_fmul: verify_fmul,
                            linalg_ops,
                            total_fmul: harvest_fmul + verify_fmul + linalg_ops,
                        };
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct S3M2IcResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub fb_unsigned: usize,
    pub fb_signed: usize,
    pub relations_collected: usize,
    pub target_trials: u64,
    pub s3_checks_passed: u64,
    pub total_fmul: u64,
}

/// Live m=2 (S_3 2-summand) index calculus baseline at B = 2M ~ p^{1/3} (Omega(p^{2/3}) scaling).
pub fn solve_s3_m2_ic(
    curve: &Curve,
    q: Point,
    extra_rels: usize,
    rng: &mut SplitMix64,
) -> S3M2IcResult {
    let p = curve.p;
    let n = curve.order;
    let mut fmul = 0u64;
    let mut linalg_ops = 0u64;

    let m_fb = (((p as f64).powf(1.0 / 3.0) * 0.5).ceil() as usize).max(6);
    let fb = build_factor_base(curve, m_fb, &mut fmul);
    let m_fb = fb.len();
    let b_signed = 2 * m_fb;

    let mut pair_map: HashMap<Point, (usize, i8, usize, i8)> =
        HashMap::with_capacity(b_signed * b_signed / 2);
    for i in 0..m_fb {
        for j in (i + 1)..m_fb {
            for (si, pi) in [(1i8, fb[i]), (-1i8, curve.neg(fb[i]))] {
                for (sj, pj) in [(1i8, fb[j]), (-1i8, curve.neg(fb[j]))] {
                    let sum = curve.add(pi, pj, &mut fmul);
                    pair_map.entry(sum).or_insert((i, si, j, sj));
                }
            }
        }
    }

    let target_rels = m_fb + extra_rels;
    let mut rows: Vec<(Vec<(usize, u64)>, u64)> = Vec::with_capacity(target_rels + 16);
    let mut target_trials = 0u64;
    let mut s3_ok = 0u64;

    loop {
        let a_j = 1 + rng.gen_range(n - 1);
        let b_j = 1 + rng.gen_range(n - 1);
        let r_pt = curve.add(
            curve.mul_scalar(a_j, curve.gen, &mut fmul),
            curve.mul_scalar(b_j, q, &mut fmul),
            &mut fmul,
        );
        target_trials += 1;

        let Point::Affine(xr, _) = r_pt else {
            continue;
        };
        if let Some(&(i, si, j, sj)) = pair_map.get(&r_pt) {
            let (Point::Affine(x1, _), Point::Affine(x2, _)) = (fb[i], fb[j]) else {
                continue;
            };
            let (e1, e2, e3) = elem_sym3(x1, x2, xr, p, &mut fmul);
            let s3_val = s3_sym(curve, e1, e2, e3, &mut fmul);
            assert_eq!(s3_val, 0, "S_3 must vanish on exact 2-summand relation");
            s3_ok += 1;

            let s_to_mod = |s: i8| if s > 0 { 1u64 } else { n - 1 };
            let terms = vec![
                (i, s_to_mod(si)),
                (j, s_to_mod(sj)),
                (m_fb, fp_neg(b_j, n)),
            ];
            rows.push((terms, a_j));

            if rows.len() >= target_rels && (rows.len() - target_rels).is_multiple_of(4) {
                if let Some(k_rec) = solve_last_var_mod_n(&rows, m_fb + 1, n, &mut linalg_ops) {
                    let mut vmul = 0u64;
                    if curve.mul_scalar(k_rec, curve.gen, &mut vmul) == q {
                        return S3M2IcResult {
                            recovered_k: k_rec,
                            verified: true,
                            fb_unsigned: m_fb,
                            fb_signed: b_signed,
                            relations_collected: rows.len(),
                            target_trials,
                            s3_checks_passed: s3_ok,
                            total_fmul: fmul + linalg_ops,
                        };
                    }
                }
            }
        }
    }
}

/// Exact m=3 free-oracle AM-GM lower bound: min_{B >= 1} (3*B^2 + 6*N/B^2) >= 6*sqrt(2*N).
pub fn idealized_free_s4_oracle_lb(n: u64) -> (f64, u64, f64) {
    let nf = n as f64;
    let amgm_lb = 6.0 * (2.0 * nf).sqrt();
    let b_opt = ((2.0 * nf).powf(0.25).round() as u64).max(1);
    let mut best = f64::INFINITY;
    let mut best_b = b_opt;
    for b in b_opt.saturating_sub(2).max(1)..=(b_opt + 2) {
        let bf = b as f64;
        let cost = 3.0 * bf * bf + (6.0 * nf) / (bf * bf);
        if cost < best {
            best = cost;
            best_b = b;
        }
    }
    (amgm_lb, best_b, best)
}
