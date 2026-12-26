//! `EQ-SBM` (Étale Multiset Quotient Evaluation + Stratified Grevlex Buchberger-Möller)
//! producing the exact reduced grevlex Gröbner basis of `(Q_t(u, v, r)) + I_grid(D)`
//! over `F_p[u, v, r]` (`(u, v, r) = (x + y + z, x*y + x*z + y*z, x*y*z)`).
//!
//! ## Scholarly Attribution & Prior Repository Baseline Context
//! - Builds directly on `suite/research/s4_shared_grid_20261212` (which introduced the
//!   symmetric Hasse-derivative multiset grid ideal `I_grid(D)`, measured `Ordered F4`,
//!   `Multiset F4`, and `Multiset Closure` across `w = 5..14` and UNSAT controls, and posed
//!   computing the exact reduced grevlex basis in `O(N^2 polylog N)` as an open problem)
//!   and `suite/research/s4_rank_profile_20261212` (which established the étale
//!   product-of-fields grid interpolation isomorphism `F_p[u, v, r]/I_grid(D) ~= F_p^N`,
//!   rectangular rank-profile elimination, and streaming Buchberger-Möller evaluation on
//!   surviving multisets).
//! - `EQ-SBM` eliminates symmetric quartic pre-expansion and Hasse-grid equation generation
//!   entirely: it evaluates `S_4(x, y, z, t)` directly on `Sym^3(D)` with hoisted
//!   `z`-invariants (`w` evaluations) and hoisted `(x, y)`-pair invariants (`w*(w+1)/2`
//!   evaluations), computing `(u, v, r)` strictly on zero-locus hits `Z_t` (`s = |Z_t|`),
//!   certified UNSAT (`{1}`) in `O(N)` field ops when `s = 0` and exact reduced grevlex
//!   basis in `Theta(N + s^3)` ops.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use super::poly_arith::{CountedFp, FieldOpLedger};

/// Exponent triple `[i, j, k]` for `u^i * v^j * r^k`.
pub type Monomial3 = [u32; 3];

/// Canonical reduced grevlex polynomial: `(monomial, coeff)` sorted in **descending**
/// grevlex order (leading monomial first with coefficient `1`), matching the snapshot format
/// of `suite/research/s4_rank_profile_20261212/baseline/basis/*.basis`.
pub type GrevlexPoly3 = Vec<(Monomial3, u64)>;

/// Complete output of `EQ-SBM` on `(D, t, a, b, p)`.
#[derive(Clone, Debug)]
pub struct EqSbmResult {
    pub basis: Vec<GrevlexPoly3>,
    pub total_orbits_n: usize,
    pub zero_orbits_s: usize,
    pub zero_points_uvr: Vec<[u64; 3]>,
    pub standard_monomials: Vec<Monomial3>,
    pub ledger: FieldOpLedger,
}

/// Grevlex comparison on `(u, v, r)`: smaller total degree first; for equal total degree,
/// `m1 < m2` iff the last nonzero entry of `m1 - m2` is **positive** (i.e. larger `r` is
/// smaller in grevlex, then larger `v` is smaller in grevlex).
#[inline]
pub fn cmp_grevlex_3(a: &Monomial3, b: &Monomial3) -> Ordering {
    let da = a[0] + a[1] + a[2];
    let db = b[0] + b[1] + b[2];
    match da.cmp(&db) {
        Ordering::Equal => match b[2].cmp(&a[2]) {
            Ordering::Equal => b[1].cmp(&a[1]),
            other => other,
        },
        other => other,
    }
}

#[inline]
pub fn mon_divides_3(a: &Monomial3, b: &Monomial3) -> bool {
    a[0] <= b[0] && a[1] <= b[1] && a[2] <= b[2]
}

/// Generate all 3-variable monomials of degree `<= max_deg` in strictly ascending grevlex order.
pub fn generate_grevlex_monomials_3(max_deg: u32) -> Vec<Monomial3> {
    let cap = ((max_deg as usize + 1) * (max_deg as usize + 2) * (max_deg as usize + 3)) / 6;
    let mut mons = Vec::with_capacity(cap);
    for d in 0..=max_deg {
        for r in (0..=d).rev() {
            for v in (0..=(d - r)).rev() {
                let u = d - r - v;
                mons.push([u, v, r]);
            }
        }
    }
    mons
}

/// Compute the exact reduced grevlex Gröbner basis of `(Q_t(u, v, r)) + I_grid(D)` over `F_p`
/// via `EQ-SBM` (hoisted étale multiset quotient scan + incremental grevlex Buchberger-Möller).
pub fn eq_sbm_s4_reduced_grevlex_basis(
    domain_d: &[u64],
    t_coord: u64,
    curve_a: u64,
    curve_b: u64,
    p: u64,
) -> EqSbmResult {
    let mut f = CountedFp::new(p);
    let w = domain_d.len();
    let t = t_coord % p;
    let a = curve_a % p;
    let b = curve_b % p;

    let two_b = f.add(b, b);
    let four_b = f.add(two_b, two_b);

    // Step 1: Precompute `(z, D', E, L)` for each `z in D` (`w` evaluations instead of `w^3`).
    let mut z_data: Vec<(u64, u64, u64, u64)> = Vec::with_capacity(w);
    for &z_raw in domain_d {
        let z = z_raw % p;
        let zt_diff = f.sub(z, t);
        let dp = f.mul(zt_diff, zt_diff);
        let z_plus_t = f.add(z, t);
        let zt = f.mul(z, t);
        let zt_pa = f.add(zt, a);
        let t2 = f.mul(z_plus_t, zt_pa);
        let t2_2b = f.add(t2, two_b);
        let two_t2_2b = f.add(t2_2b, t2_2b);
        let e_val = f.neg(two_t2_2b);
        let zt_ma = f.sub(zt, a);
        let zt_ma_sq = f.mul(zt_ma, zt_ma);
        let fb_zpt = f.mul(four_b, z_plus_t);
        let l_val = f.sub(zt_ma_sq, fb_zpt);
        z_data.push((z, dp, e_val, l_val));
    }

    // Stream multiset orbits `{i <= j <= k}` with hoisted pair invariants `(A, B, C)`.
    let mut z_t: Vec<[u64; 3]> = Vec::new();
    let mut n_orbits = 0usize;
    for i in 0..w {
        let x = z_data[i].0;
        for j in i..w {
            let y = z_data[j].0;
            let xy_diff = f.sub(x, y);
            let a_pair = f.mul(xy_diff, xy_diff);
            let x_plus_y = f.add(x, y);
            let xy = f.mul(x, y);
            let xy_pa = f.add(xy, a);
            let t1 = f.mul(x_plus_y, xy_pa);
            let t1_2b = f.add(t1, two_b);
            let two_t1_2b = f.add(t1_2b, t1_2b);
            let b_pair = f.neg(two_t1_2b);
            let xy_ma = f.sub(xy, a);
            let xy_ma_sq = f.mul(xy_ma, xy_ma);
            let fb_xpy = f.mul(four_b, x_plus_y);
            let c_pair = f.sub(xy_ma_sq, fb_xpy);

            for &(z, dp, e_val, l_val) in &z_data[j..w] {
                n_orbits += 1;
                let al = f.mul(a_pair, l_val);
                let dc = f.mul(dp, c_pair);
                let al_dc = f.sub(al, dc);
                let ae = f.mul(a_pair, e_val);
                let db = f.mul(dp, b_pair);
                let ae_db = f.sub(ae, db);
                let bl = f.mul(b_pair, l_val);
                let ec = f.mul(e_val, c_pair);
                let bl_ec = f.sub(bl, ec);
                let al_dc_sq = f.mul(al_dc, al_dc);
                let cross_prod = f.mul(ae_db, bl_ec);
                let s4_val = f.sub(al_dc_sq, cross_prod);
                if s4_val == 0 {
                    let u = f.add(x_plus_y, z);
                    let xpy_z = f.mul(x_plus_y, z);
                    let v = f.add(xy, xpy_z);
                    let r = f.mul(xy, z);
                    z_t.push([u, v, r]);
                }
            }
        }
    }

    let s = z_t.len();
    if s == 0 {
        return EqSbmResult {
            basis: vec![vec![([0, 0, 0], 1)]],
            total_orbits_n: n_orbits,
            zero_orbits_s: 0,
            zero_points_uvr: vec![],
            standard_monomials: vec![],
            ledger: f.ledger,
        };
    }

    // Step 2: Incremental grevlex Buchberger-Möller over the `s` points of `Z_t`.
    let candidates = generate_grevlex_monomials_3(w as u32);
    let mut std_mons: Vec<Monomial3> = Vec::with_capacity(s);
    let mut std_eval_cache: BTreeMap<Monomial3, Vec<u64>> = BTreeMap::new();
    std_eval_cache.insert([0, 0, 0], vec![1u64; s]);

    // `pivots` in order of discovery: `(pt_idx, norm_eval_vec, norm_std_coeffs)`
    let mut pivots: Vec<(usize, Vec<u64>, Vec<u64>)> = Vec::with_capacity(s);
    let mut gb_leading: Vec<Monomial3> = Vec::new();
    let mut gb_polys: Vec<GrevlexPoly3> = Vec::new();

    for mon in candidates {
        if gb_leading.iter().any(|lm| mon_divides_3(lm, &mon)) {
            continue;
        }
        let vec_eval = if mon == [0, 0, 0] {
            vec![1u64; s]
        } else {
            let (parent, coord) = if mon[0] > 0 {
                ([mon[0] - 1, mon[1], mon[2]], 0usize)
            } else if mon[1] > 0 {
                ([mon[0], mon[1] - 1, mon[2]], 1usize)
            } else {
                ([mon[0], mon[1], mon[2] - 1], 2usize)
            };
            // Because `mon` has no leading-ideal divisor, every variable-decrement parent is standard!
            let pvec = &std_eval_cache[&parent];
            let mut v_out = vec![0u64; s];
            for idx in 0..s {
                v_out[idx] = f.mul(pvec[idx], z_t[idx][coord]);
            }
            v_out
        };

        let mut cur_vec = vec_eval.clone();
        let mut comb = vec![0u64; std_mons.len()];
        for (pt_idx, p_eval, p_comb) in &pivots {
            let c = cur_vec[*pt_idx];
            if c == 0 {
                continue;
            }
            cur_vec[*pt_idx] = 0;
            for idx in 0..s {
                if idx != *pt_idx && p_eval[idx] != 0 {
                    let prod = f.mul(c, p_eval[idx]);
                    cur_vec[idx] = f.sub(cur_vec[idx], prod);
                }
            }
            for (q, &pc_val) in p_comb.iter().enumerate() {
                if pc_val != 0 {
                    let prod = f.mul(c, pc_val);
                    comb[q] = if comb[q] == 0 {
                        prod
                    } else {
                        f.add(comb[q], prod)
                    };
                }
            }
        }

        if let Some(nz_pt) = cur_vec.iter().position(|&val| val != 0) {
            let lead_val = cur_vec[nz_pt];
            let inv_lead = if lead_val == 1 { 1 } else { f.inv(lead_val) };
            let norm_eval: Vec<u64> = cur_vec
                .into_iter()
                .map(|v| {
                    if v == 0 || inv_lead == 1 {
                        v
                    } else {
                        f.mul(v, inv_lead)
                    }
                })
                .collect();
            let mut norm_comb: Vec<u64> = Vec::with_capacity(comb.len() + 1);
            for c in comb {
                if c == 0 {
                    norm_comb.push(0);
                } else {
                    let scaled = if inv_lead == 1 { c } else { f.mul(c, inv_lead) };
                    norm_comb.push(f.neg(scaled));
                }
            }
            norm_comb.push(inv_lead);
            std_eval_cache.insert(mon, vec_eval);
            std_mons.push(mon);
            pivots.push((nz_pt, norm_eval, norm_comb));
        } else {
            // Minimal reduced grevlex generator: `mon - sum_q comb[q] * std_mons[q]`
            let mut poly: GrevlexPoly3 = Vec::with_capacity(1 + comb.len());
            poly.push((mon, 1));
            for (q, &coeff) in comb.iter().enumerate().rev() {
                if coeff != 0 {
                    poly.push((std_mons[q], f.neg(coeff)));
                }
            }
            poly.sort_by(|(m1, _), (m2, _)| cmp_grevlex_3(m2, m1));
            gb_leading.push(mon);
            gb_polys.push(poly);
        }
    }

    assert_eq!(
        std_mons.len(),
        s,
        "EQ-SBM staircase footprint {} must equal |Z_t| = {}",
        std_mons.len(),
        s
    );

    EqSbmResult {
        basis: gb_polys,
        total_orbits_n: n_orbits,
        zero_orbits_s: s,
        zero_points_uvr: z_t,
        standard_monomials: std_mons,
        ledger: f.ledger,
    }
}

/// Evaluate a grevlex polynomial in `(u, v, r)` at `pt = [u, v, r]` modulo `p` (uncounted check).
pub fn eval_grevlex_poly3_uncounted(poly: &GrevlexPoly3, pt: [u64; 3], p: u64) -> u64 {
    let mut acc = 0u128;
    let pm = p as u128;
    for &(mon, c) in poly {
        let mut term = (c % p) as u128;
        for (coord, &exp) in mon.iter().enumerate() {
            let mut base = (pt[coord] % p) as u128;
            let mut e = exp;
            while e > 0 {
                if e & 1 == 1 {
                    term = (term * base) % pm;
                }
                e >>= 1;
                if e > 0 {
                    base = (base * base) % pm;
                }
            }
        }
        acc = (acc + term) % pm;
    }
    acc as u64
}

/// Verify that `res` is a minimal, interreduced grevlex Gröbner basis vanishing on all `Z_t`
/// with exact quotient dimension `|Z_t|`.
pub fn verify_eq_sbm_reduced_basis(res: &EqSbmResult, w: usize, p: u64) -> Result<(), String> {
    if res.zero_orbits_s == 0 {
        if res.basis != vec![vec![([0, 0, 0], 1)]] {
            return Err("UNSAT basis must be {[0,0,0]: 1}".into());
        }
        return Ok(());
    }
    let mut lms: Vec<Monomial3> = Vec::with_capacity(res.basis.len());
    for g in &res.basis {
        if g.is_empty() || g[0].1 != 1 {
            return Err("non-monic or empty generator in EQ-SBM basis".into());
        }
        for pair in g.windows(2) {
            if cmp_grevlex_3(&pair[0].0, &pair[1].0) != Ordering::Greater {
                return Err("terms inside generator not strictly descending in grevlex".into());
            }
        }
        lms.push(g[0].0);
    }
    for i in 0..lms.len() {
        for j in 0..lms.len() {
            if i != j && mon_divides_3(&lms[i], &lms[j]) {
                return Err("leading monomials are not minimal".into());
            }
        }
    }
    for g in &res.basis {
        for &(tail_m, _) in &g[1..] {
            if lms.iter().any(|lm| mon_divides_3(lm, &tail_m)) {
                return Err("tail monomial is reducible by leading ideal (not reduced GB)".into());
            }
        }
        for &pt in &res.zero_points_uvr {
            if eval_grevlex_poly3_uncounted(g, pt, p) != 0 {
                return Err(format!("generator failed to vanish on zero orbit {pt:?}"));
            }
        }
    }
    let footprint = generate_grevlex_monomials_3(w as u32)
        .into_iter()
        .filter(|m| !lms.iter().any(|lm| mon_divides_3(lm, m)))
        .count();
    if footprint != res.zero_orbits_s {
        return Err(format!(
            "staircase footprint {footprint} != zero_orbits_s {}",
            res.zero_orbits_s
        ));
    }
    Ok(())
}
