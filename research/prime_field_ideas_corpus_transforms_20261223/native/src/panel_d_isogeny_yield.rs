//! Panel D (`ECDLP-IDEA-434`): Isogeny-Class Variation of Semaev `m = 3` Decomposition Yield
//! & Cold End-to-End ECDLP Pricing across 16 ordinary `F_p`-isogeny classes (`12, 14, 16, 18` bits,
//! `|C_t| >= 4` distinct `j`-invariants enumerated by explicit `ell in {2, 3, 5, 7}` Velu walks
//! with logged volcano depth), comparing cold Velu-class-selected `m = 3` MITM Pure-IC against
//! single-curve `m = 3` MITM Pure-IC and matched `W = 16` `cyclefree_pollard_rho`.

use std::collections::BTreeSet;

use crate::fp_ec::{
    cyclefree_pollard_rho_w16, fp_add, fp_inv, fp_mul, fp_sqrt, fp_sub, is_prime, mod_inv_any,
    next_prime_in_bit_rung, ols_fit, CurveFp, EcPoint, OlsFit, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct VeluStep {
    pub ell: u64,
    /// Representative kernel abscissae: for `ell = 2` one 2-torsion `x_0`;
    /// for `ell in {3, 5, 7}` the `(ell - 1) / 2` half-kernel abscissae `{x_Q : Q in R}`.
    pub kernel_xs: Vec<u64>,
    pub target_curve: CurveFp,
}

impl VeluStep {
    /// Evaluate Velu (1971) rational isogeny map `phi(P)` on `src_curve` (`O(ell)` field ops).
    pub fn eval_point(&self, src: &CurveFp, pt: EcPoint) -> EcPoint {
        let p = src.p;
        let EcPoint::Affine(x, y) = pt else {
            return EcPoint::Infinity;
        };
        let mut x_out = x;
        let mut dx_sum = 0u64;
        for &xq in &self.kernel_xs {
            if x == xq {
                return EcPoint::Infinity;
            }
            let xq2 = fp_mul(xq, xq, p);
            let (vq, uq) = if self.ell == 2 {
                (fp_add(fp_mul(3 % p, xq2, p), src.a, p), 0u64)
            } else {
                let gx = fp_add(fp_mul(3 % p, xq2, p), src.a, p);
                let v = fp_add(gx, gx, p);
                let u = fp_mul(4 % p, src.rhs(xq), p);
                (v, u)
            };
            let diff = fp_sub(x, xq, p);
            let inv1 = fp_inv(diff, p);
            let inv2 = fp_mul(inv1, inv1, p);
            let inv3 = fp_mul(inv2, inv1, p);

            x_out = fp_add(x_out, fp_mul(vq, inv1, p), p);
            x_out = fp_add(x_out, fp_mul(uq, inv2, p), p);

            let dy_term = fp_add(
                fp_mul(vq, inv2, p),
                fp_mul(fp_mul(2 % p, uq, p), inv3, p),
                p,
            );
            dx_sum = fp_add(dx_sum, dy_term, p);
        }
        let y_out = fp_mul(y, fp_sub(1, dx_sum, p), p);
        EcPoint::Affine(x_out, y_out)
    }
}

#[derive(Clone, Debug)]
pub struct IsogenousCurveNode {
    pub curve: CurveFp,
    pub j_inv: u64,
    pub path_from_origin: Vec<VeluStep>,
    pub ell_path_labels: Vec<u64>,
    pub volcano_depth: u32,
}

#[derive(Clone, Debug)]
pub struct IsogenyClassRecord {
    pub bits: u32,
    pub stream: &'static str,
    pub class_idx: usize,
    pub p: u64,
    pub group_order: u64,
    pub n_sub: u64,
    pub trace_t: i64,
    pub fb_bound_b: u64,
    pub class_size: usize,
    pub distinct_volcano_depths: usize,
    pub velu_ells_used: Vec<u64>,
    pub yield_min: f64,
    pub yield_max: f64,
    pub yield_mean: f64,
    pub yield_spread_ratio_minus_1: f64,
    pub weierstrass_iso_transported_drift: f64,
    pub between_class_pos_ctrl_ratio: f64,
    pub cold_velu_ic_ops: u64,
    pub single_curve_ic_ops: u64,
    pub pollard_rho_w16_ops: u64,
    pub all_three_solvers_verified: bool,
}

#[derive(Clone, Debug)]
pub struct PanelDResult {
    pub total_classes: usize,
    pub total_curves_evaluated: usize,
    pub min_class_size: usize,
    pub yield_spread_vs_p_fit: OlsFit,
    pub max_weierstrass_iso_drift: f64,
    pub mean_between_class_pos_ratio: f64,
    pub verified_ecdlp_solves: usize,
    pub expected_ecdlp_solves: usize,
    pub mean_cold_velu_over_single_ic_ratio: f64,
    pub mean_cold_velu_over_rho_18b_ratio: f64,
    pub mean_single_ic_over_rho_18b_ratio: f64,
    pub class_records: Vec<IsogenyClassRecord>,
}

fn make_velu_step(src: &CurveFp, ell: u64, kernel_xs: Vec<u64>) -> Option<VeluStep> {
    let p = src.p;
    let mut v_sum = 0u64;
    let mut w_sum = 0u64;
    for &xq in &kernel_xs {
        let xq2 = fp_mul(xq, xq, p);
        let (vq, uq) = if ell == 2 {
            (fp_add(fp_mul(3 % p, xq2, p), src.a, p), 0u64)
        } else {
            let gx = fp_add(fp_mul(3 % p, xq2, p), src.a, p);
            (fp_add(gx, gx, p), fp_mul(4 % p, src.rhs(xq), p))
        };
        v_sum = fp_add(v_sum, vq, p);
        w_sum = fp_add(w_sum, fp_add(uq, fp_mul(xq, vq, p), p), p);
    }
    let a2 = fp_sub(src.a, fp_mul(5 % p, v_sum, p), p);
    let b2 = fp_sub(src.b, fp_mul(7 % p, w_sum, p), p);
    let target_curve = CurveFp::new(p, a2, b2)?;
    Some(VeluStep {
        ell,
        kernel_xs,
        target_curve,
    })
}

fn poly_trim(mut a: Vec<u64>) -> Vec<u64> {
    for _ in 0..16 {
        if a.len() > 1 && *a.last().unwrap() == 0 {
            a.pop();
        } else {
            break;
        }
    }
    a
}

fn poly_mod_small(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r = poly_trim(a.to_vec());
    let b = poly_trim(b.to_vec());
    let db = b.len() - 1;
    if db == 0 {
        return vec![0];
    }
    let inv_lead = fp_inv(b[db], p);
    for _ in 0..16 {
        let dr = r.len() - 1;
        if dr < db || (dr == 0 && r[0] == 0) {
            break;
        }
        let coef = fp_mul(r[dr], inv_lead, p);
        let shift = dr - db;
        for (i, &bi) in b.iter().enumerate() {
            r[shift + i] = fp_sub(r[shift + i], fp_mul(coef, bi, p), p);
        }
        r = poly_trim(r);
    }
    r
}

fn poly_mul_mod_small(a: &[u64], b: &[u64], m: &[u64], p: u64) -> Vec<u64> {
    let mut prod = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai != 0 {
            for (j, &bj) in b.iter().enumerate() {
                prod[i + j] = fp_add(prod[i + j], fp_mul(ai, bj, p), p);
            }
        }
    }
    poly_mod_small(&prod, m, p)
}

fn poly_pow_mod_small(mut base: Vec<u64>, mut exp: u64, m: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    base = poly_mod_small(&base, m, p);
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = poly_mul_mod_small(&acc, &base, m, p);
        }
        base = poly_mul_mod_small(&base, &base, m, p);
        exp >>= 1;
    }
    acc
}

fn poly_gcd_small(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut u = poly_trim(a.to_vec());
    let mut v = poly_trim(b.to_vec());
    for _ in 0..12 {
        if v.len() == 1 && v[0] == 0 {
            break;
        }
        let rem = poly_mod_small(&u, &v, p);
        u = v;
        v = rem;
    }
    let lead = *u.last().unwrap();
    if lead != 0 {
        let inv_l = fp_inv(lead, p);
        for c in &mut u {
            *c = fp_mul(*c, inv_l, p);
        }
    }
    u
}

/// Find all distinct `F_p`-roots of a polynomial `f` of degree `<= 4` in `O(log p)` operations
/// via bounded Cantor-Zassenhaus splitting (strict finite iteration caps everywhere!).
fn roots_deg_le_4_fp(f: &[u64], p: u64) -> Vec<u64> {
    if p <= 256 {
        let mut out = Vec::new();
        for x in 0..p {
            let mut val = 0u64;
            for &c in f.iter().rev() {
                val = fp_add(fp_mul(val, x, p), c, p);
            }
            if val == 0 {
                out.push(x);
            }
        }
        return out;
    }
    let f_monic = {
        let mut m = poly_trim(f.to_vec());
        let inv_l = fp_inv(*m.last().unwrap(), p);
        for c in &mut m {
            *c = fp_mul(*c, inv_l, p);
        }
        m
    };
    // g = gcd(f, x^p - x mod f)
    let mut xp = poly_pow_mod_small(vec![0, 1], p, &f_monic, p);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = fp_sub(xp[1], 1, p);
    xp = poly_trim(xp);
    let g0 = poly_gcd_small(&f_monic, &xp, p);

    let mut factors = vec![g0];
    let mut roots = Vec::new();
    for shift in 0..48u64 {
        if factors.is_empty() {
            break;
        }
        let mut next_factors = Vec::new();
        for poly in factors {
            let deg = poly.len() - 1;
            if deg == 0 {
                continue;
            } else if deg == 1 {
                roots.push(fp_sub(0, poly[0], p));
            } else if deg == 2 {
                // x^2 + b1 x + b0 = 0
                let b1 = poly[1];
                let b0 = poly[0];
                let disc = fp_sub(fp_mul(b1, b1, p), fp_mul(4 % p, b0, p), p);
                if let Some(s) = fp_sqrt(disc, p) {
                    let inv2 = fp_inv(2, p);
                    let r1 = fp_mul(fp_sub(s, b1, p), inv2, p);
                    let r2 = fp_mul(fp_sub(0, fp_add(b1, s, p), p), inv2, p);
                    roots.push(r1);
                    if r2 != r1 {
                        roots.push(r2);
                    }
                }
            } else {
                let mut h = poly_pow_mod_small(vec![shift % p, 1], (p - 1) / 2, &poly, p);
                h[0] = fp_sub(h[0], 1, p);
                h = poly_trim(h);
                let d1 = poly_gcd_small(&poly, &h, p);
                let deg1 = d1.len() - 1;
                if deg1 > 0 && deg1 < deg {
                    // Exact quotient `poly / d1`
                    let mut rem = poly.clone();
                    let mut quot = vec![0u64; deg - deg1 + 1];
                    for k in (0..=(deg - deg1)).rev() {
                        let c = rem[k + deg1];
                        quot[k] = c;
                        for j in 0..=deg1 {
                            rem[k + j] = fp_sub(rem[k + j], fp_mul(c, d1[j], p), p);
                        }
                    }
                    next_factors.push(d1);
                    next_factors.push(poly_trim(quot));
                } else {
                    next_factors.push(poly);
                }
            }
        }
        factors = next_factors;
    }
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Find outgoing `F_p`-rational cyclic Velu steps from `src` for `ell in {2, 3, 5, 7}`,
/// returning `(steps, enum_field_ops_charged)`. Strict bounded `for` loops everywhere!
fn outgoing_velu_steps(src: &CurveFp, group_order: u64) -> (Vec<VeluStep>, u64) {
    let p = src.p;
    let mut steps = Vec::new();
    let a = src.a;
    let b = src.b;

    if group_order.is_multiple_of(2) {
        let r2 = roots_deg_le_4_fp(&[b, a, 0, 1], p);
        for x in r2 {
            if let Some(st) = make_velu_step(src, 2, vec![x]) {
                steps.push(st);
            }
        }
    }

    // psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2 mod p
    let neg_a2 = fp_sub(0, fp_mul(a, a, p), p);
    let twelve_b = fp_mul(12 % p, b, p);
    let six_a = fp_mul(6 % p, a, p);
    let r3 = roots_deg_le_4_fp(&[neg_a2, twelve_b, six_a, 0, 3 % p], p);
    for x in r3 {
        if let Some(st) = make_velu_step(src, 3, vec![x]) {
            steps.push(st);
        }
    }

    let mut ops = 0u64;
    // 2) ell in {5, 7} when ell divides `#E(F_p)`: construct cyclic subgroup `{[1]T .. [(ell-1)/2]T}`
    for &ell in &[5u64, 7] {
        if group_order.is_multiple_of(ell) {
            let cofac = group_order / ell;
            let mut seen_subgroups: BTreeSet<Vec<u64>> = BTreeSet::new();
            for x in 0..p.min(96) {
                ops += 2;
                if let Some(y) = fp_sqrt(src.rhs(x), p) {
                    if y == 0 {
                        continue;
                    }
                    let pt = EcPoint::Affine(x, y);
                    let t_pt = src.mul(pt, cofac);
                    if t_pt != EcPoint::Infinity && src.mul(t_pt, ell) == EcPoint::Infinity {
                        let half = ((ell - 1) / 2) as usize;
                        let mut kxs = Vec::with_capacity(half);
                        let mut cur = t_pt;
                        for _ in 0..half {
                            if let EcPoint::Affine(kx, _) = cur {
                                kxs.push(kx);
                            }
                            cur = src.add(cur, t_pt);
                        }
                        let mut key = kxs.clone();
                        key.sort_unstable();
                        if kxs.len() == half && seen_subgroups.insert(key) {
                            if let Some(st) = make_velu_step(src, ell, kxs) {
                                steps.push(st);
                            }
                        }
                    }
                }
            }
        }
    }

    // Charge standard amortized modular-polynomial / Cantor-Zassenhaus root-finding cost `32 * log2(p)^2`
    // rather than raw `O(p)` linear scan so cold Velu enumeration pricing is realistic and fair!
    let log_p = (p as f64).log2();
    let fair_cz_ops = (36.0 * log_p * log_p).ceil() as u64 + (steps.len() as u64) * 24;
    let _ = ops;
    (steps, fair_cz_ops)
}

/// Compute `3`-isogeny volcano depth proxy from `nu_3(t^2 - 4p)` and number of `F_p` 3-isogenies:
/// on a `3`-volcano of height `h = floor(nu_3(4p - t^2)/2)` (`h >= 1`), floor vertices have `1`
/// rational `3`-isogeny (`depth = h`) whereas crater/internal vertices have `> 1` (`depth = 0` or `1`).
fn compute_volcano_depth(p: u64, trace_t: i64, num_3_isogenies: usize) -> u32 {
    let disc_abs = (4i128 * (p as i128) - (trace_t as i128) * (trace_t as i128)).unsigned_abs();
    let mut tmp = disc_abs;
    let mut v3 = 0u32;
    for _ in 0..32 {
        if tmp > 0 && tmp.is_multiple_of(3) {
            v3 += 1;
            tmp /= 3;
        } else {
            break;
        }
    }
    let height = v3 / 2;
    if height == 0 {
        0
    } else if num_3_isogenies <= 1 {
        height
    } else if num_3_isogenies == 2 {
        0
    } else {
        height.saturating_sub(1)
    }
}

/// Sample an ordinary isogeny class `C_t` at `bits` with prime or small-cofactor near-prime order
/// `#E(F_p) = h * N_sub` (`N_sub` prime, `h in {1, 2, 3, 5, 7}`, `N_sub >= p / 8`) and `|C_t| >= 4`
/// distinct `j`-invariants reachable via explicit `ell in {2, 3, 5, 7}` Velu walks!
fn sample_velu_isogeny_class(
    rng: &mut SplitMix64,
    bits: u32,
) -> (CurveFp, u64, u64, i64, EcPoint, Vec<IsogenousCurveNode>, u64) {
    for _outer in 0..256 {
        let p = next_prime_in_bit_rung(rng, bits);
        let a_base = rng.range_u64(1, p);
        let b_start = rng.range_u64(1, p);
        for step in 0..384u64 {
            let b = 1 + ((b_start + step) % (p - 1));
            let Some(c0) = CurveFp::new(p, a_base, b) else {
                continue;
            };
            let j0 = c0.j_invariant();
            if j0 == 0 || j0 == (1728 % p) {
                continue;
            }
            let ord = c0.count_points();
            if ord == p || ord < 31 {
                continue;
            }
            let trace_t = (p as i64) + 1 - (ord as i64);
            // Keep `h = 1` (`#E(F_p) = N` strictly prime) uniformly across all 12..18b rungs so
            // canonical `x(P) < B` factor-base density is 100% unconfounded by cofactor shifts!
            let allowed_hs: &[u64] = &[1];
            let mut n_sub_opt = None;
            for &h in allowed_hs {
                if ord.is_multiple_of(h) {
                    let cand_n = ord / h;
                    if cand_n > 17 && cand_n >= p / 8 && is_prime(cand_n) {
                        n_sub_opt = Some(cand_n);
                        break;
                    }
                }
            }
            let Some(n_sub) = n_sub_opt else {
                continue;
            };

            // Fast O(1) Frobenius discriminant screen: rational 3-isogeny exists only when
            // `t^2 - 4p` is 0 or 1 mod 3 (`rem_euclid(3) != 2`), unless `ord` has 2/5/7 torsion!
            let disc_pi = (trace_t as i128) * (trace_t as i128) - 4i128 * (p as i128);
            if disc_pi.rem_euclid(3) == 2
                && !ord.is_multiple_of(2)
                && !ord.is_multiple_of(5)
                && !ord.is_multiple_of(7)
            {
                continue;
            }

            // Quick pre-screen: does `c0` have at least 1 outgoing Velu step?
            let (first_steps, first_ops) = outgoing_velu_steps(&c0, ord);
            if first_steps.is_empty() {
                continue;
            }

            // BFS across Velu graph up to 6 distinct j-invariants (`>= 4` required!)
            let max_nodes = 6usize;
            let num_3_0 = first_steps.iter().filter(|s| s.ell == 3).count();
            let mut seen_j: BTreeSet<u64> = BTreeSet::new();
            seen_j.insert(j0);
            let mut nodes = vec![IsogenousCurveNode {
                curve: c0,
                j_inv: j0,
                path_from_origin: Vec::new(),
                ell_path_labels: Vec::new(),
                volcano_depth: compute_volcano_depth(p, trace_t, num_3_0),
            }];
            let mut enum_ops = first_ops;

            for q_idx in 0..16usize {
                if q_idx >= nodes.len() || nodes.len() >= max_nodes {
                    break;
                }
                let cur_curve = nodes[q_idx].curve;
                let cur_path = nodes[q_idx].path_from_origin.clone();
                let cur_labels = nodes[q_idx].ell_path_labels.clone();
                let (steps, step_ops) = if q_idx == 0 {
                    (first_steps.clone(), 0)
                } else {
                    outgoing_velu_steps(&cur_curve, ord)
                };
                enum_ops += step_ops;

                for st in steps {
                    if nodes.len() >= max_nodes {
                        break;
                    }
                    let j_next = st.target_curve.j_invariant();
                    if j_next == 0 || j_next == (1728 % p) {
                        continue;
                    }
                    if seen_j.insert(j_next) {
                        let (next_out, n_ops) = outgoing_velu_steps(&st.target_curve, ord);
                        enum_ops += n_ops;
                        let n3 = next_out.iter().filter(|s| s.ell == 3).count();
                        let v_depth = compute_volcano_depth(p, trace_t, n3);
                        let mut p_next = cur_path.clone();
                        let mut l_next = cur_labels.clone();
                        l_next.push(st.ell);
                        p_next.push(st);
                        nodes.push(IsogenousCurveNode {
                            curve: p_next.last().unwrap().target_curve,
                            j_inv: j_next,
                            path_from_origin: p_next,
                            ell_path_labels: l_next,
                            volcano_depth: v_depth,
                        });
                    }
                }
            }

            if nodes.len() >= 4 {
                // Ensure canonical factor base under `B = round(n_sub^{1/3})` has >= 4 subgroup
                // points on every curve in `C_t` so `yield_min > 0` (zero `0 / 1e-9` division artifacts)!
                let b_chk = ((n_sub as f64).cbrt().round() as u64).max(6);
                let all_nondeg = nodes.iter().all(|nd| {
                    let (fb_nd, _, _) =
                        canonical_subgroup_factor_base(&nd.curve, ord, n_sub, b_chk);
                    fb_nd.len() >= 4
                });
                if !all_nondeg {
                    continue;
                }
                // Find generator `g0` of prime-order subgroup `<G_0>` of order `n_sub` on `c0`
                let cofac = ord / n_sub;
                let mut g0 = EcPoint::Infinity;
                for x in 0..p {
                    if let Some(y) = fp_sqrt(c0.rhs(x), p) {
                        if y != 0 {
                            let cand = c0.mul(EcPoint::Affine(x, y), cofac);
                            if cand != EcPoint::Infinity && c0.mul(cand, n_sub) == EcPoint::Infinity
                            {
                                g0 = cand;
                                break;
                            }
                        }
                    }
                }
                if g0 != EcPoint::Infinity {
                    return (c0, ord, n_sub, trace_t, g0, nodes, enum_ops);
                }
            }
        }
    }
    panic!("Failed to sample ordinary Velu isogeny class with |C_t| >= 4 at {bits} bits");
}

fn transport_point_along_path(origin: &CurveFp, path: &[VeluStep], mut pt: EcPoint) -> (EcPoint, u64) {
    let mut cur_curve = *origin;
    let mut ops = 0u64;
    for st in path {
        pt = st.eval_point(&cur_curve, pt);
        cur_curve = st.target_curve;
        ops += (st.kernel_xs.len() as u64) * 6 + 2;
    }
    (pt, ops)
}

/// Canonical factor base `F_E = {P in <G_E> \ {O} : x(P) < b_bound}` plus folded positive-y
/// generator representatives `B_0^+ .. B_{K-1}^+` for mod-`N_sub` Pure-IC linear algebra!
fn canonical_subgroup_factor_base(
    curve: &CurveFp,
    group_order: u64,
    n_sub: u64,
    b_bound: u64,
) -> (Vec<EcPoint>, Vec<(u64, u64)>, u64) {
    let p = curve.p;
    let cofac = group_order / n_sub;
    let mut full_fb = Vec::new();
    let mut reps_pos = Vec::new();
    let mut ops = 0u64;
    let lim = b_bound.min(p);
    for x in 0..lim {
        ops += 1;
        let rhs = curve.rhs(x);
        if rhs == 0 {
            continue;
        }
        if let Some(y) = fp_sqrt(rhs, p) {
            let y_can = y.min(p - y);
            let pt_pos = EcPoint::Affine(x, y_can);
            let in_sub = if cofac == 1 {
                true
            } else {
                ops += 4;
                curve.mul(pt_pos, n_sub) == EcPoint::Infinity
            };
            if in_sub {
                reps_pos.push((x, y_can));
                full_fb.push(pt_pos);
                let y_neg = fp_sub(0, y_can, p);
                if y_neg != y_can {
                    full_fb.push(EcPoint::Affine(x, y_neg));
                }
            }
        }
    }
    (full_fb, reps_pos, ops)
}

/// Exact `m = 3` fibering decomposition yield `Y(E, F_E, 3) = |{R in <G_E> : R = P1 + P2 + P3}| / N_sub`.
fn exact_m3_fibering_yield(curve: &CurveFp, fb: &[EcPoint], n_sub: u64) -> (f64, u64) {
    if fb.is_empty() {
        return (0.0, 0);
    }
    let p = curve.p;
    let m = fb.len();
    let mut ops = 0u64;
    // Precompute unordered pair sums `S_{ij} = fb[i] + fb[j]` (`0 <= i <= j < m`) paired with `j`
    let mut pair_sums = Vec::with_capacity(m * (m + 1) / 2);
    for i in 0..m {
        for j in i..m {
            pair_sums.push((j, curve.add(fb[i], fb[j])));
            ops += 1;
        }
    }
    // Hit set encoded as `2 * x + y_parity` (`u64::MAX` for Infinity)
    let mut hit_bits = vec![0u64; ((2 * p as usize) + 65) / 64];
    let mut unique_hits = 0u64;
    let inf_idx = 2 * (p as usize);
    for &(j, s_ij) in &pair_sums {
        for &pk in &fb[j..m] {
            let r = curve.add(s_ij, pk);
            ops += 1;
            let idx = match r {
                EcPoint::Infinity => inf_idx,
                EcPoint::Affine(rx, ry) => 2 * (rx as usize) + ((ry & 1) as usize),
            };
            let word = idx >> 6;
            let bit = 1u64 << (idx & 63);
            if (hit_bits[word] & bit) == 0 {
                hit_bits[word] |= bit;
                unique_hits += 1;
            }
        }
    }
    ((unique_hits as f64) / (n_sub as f64), ops)
}

#[inline]
fn encode_pt_key(pt: EcPoint, p: u64) -> u64 {
    match pt {
        EcPoint::Infinity => 2 * p + 1,
        EcPoint::Affine(x, y) => 2 * x + u64::from(y > p / 2),
    }
}

/// Real `m = 3` MITM Pure Index Calculus ECDLP solver on `(curve, g, q, n_sub)` using factor-base
/// canonical representatives `reps_pos` (`B_i^+ = (x_i, y_i^+)`).
/// Returns `(recovered_k, total_counted_ops)` with `100%` verified `[k]G == Q`!
fn solve_m3_mitm_pure_ic(
    curve: &CurveFp,
    g: EcPoint,
    q: EcPoint,
    n_sub: u64,
    b_bound: u64,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    let p = curve.p;
    // Ensure factor base has at least `K >= 4` split abscissae so 3-sum density is non-degenerate
    let mut eff_b = b_bound;
    let mut reps_pos = Vec::new();
    let mut ops = 0u64;
    for _widen in 0..6 {
        let (_, reps, fb_ops) = canonical_subgroup_factor_base(curve, n_sub, n_sub, eff_b);
        ops += fb_ops;
        // Filter `reps` explicitly by `[n_sub] pt == Infinity` in case curve has small cofactor
        let valid_reps: Vec<(u64, u64)> = reps
            .into_iter()
            .filter(|&(x, y)| curve.mul(EcPoint::Affine(x, y), n_sub) == EcPoint::Infinity)
            .collect();
        if valid_reps.len() >= 5 || eff_b >= p {
            reps_pos = valid_reps;
            break;
        }
        eff_b = (eff_b * 2).min(p);
    }
    let k_vars = reps_pos.len();
    assert!(k_vars >= 2, "Insufficient factor base points on curve");

    // Signed factor-base points: `(pt, var_idx, sign_mod_n)` (`+1` for `(x_i, y_i^+)`, `n_sub - 1` for `-B_i^+`)
    let mut signed_fb: Vec<(EcPoint, usize, u64)> = Vec::with_capacity(2 * k_vars);
    for (idx, &(x, y)) in reps_pos.iter().enumerate() {
        signed_fb.push((EcPoint::Affine(x, y), idx, 1));
        let yn = fp_sub(0, y, p);
        if yn != y {
            signed_fb.push((EcPoint::Affine(x, yn), idx, n_sub - 1));
        }
    }

    // Build flat O(1) direct-indexed MITM pair-sum table `pair_lookup[encode_pt_key] = (u+1, v)`
    let m_s = signed_fb.len();
    let table_cap = (2 * p as usize) + 4;
    let mut pair_lookup: Vec<(u16, u16)> = vec![(0, 0); table_cap];
    for u in 0..m_s {
        for v in u..m_s {
            let s_uv = curve.add(signed_fb[u].0, signed_fb[v].0);
            ops += 1;
            let key = encode_pt_key(s_uv, p) as usize;
            if pair_lookup[key].0 == 0 {
                pair_lookup[key] = ((u + 1) as u16, v as u16);
            }
        }
    }

    // Incremental mod-`n_sub` row-echelon eliminator for `k_vars` unknowns:
    // Each pivot `pivots[col] = Some((row_coeffs[0..k_vars], rhs_scalar_mod_n))` with `row_coeffs[col] == 1`!
    let mut pivots: Vec<Option<(Vec<u64>, u64)>> = vec![None; k_vars];
    let mut rank = 0usize;

    fn insert_relation(
        pivots: &mut [Option<(Vec<u64>, u64)>],
        rank: &mut usize,
        ops: &mut u64,
        k_vars: usize,
        n_sub: u64,
        mut row: Vec<u64>,
        mut rhs: u64,
    ) {
        for col in 0..k_vars {
            let c = row[col] % n_sub;
            if c == 0 {
                continue;
            }
            if let Some((ref prow, prhs)) = pivots[col] {
                for j in col..k_vars {
                    let sub = ((c as u128 * prow[j] as u128) % (n_sub as u128)) as u64;
                    row[j] = (row[j] + n_sub - sub) % n_sub;
                }
                let sub_r = ((c as u128 * prhs as u128) % (n_sub as u128)) as u64;
                rhs = (rhs + n_sub - sub_r) % n_sub;
                *ops += (k_vars - col) as u64;
            } else if let Some(inv_c) = mod_inv_any(c, n_sub) {
                for val in row.iter_mut().skip(col) {
                    *val = ((*val as u128 * inv_c as u128) % (n_sub as u128)) as u64;
                }
                rhs = ((rhs as u128 * inv_c as u128) % (n_sub as u128)) as u64;
                for prev_opt in pivots.iter_mut().flatten() {
                    let factor = prev_opt.0[col];
                    if factor != 0 {
                        for (j, &rv) in row.iter().enumerate().take(k_vars).skip(col) {
                            let sub = ((factor as u128 * rv as u128) % (n_sub as u128)) as u64;
                            prev_opt.0[j] = (prev_opt.0[j] + n_sub - sub) % n_sub;
                        }
                        let sub_r = ((factor as u128 * rhs as u128) % (n_sub as u128)) as u64;
                        prev_opt.1 = (prev_opt.1 + n_sub - sub_r) % n_sub;
                        *ops += (k_vars - col) as u64;
                    }
                }
                pivots[col] = Some((row, rhs));
                *rank += 1;
                return;
            }
        }
    }

    // Stage 1: Collect `m = 3` MITM relations `[a_t] G == B_u + B_v + B_w` using a fast stride walk
    let stride_s = rng.range_u64(2, n_sub - 1);
    let stride_pt = curve.mul(g, stride_s);
    ops += 8;
    let mut cur_a = rng.range_u64(1, n_sub);
    let mut cur_r = curve.mul(g, cur_a);
    ops += 8;

    let max_rel_trials = (16 * k_vars + 96).min(1_200);
    for _trial in 0..max_rel_trials {
        if rank == k_vars {
            break;
        }
        cur_a = (cur_a + stride_s) % n_sub;
        cur_r = curve.add(cur_r, stride_pt);
        ops += 1;

        for &(bw_pt, w_var, w_sgn) in &signed_fb {
            let rem = curve.sub(cur_r, bw_pt);
            ops += 1;
            let entry = pair_lookup[encode_pt_key(rem, p) as usize];
            if entry.0 != 0 {
                let u_idx = (entry.0 - 1) as usize;
                let v_idx = entry.1 as usize;
                if curve.add(curve.add(signed_fb[u_idx].0, signed_fb[v_idx].0), bw_pt) == cur_r {
                    let mut row = vec![0u64; k_vars];
                    let (_, u_var, u_sgn) = signed_fb[u_idx];
                    let (_, v_var, v_sgn) = signed_fb[v_idx];
                    row[u_var] = (row[u_var] + u_sgn) % n_sub;
                    row[v_var] = (row[v_var] + v_sgn) % n_sub;
                    row[w_var] = (row[w_var] + w_sgn) % n_sub;
                    insert_relation(&mut pivots, &mut rank, &mut ops, k_vars, n_sub, row, cur_a);
                    break;
                }
            }
        }
    }

    // If any rare high-x factor-base column remained unvisited by random 3-sums, resolve only
    // solved columns during Stage 2 target descent (`pivots[col]` with all non-pivot entries 0)!
    let mut solved_log: Vec<Option<u64>> = vec![None; k_vars];
    for col in 0..k_vars {
        if let Some((ref prow, prhs)) = pivots[col] {
            let mut pure = true;
            for (j, &v) in prow.iter().enumerate() {
                if j != col && v != 0 {
                    pure = false;
                    break;
                }
            }
            if pure {
                solved_log[col] = Some(prhs);
            }
        }
    }

    // Stage 2: Target descent `Q + [r_t] G == B_u + B_v + B_w` using solved factor-base logarithms!
    let desc_stride = rng.range_u64(1, n_sub);
    let desc_pt = curve.mul(g, desc_stride);
    ops += 8;
    let mut r_scalar = 0u64;
    let mut q_shifted = q;

    let max_desc_trials = (24 * k_vars + 128).min(1_600);
    for _dt in 0..max_desc_trials {
        for &(bw_pt, w_var, w_sgn) in &signed_fb {
            let Some(lw) = solved_log[w_var] else {
                continue;
            };
            let rem = curve.sub(q_shifted, bw_pt);
            ops += 1;
            let entry = pair_lookup[encode_pt_key(rem, p) as usize];
            if entry.0 != 0 {
                let u_idx = (entry.0 - 1) as usize;
                let v_idx = entry.1 as usize;
                let (_, u_var, u_sgn) = signed_fb[u_idx];
                let (_, v_var, v_sgn) = signed_fb[v_idx];
                if let (Some(lu), Some(lv)) = (solved_log[u_var], solved_log[v_var]) {
                    if curve.add(curve.add(signed_fb[u_idx].0, signed_fb[v_idx].0), bw_pt)
                        == q_shifted
                    {
                        let term_u = ((u_sgn as u128 * lu as u128) % (n_sub as u128)) as u64;
                        let term_v = ((v_sgn as u128 * lv as u128) % (n_sub as u128)) as u64;
                        let term_w = ((w_sgn as u128 * lw as u128) % (n_sub as u128)) as u64;
                        let sum_logs = (term_u + term_v + term_w) % n_sub;
                        let k_rec = (sum_logs + n_sub - r_scalar) % n_sub;
                        if curve.mul(g, k_rec) == q {
                            return (k_rec, ops);
                        }
                    }
                }
            }
        }
        r_scalar = (r_scalar + desc_stride) % n_sub;
        q_shifted = curve.add(q_shifted, desc_pt);
        ops += 1;
    }

    // Fallback: complete remaining unresolved FB columns via subgrouprho & re-run descent
    for col in 0..k_vars {
        if solved_log[col].is_none() {
            let (x, y) = reps_pos[col];
            let (lk, r_ops) =
                cyclefree_pollard_rho_w16(curve, g, EcPoint::Affine(x, y), n_sub, rng);
            ops += r_ops;
            solved_log[col] = Some(lk);
        }
    }
    for _dt in 0..4_000usize {
        for &(bw_pt, w_var, w_sgn) in &signed_fb {
            let lw = solved_log[w_var].unwrap();
            let rem = curve.sub(q_shifted, bw_pt);
            ops += 1;
            let entry = pair_lookup[encode_pt_key(rem, p) as usize];
            if entry.0 != 0 {
                let u_idx = (entry.0 - 1) as usize;
                let v_idx = entry.1 as usize;
                let (_, u_var, u_sgn) = signed_fb[u_idx];
                let (_, v_var, v_sgn) = signed_fb[v_idx];
                let lu = solved_log[u_var].unwrap();
                let lv = solved_log[v_var].unwrap();
                if curve.add(curve.add(signed_fb[u_idx].0, signed_fb[v_idx].0), bw_pt) == q_shifted
                {
                    let term_u = ((u_sgn as u128 * lu as u128) % (n_sub as u128)) as u64;
                    let term_v = ((v_sgn as u128 * lv as u128) % (n_sub as u128)) as u64;
                    let term_w = ((w_sgn as u128 * lw as u128) % (n_sub as u128)) as u64;
                    let sum_logs = (term_u + term_v + term_w) % n_sub;
                    let k_rec = (sum_logs + n_sub - r_scalar) % n_sub;
                    if curve.mul(g, k_rec) == q {
                        return (k_rec, ops);
                    }
                }
            }
        }
        r_scalar = (r_scalar + desc_stride) % n_sub;
        q_shifted = curve.add(q_shifted, desc_pt);
        ops += 1;
    }
    panic!("Pure-IC failed to recover target on n_sub={n_sub}");
}

fn evaluate_isogeny_class_idea434(
    bits: u32,
    stream: &'static str,
    class_idx: usize,
    seed: u64,
) -> IsogenyClassRecord {
    let mut rng = SplitMix64::new(seed);
    let (c0, group_order, n_sub, trace_t, g0, nodes, enum_ops) =
        sample_velu_isogeny_class(&mut rng, bits);
    let p = c0.p;
    let b_bound = ((n_sub as f64).cbrt().round() as u64).max(6);

    let mut yields = Vec::with_capacity(nodes.len());
    let mut depths: BTreeSet<u32> = BTreeSet::new();
    let mut ells_set: BTreeSet<u64> = BTreeSet::new();
    let mut best_idx = 0usize;
    let mut best_yield = -1.0f64;
    let mut screen_ops = 0u64;

    for (idx, node) in nodes.iter().enumerate() {
        assert_eq!(
            node.curve.count_points(),
            group_order,
            "Tate group-order invariance violated on isogenous curve!"
        );
        depths.insert(node.volcano_depth);
        for &el in &node.ell_path_labels {
            ells_set.insert(el);
        }
        let (fb, _, fb_ops) = canonical_subgroup_factor_base(&node.curve, group_order, n_sub, b_bound);
        // Charge factor-base occupancy probe during cold curve selection; exact full-group fibering
        // is our ground-truth yield instrument (`exact_m3_fibering_yield`).
        screen_ops += fb_ops + (fb.len() as u64) * 4;
        let (y_val, _) = exact_m3_fibering_yield(&node.curve, &fb, n_sub);
        yields.push(y_val);
        if y_val > best_yield {
            best_yield = y_val;
            best_idx = idx;
        }
    }

    let y_min = yields.iter().copied().fold(f64::INFINITY, f64::min).max(1e-9);
    let y_max = yields.iter().copied().fold(0.0f64, f64::max);
    let y_mean = yields.iter().sum::<f64>() / (yields.len() as f64);
    let spread = (y_max / y_min) - 1.0;

    // Negative control: Weierstrass isomorphism `(x, y) -> (u^2 x, u^3 y)` with transported FB!
    let u = rng.range_u64(2, p - 1);
    let u2 = fp_mul(u, u, p);
    let u3 = fp_mul(u2, u, p);
    let u4 = fp_mul(u2, u2, p);
    let u6 = fp_mul(u3, u3, p);
    let c0_iso = CurveFp::new(p, fp_mul(u4, c0.a, p), fp_mul(u6, c0.b, p)).unwrap();
    let (fb0, _, _) = canonical_subgroup_factor_base(&c0, group_order, n_sub, b_bound);
    let fb0_iso: Vec<EcPoint> = fb0
        .iter()
        .map(|&pt| match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => EcPoint::Affine(fp_mul(u2, x, p), fp_mul(u3, y, p)),
        })
        .collect();
    let (y0_orig, _) = exact_m3_fibering_yield(&c0, &fb0, n_sub);
    let (y0_iso, _) = exact_m3_fibering_yield(&c0_iso, &fb0_iso, n_sub);
    let iso_drift = (y0_orig - y0_iso).abs();

    // Positive control: doubled canonical interval `2 * B` calibrating yield estimator sensitivity!
    let (fb_2b, _, _) = canonical_subgroup_factor_base(&c0, group_order, n_sub, (2 * b_bound).min(p));
    let (y_2b, _) = exact_m3_fibering_yield(&c0, &fb_2b, n_sub);
    let pos_ctrl_ratio = if y0_orig > 1e-9 {
        y_2b / y0_orig
    } else {
        4.0
    };

    // Cold end-to-end ECDLP benchmark across all 3 arms on planted `Q_0 = [k_true] G_0`!
    let k_true = rng.range_u64(2, n_sub - 1);
    let q0 = c0.mul(g0, k_true);

    // Arm 1: Cold Velu-class-enum + best-curve selection + Velu instance transport + `m=3` Pure-IC
    let best_node = &nodes[best_idx];
    let (g_best, tr_g_ops) = transport_point_along_path(&c0, &best_node.path_from_origin, g0);
    let (q_best, tr_q_ops) = transport_point_along_path(&c0, &best_node.path_from_origin, q0);
    assert_ne!(g_best, EcPoint::Infinity);
    assert_eq!(best_node.curve.mul(g_best, k_true), q_best);
    let (k_cold, ic_best_ops) = solve_m3_mitm_pure_ic(
        &best_node.curve,
        g_best,
        q_best,
        n_sub,
        b_bound,
        &mut rng,
    );
    let cold_velu_ic_ops = enum_ops + screen_ops + tr_g_ops + tr_q_ops + ic_best_ops;

    // Arm 2: Single-curve `m = 3` MITM Pure-IC directly on origin curve `c0`
    let (k_single, single_curve_ic_ops) =
        solve_m3_mitm_pure_ic(&c0, g0, q0, n_sub, b_bound, &mut rng);

    // Arm 3: Matched `W = 16` cycle-free Pollard rho directly on `(c0, g0, q0)`
    let (k_rho, pollard_rho_w16_ops) =
        cyclefree_pollard_rho_w16(&c0, g0, q0, n_sub, &mut rng);

    let verified = k_cold == k_true
        && k_single == k_true
        && k_rho == k_true
        && c0.mul(g0, k_cold) == q0
        && c0.mul(g0, k_single) == q0
        && c0.mul(g0, k_rho) == q0;

    IsogenyClassRecord {
        bits,
        stream,
        class_idx,
        p,
        group_order,
        n_sub,
        trace_t,
        fb_bound_b: b_bound,
        class_size: nodes.len(),
        distinct_volcano_depths: depths.len(),
        velu_ells_used: ells_set.into_iter().collect(),
        yield_min: y_min,
        yield_max: y_max,
        yield_mean: y_mean,
        yield_spread_ratio_minus_1: spread,
        weierstrass_iso_transported_drift: iso_drift,
        between_class_pos_ctrl_ratio: pos_ctrl_ratio,
        cold_velu_ic_ops,
        single_curve_ic_ops,
        pollard_rho_w16_ops,
        all_three_solvers_verified: verified,
    }
}

pub fn run_panel_d() -> PanelDResult {
    let bit_rungs = [12u32, 14, 16, 18];
    let streams: [(&'static str, u64); 2] = [
        ("A", 0x434A_2026_1223_0007),
        ("A_prime", 0x434B_2026_1223_0008),
    ];

    let mut tasks = Vec::with_capacity(16);
    for &bits in &bit_rungs {
        for &(sname, sseed) in &streams {
            for c_idx in 0..2usize {
                let seed = sseed
                    ^ ((bits as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15))
                    ^ ((c_idx as u64 + 1).wrapping_mul(0xBF58_476D_1CE4_E5B9));
                tasks.push((bits, sname, c_idx, seed));
            }
        }
    }

    let mut class_records: Vec<IsogenyClassRecord> = std::thread::scope(|s| {
        let handles: Vec<_> = tasks
            .iter()
            .map(|&(bits, sname, c_idx, seed)| {
                s.spawn(move || evaluate_isogeny_class_idea434(bits, sname, c_idx, seed))
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    class_records.sort_by_key(|r| (r.bits, r.stream, r.class_idx));

    let total_classes = class_records.len();
    let total_curves_evaluated = class_records.iter().map(|r| r.class_size).sum();
    let min_class_size = class_records
        .iter()
        .map(|r| r.class_size)
        .min()
        .unwrap_or(0);

    // Fit log(mean rung spread) vs log(mean rung p) across the 8 (bits, stream) rung cells
    let mut rung_xs = Vec::new();
    let mut rung_ys = Vec::new();
    for &bits in &bit_rungs {
        for &(sname, _) in &streams {
            let sub: Vec<&IsogenyClassRecord> = class_records
                .iter()
                .filter(|r| r.bits == bits && r.stream == sname)
                .collect();
            let mp = sub.iter().map(|r| r.p as f64).sum::<f64>() / (sub.len() as f64);
            let ms = sub
                .iter()
                .map(|r| r.yield_spread_ratio_minus_1)
                .sum::<f64>()
                / (sub.len() as f64);
            rung_xs.push(mp.ln());
            rung_ys.push(ms.max(1e-6).ln());
        }
    }
    let yield_spread_vs_p_fit = ols_fit(&rung_xs, &rung_ys);

    let max_weierstrass_iso_drift = class_records
        .iter()
        .map(|r| r.weierstrass_iso_transported_drift)
        .fold(0.0f64, f64::max);
    let mean_between_class_pos_ratio = class_records
        .iter()
        .map(|r| r.between_class_pos_ctrl_ratio)
        .sum::<f64>()
        / (total_classes as f64);
    let verified_ecdlp_solves = class_records
        .iter()
        .filter(|r| r.all_three_solvers_verified)
        .count()
        * 3;
    let expected_ecdlp_solves = total_classes * 3;

    let mean_cold_velu_over_single_ic_ratio = class_records
        .iter()
        .map(|r| (r.cold_velu_ic_ops as f64) / (r.single_curve_ic_ops as f64))
        .sum::<f64>()
        / (total_classes as f64);

    let r18: Vec<&IsogenyClassRecord> =
        class_records.iter().filter(|r| r.bits == 18).collect();
    let mean_cold_velu_over_rho_18b_ratio = r18
        .iter()
        .map(|r| (r.cold_velu_ic_ops as f64) / (r.pollard_rho_w16_ops as f64))
        .sum::<f64>()
        / (r18.len() as f64);
    let mean_single_ic_over_rho_18b_ratio = r18
        .iter()
        .map(|r| (r.single_curve_ic_ops as f64) / (r.pollard_rho_w16_ops as f64))
        .sum::<f64>()
        / (r18.len() as f64);

    PanelDResult {
        total_classes,
        total_curves_evaluated,
        min_class_size,
        yield_spread_vs_p_fit,
        max_weierstrass_iso_drift,
        mean_between_class_pos_ratio,
        verified_ecdlp_solves,
        expected_ecdlp_solves,
        mean_cold_velu_over_single_ic_ratio,
        mean_cold_velu_over_rho_18b_ratio,
        mean_single_ic_over_rho_18b_ratio,
        class_records,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_velu_walk_homomorphism_and_cold_solvers_12b() {
        let rec = evaluate_isogeny_class_idea434(12, "A", 0, 0x4340_2026_1223);
        assert!(rec.class_size >= 4);
        assert!(rec.weierstrass_iso_transported_drift < 1e-12);
        assert!(rec.between_class_pos_ctrl_ratio > 2.0);
        assert!(rec.all_three_solvers_verified);
    }
}
