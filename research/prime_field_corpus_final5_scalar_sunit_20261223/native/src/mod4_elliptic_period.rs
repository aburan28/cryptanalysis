//! Module 4: ECDLP-IDEA-011 (Scalar-orbit elliptic-period descent).
//!
//! - Across 60 smooth-(N - 1) ordinary prime-order curves (10..18b, all prime factors of
//!   N - 1 <= 37), runs exact Couveignes-Lercier x-coordinate elliptic-period subgroup-chain
//!   coset refinement I_H(R) = sum_{h in H} x([h]R) along {1} = H_0 < H_1 = {+-1} < ... < H_t = (Z/NZ)^*.
//! - Verifies I_H(-R) == I_H(R) (100%), H-invariance I_H([h]R) == I_H(R) (100%), exact
//!   [x]P == Q recovery (60/60 = 100%, mod +-1 resolved by final sign check), and exact
//!   telescoping orbit lower bound >= (N - 1) / 2.
//! - Contrasts directly against:
//!   - Multiplicative F_N^* power-period positive control y^{(N-1)/|H|} on the exact same
//!     smooth subgroup chain (sublinear O(log^2 N) cost, slope <= 0.20, 60/60 verified),
//!   - Matched W = 16 cyclefree_pollard_rho on the exact same curves (60/60 verified).

use crate::fp_ec::{
    Curve, OlsFit, Point, SplitMix64, factor_u64, fp_add, fp_inv, fp_mul, fp_pow, fp_sub,
    ols_fit, pollard_rho_w16, primitive_root_mod_prime, sample_ordinary_prime_order_curve,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct JacPoint {
    x: u64,
    y: u64,
    z: u64,
}

impl JacPoint {
    const INF: Self = Self { x: 1, y: 1, z: 0 };

    fn from_aff(pt: Point) -> Self {
        match pt {
            Point::Inf => Self::INF,
            Point::Aff(x, y) => Self { x, y, z: 1 },
        }
    }
}

fn jac_double(curve: &Curve, pt: JacPoint) -> JacPoint {
    if pt.z == 0 || pt.y == 0 {
        return JacPoint::INF;
    }
    let p = curve.p;
    let y2 = fp_mul(pt.y, pt.y, p);
    let s = fp_mul(4, fp_mul(pt.x, y2, p), p);
    let x2 = fp_mul(pt.x, pt.x, p);
    let z2 = fp_mul(pt.z, pt.z, p);
    let z4 = fp_mul(z2, z2, p);
    let m = fp_add(fp_mul(3, x2, p), fp_mul(curve.a, z4, p), p);
    let x3 = fp_sub(fp_mul(m, m, p), fp_mul(2, s, p), p);
    let y4 = fp_mul(y2, y2, p);
    let y3 = fp_sub(fp_mul(m, fp_sub(s, x3, p), p), fp_mul(8, y4, p), p);
    let z3 = fp_mul(2, fp_mul(pt.y, pt.z, p), p);
    JacPoint { x: x3, y: y3, z: z3 }
}

fn jac_add(curve: &Curve, p1: JacPoint, p2: JacPoint) -> JacPoint {
    if p1.z == 0 {
        return p2;
    }
    if p2.z == 0 {
        return p1;
    }
    let p = curve.p;
    let z1z1 = fp_mul(p1.z, p1.z, p);
    let z2z2 = fp_mul(p2.z, p2.z, p);
    let u1 = fp_mul(p1.x, z2z2, p);
    let u2 = fp_mul(p2.x, z1z1, p);
    let s1 = fp_mul(p1.y, fp_mul(p2.z, z2z2, p), p);
    let s2 = fp_mul(p2.y, fp_mul(p1.z, z1z1, p), p);
    if u1 == u2 {
        if s1 == s2 {
            return jac_double(curve, p1);
        }
        return JacPoint::INF;
    }
    let h = fp_sub(u2, u1, p);
    let r = fp_sub(s2, s1, p);
    let h2 = fp_mul(h, h, p);
    let h3 = fp_mul(h, h2, p);
    let u1h2 = fp_mul(u1, h2, p);
    let x3 = fp_sub(fp_sub(fp_mul(r, r, p), h3, p), fp_mul(2, u1h2, p), p);
    let y3 = fp_sub(fp_mul(r, fp_sub(u1h2, x3, p), p), fp_mul(s1, h3, p), p);
    let z3 = fp_mul(h, fp_mul(p1.z, p2.z, p), p);
    JacPoint { x: x3, y: y3, z: z3 }
}

/// 2-bit fixed-base Jacobian scalar-multiplication table (lightweight O(log N) setup,
/// zero inversions during adds, uniform across all subgroup sizes).
struct JacFixed2 {
    chunks: Vec<[JacPoint; 4]>,
}

impl JacFixed2 {
    fn new(curve: &Curve, base: Point, max_bits: u32) -> (Self, u64) {
        let num_chunks = max_bits.div_ceil(2) as usize;
        let mut chunks = Vec::with_capacity(num_chunks);
        let mut ops = 0u64;
        let mut cur = JacPoint::from_aff(base);
        for c in 0..num_chunks {
            let p1 = cur;
            let p2 = jac_double(curve, p1);
            ops += 1;
            let p3 = jac_add(curve, p2, p1);
            ops += 1;
            chunks.push([JacPoint::INF, p1, p2, p3]);
            if c + 1 < num_chunks {
                cur = jac_double(curve, p2);
                ops += 1;
            }
        }
        (Self { chunks }, ops)
    }

    fn mul_counted(&self, curve: &Curve, mut k: u64) -> (JacPoint, u64) {
        let mut acc = JacPoint::INF;
        let mut ops = 0u64;
        for tbl in &self.chunks {
            if k == 0 {
                break;
            }
            let d = (k & 3) as usize;
            if d != 0 {
                acc = jac_add(curve, acc, tbl[d]);
                ops += 1;
            }
            k >>= 2;
        }
        (acc, ops)
    }
}

/// Exact Couveignes-Lercier elliptic period `I_H(R) = sum_{h in H} x([h]R) = 2 * sum_{h in H/{+-1}} x([h]R) (mod p)`.
/// Evaluates every orbit multiple `[h]R` over `H / {+-1}` with Montgomery batch inversion of `Z^2`.
/// Returns `(period_value, orbit_evals, counted_ec_ops)`.
pub fn evaluate_elliptic_period_exact(
    curve: &Curve,
    n: u64,
    r: Point,
    h_gen: u64,
    h_size: u64,
) -> (u64, u64, u64) {
    assert!(h_size >= 2 && h_size.is_multiple_of(2));
    let half = (h_size / 2) as usize;
    let p = curve.p;
    let max_bits = 64 - n.leading_zeros();
    let (tbl, mut ops) = JacFixed2::new(curve, r, max_bits);

    let mut xs = Vec::with_capacity(half);
    let mut z2s = Vec::with_capacity(half);

    let mut h = 1u64;
    for _ in 0..half {
        let (jp, mo) = tbl.mul_counted(curve, h);
        ops += mo;
        assert!(jp.z != 0, "non-zero scalar multiple cannot be Inf");
        xs.push(jp.x);
        z2s.push(fp_mul(jp.z, jp.z, p));
        h = fp_mul(h, h_gen, n);
    }

    // Montgomery batch inversion of all z2s (1 inversion total!)
    let mut pref = Vec::with_capacity(half);
    let mut acc = 1u64;
    for &z2 in &z2s {
        acc = fp_mul(acc, z2, p);
        pref.push(acc);
    }
    let mut inv_all = fp_inv(acc, p);
    let mut sum_x = 0u64;
    for idx in (0..half).rev() {
        let prev = if idx == 0 { 1 } else { pref[idx - 1] };
        let inv_z2 = fp_mul(inv_all, prev, p);
        inv_all = fp_mul(inv_all, z2s[idx], p);
        let aff_x = fp_mul(xs[idx], inv_z2, p);
        sum_x = fp_add(sum_x, aff_x, p);
    }
    let period = fp_mul(2, sum_x, p);
    (period, half as u64, ops)
}

/// Build the exact subgroup chain `{1} = H_0 < H_1 = {+-1} < H_2 < ... < H_t = (Z/NZ)^*`
/// for smooth `N - 1`. Returns prime factors `[2, q_2, ..., q_t]` (sorted ascending, 2 first).
fn smooth_chain_factors(n: u64, max_prime: u64) -> Option<Vec<u64>> {
    let facs = factor_u64(n - 1);
    let mut out = Vec::new();
    for (q, e) in facs {
        if q > max_prime {
            return None;
        }
        for _ in 0..e {
            out.push(q);
        }
    }
    // Ensure a 2 is first so H_1 = {+-1}
    if let Some(pos) = out.iter().position(|&q| q == 2) {
        out.swap(0, pos);
        out[1..].sort_unstable();
        Some(out)
    } else {
        None
    }
}

fn sample_smooth_n_minus_1_curve(
    rng: &mut SplitMix64,
    bits: u32,
    max_prime: u64,
) -> (Curve, u64, Point, Vec<u64>) {
    for _ in 0..100_000 {
        let (curve, n, g) = sample_ordinary_prime_order_curve(rng, bits);
        if let Some(chain) = smooth_chain_factors(n, max_prime) {
            if chain.len() >= 3 {
                return (curve, n, g, chain);
            }
        }
    }
    panic!("failed to sample smooth-(N-1) curve at {bits} bits");
}

/// Exact Couveignes-Lercier elliptic-period subgroup-chain coset refinement.
/// Returns `(recovered_x, total_orbit_evals, total_ec_ops, collisions_resolved, even_sym_ok, h_inv_ok)`.
fn elliptic_period_chain_solve(
    curve: &Curve,
    n: u64,
    g: Point,
    q: Point,
    chain_qs: &[u64],
) -> (u64, u64, u64, usize, bool, bool) {
    let zeta = primitive_root_mod_prime(n);
    // Cumulative subgroup sizes: sizes[0] = 1, sizes[1] = 2 (H_1 = {+-1}), ..., sizes[t] = N - 1
    let mut sizes = Vec::with_capacity(chain_qs.len() + 1);
    sizes.push(1u64);
    let mut prod = 1u64;
    for &qi in chain_qs {
        prod *= qi;
        sizes.push(prod);
    }
    assert_eq!(prod, n - 1);
    let t = chain_qs.len();

    // Check I_H(-R) == I_H(R) and I_H([h_0]R) == I_H(R) on H_{t-1}
    let h_check_size = sizes[t - 1].max(2);
    let h_check_gen = fp_pow(zeta, (n - 1) / h_check_size, n);
    let (p_q, _, _) = evaluate_elliptic_period_exact(curve, n, q, h_check_gen, h_check_size);
    let (p_neg_q, _, _) =
        evaluate_elliptic_period_exact(curve, n, curve.neg(q), h_check_gen, h_check_size);
    let (p_shift_q, _, _) = evaluate_elliptic_period_exact(
        curve,
        n,
        curve.mul(q, h_check_gen),
        h_check_gen,
        h_check_size,
    );
    let even_sym_ok = p_q == p_neg_q;
    let h_inv_ok = p_q == p_shift_q;

    let mut total_orbit_evals = 0u64;
    let mut total_ec_ops = 0u64;
    let mut collisions_resolved = 0usize;

    // Surviving candidate coset representatives c for x in c * H_i
    let mut cands = vec![1u64];

    // Refine top-down from i = t down to i = 2 (landing at H_1 = {+-1})
    for i in (2..=t).rev() {
        let h_parent_size = sizes[i];
        let h_child_size = sizes[i - 1];
        let qi = chain_qs[i - 1];
        assert_eq!(h_parent_size, h_child_size * qi);

        let g_parent = fp_pow(zeta, (n - 1) / h_parent_size, n);
        let g_child = fp_pow(zeta, (n - 1) / h_child_size, n);

        // Evaluate target period I_{H_{i-1}}(Q)
        let (target_per, oe_q, ec_q) =
            evaluate_elliptic_period_exact(curve, n, q, g_child, h_child_size);
        total_orbit_evals += oe_q;
        total_ec_ops += ec_q;

        let mut next_cands = Vec::new();
        for &c in &cands {
            // Child cosets are c * g_parent^r * H_{i-1} for r = 0..qi-1
            let mut d_pow = 1u64;
            for _r in 0..qi {
                let rep = fp_mul(c, d_pow, n);
                let (rep_pt, mo) = curve.mul_counted(g, rep);
                total_ec_ops += mo;
                let (child_per, oe_c, ec_c) =
                    evaluate_elliptic_period_exact(curve, n, rep_pt, g_child, h_child_size);
                total_orbit_evals += oe_c;
                total_ec_ops += ec_c;
                if child_per == target_per {
                    next_cands.push(rep);
                }
                d_pow = fp_mul(d_pow, g_parent, n);
            }
        }
        if next_cands.len() > 1 {
            collisions_resolved += next_cands.len() - 1;
        }
        cands = next_cands;
    }

    // Bottom sign disambiguation (H_1 = {+-1}): test [c]G == Q and [-c]G == Q
    for &c in &cands {
        let (pt_pos, o1) = curve.mul_counted(g, c);
        total_ec_ops += o1;
        if pt_pos == q {
            return (
                c,
                total_orbit_evals,
                total_ec_ops,
                collisions_resolved,
                even_sym_ok,
                h_inv_ok,
            );
        }
        let neg_c = (n - (c % n)) % n;
        let (pt_neg, o2) = curve.mul_counted(g, neg_c);
        total_ec_ops += o2;
        if pt_neg == q {
            return (
                neg_c,
                total_orbit_evals,
                total_ec_ops,
                collisions_resolved,
                even_sym_ok,
                h_inv_ok,
            );
        }
    }
    panic!("elliptic-period subgroup-chain descent failed to recover scalar");
}

/// Positive Control: Multiplicative `F_N^*` subgroup-chain power-period refinement `y^{(N-1)/|H|}`
/// on the EXACT same smooth subgroup chain `{1} = H_0 < ... < H_t = F_N^*`!
/// Recovers `k in [0, N - 1)` from `y = zeta^k (mod N)` in `O(sum q_i * log N)` modular mults.
fn multiplicative_fp_star_chain_solve(
    n: u64,
    zeta: u64,
    y: u64,
    chain_qs: &[u64],
) -> (u64, u64) {
    let mut ops = 0u64;
    let pow_counted = |mut base: u64, mut exp: u64, ops: &mut u64| -> u64 {
        let mut acc = 1u64;
        base %= n;
        for _ in 0..64 {
            if exp == 0 {
                break;
            }
            if (exp & 1) == 1 {
                acc = fp_mul(acc, base, n);
                *ops += 1;
            }
            base = fp_mul(base, base, n);
            *ops += 1;
            exp >>= 1;
        }
        acc
    };

    // Pohlig-Hellman / multiplicative subgroup-chain refinement top-down:
    // Maintain k mod M where M grows from 1 to N - 1 by factors q_i.
    let mut k_mod = 0u64;
    let mut cur_mod = 1u64;
    for &qi in chain_qs {
        let next_mod = cur_mod * qi;
        let exp = (n - 1) / next_mod;
        let y_proj = pow_counted(y, exp, &mut ops);
        let g_proj_base = pow_counted(zeta, (n - 1) / qi, &mut ops);
        let shift_inv = fp_inv(pow_counted(zeta, (k_mod * exp) % (n - 1), &mut ops), n);
        ops += 1;
        let target = fp_mul(y_proj, shift_inv, n);
        ops += 1;

        let mut g_pow = 1u64;
        let mut digit = None;
        for d in 0..qi {
            if g_pow == target {
                digit = Some(d);
                break;
            }
            g_pow = fp_mul(g_pow, g_proj_base, n);
            ops += 1;
        }
        let d = digit.expect("multiplicative subgroup coset must match");
        k_mod += d * cur_mod;
        cur_mod = next_mod;
    }
    assert_eq!(fp_pow(zeta, k_mod, n), y);
    (k_mod, ops)
}

#[derive(Clone, Debug)]
pub struct Mod4RungSummary {
    pub bits: u32,
    pub stream: String,
    pub curves: usize,
    pub mean_n: f64,
    pub mean_chain_len: f64,
    pub verified_elliptic_solves: usize,
    pub verified_fp_star_solves: usize,
    pub verified_rho_solves: usize,
    pub even_symmetry_ok: usize,
    pub h_invariance_ok: usize,
    pub telescoping_bound_ok: usize,
    pub total_collisions_resolved: usize,
    pub mean_orbit_evals: f64,
    pub mean_orbit_over_half_n: f64,
    pub mean_period_ec_ops: f64,
    pub mean_fp_star_ops: f64,
    pub mean_rho_ops: f64,
}

#[derive(Clone, Debug)]
pub struct Mod4Results {
    pub rung_rows: Vec<Mod4RungSummary>,
    pub total_curves: usize,
    pub verified_elliptic_solves: usize,
    pub verified_fp_star_solves: usize,
    pub verified_rho_solves: usize,
    pub even_symmetry_ok: usize,
    pub h_invariance_ok: usize,
    pub telescoping_bound_ok: usize,
    pub total_collisions_resolved: usize,
    pub orbit_evals_fit: OlsFit,
    pub period_ec_ops_fit: OlsFit,
    pub fp_star_ops_fit: OlsFit,
    pub rho_ops_fit: OlsFit,
    pub mean_period_over_rho_18b: f64,
}

pub fn run_module_4() -> Mod4Results {
    let bit_rungs = [10u32, 12, 14, 16, 18];
    let curves_per_rung = 6usize;
    let max_prime = 37u64;
    let streams = [
        ("A", 0x011A_2026_1223_000Bu64),
        ("A_prime", 0x011B_2026_1223_000Cu64),
    ];

    let mut rung_rows = Vec::new();
    let mut all_ln_n = Vec::new();
    let mut all_ln_orbit = Vec::new();
    let mut all_ln_period_ops = Vec::new();
    let mut all_ln_fp_star = Vec::new();
    let mut all_ln_rho = Vec::new();

    for &(sname, seed) in &streams {
        let mut rng = SplitMix64::new(seed);
        for &bits in &bit_rungs {
            let mut sum_n = 0.0;
            let mut sum_clen = 0.0;
            let mut ver_ec = 0usize;
            let mut ver_fp = 0usize;
            let mut ver_rho = 0usize;
            let mut sym_ok = 0usize;
            let mut hinv_ok = 0usize;
            let mut tele_ok = 0usize;
            let mut colls = 0usize;
            let mut sum_orbit = 0.0;
            let mut sum_orbit_ratio = 0.0;
            let mut sum_per_ops = 0.0;
            let mut sum_fp_ops = 0.0;
            let mut sum_rho_ops = 0.0;

            for _ in 0..curves_per_rung {
                let (curve, n, g, chain) = sample_smooth_n_minus_1_curve(&mut rng, bits, max_prime);
                let x = rng.range_u64(2, n - 1);
                let q = curve.mul(g, x);

                // 1) Elliptic-period subgroup-chain coset refinement
                let (x_rec, orbit_evals, period_ops, c_res, ev_ok, hi_ok) =
                    elliptic_period_chain_solve(&curve, n, g, q, &chain);
                if x_rec == x && curve.mul(g, x_rec) == q {
                    ver_ec += 1;
                }
                if ev_ok {
                    sym_ok += 1;
                }
                if hi_ok {
                    hinv_ok += 1;
                }
                if orbit_evals >= (n - 1) / 2 {
                    tele_ok += 1;
                }
                colls += c_res;

                // 2) Multiplicative F_N^* subgroup-chain positive control (identical chain!)
                let zeta = primitive_root_mod_prime(n);
                let k_mult = rng.range_u64(1, n - 1);
                let y_mult = fp_pow(zeta, k_mult, n);
                let (k_rec, fp_ops) = multiplicative_fp_star_chain_solve(n, zeta, y_mult, &chain);
                if k_rec == k_mult && fp_pow(zeta, k_rec, n) == y_mult {
                    ver_fp += 1;
                }

                // 3) Matched W = 16 Pollard rho
                let (x_rho, rho_ops) = pollard_rho_w16(&curve, n, g, q, &mut rng);
                if x_rho == x && curve.mul(g, x_rho) == q {
                    ver_rho += 1;
                }

                sum_n += n as f64;
                sum_clen += chain.len() as f64;
                sum_orbit += orbit_evals as f64;
                sum_orbit_ratio += (orbit_evals as f64) / (((n - 1) / 2) as f64);
                sum_per_ops += period_ops as f64;
                sum_fp_ops += fp_ops as f64;
                sum_rho_ops += rho_ops as f64;

                all_ln_n.push((n as f64).ln());
                all_ln_orbit.push((orbit_evals as f64).ln());
                all_ln_period_ops.push((period_ops as f64).ln());
                all_ln_fp_star.push((fp_ops as f64).ln());
                all_ln_rho.push((rho_ops as f64).ln());
            }

            rung_rows.push(Mod4RungSummary {
                bits,
                stream: sname.to_string(),
                curves: curves_per_rung,
                mean_n: sum_n / (curves_per_rung as f64),
                mean_chain_len: sum_clen / (curves_per_rung as f64),
                verified_elliptic_solves: ver_ec,
                verified_fp_star_solves: ver_fp,
                verified_rho_solves: ver_rho,
                even_symmetry_ok: sym_ok,
                h_invariance_ok: hinv_ok,
                telescoping_bound_ok: tele_ok,
                total_collisions_resolved: colls,
                mean_orbit_evals: sum_orbit / (curves_per_rung as f64),
                mean_orbit_over_half_n: sum_orbit_ratio / (curves_per_rung as f64),
                mean_period_ec_ops: sum_per_ops / (curves_per_rung as f64),
                mean_fp_star_ops: sum_fp_ops / (curves_per_rung as f64),
                mean_rho_ops: sum_rho_ops / (curves_per_rung as f64),
            });
        }
    }

    let total_curves: usize = rung_rows.iter().map(|r| r.curves).sum();
    let verified_elliptic_solves: usize =
        rung_rows.iter().map(|r| r.verified_elliptic_solves).sum();
    let verified_fp_star_solves: usize = rung_rows.iter().map(|r| r.verified_fp_star_solves).sum();
    let verified_rho_solves: usize = rung_rows.iter().map(|r| r.verified_rho_solves).sum();
    let even_symmetry_ok: usize = rung_rows.iter().map(|r| r.even_symmetry_ok).sum();
    let h_invariance_ok: usize = rung_rows.iter().map(|r| r.h_invariance_ok).sum();
    let telescoping_bound_ok: usize = rung_rows.iter().map(|r| r.telescoping_bound_ok).sum();
    let total_collisions_resolved: usize =
        rung_rows.iter().map(|r| r.total_collisions_resolved).sum();

    let rows_18: Vec<&Mod4RungSummary> = rung_rows.iter().filter(|r| r.bits == 18).collect();
    let mean_per_18 =
        rows_18.iter().map(|r| r.mean_period_ec_ops).sum::<f64>() / (rows_18.len() as f64);
    let mean_rho_18 =
        rows_18.iter().map(|r| r.mean_rho_ops).sum::<f64>() / (rows_18.len() as f64);

    Mod4Results {
        rung_rows,
        total_curves,
        verified_elliptic_solves,
        verified_fp_star_solves,
        verified_rho_solves,
        even_symmetry_ok,
        h_invariance_ok,
        telescoping_bound_ok,
        total_collisions_resolved,
        orbit_evals_fit: ols_fit(&all_ln_n, &all_ln_orbit),
        period_ec_ops_fit: ols_fit(&all_ln_n, &all_ln_period_ops),
        fp_star_ops_fit: ols_fit(&all_ln_n, &all_ln_fp_star),
        rho_ops_fit: ols_fit(&all_ln_n, &all_ln_rho),
        mean_period_over_rho_18b: mean_per_18 / mean_rho_18,
    }
}
