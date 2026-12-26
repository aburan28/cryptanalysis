#![forbid(unsafe_code)]

use crate::ec::{Curve, Point};
use crate::fp::{add_mod, mul_mod_c, neg_mod, sub_mod};
use crate::poly::{cz_fp_roots, poly_mul, poly_scale, poly_sub, poly_trim, Poly};
use crate::prng::SplitMix64;

/// Precomputed exact multiplication polynomials (phi_k(x), psi_k(x)^2) on E(F_p)
/// satisfying x([k]P) = phi_k(x(P)) / psi_k(x(P))^2, deg(phi_k) = k^2, deg(psi_k^2) = k^2 - 1.
#[derive(Clone, Debug)]
pub struct MultPolyTable {
    pub p: u64,
    pub phi: Vec<Poly>,
    pub psi_sq: Vec<Poly>,
    pub build_fmuls: Vec<u64>,
}

/// Build reduced division polynomials g_n(x) for n = 0..=max_k + 1 and exact
/// multiplication polynomials (phi_k, psi_k^2) for k = 1..=max_k.
pub fn build_mult_polys(curve: &Curve, max_k: usize) -> MultPolyTable {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let mut fmuls = 0u64;

    // W(x) = 4*(x^3 + A*x + B) = (2y)^2
    let w: Poly = vec![
        mul_mod_c(4, b, p, &mut fmuls),
        mul_mod_c(4, a, p, &mut fmuls),
        0,
        4 % p,
    ];
    let w2 = poly_mul(&w, &w, p, &mut fmuls);

    let need_g = (max_k + 2).max(5);
    let mut g: Vec<Poly> = vec![Vec::new(); need_g];
    g[0] = Vec::new();
    g[1] = vec![1];
    g[2] = vec![1];

    // g_3 = 3 x^4 + 6 A x^2 + 12 B x - A^2
    let a2 = mul_mod_c(a, a, p, &mut fmuls);
    let mut g3 = vec![
        neg_mod(a2, p),
        mul_mod_c(12 % p, b, p, &mut fmuls),
        mul_mod_c(6 % p, a, p, &mut fmuls),
        0,
        3 % p,
    ];
    poly_trim(&mut g3);
    g[3] = g3;

    // g_4 = 2*(x^6 + 5 A x^4 + 20 B x^3 - 5 A^2 x^2 - 4 A B x - 8 B^2 - A^3)
    let a3 = mul_mod_c(a2, a, p, &mut fmuls);
    let b2 = mul_mod_c(b, b, p, &mut fmuls);
    let ab = mul_mod_c(a, b, p, &mut fmuls);
    let c0_inner = neg_mod(add_mod(mul_mod_c(8 % p, b2, p, &mut fmuls), a3, p), p);
    let c1_inner = neg_mod(mul_mod_c(4 % p, ab, p, &mut fmuls), p);
    let c2_inner = neg_mod(mul_mod_c(5 % p, a2, p, &mut fmuls), p);
    let c3_inner = mul_mod_c(20 % p, b, p, &mut fmuls);
    let c4_inner = mul_mod_c(5 % p, a, p, &mut fmuls);
    let mut g4 = vec![
        mul_mod_c(2, c0_inner, p, &mut fmuls),
        mul_mod_c(2, c1_inner, p, &mut fmuls),
        mul_mod_c(2, c2_inner, p, &mut fmuls),
        mul_mod_c(2, c3_inner, p, &mut fmuls),
        mul_mod_c(2, c4_inner, p, &mut fmuls),
        0,
        2 % p,
    ];
    poly_trim(&mut g4);
    g[4] = g4;

    for n in 5..need_g {
        if n % 2 == 1 {
            let m = n / 2;
            let gm2 = poly_mul(&g[m], &g[m], p, &mut fmuls);
            let gm3 = poly_mul(&gm2, &g[m], p, &mut fmuls);
            let gmp1_2 = poly_mul(&g[m + 1], &g[m + 1], p, &mut fmuls);
            let gmp1_3 = poly_mul(&gmp1_2, &g[m + 1], p, &mut fmuls);
            let mut t1 = poly_mul(&g[m + 2], &gm3, p, &mut fmuls);
            let mut t2 = poly_mul(&g[m - 1], &gmp1_3, p, &mut fmuls);
            if m % 2 == 0 {
                t1 = poly_mul(&w2, &t1, p, &mut fmuls);
            } else {
                t2 = poly_mul(&w2, &t2, p, &mut fmuls);
            }
            g[n] = poly_sub(&t1, &t2, p);
        } else {
            let m = n / 2;
            let gmm1_2 = poly_mul(&g[m - 1], &g[m - 1], p, &mut fmuls);
            let gmp1_2 = poly_mul(&g[m + 1], &g[m + 1], p, &mut fmuls);
            let t1 = poly_mul(&g[m + 2], &gmm1_2, p, &mut fmuls);
            let t2 = poly_mul(&g[m - 2], &gmp1_2, p, &mut fmuls);
            let diff = poly_sub(&t1, &t2, p);
            g[n] = poly_mul(&g[m], &diff, p, &mut fmuls);
        }
    }

    let mut phi = vec![Vec::new(); max_k + 1];
    let mut psi_sq = vec![Vec::new(); max_k + 1];
    let mut build_fmuls = vec![0u64; max_k + 1];

    let poly_x = vec![0u64, 1];
    for k in 1..=max_k {
        let mut kf = 0u64;
        let gk2 = poly_mul(&g[k], &g[k], p, &mut kf);
        let prod_neighbors = poly_mul(&g[k + 1], &g[k - 1], p, &mut kf);
        if k % 2 == 1 {
            // odd k: psi_k^2 = g_k^2, psi_{k+1}*psi_{k-1} = W * g_{k+1} * g_{k-1}
            let psq = gk2;
            let x_psq = poly_mul(&poly_x, &psq, p, &mut kf);
            let w_prod = poly_mul(&w, &prod_neighbors, p, &mut kf);
            phi[k] = poly_sub(&x_psq, &w_prod, p);
            psi_sq[k] = psq;
        } else {
            // even k: psi_k^2 = W * g_k^2, psi_{k+1}*psi_{k-1} = g_{k+1} * g_{k-1}
            let psq = poly_mul(&w, &gk2, p, &mut kf);
            let x_psq = poly_mul(&poly_x, &psq, p, &mut kf);
            phi[k] = poly_sub(&x_psq, &prod_neighbors, p);
            psi_sq[k] = psq;
        }
        build_fmuls[k] = fmuls + kf;
    }

    MultPolyTable {
        p,
        phi,
        psi_sq,
        build_fmuls,
    }
}

/// Form F_k(x) = phi_k(x) - x_q * psi_k(x)^2 (monic of exact degree k^2).
pub fn form_fk(table: &MultPolyTable, k: usize, x_q: u64, fmuls: &mut u64) -> Poly {
    let scaled = poly_scale(&table.psi_sq[k], x_q, table.p, fmuls);
    poly_sub(&table.phi[k], &scaled, table.p)
}

/// N-free curve division: solve [k]P = Q purely by finding F_p-roots of
/// F_k(x) = phi_k(x) - x(Q) * psi_k(x)^2 via Cantor-Zassenhaus and lifting x -> +-y.
/// Uses ZERO knowledge of #E(F_p) = N. Charges full (phi_k, psi_k^2) construction + CZ root-finding.
/// Returns (recovered_point, num_fp_roots, deg_fk, total_fmuls, rootfind_fmuls).
pub fn n_free_curve_divide(
    curve: &Curve,
    table: &MultPolyTable,
    k: usize,
    q_pt: Point,
    rng: &mut SplitMix64,
) -> (Option<Point>, usize, usize, u64, u64) {
    let Point::Aff(x_q, _) = q_pt else {
        return (Some(Point::Inf), 0, 0, 0, 0);
    };
    let mut rf_fmuls = 0u64;
    let fk = form_fk(table, k, x_q, &mut rf_fmuls);
    let deg_fk = fk.len().saturating_sub(1);
    let roots = cz_fp_roots(&fk, curve.p, rng, &mut rf_fmuls);
    let num_roots = roots.len();
    let mut found = None;
    for rx in roots {
        if let Some((p_pos, p_neg)) = curve.lift_x_c(rx, &mut rf_fmuls) {
            if curve.mul_c(k as u64, p_pos, &mut rf_fmuls) == q_pt {
                found = Some(p_pos);
                break;
            }
            if curve.mul_c(k as u64, p_neg, &mut rf_fmuls) == q_pt {
                found = Some(p_neg);
                break;
            }
        }
    }
    let total_fmuls = table.build_fmuls[k] + rf_fmuls;
    (found, num_roots, deg_fk, total_fmuls, rf_fmuls)
}

/// Live N-free sequential division-polynomial scan for cold ECDLP:
/// 1. Tests small k in {2..=5} via live polynomial F_k(x) CZ root-finding;
/// 2. Evaluates exact F_k(x(G)) = phi_k(x(G)) - x(Q) * psi_k(x(G))^2 == 0
///    sequentially for k = 1, 2, ..., N - 1 without using #E(F_p) = N to shortcut N - k,
///    certifying [k]G == Q directly.
///
/// Returns (recovered_k, candidates_tested, fmuls).
pub fn divpoly_sequential_cz_scan(
    curve: &Curve,
    table_small: &MultPolyTable,
    q_pt: Point,
    rng: &mut SplitMix64,
) -> (u64, u64, u64) {
    let Point::Aff(x_g, _) = curve.g else {
        panic!("generator cannot be Inf");
    };
    let Point::Aff(x_q, _) = q_pt else {
        panic!("target cannot be Inf");
    };
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let n = curve.order;
    let mut fmuls = 0u64;

    if curve.g == q_pt {
        return (1, 1, fmuls);
    }

    // Live CZ small-k check for k in 2..=5
    for k in 2..=5usize {
        let fk = form_fk(table_small, k, x_q, &mut fmuls);
        let roots = cz_fp_roots(&fk, p, rng, &mut fmuls);
        if roots.contains(&x_g) && curve.mul_c(k as u64, curve.g, &mut fmuls) == q_pt {
            return (k as u64, k as u64, fmuls);
        }
    }

    // N-free sequential division-polynomial value scan F_k(x(G)) == 0 for k = 6..N-1
    let max_k = (n - 1) as usize;
    let x = x_g;
    let x2 = mul_mod_c(x, x, p, &mut fmuls);
    let x3 = mul_mod_c(x2, x, p, &mut fmuls);
    let ax = mul_mod_c(a, x, p, &mut fmuls);
    let rhs = add_mod(add_mod(x3, ax, p), b, p);
    let w = mul_mod_c(4, rhs, p, &mut fmuls);
    let w2 = mul_mod_c(w, w, p, &mut fmuls);

    let mut gv = vec![0u64; max_k + 3];
    gv[0] = 0;
    gv[1] = 1;
    gv[2] = 1;
    let a2 = mul_mod_c(a, a, p, &mut fmuls);
    let x4 = mul_mod_c(x2, x2, p, &mut fmuls);
    gv[3] = sub_mod(
        add_mod(
            add_mod(
                mul_mod_c(3, x4, p, &mut fmuls),
                mul_mod_c(6 % p, mul_mod_c(a, x2, p, &mut fmuls), p, &mut fmuls),
                p,
            ),
            mul_mod_c(12 % p, mul_mod_c(b, x, p, &mut fmuls), p, &mut fmuls),
            p,
        ),
        a2,
        p,
    );
    let a3 = mul_mod_c(a2, a, p, &mut fmuls);
    let b2 = mul_mod_c(b, b, p, &mut fmuls);
    let ab = mul_mod_c(a, b, p, &mut fmuls);
    let x6 = mul_mod_c(x4, x2, p, &mut fmuls);
    let g4_pos = add_mod(
        add_mod(
            x6,
            mul_mod_c(5 % p, mul_mod_c(a, x4, p, &mut fmuls), p, &mut fmuls),
            p,
        ),
        mul_mod_c(20 % p, mul_mod_c(b, x3, p, &mut fmuls), p, &mut fmuls),
        p,
    );
    let g4_neg = add_mod(
        add_mod(
            mul_mod_c(5 % p, mul_mod_c(a2, x2, p, &mut fmuls), p, &mut fmuls),
            mul_mod_c(4 % p, mul_mod_c(ab, x, p, &mut fmuls), p, &mut fmuls),
            p,
        ),
        add_mod(mul_mod_c(8 % p, b2, p, &mut fmuls), a3, p),
        p,
    );
    gv[4] = mul_mod_c(2, sub_mod(g4_pos, g4_neg, p), p, &mut fmuls);

    let mut computed_up_to = 4usize;
    let x_minus_xq = sub_mod(x, x_q, p);

    for k in 6..=max_k {
        while computed_up_to <= k + 1 {
            let idx = computed_up_to + 1;
            if idx % 2 == 1 {
                let m = idx / 2;
                let gm = gv[m];
                let gm3 = mul_mod_c(mul_mod_c(gm, gm, p, &mut fmuls), gm, p, &mut fmuls);
                let gmp1 = gv[m + 1];
                let gmp1_3 = mul_mod_c(mul_mod_c(gmp1, gmp1, p, &mut fmuls), gmp1, p, &mut fmuls);
                let mut t1 = mul_mod_c(gv[m + 2], gm3, p, &mut fmuls);
                let mut t2 = mul_mod_c(gv[m - 1], gmp1_3, p, &mut fmuls);
                if m.is_multiple_of(2) {
                    t1 = mul_mod_c(w2, t1, p, &mut fmuls);
                } else {
                    t2 = mul_mod_c(w2, t2, p, &mut fmuls);
                }
                gv[idx] = sub_mod(t1, t2, p);
            } else {
                let m = idx / 2;
                let gmm1_2 = mul_mod_c(gv[m - 1], gv[m - 1], p, &mut fmuls);
                let gmp1_2 = mul_mod_c(gv[m + 1], gv[m + 1], p, &mut fmuls);
                let t1 = mul_mod_c(gv[m + 2], gmm1_2, p, &mut fmuls);
                let t2 = mul_mod_c(gv[m - 2], gmp1_2, p, &mut fmuls);
                gv[idx] = mul_mod_c(gv[m], sub_mod(t1, t2, p), p, &mut fmuls);
            }
            computed_up_to = idx;
        }
        let gk2 = mul_mod_c(gv[k], gv[k], p, &mut fmuls);
        let prod_nb = mul_mod_c(gv[k + 1], gv[k - 1], p, &mut fmuls);
        let fk_val = if k % 2 == 1 {
            let lhs = mul_mod_c(x_minus_xq, gk2, p, &mut fmuls);
            let rhs_v = mul_mod_c(w, prod_nb, p, &mut fmuls);
            sub_mod(lhs, rhs_v, p)
        } else {
            let psq = mul_mod_c(w, gk2, p, &mut fmuls);
            let lhs = mul_mod_c(x_minus_xq, psq, p, &mut fmuls);
            sub_mod(lhs, prod_nb, p)
        };
        if fk_val == 0 && curve.mul_c(k as u64, curve.g, &mut fmuls) == q_pt {
            return (k as u64, k as u64, fmuls);
        }
    }
    panic!("divpoly_sequential_cz_scan failed to find target k on prime-order curve");
}
