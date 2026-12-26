//! Panel 1: Exact Monsky-Washnitzer `H^1_{MW}(E / Q_p)` Frobenius Matrix `M_F`
//! (Kedlaya's Algorithm mod `p^2, p^3`) across Ordinary & Anomalous Prime-Field Curves (`p in [17..251]`).

use crate::arith::{
    add_mod_u128, add_mod_u64, direct_point_count_fp, inv_mod_u128, is_prime_u64, mul_mod_u128,
    mul_mod_u64, neg_mod_u128, pow_u128_exact, sub_mod_u128, trunc_vp_u128, SplitMix64,
};

const PANEL1_PRIMES: [u64; 24] = [
    17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 79, 89, 101, 113, 131, 151, 173, 197,
    223, 251,
];

const PANEL1_ANOMALOUS_PRIMES: [u64; 8] = [17, 29, 43, 61, 89, 131, 197, 251];

const WORKING_W: u32 = 9;
const SHIFT_S: u32 = 4;
const BINOM_K: usize = 4;

#[derive(Clone, Debug)]
pub struct Panel1CurveRow {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub regime: &'static str,
    pub order: u64,
    pub trace_t: i64,
    pub mf_mod_p3: [[u128; 2]; 2],
    pub tr_mod_p2_ok: bool,
    pub tr_mod_p3_ok: bool,
    pub det_mod_p2_ok: bool,
    pub det_mod_p3_ok: bool,
    pub cayley_hamilton_ok: bool,
    pub alpha_unit_mod_p3: u128,
    pub alpha_root_ok: bool,
    pub eigenvector_ok: bool,
    pub vp_one_minus_alpha: u32,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub total_curves: usize,
    pub ordinary_curves: usize,
    pub anomalous_curves: usize,
    pub exact_tr_p2_matches: usize,
    pub exact_tr_p3_matches: usize,
    pub exact_det_p2_matches: usize,
    pub exact_det_p3_matches: usize,
    pub exact_ch_p3_matches: usize,
    pub exact_alpha_matches: usize,
    pub exact_eigenvector_matches: usize,
    pub ordinary_vp_zero_count: usize,
    pub anomalous_vp_one_count: usize,
    pub exact_match_rate: f64,
    pub falsifier_triggered: bool,
    pub rows: Vec<Panel1CurveRow>,
}

fn poly_trim(v: &mut Vec<u128>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_add_mod(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out.push(add_mod_u128(av, bv, m));
    }
    poly_trim(&mut out);
    out
}

fn poly_sub_mod(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        out.push(sub_mod_u128(av, bv, m));
    }
    poly_trim(&mut out);
    out
}

fn poly_mul_mod(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u128; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod_u128(out[i + j], mul_mod_u128(ai, bj, m), m);
        }
    }
    poly_trim(&mut out);
    out
}

/// Divide `f(x)` by monic cubic `Q(x) = x^3 + a*x + b` modulo `m`, returning `(quotient, remainder)`.
fn poly_divmod_q(f: &[u128], a: u128, b: u128, m: u128) -> (Vec<u128>, [u128; 3]) {
    if f.len() <= 3 {
        let mut rem = [0u128; 3];
        for (i, &v) in f.iter().enumerate() {
            rem[i] = v;
        }
        return (Vec::new(), rem);
    }
    let mut work = f.to_vec();
    let mut q = vec![0u128; f.len() - 3];
    for i in (3..f.len()).rev() {
        let c = work[i];
        q[i - 3] = c;
        if c != 0 {
            work[i - 2] = sub_mod_u128(work[i - 2], mul_mod_u128(c, a, m), m);
            work[i - 3] = sub_mod_u128(work[i - 3], mul_mod_u128(c, b, m), m);
            work[i] = 0;
        }
    }
    poly_trim(&mut q);
    (q, [work[0], work[1], work[2]])
}

fn div_exact_p_mod(val: u128, denom: u64, p: u64, m: u128) -> u128 {
    let mut d = denom;
    let mut v = 0u32;
    for _ in 0..8 {
        if d.is_multiple_of(p) {
            d /= p;
            v += 1;
        } else {
            break;
        }
    }
    let pv = pow_u128_exact(p, v);
    assert!(
        val.is_multiple_of(pv),
        "Kedlaya exact p^{v} divisibility failed at p={p}"
    );
    let inv_d = inv_mod_u128(d as u128, m).expect("unit part invertible mod p^W");
    mul_mod_u128(val / pv, inv_d, m)
}

/// Compute exact Monsky-Washnitzer Frobenius matrix `M_F` on `{omega_0 = dx/2y, omega_1 = x dx/2y}`
/// modulo `p^3` via Kedlaya's overconvergent reduction over `Z/p^9 Z`.
#[must_use]
pub fn kedlaya_frobenius_matrix_mod_p3(p: u64, a_fp: u64, b_fp: u64) -> [[u128; 2]; 2] {
    let m = pow_u128_exact(p, WORKING_W);
    let shift = pow_u128_exact(p, SHIFT_S);
    let p3 = pow_u128_exact(p, 3);
    let a = a_fp as u128;
    let b = b_fp as u128;
    let pu = p as u128;

    let q_poly = vec![b, a, 0, 1];
    let qp_poly = vec![a, 0, 3];

    // Bezout identity R(x)*Q(x) + S(x)*Q'(x) = 1 mod p^W
    let a3 = mul_mod_u128(mul_mod_u128(a, a, m), a, m);
    let b2 = mul_mod_u128(b, b, m);
    let delta0 = add_mod_u128(mul_mod_u128(4, a3, m), mul_mod_u128(27, b2, m), m);
    let inv_d0 = inv_mod_u128(delta0, m).expect("nonsingular mod p");
    let r_poly = vec![
        mul_mod_u128(mul_mod_u128(27, b, m), inv_d0, m),
        neg_mod_u128(mul_mod_u128(mul_mod_u128(18, a, m), inv_d0, m), m),
    ];
    let s_poly = vec![
        mul_mod_u128(mul_mod_u128(4, mul_mod_u128(a, a, m), m), inv_d0, m),
        neg_mod_u128(mul_mod_u128(mul_mod_u128(9, b, m), inv_d0, m), m),
        mul_mod_u128(mul_mod_u128(6, a, m), inv_d0, m),
    ];

    // Compute Q(x^p) and Q(x)^p mod p^W
    let p_us = p as usize;
    let mut q_xp = vec![0u128; 3 * p_us + 1];
    q_xp[0] = b;
    q_xp[p_us] = a;
    q_xp[3 * p_us] = 1;

    let mut q_pow = vec![1u128];
    let mut base = q_poly.clone();
    let mut exp = p;
    for _ in 0..16 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            q_pow = poly_mul_mod(&q_pow, &base, m);
        }
        exp >>= 1;
        if exp > 0 {
            base = poly_mul_mod(&base, &base, m);
        }
    }
    let u_poly = poly_sub_mod(&q_xp, &q_pow, m);
    debug_assert!(u_poly.iter().all(|&c| c.is_multiple_of(pu)));

    // Precompute powers U(x)^k for k = 0..BINOM_K
    let mut u_pows: Vec<Vec<u128>> = Vec::with_capacity(BINOM_K);
    u_pows.push(vec![1u128]);
    for k in 1..BINOM_K {
        let next = poly_mul_mod(&u_pows[k - 1], &u_poly, m);
        u_pows.push(next);
    }

    // Precompute binomial coefficients binom(-1/2, k) mod p^W
    let mut binoms = [0u128; BINOM_K];
    binoms[0] = 1;
    for k in 0..(BINOM_K - 1) {
        let num = neg_mod_u128((2 * k + 1) as u128, m);
        let den = inv_mod_u128((2 * (k + 1)) as u128, m).expect("2*(k+1) unit");
        binoms[k + 1] = mul_mod_u128(binoms[k], mul_mod_u128(num, den, m), m);
    }

    let s_max = (BINOM_K - 1) * p_us + (p_us - 1) / 2;
    let mut cols = [[0u128; 2]; 2];

    for (idx, col_out) in cols.iter_mut().enumerate() {
        let mut poles = vec![[0u128; 3]; s_max + 1];
        let mut poly_part: Vec<u128> = Vec::new();

        for k in 0..BINOM_K {
            let sk = k * p_us + (p_us - 1) / 2;
            let coeff = mul_mod_u128(mul_mod_u128(shift, pu, m), binoms[k], m);
            let deg_shift = p_us * idx + p_us - 1;
            let mut cur = vec![0u128; deg_shift + u_pows[k].len()];
            for (j, &uj) in u_pows[k].iter().enumerate() {
                if uj != 0 {
                    cur[deg_shift + j] = mul_mod_u128(uj, coeff, m);
                }
            }
            poly_trim(&mut cur);

            for s in (1..=sk).rev() {
                let (q_next, rem) = poly_divmod_q(&cur, a, b, m);
                for j in 0..3 {
                    poles[s][j] = add_mod_u128(poles[s][j], rem[j], m);
                }
                cur = q_next;
                if cur.is_empty() {
                    break;
                }
            }
            if !cur.is_empty() {
                poly_part = poly_add_mod(&poly_part, &cur, m);
            }
        }

        // Vertical reduction: s = s_max down to 1
        for s in (1..=s_max).rev() {
            let cs = poles[s];
            if cs == [0, 0, 0] {
                continue;
            }
            let mut cs_vec = cs.to_vec();
            poly_trim(&mut cs_vec);
            let cs_s = poly_mul_mod(&cs_vec, &s_poly, m);
            let (q2, r2) = poly_divmod_q(&cs_s, a, b, m);
            let t_poly = poly_add_mod(
                &poly_mul_mod(&cs_vec, &r_poly, m),
                &poly_mul_mod(&q2, &qp_poly, m),
                m,
            );
            let (tq, tr) = poly_divmod_q(&t_poly, a, b, m);

            if !tq.is_empty() {
                if s >= 3 {
                    for (j, &v) in tq.iter().enumerate() {
                        poles[s - 2][j] = add_mod_u128(poles[s - 2][j], v, m);
                    }
                } else if s == 2 {
                    poly_part = poly_add_mod(&poly_part, &tq, m);
                } else {
                    poly_part = poly_add_mod(&poly_part, &poly_mul_mod(&tq, &q_poly, m), m);
                }
            }

            // r2'(x) = r2[1] + 2*r2[2]*x
            let r2p0 = r2[1];
            let r2p1 = add_mod_u128(r2[2], r2[2], m);
            let denom = (2 * s - 1) as u64;
            let sc0 = div_exact_p_mod(add_mod_u128(r2p0, r2p0, m), denom, p, m);
            let sc1 = div_exact_p_mod(add_mod_u128(r2p1, r2p1, m), denom, p, m);
            let add_s1 = [
                add_mod_u128(tr[0], sc0, m),
                add_mod_u128(tr[1], sc1, m),
                tr[2],
            ];
            if s >= 2 {
                for j in 0..3 {
                    poles[s - 1][j] = add_mod_u128(poles[s - 1][j], add_s1[j], m);
                }
            } else {
                let mut v = add_s1.to_vec();
                poly_trim(&mut v);
                poly_part = poly_add_mod(&poly_part, &v, m);
            }
        }

        // Horizontal reduction of poly_part down to degree <= 1
        let max_horiz = poly_part.len();
        for _ in 0..max_horiz {
            if poly_part.len() <= 2 {
                break;
            }
            let d = poly_part.len() - 1;
            let cd = poly_part.pop().unwrap_or(0);
            if cd == 0 {
                continue;
            }
            let denom = (2 * d - 1) as u64;
            let num2 = neg_mod_u128(
                mul_mod_u128(mul_mod_u128(cd, (2 * d - 3) as u128, m), a, m),
                m,
            );
            let c_m2 = div_exact_p_mod(num2, denom, p, m);
            poly_part[d - 2] = add_mod_u128(poly_part[d - 2], c_m2, m);
            if d >= 3 {
                let num3 = neg_mod_u128(
                    mul_mod_u128(mul_mod_u128(cd, (2 * d - 4) as u128, m), b, m),
                    m,
                );
                let c_m3 = div_exact_p_mod(num3, denom, p, m);
                poly_part[d - 3] = add_mod_u128(poly_part[d - 3], c_m3, m);
            }
        }

        let c0 = *poly_part.first().unwrap_or(&0);
        let c1 = *poly_part.get(1).unwrap_or(&0);
        assert!(c0.is_multiple_of(shift) && c1.is_multiple_of(shift));
        col_out[0] = (c0 / shift) % p3;
        col_out[1] = (c1 / shift) % p3;
    }

    // Matrix M_F = [[col0[0], col1[0]], [col0[1], col1[1]]]
    [[cols[0][0], cols[1][0]], [cols[0][1], cols[1][1]]]
}

/// Hensel-lift the unique unit-root eigenvalue `alpha_unit mod p^3` satisfying
/// `alpha^2 - t_E * alpha + p == 0 mod p^3` and `alpha == t_E mod p` (for `p nmid t_E`).
#[must_use]
pub fn hensel_unit_root_mod_p3(p: u64, trace_t: i64) -> u128 {
    let p3 = pow_u128_exact(p, 3);
    let t_mod = (trace_t as i128).rem_euclid(p3 as i128) as u128;
    let pu = p as u128;
    let mut alpha = ((trace_t as i128).rem_euclid(p as i128)) as u128;
    for _ in 0..5 {
        // f(alpha) = alpha^2 - t*alpha + p, f'(alpha) = 2*alpha - t
        let f = add_mod_u128(
            sub_mod_u128(mul_mod_u128(alpha, alpha, p3), mul_mod_u128(t_mod, alpha, p3), p3),
            pu,
            p3,
        );
        if f == 0 {
            break;
        }
        let fp = sub_mod_u128(add_mod_u128(alpha, alpha, p3), t_mod, p3);
        let inv_fp = inv_mod_u128(fp, p3).expect("2*alpha - t == t != 0 mod p");
        alpha = sub_mod_u128(alpha, mul_mod_u128(f, inv_fp, p3), p3);
    }
    alpha
}

fn check_cayley_hamilton_mod(mf: [[u128; 2]; 2], t_mod: u128, p_mod: u128, m: u128) -> bool {
    let m00 = mf[0][0];
    let m01 = mf[0][1];
    let m10 = mf[1][0];
    let m11 = mf[1][1];
    let sq00 = add_mod_u128(mul_mod_u128(m00, m00, m), mul_mod_u128(m01, m10, m), m);
    let sq01 = add_mod_u128(mul_mod_u128(m00, m01, m), mul_mod_u128(m01, m11, m), m);
    let sq10 = add_mod_u128(mul_mod_u128(m10, m00, m), mul_mod_u128(m11, m10, m), m);
    let sq11 = add_mod_u128(mul_mod_u128(m10, m01, m), mul_mod_u128(m11, m11, m), m);

    let r00 = add_mod_u128(sub_mod_u128(sq00, mul_mod_u128(t_mod, m00, m), m), p_mod, m);
    let r01 = sub_mod_u128(sq01, mul_mod_u128(t_mod, m01, m), m);
    let r10 = sub_mod_u128(sq10, mul_mod_u128(t_mod, m10, m), m);
    let r11 = add_mod_u128(sub_mod_u128(sq11, mul_mod_u128(t_mod, m11, m), m), p_mod, m);
    r00 == 0 && r01 == 0 && r10 == 0 && r11 == 0
}

fn check_slope0_eigenvector_mod_p3(mf: [[u128; 2]; 2], alpha: u128, p: u64) -> bool {
    let p3 = pow_u128_exact(p, 3);
    let pu = p as u128;
    // Since m00 == 0 mod p and m11 == t_E == alpha mod p,
    // (M_F - alpha * I) has top-left entry (-alpha) which is a unit mod p!
    // Hence v = (m01, alpha - m00) has v1 == alpha != 0 mod p and satisfies (M_F - alpha I) v == 0 mod p^3!
    let v0 = mf[0][1] % p3;
    let v1 = sub_mod_u128(alpha, mf[0][0], p3);
    if v1.is_multiple_of(pu) && v0.is_multiple_of(pu) {
        return false;
    }
    let e0 = sub_mod_u128(
        add_mod_u128(mul_mod_u128(mf[0][0], v0, p3), mul_mod_u128(mf[0][1], v1, p3), p3),
        mul_mod_u128(alpha, v0, p3),
        p3,
    );
    let e1 = sub_mod_u128(
        add_mod_u128(mul_mod_u128(mf[1][0], v0, p3), mul_mod_u128(mf[1][1], v1, p3), p3),
        mul_mod_u128(alpha, v1, p3),
        p3,
    );
    e0 == 0 && e1 == 0
}

fn evaluate_panel1_curve(p: u64, a: u64, b: u64, order: u64, regime: &'static str) -> Panel1CurveRow {
    let trace_t = (p as i64) + 1 - (order as i64);
    let mf = kedlaya_frobenius_matrix_mod_p3(p, a, b);
    let p2 = pow_u128_exact(p, 2);
    let p3 = pow_u128_exact(p, 3);
    let t_mod_p2 = (trace_t as i128).rem_euclid(p2 as i128) as u128;
    let t_mod_p3 = (trace_t as i128).rem_euclid(p3 as i128) as u128;

    let tr_p3 = add_mod_u128(mf[0][0], mf[1][1], p3);
    let det_p3 = sub_mod_u128(
        mul_mod_u128(mf[0][0], mf[1][1], p3),
        mul_mod_u128(mf[0][1], mf[1][0], p3),
        p3,
    );
    let tr_mod_p2_ok = (tr_p3 % p2) == t_mod_p2;
    let tr_mod_p3_ok = tr_p3 == t_mod_p3;
    let det_mod_p2_ok = (det_p3 % p2) == (p as u128);
    let det_mod_p3_ok = det_p3 == (p as u128);
    let cayley_hamilton_ok = check_cayley_hamilton_mod(mf, t_mod_p3, p as u128, p3);

    let alpha_unit = hensel_unit_root_mod_p3(p, trace_t);
    let alpha_res = add_mod_u128(
        sub_mod_u128(
            mul_mod_u128(alpha_unit, alpha_unit, p3),
            mul_mod_u128(t_mod_p3, alpha_unit, p3),
            p3,
        ),
        p as u128,
        p3,
    );
    let alpha_root_ok = alpha_res == 0 && (alpha_unit % (p as u128)) == ((trace_t as i128).rem_euclid(p as i128) as u128);
    let eigenvector_ok = check_slope0_eigenvector_mod_p3(mf, alpha_unit, p);
    let one_minus_alpha = sub_mod_u128(1, alpha_unit, p3);
    let vp_one_minus_alpha = trunc_vp_u128(one_minus_alpha, p, 3);

    Panel1CurveRow {
        p,
        a,
        b,
        regime,
        order,
        trace_t,
        mf_mod_p3: mf,
        tr_mod_p2_ok,
        tr_mod_p3_ok,
        det_mod_p2_ok,
        det_mod_p3_ok,
        cayley_hamilton_ok,
        alpha_unit_mod_p3: alpha_unit,
        alpha_root_ok,
        eigenvector_ok,
        vp_one_minus_alpha,
    }
}

pub fn run_panel1() -> Panel1Result {
    let mut rng = SplitMix64::new(2026122551);
    let mut rows = Vec::with_capacity(56);

    // 48 ordinary non-anomalous prime-order curves (2 per prime across 24 primes in [17..251])
    for &p in &PANEL1_PRIMES {
        let mut found = 0usize;
        let mut seen = Vec::new();
        for _attempt in 0..20000 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            if seen.contains(&(a, b)) {
                continue;
            }
            let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
            let b2 = mul_mod_u64(b, b, p);
            if add_mod_u64(mul_mod_u64(4 % p, a3, p), mul_mod_u64(27 % p, b2, p), p) == 0 {
                continue;
            }
            let order = direct_point_count_fp(p, a, b);
            let t = (p as i64) + 1 - (order as i64);
            if t != 0 && t != 1 && is_prime_u64(order) {
                seen.push((a, b));
                rows.push(evaluate_panel1_curve(p, a, b, order, "ordinary"));
                found += 1;
                if found == 2 {
                    break;
                }
            }
        }
        assert_eq!(found, 2, "expected 2 ordinary prime-order curves at p={p}");
    }

    // 8 anomalous curves (t_E = 1, #E(F_p) = p) across 8 primes spanning [17..251]
    for &p in &PANEL1_ANOMALOUS_PRIMES {
        let mut found = false;
        'outer: for a in 1..p {
            for b in 1..p {
                let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
                let b2 = mul_mod_u64(b, b, p);
                if add_mod_u64(mul_mod_u64(4 % p, a3, p), mul_mod_u64(27 % p, b2, p), p) == 0 {
                    continue;
                }
                let order = direct_point_count_fp(p, a, b);
                if order == p {
                    rows.push(evaluate_panel1_curve(p, a, b, order, "anomalous"));
                    found = true;
                    break 'outer;
                }
            }
        }
        assert!(found, "expected anomalous curve at p={p}");
    }

    let total_curves = rows.len();
    let ordinary_curves = rows.iter().filter(|r| r.regime == "ordinary").count();
    let anomalous_curves = rows.iter().filter(|r| r.regime == "anomalous").count();
    let exact_tr_p2_matches = rows.iter().filter(|r| r.tr_mod_p2_ok).count();
    let exact_tr_p3_matches = rows.iter().filter(|r| r.tr_mod_p3_ok).count();
    let exact_det_p2_matches = rows.iter().filter(|r| r.det_mod_p2_ok).count();
    let exact_det_p3_matches = rows.iter().filter(|r| r.det_mod_p3_ok).count();
    let exact_ch_p3_matches = rows.iter().filter(|r| r.cayley_hamilton_ok).count();
    let exact_alpha_matches = rows.iter().filter(|r| r.alpha_root_ok).count();
    let exact_eigenvector_matches = rows.iter().filter(|r| r.eigenvector_ok).count();
    let ordinary_vp_zero_count = rows
        .iter()
        .filter(|r| r.regime == "ordinary" && r.vp_one_minus_alpha == 0)
        .count();
    let anomalous_vp_one_count = rows
        .iter()
        .filter(|r| r.regime == "anomalous" && r.vp_one_minus_alpha == 1)
        .count();

    let all_exact = rows
        .iter()
        .filter(|r| {
            r.tr_mod_p2_ok
                && r.tr_mod_p3_ok
                && r.det_mod_p2_ok
                && r.det_mod_p3_ok
                && r.cayley_hamilton_ok
                && r.alpha_root_ok
                && r.eigenvector_ok
        })
        .count();
    let exact_match_rate = (all_exact as f64) / (total_curves as f64);
    let falsifier_triggered = all_exact != total_curves
        || ordinary_vp_zero_count != ordinary_curves
        || anomalous_vp_one_count != anomalous_curves;

    Panel1Result {
        total_curves,
        ordinary_curves,
        anomalous_curves,
        exact_tr_p2_matches,
        exact_tr_p3_matches,
        exact_det_p2_matches,
        exact_det_p3_matches,
        exact_ch_p3_matches,
        exact_alpha_matches,
        exact_eigenvector_matches,
        ordinary_vp_zero_count,
        anomalous_vp_one_count,
        exact_match_rate,
        falsifier_triggered,
        rows,
    }
}
