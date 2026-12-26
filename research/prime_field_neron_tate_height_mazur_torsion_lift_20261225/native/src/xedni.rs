use crate::bigint::{BigInt, BigRat};
use crate::ec_fp::{
    add_mod, inv_mod, is_prime_u64, mul_mod, sub_mod, CurveFp, CurveFpGen, PointFp, SplitMix64,
};
use crate::ec_q::{CurveQ, PointQ};
use crate::lll::{integer_nullspace, lll_reduce, max_vec_bit_len};

#[derive(Clone, Debug)]
pub struct XedniLift {
    pub curve_q: CurveQ,
    pub pts_q: [PointQ; 4],
    pub cubic_c: [BigInt; 7],
    pub k_scale: BigInt,
    pub c_bits_before_lll: usize,
    pub c_bits_after_lll: usize,
    pub proj_cols: [[u64; 3]; 3],
    pub anchor_r: PointFp,
    pub src_pts: [PointFp; 4],
}

fn solve3_mod(cols: [[u64; 3]; 3], rhs: [u64; 3], p: u64) -> Option<[u64; 3]> {
    let mut m = [[0u64; 4]; 3];
    for r in 0..3 {
        for c in 0..3 {
            m[r][c] = cols[c][r] % p;
        }
        m[r][3] = rhs[r] % p;
    }
    for c in 0..3 {
        let piv = (c..3).find(|&r| m[r][c] != 0)?;
        m.swap(c, piv);
        let iv = inv_mod(m[c][c], p)?;
        for cell in m[c].iter_mut().skip(c) {
            *cell = mul_mod(*cell, iv, p);
        }
        let piv_row = m[c];
        for (r, row) in m.iter_mut().enumerate() {
            if r != c && row[c] != 0 {
                let f = row[c];
                for (cell, &pcell) in row.iter_mut().zip(piv_row.iter()).skip(c) {
                    let sub = mul_mod(f, pcell, p);
                    *cell = sub_mod(*cell, sub, p);
                }
            }
        }
    }
    Some([m[0][3], m[1][3], m[2][3]])
}

fn bal_mod(x: u64, p: u64) -> i64 {
    if x <= p / 2 {
        x as i64
    } else {
        (x as i64) - (p as i64)
    }
}

/// Expand 5 free parameters (c210, c120, c030, c111, c021) to the 7-coefficient
/// Silverman-Tate cubic (c210, c120, c030, c201, c111, c021, c012) vanishing at
/// [0:0:1] (with tangent y=0), [1:0:0], (0, 1), and (1, 2).
fn expand5_bigint(u: &[BigInt; 5]) -> [BigInt; 7] {
    let c210 = u[0].clone();
    let c120 = u[1].clone();
    let c030 = u[2].clone();
    let c111 = u[3].clone();
    let c021 = u[4].clone();
    let c012 = c030.add(&c021).neg();
    let c201 = c210
        .mul_u64(2)
        .add(&c120.mul_u64(4))
        .add(&c030.mul_u64(6))
        .add(&c111.mul_u64(2))
        .add(&c021.mul_u64(2))
        .neg();
    [c210, c120, c030, c201, c111, c021, c012]
}

fn eval_cubic7_bigint(c: &[BigInt; 7], x: i64, y: i64) -> BigInt {
    let xb = BigInt::from_i64(x);
    let yb = BigInt::from_i64(y);
    let x2 = xb.mul(&xb);
    let y2 = yb.mul(&yb);
    let y3 = y2.mul(&yb);
    c[0].mul(&x2)
        .mul(&yb)
        .add(&c[1].mul(&xb).mul(&y2))
        .add(&c[2].mul(&y3))
        .add(&c[3].mul(&x2))
        .add(&c[4].mul(&xb).mul(&yb))
        .add(&c[5].mul(&y2))
        .add(&c[6].mul(&yb))
}

/// Compute exact degree-3 homogeneous polynomial Y^2 Z - X^3 - A X Z^2 - B Z^3
/// in (x, y, z) where (X, Y, Z) = M * (x, y, z), returning the 7 Silverman-Tate
/// coefficients (c210, c120, c030, c201, c111, c021, c012) mod p plus verifying
/// that c300, c102, c003 vanish identically mod p.
fn pullback_cubic_fp(
    curve: &CurveFp,
    cols: [[u64; 3]; 3],
) -> Option<[u64; 7]> {
    let p = curve.p;
    let x_lin = [cols[0][0], cols[1][0], cols[2][0]];
    let y_lin = [cols[0][1], cols[1][1], cols[2][1]];
    let z_lin = [cols[0][2], cols[1][2], cols[2][2]];

    // Multiply 3 linear forms into 10 degree-3 monomials indexed by (i, j, k) with i+j+k=3
    let mul3 = |u: [u64; 3], v: [u64; 3], w: [u64; 3]| -> [u64; 10] {
        // Order: (3,0,0), (2,1,0), (1,2,0), (0,3,0), (2,0,1), (1,1,1), (0,2,1), (1,0,2), (0,1,2), (0,0,3)
        let mut out = [0u64; 10];
        let idx = |e0: usize, e1: usize, e2: usize| -> usize {
            match (e0, e1, e2) {
                (3, 0, 0) => 0,
                (2, 1, 0) => 1,
                (1, 2, 0) => 2,
                (0, 3, 0) => 3,
                (2, 0, 1) => 4,
                (1, 1, 1) => 5,
                (0, 2, 1) => 6,
                (1, 0, 2) => 7,
                (0, 1, 2) => 8,
                (0, 0, 3) => 9,
                _ => unreachable!(),
            }
        };
        for a in 0..3 {
            for b in 0..3 {
                let uv = mul_mod(u[a], v[b], p);
                for c in 0..3 {
                    let mut e = [0usize; 3];
                    e[a] += 1;
                    e[b] += 1;
                    e[c] += 1;
                    let slot = idx(e[0], e[1], e[2]);
                    let term = mul_mod(uv, w[c], p);
                    out[slot] = add_mod(out[slot], term, p);
                }
            }
        }
        out
    };

    let y2z = mul3(y_lin, y_lin, z_lin);
    let x3 = mul3(x_lin, x_lin, x_lin);
    let xz2 = mul3(x_lin, z_lin, z_lin);
    let z3 = mul3(z_lin, z_lin, z_lin);
    let mut poly = [0u64; 10];
    for t in 0..10 {
        let mut v = sub_mod(y2z[t], x3[t], p);
        v = sub_mod(v, mul_mod(curve.a, xz2[t], p), p);
        v = sub_mod(v, mul_mod(curve.b, z3[t], p), p);
        poly[t] = v;
    }
    if poly[0] != 0 || poly[7] != 0 || poly[9] != 0 {
        return None;
    }
    // Extract (210, 120, 030, 201, 111, 021, 012) = indices (1, 2, 3, 4, 5, 6, 8)
    Some([
        poly[1], poly[2], poly[3], poly[4], poly[5], poly[6], poly[8],
    ])
}

/// Construct an explicit 3D-LLL-minimized Silverman-Tate Xedni lift passing through
/// r=4 lifted points P_1..P_4 from cold prime-order E(F_p) with non-flex anchor R.
pub fn build_xedni_lll_lift(
    curve: &CurveFp,
    n_order: u64,
    g: PointFp,
    rng: &mut SplitMix64,
) -> XedniLift {
    let p = curve.p;
    loop {
        // Sample 5 distinct nonzero scalars for (R, P1, P2, P3, P4)
        let mut scalars = [0u64; 5];
        for i in 0..5 {
            loop {
                let s = 2 + rng.gen_range(n_order - 3);
                if !scalars[..i].contains(&s) {
                    scalars[i] = s;
                    break;
                }
            }
        }
        let r_pt = curve.mul(scalars[0], g);
        let p1 = curve.mul(scalars[1], g);
        let p2 = curve.mul(scalars[2], g);
        let p3 = curve.mul(scalars[3], g);
        let p4 = curve.mul(scalars[4], g);
        let s_pt = curve.neg(curve.add(r_pt, r_pt)); // -2R on tangent line at R

        let (
            PointFp::Affine(rx, ry),
            PointFp::Affine(sx, sy),
            PointFp::Affine(p1x, p1y),
            PointFp::Affine(p2x, p2y),
            PointFp::Affine(p3x, p3y),
            PointFp::Affine(p4x, p4y),
        ) = (r_pt, s_pt, p1, p2, p3, p4)
        else {
            continue;
        };

        let vr = [rx, ry, 1];
        let vs = [sx, sy, 1];
        let vp1 = [p1x, p1y, 1];
        let vp2 = [p2x, p2y, 1];

        // Solve lam1*S + 2*lam2*P1 - lam0*R = P2 in F_p^3
        let Some([lam1, two_lam2, neg_lam0]) = solve3_mod([vs, vp1, vr], vp2, p) else {
            continue;
        };
        if lam1 == 0 || two_lam2 == 0 || neg_lam0 == 0 {
            continue;
        }
        let Some(inv2) = inv_mod(2, p) else {
            continue;
        };
        let lam2 = mul_mod(two_lam2, inv2, p);
        let lam0 = sub_mod(0, neg_lam0, p);

        let mut c1 = [0u64; 3];
        let mut c2 = [0u64; 3];
        let mut c3 = [0u64; 3];
        for i in 0..3 {
            c1[i] = mul_mod(lam1, vs[i], p);
            c3[i] = mul_mod(lam0, vr[i], p);
            c2[i] = sub_mod(mul_mod(lam2, vp1[i], p), c3[i], p);
        }
        let cols = [c1, c2, c3];

        // Map P3 and P4 via M^{-1}
        let Some([u3, v3, w3]) = solve3_mod(cols, [p3x, p3y, 1], p) else {
            continue;
        };
        let Some([u4, v4, w4]) = solve3_mod(cols, [p4x, p4y, 1], p) else {
            continue;
        };
        if w3 == 0 || w4 == 0 || v3 == 0 || v4 == 0 {
            continue;
        }
        let Some(iw3) = inv_mod(w3, p) else { continue };
        let Some(iw4) = inv_mod(w4, p) else { continue };
        let x3_fp = mul_mod(u3, iw3, p);
        let y3_fp = mul_mod(v3, iw3, p);
        let x4_fp = mul_mod(u4, iw4, p);
        let y4_fp = mul_mod(v4, iw4, p);
        let x3_z = bal_mod(x3_fp, p);
        let y3_z = bal_mod(y3_fp, p);
        let x4_z = bal_mod(x4_fp, p);
        let y4_z = bal_mod(y4_fp, p);
        if y3_z == 0 || y4_z == 0 {
            continue;
        }

        let Some(fp_vec) = pullback_cubic_fp(curve, cols) else {
            continue;
        };
        if fp_vec[0] == 0 || fp_vec[3] == 0 || fp_vec[6] == 0 {
            continue;
        }

        // Normalize 5 free coords u_fp = (c210, c120, c030, c111, c021) so u_fp[0] == 1 mod p
        let Some(iv0) = inv_mod(fp_vec[0], p) else {
            continue;
        };
        let u_fp_u64 = [
            1u64,
            mul_mod(fp_vec[1], iv0, p),
            mul_mod(fp_vec[2], iv0, p),
            mul_mod(fp_vec[4], iv0, p),
            mul_mod(fp_vec[5], iv0, p),
        ];

        // 5D basis of Z^5 vectors congruent to lam * u_fp (mod p):
        let p_big = BigInt::from_u64(p);
        let mut basis_u: Vec<[BigInt; 5]> = Vec::with_capacity(5);
        basis_u.push([
            BigInt::from_u64(u_fp_u64[0]),
            BigInt::from_u64(u_fp_u64[1]),
            BigInt::from_u64(u_fp_u64[2]),
            BigInt::from_u64(u_fp_u64[3]),
            BigInt::from_u64(u_fp_u64[4]),
        ]);
        for i in 1..5 {
            let mut row = [
                BigInt::zero(),
                BigInt::zero(),
                BigInt::zero(),
                BigInt::zero(),
                BigInt::zero(),
            ];
            row[i] = p_big.clone();
            basis_u.push(row);
        }

        // 2x5 exact integer incidence matrix for P3_tilde and P4_tilde divided by p
        let mut rows_z = Vec::with_capacity(2);
        let mut ok_div = true;
        for (xz, yz) in [(x3_z, y3_z), (x4_z, y4_z)] {
            let mut row = Vec::with_capacity(5);
            for bu in &basis_u {
                let c7 = expand5_bigint(bu);
                let val = eval_cubic7_bigint(&c7, xz, yz);
                let (q, r) = val.div_rem(&p_big);
                if !r.is_zero() {
                    ok_div = false;
                    break;
                }
                row.push(q);
            }
            if !ok_div {
                break;
            }
            rows_z.push(row);
        }
        if !ok_div {
            continue;
        }

        let ker = integer_nullspace(&rows_z);
        if ker.len() != 3 {
            continue;
        }

        // Map 3 kernel vectors into Z^7 cubic coefficient vectors
        let mut ker7: Vec<Vec<BigInt>> = Vec::with_capacity(3);
        for kv in &ker {
            let mut u_comb = [
                BigInt::zero(),
                BigInt::zero(),
                BigInt::zero(),
                BigInt::zero(),
                BigInt::zero(),
            ];
            for i in 0..5 {
                for j in 0..5 {
                    u_comb[j] = u_comb[j].add(&kv[i].mul(&basis_u[i][j]));
                }
            }
            ker7.push(expand5_bigint(&u_comb).to_vec());
        }

        let c_bits_before_lll = ker7
            .iter()
            .map(|v| max_vec_bit_len(v))
            .min()
            .unwrap_or(0);

        // Run exact 3D rational-GS LLL on ker7
        let red = lll_reduce(ker7);

        // Select shortest reduced vector that reduces nonsingularly mod p with K != 0 mod p
        let mut chosen: Option<[BigInt; 7]> = None;
        for v in &red {
            let c210 = v[0].clone();
            let c120 = v[1].clone();
            let c030 = v[2].clone();
            let c201 = v[3].clone();
            let c111 = v[4].clone();
            let c021 = v[5].clone();
            let c012 = v[6].clone();
            let k_mod = mul_mod(c201.rem_euclid_u64(p), c012.rem_euclid_u64(p), p);
            if k_mod == 0 || c210.rem_euclid_u64(p) == 0 {
                continue;
            }
            chosen = Some([c210, c120, c030, c201, c111, c021, c012]);
            break;
        }
        let Some(cubic_c) = chosen else {
            continue;
        };

        let c_bits_after_lll = max_vec_bit_len(&cubic_c);
        let [ref c210, ref c120, ref c030, ref c201, ref c111, ref c021, ref c012] = cubic_c;
        let k_scale = c201.mul(c012).neg();
        let a1 = c111.clone();
        let a2 = c201.mul(c021).add(&c210.mul(c012)).neg();
        let a3 = c120.mul(&k_scale);
        let a4 = k_scale.mul(&c201.mul(c030).add(&c210.mul(c021)).neg());
        let a6 = k_scale.mul(&k_scale).mul(&c210.mul(c030).neg());
        let curve_q = CurveQ::new(a1, a2, a3, a4, a6);
        let disc = curve_q.discriminant();
        if disc.is_zero() || disc.rem_euclid_u64(p) == 0 {
            continue;
        }

        let to_weier = |x: i64, y: i64| -> PointQ {
            let u = BigRat::new(BigInt::one(), BigInt::from_i64(y));
            let factor = BigRat::from_int(c210.clone())
                .add(&BigRat::from_int(c201.clone()).mul(&u));
            let w = factor.mul(&BigRat::new(BigInt::from_i64(x), BigInt::from_i64(y)));
            let k_rat = BigRat::from_int(k_scale.clone());
            PointQ::Affine(k_rat.mul(&u), k_rat.mul(&w))
        };

        let pts_q = [
            to_weier(0, 1),
            to_weier(1, 2),
            to_weier(x3_z, y3_z),
            to_weier(x4_z, y4_z),
        ];

        return XedniLift {
            curve_q,
            pts_q,
            cubic_c,
            k_scale,
            c_bits_before_lll,
            c_bits_after_lll,
            proj_cols: cols,
            anchor_r: r_pt,
            src_pts: [p1, p2, p3, p4],
        };
    }
}

/// Map a point on E_tilde(F_p) back to the original curve E(F_p) via the exact
/// inverse Silverman-Tate birational isomorphism psi: E_tilde(F_p) -> E(F_p).
pub fn map_weier_fp_to_source_fp(lift: &XedniLift, pt_fp: PointFp, p: u64) -> Option<PointFp> {
    let PointFp::Affine(x_w, y_w) = pt_fp else {
        return Some(lift.anchor_r);
    };
    let k_mod = lift.k_scale.rem_euclid_u64(p);
    let c210_m = lift.cubic_c[0].rem_euclid_u64(p);
    let c201_m = lift.cubic_c[3].rem_euclid_u64(p);
    if x_w == 0 {
        return None;
    }
    let denom = add_mod(mul_mod(c210_m, k_mod, p), mul_mod(c201_m, x_w, p), p);
    if denom == 0 {
        return None;
    }
    let y_cub = mul_mod(k_mod, inv_mod(x_w, p)?, p);
    let x_cub = mul_mod(
        mul_mod(k_mod, y_w, p),
        inv_mod(mul_mod(x_w, denom, p), p)?,
        p,
    );
    let cols = lift.proj_cols;
    let big_x = add_mod(
        add_mod(mul_mod(cols[0][0], x_cub, p), mul_mod(cols[1][0], y_cub, p), p),
        cols[2][0],
        p,
    );
    let big_y = add_mod(
        add_mod(mul_mod(cols[0][1], x_cub, p), mul_mod(cols[1][1], y_cub, p), p),
        cols[2][1],
        p,
    );
    let big_z = add_mod(
        add_mod(mul_mod(cols[0][2], x_cub, p), mul_mod(cols[1][2], y_cub, p), p),
        cols[2][2],
        p,
    );
    if big_z == 0 {
        return Some(PointFp::Inf);
    }
    let iz = inv_mod(big_z, p)?;
    Some(PointFp::Affine(mul_mod(big_x, iz, p), mul_mod(big_y, iz, p)))
}

/// Generate all canonical nontrivial integer 4-tuples c in [-bound, bound]^4 \ {0}
/// up to global sign (first nonzero entry > 0). For bound=3, count = (7^4 - 1)/2 = 1,200.
pub fn canonical_coeff_tuples(bound: i64) -> Vec<[i64; 4]> {
    let mut out = Vec::new();
    for c1 in -bound..=bound {
        for c2 in -bound..=bound {
            for c3 in -bound..=bound {
                for c4 in -bound..=bound {
                    let v = [c1, c2, c3, c4];
                    if let Some(&first_nz) = v.iter().find(|&&x| x != 0) {
                        if first_nz > 0 {
                            out.push(v);
                        }
                    }
                }
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct MultiPrimeAuditResult {
    pub aux_primes: Vec<u64>,
    pub candidates_tested: usize,
    pub survivors_by_prime: Vec<usize>,
    pub exact_q_relations_found: usize,
    pub sample_relation: Option<[i64; 4]>,
}

/// Audit all canonical coefficient tuples |c_i| <= bound on `curve_q` with `pts_q`
/// via `aux_prime_count` good auxiliary primes q_j >= aux_prime_min (q_j != exclude_p),
/// verifying any all-prime survivor exactly in BigRat E(Q).
pub fn audit_multi_prime_relations(
    curve_q: &CurveQ,
    pts_q: &[PointQ; 4],
    exclude_p: u64,
    coeff_bound: i64,
    aux_prime_count: usize,
    aux_prime_min: u64,
) -> MultiPrimeAuditResult {
    let disc = curve_q.discriminant();
    let mut aux_primes = Vec::with_capacity(aux_prime_count);
    let mut aux_curves: Vec<(CurveFpGen, [PointFp; 4])> = Vec::with_capacity(aux_prime_count);
    let mut q = aux_prime_min | 1;
    while aux_primes.len() < aux_prime_count {
        if q != exclude_p && is_prime_u64(q) {
            if let Some(cg) = curve_q.reduce_mod_prime(q, &disc) {
                let mut reduced = [PointFp::Inf; 4];
                let mut ok = true;
                for i in 0..4 {
                    if let Some(rp) = CurveQ::reduce_point_mod_prime(&pts_q[i], q) {
                        if cg.is_on_curve(rp) {
                            reduced[i] = rp;
                        } else {
                            ok = false;
                            break;
                        }
                    } else {
                        ok = false;
                        break;
                    }
                }
                if ok {
                    aux_primes.push(q);
                    aux_curves.push((cg, reduced));
                }
            }
        }
        q += 2;
    }

    let tuples = canonical_coeff_tuples(coeff_bound);
    let candidates_tested = tuples.len();
    let span = (2 * coeff_bound + 1) as usize;
    let offset = coeff_bound;

    // Precompute [c]P_i mod q_j for each auxiliary prime
    let mut active: Vec<[i64; 4]> = tuples;
    let mut survivors_by_prime = Vec::with_capacity(aux_prime_count);

    for (cg, rpts) in &aux_curves {
        let mut table = vec![vec![PointFp::Inf; span]; 4];
        for i in 0..4 {
            for c in -coeff_bound..=coeff_bound {
                table[i][(c + offset) as usize] = cg.mul_signed(c, rpts[i]);
            }
        }
        active.retain(|&coeffs| {
            let mut acc = PointFp::Inf;
            for i in 0..4 {
                let term = table[i][(coeffs[i] + offset) as usize];
                acc = cg.add(acc, term);
            }
            acc == PointFp::Inf
        });
        survivors_by_prime.push(active.len());
    }

    // Exact BigRat E(Q) verification of any candidate surviving all auxiliary primes
    let mut exact_q_relations_found = 0usize;
    let mut sample_relation = None;
    for coeffs in active {
        let mut acc = PointQ::Inf;
        for i in 0..4 {
            let term = curve_q.mul(coeffs[i], &pts_q[i]);
            acc = curve_q.add(&acc, &term);
        }
        if acc == PointQ::Inf {
            exact_q_relations_found += 1;
            if sample_relation.is_none() {
                sample_relation = Some(coeffs);
            }
        }
    }

    MultiPrimeAuditResult {
        aux_primes,
        candidates_tested,
        survivors_by_prime,
        exact_q_relations_found,
        sample_relation,
    }
}
