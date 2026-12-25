//! Prime-field arithmetic, univariate polynomials over F_p[X], mod-p linear algebra,
//! SplitMix64 PRNG, and the Universal 5-Chart Elliptic Curve Engine (Short Weierstrass,
//! Rescaled Weierstrass, Affine-Shifted Weierstrass, Montgomery, Twisted Edwards,
//! Jacobi Quartic, and Hesse Cubic Inflection charts).

/// Deterministic 64-bit SplitMix64 PRNG matching `SEEDS.json`.
#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }

    /// Standard uniform in `(0, 1)`.
    pub fn next_f64_open01(&mut self) -> f64 {
        let u = (self.next_u64() >> 11) as f64;
        (u + 0.5) / ((1u64 << 53) as f64)
    }

    /// Unit-mean exponential `Exp(1)` via inverse CDF.
    pub fn next_exp1(&mut self) -> f64 {
        -self.next_f64_open01().ln()
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

#[inline]
pub fn fp_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "division by zero mod {p}");
    fp_pow(a % p, p - 2, p)
}

/// Tonelli-Shanks modular square root over odd prime `p`.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if fp_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = fp_pow(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_mul(t, t, p);
        while tmp != 1 {
            tmp = fp_mul(tmp, tmp, p);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    Some(r.min(p - r))
}

/// Trim trailing zeros from low-degree-first polynomial `c_0 + c_1 X + ...`.
pub fn poly_trim(mut f: Vec<u64>) -> Vec<u64> {
    while f.last() == Some(&0) {
        f.pop();
    }
    f
}

pub fn poly_deg(f: &[u64]) -> isize {
    let mut d = f.len() as isize - 1;
    while d >= 0 && f[d as usize] == 0 {
        d -= 1;
    }
    d
}

pub fn poly_eval(f: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in f.iter().rev() {
        acc = fp_add(fp_mul(acc, x, p), c % p, p);
    }
    acc
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fp_add(av, bv, p);
    }
    poly_trim(out)
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = fp_sub(av, bv, p);
    }
    poly_trim(out)
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            out[i + j] = fp_add(out[i + j], fp_mul(av, bv, p), p);
        }
    }
    poly_trim(out)
}

pub fn poly_rem(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let b = poly_trim(b.to_vec());
    assert!(!b.is_empty(), "polynomial division by zero");
    let mut r = poly_trim(a.to_vec());
    let db = b.len() - 1;
    let inv_lb = fp_inv(b[db], p);
    while r.len() > db && !r.is_empty() {
        let dr = r.len() - 1;
        let coeff = fp_mul(r[dr], inv_lb, p);
        let shift = dr - db;
        for j in 0..=db {
            let sub = fp_mul(coeff, b[j], p);
            r[shift + j] = fp_sub(r[shift + j], sub, p);
        }
        r = poly_trim(r);
    }
    r
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut x = poly_trim(a.to_vec());
    let mut y = poly_trim(b.to_vec());
    while !y.is_empty() {
        let r = poly_rem(&x, &y, p);
        x = y;
        y = r;
    }
    if let Some(&lc) = x.last() {
        let inv = fp_inv(lc, p);
        for c in &mut x {
            *c = fp_mul(*c, inv, p);
        }
    }
    x
}

/// Dandelin-Graeffe single root-squaring step `G_1(f)(y) = (-1)^d (f_e(y)^2 - y f_o(y)^2)`.
pub fn poly_graeffe_dandelin(f: &[u64], p: u64) -> Vec<u64> {
    let f = poly_trim(f.to_vec());
    if f.is_empty() {
        return Vec::new();
    }
    let d = f.len() - 1;
    let mut fe = Vec::new();
    let mut fo = Vec::new();
    for (i, &c) in f.iter().enumerate() {
        if i % 2 == 0 {
            fe.push(c);
        } else {
            fo.push(c);
        }
    }
    let fe2 = poly_mul(&fe, &fe, p);
    let fo2 = poly_mul(&fo, &fo, p);
    let mut y_fo2 = vec![0u64; if fo2.is_empty() { 0 } else { fo2.len() + 1 }];
    for (i, &c) in fo2.iter().enumerate() {
        y_fo2[i + 1] = c;
    }
    let mut diff = poly_sub(&fe2, &y_fo2, p);
    if d % 2 == 1 {
        for c in &mut diff {
            *c = fp_neg(*c, p);
        }
    }
    poly_trim(diff)
}

/// Exact matrix rank over F_p via row-reduced echelon form.
pub fn matrix_rank_mod_p(rows: &[Vec<u64>], ncols: usize, p: u64) -> usize {
    let mut mat = rows.to_vec();
    let nrows = mat.len();
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] % p != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else { continue };
        mat.swap(rank, piv_r);
        let inv = fp_inv(mat[rank][col], p);
        for cell in mat[rank].iter_mut().take(ncols).skip(col) {
            *cell = fp_mul(*cell, inv, p);
        }
        let piv_row = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate().take(nrows) {
            if r != rank && row[col] != 0 {
                let factor = row[col];
                for (c, &pv) in piv_row.iter().enumerate().skip(col) {
                    row[c] = fp_sub(row[c], fp_mul(factor, pv, p), p);
                }
            }
        }
        rank += 1;
    }
    rank
}

/// Canonical RREF row-space basis over F_q (`q` prime) for comparing subspace equality.
pub fn canonical_row_space_rref(rows: &[Vec<u64>], ncols: usize, q: u64) -> Vec<Vec<u64>> {
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&v| v % q).collect())
        .collect();
    let nrows = mat.len();
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut piv = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_r) = piv else { continue };
        mat.swap(rank, piv_r);
        let inv = fp_inv(mat[rank][col], q);
        for cell in mat[rank].iter_mut().take(ncols).skip(col) {
            *cell = fp_mul(*cell, inv, q);
        }
        let piv_row = mat[rank].clone();
        for (r, row) in mat.iter_mut().enumerate().take(nrows) {
            if r != rank && row[col] != 0 {
                let factor = row[col];
                for (c, &pv) in piv_row.iter().enumerate().skip(col) {
                    row[c] = fp_sub(row[c], fp_mul(factor, pv, q), q);
                }
            }
        }
        rank += 1;
    }
    mat.truncate(rank);
    mat
}

/// Sylvester resultant `Res_z(f(z), g(z))` mod `p`, together with projective `z = inf` check:
/// vanishes on `P^1_z` iff either both leading coefficients at expected degrees `(df, dg)` vanish
/// simultaneously (`z = inf` root!) OR the affine Sylvester determinant vanishes!
pub fn homogenized_resultant_vanishes(
    f_coeffs: &[u64],
    df_expected: usize,
    g_coeffs: &[u64],
    dg_expected: usize,
    p: u64,
) -> bool {
    let lf = f_coeffs.get(df_expected).copied().unwrap_or(0) % p;
    let lg = g_coeffs.get(dg_expected).copied().unwrap_or(0) % p;
    if lf == 0 && lg == 0 {
        return true;
    }
    let f = poly_trim(f_coeffs.to_vec());
    let g = poly_trim(g_coeffs.to_vec());
    if f.is_empty() || g.is_empty() {
        return true;
    }
    let gcd = poly_gcd(&f, &g, p);
    gcd.len() > 1
}

/// Affine point on Short Weierstrass `y^2 = x^3 + a x + b` over `F_p` (`None` = point at infinity `O`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct EcPoint {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl WeierstrassCurve {
    pub fn on_curve(&self, pt: Option<EcPoint>) -> bool {
        let Some(pt) = pt else { return true };
        let lhs = fp_mul(pt.y, pt.y, self.p);
        let x2 = fp_mul(pt.x, pt.x, self.p);
        let rhs = fp_add(
            fp_add(fp_mul(x2, pt.x, self.p), fp_mul(self.a, pt.x, self.p), self.p),
            self.b,
            self.p,
        );
        lhs == rhs
    }

    pub fn neg(&self, pt: Option<EcPoint>) -> Option<EcPoint> {
        pt.map(|q| EcPoint {
            x: q.x,
            y: fp_neg(q.y, self.p),
        })
    }

    pub fn add(&self, p1: Option<EcPoint>, p2: Option<EcPoint>) -> Option<EcPoint> {
        let Some(q1) = p1 else { return p2 };
        let Some(q2) = p2 else { return p1 };
        let p = self.p;
        if q1.x == q2.x {
            if fp_add(q1.y, q2.y, p) == 0 {
                return None;
            }
            let num = fp_add(fp_mul(3 % p, fp_mul(q1.x, q1.x, p), p), self.a, p);
            let den = fp_inv(fp_mul(2 % p, q1.y, p), p);
            let lam = fp_mul(num, den, p);
            let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), q1.x, p), q2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(q1.x, x3, p), p), q1.y, p);
            Some(EcPoint { x: x3, y: y3 })
        } else {
            let num = fp_sub(q2.y, q1.y, p);
            let den = fp_inv(fp_sub(q2.x, q1.x, p), p);
            let lam = fp_mul(num, den, p);
            let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), q1.x, p), q2.x, p);
            let y3 = fp_sub(fp_mul(lam, fp_sub(q1.x, x3, p), p), q1.y, p);
            Some(EcPoint { x: x3, y: y3 })
        }
    }

    pub fn sub(&self, p1: Option<EcPoint>, p2: Option<EcPoint>) -> Option<EcPoint> {
        self.add(p1, self.neg(p2))
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Option<EcPoint>) -> Option<EcPoint> {
        let mut acc = None;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn signed_scalar_mul(&self, c: i64, pt: Option<EcPoint>) -> Option<EcPoint> {
        if c >= 0 {
            self.scalar_mul(c as u64, pt)
        } else {
            let pos = self.scalar_mul((-c) as u64, pt);
            self.neg(pos)
        }
    }
}

/// Universal 5-Chart Elliptic Curve Fixture over F_p supporting exact simultaneous birational
/// coordinates in Short Weierstrass, Rescaled Weierstrass, Affine-Shifted Weierstrass,
/// Montgomery (B=1), Twisted Edwards, Jacobi Quartic, and Hesse Cubic Inflection charts!
#[derive(Clone, Debug)]
pub struct Universal5ChartCurve {
    pub p: u64,
    pub hesse_mu: u64,
    pub hesse_a3: u64,
    pub hesse_c2: u64,
    pub weier: WeierstrassCurve,
    /// `Z0` 2-torsion root on `y_W^2 = x_W^3 + a_W x_W + b_W` and scale `s` (`s^2 = 3 Z0^2 + a_W`? Wait:
    /// Montgomery `Y_M^2 = X_M^3 + A_M X_M^2 + X_M` uses `x_W = x0_2tor + alpha_m^2 X_M`, `y_W = alpha_m^3 Y_M`!)
    pub x0_2tor: u64,
    pub alpha_m: u64,
    pub mont_a: u64,
    /// Twisted Edwards `a_ed * u^2 + v^2 = 1 + d_ed * u^2 * v^2` (`a_ed = A_M + 2`, `d_ed = A_M - 2`).
    pub ed_a: u64,
    pub ed_d: u64,
    /// Jacobi Quartic `v_J^2 = e_J * u_J^4 + 2 * d_J * u_J^2 + 1` (`d_J = -A_M/4`, `e_J = (A_M^2 - 4)/16`).
    pub jac_e: u64,
    pub jac_d: u64,
    /// Prime-order subgroup `<G>` of prime order `sub_n` (`G, 2G, ..., (sub_n - 1)G`, all odd-order!).
    pub sub_n: u64,
    pub generator: EcPoint,
    pub subgroup_points: Vec<EcPoint>,
}

impl Universal5ChartCurve {
    pub fn from_hesse(p: u64, mu: u64, expected_order: u64, sub_n: u64) -> Self {
        let mu3 = fp_pow(mu, 3, p);
        assert_ne!(mu3, 1, "singular Hesse parameter");
        let inv3 = fp_inv(3, p);
        // 3 T0^2 = 4(mu^3 - 1) z_H^3 - 9 mu^2 z_H^2 + 6 mu z_H - 1
        // Let A3 = 4(mu^3 - 1)/3, Z = A3 * z_H, W = A3 * T0:
        // W^2 = Z^3 + a2 Z^2 + a1 Z + a0
        let a3 = fp_mul(fp_mul(4 % p, fp_sub(mu3, 1, p), p), inv3, p);
        let a2 = fp_neg(fp_mul(fp_mul(9 % p, fp_mul(mu, mu, p), p), inv3, p), p);
        let a1 = fp_mul(fp_mul(fp_mul(6 % p, mu, p), inv3, p), a3, p);
        let a0 = fp_neg(fp_mul(inv3, fp_mul(a3, a3, p), p), p);
        // Shift Z = x_W - a2/3 to get Short Weierstrass y_W^2 = x_W^3 + A_W x_W + B_W:
        let c2 = fp_mul(a2, inv3, p); // Z = x_W - c2 <=> x_W = Z + c2
        // (x - c2)^3 + a2(x - c2)^2 + a1(x - c2) + a0
        // = x^3 + (a1 - 3 c2^2 + 2 a2 c2 - ... wait: a2 = 3 c2 => -3 c2 + a2 = 0!)
        // coeff x: 3 c2^2 - 2 a2 c2 + a1 = a1 - 3 c2^2
        // const: -c2^3 + a2 c2^2 - a1 c2 + a0 = 2 c2^3 - a1 c2 + a0
        let c2_sq = fp_mul(c2, c2, p);
        let aw = fp_sub(a1, fp_mul(3 % p, c2_sq, p), p);
        let bw = fp_add(
            fp_sub(fp_mul(2 % p, fp_mul(c2_sq, c2, p), p), fp_mul(a1, c2, p), p),
            a0,
            p,
        );
        let weier = WeierstrassCurve { p, a: aw, b: bw };

        // Enumerate all rational points on Weierstrass curve and verify order!
        let mut all_pts: Vec<Option<EcPoint>> = vec![None];
        let mut two_torsion = Vec::new();
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(aw, x, p), p), bw, p);
            if rhs == 0 {
                all_pts.push(Some(EcPoint { x, y: 0 }));
                two_torsion.push(x);
            } else if let Some(y) = fp_sqrt(rhs, p) {
                all_pts.push(Some(EcPoint { x, y }));
                all_pts.push(Some(EcPoint { x, y: p - y }));
            }
        }
        assert_eq!(all_pts.len() as u64, expected_order);

        // Find 2-torsion point x0 where x^3 + aw x + bw = (x - x0)(x^2 + x0 x + (x0^2 + aw))
        // Setting x - x0 = alpha_m^2 X_M requires constant term (x0^2 + aw) = alpha_m^4!
        //Wait: check! (alpha_m^2 X_M)((alpha_m^2 X_M + x0)^2 + x0(...) + ...):
        // Expand (x0 + s X)^3 + aw(x0 + s X) + bw = s^3 X^3 + 3 x0 s^2 X^2 + (3 x0^2 + aw) s X!
        // Divide by s^3 (where s = alpha_m^2, so y_W = alpha_m^3 Y_M => y_W^2 / s^3 = Y_M^2!):
        // Y_M^2 = X_M^3 + (3 x0 / s) X_M^2 + ((3 x0^2 + aw) / s^2) X_M!
        // So we want s^2 = 3 x0^2 + aw, i.e., s = sqrt(3 x0^2 + aw), AND s itself is a square s = alpha_m^2?
        // Wait: if we instead use B_M * Y_M^2 = X_M^3 + A_M X_M^2 + X_M:
        // Take x - x0 = s X_M with s = sqrt(3 x0^2 + aw), and y_W = s Y_raw:
        // Then s^2 Y_raw^2 = s^3 X_M^3 + 3 x0 s^2 X_M^2 + s^3 X_M
        // Divide by s^3: (1/s) Y_raw^2 = X_M^3 + (3 x0 / s) X_M^2 + X_M!
        // Note: replacing s -> -s negates B_M = 1/s! Whenever p == 3 mod 4, one of +s or -s is a QR;
        // when p == 1 mod 4 (101, 257!), we just keep general Montgomery `B_M * Y_M^2 = X_M^3 + A_M X_M^2 + X_M`
        // OR check if either +s or -s is a square! Even simpler: Montgomery summation polynomial `S_3^{Mont}`
        // depends ONLY on `A_M` (independent of `B_M`!), Twisted Edwards `a_ed = (A_M + 2)/B_M, d_ed = (A_M - 2)/B_M`
        // works for ANY `B_M != 0` with `u_E = X_M / Y_M, v_E = (X_M - 1)/(X_M + 1)`, AND Jacobi quartic
        // `B_M * Y_M^2 = (X + 2 d_J)(X^2 - 4 e_J)` works for ANY `B_M != 0` by setting `u_J = 2 (X_M) / (B_M * ...)`!
        // Let's check: with `B_M * Y_M^2 = X_M (X_M^2 + A_M X_M + 1)`, put `Y_scaled = sqrt(B_M) Y_M` when `B_M` is QR,
        // or keep `B_M` explicitly! Let's check if any root x0 has `s` or `-s` as QR, or keep `B_M` general!
        let mut chosen = None;
        for &x0 in &two_torsion {
            let slope = fp_add(fp_mul(3 % p, fp_mul(x0, x0, p), p), aw, p);
            if let Some(s0) = fp_sqrt(slope, p) {
                if s0 != 0 {
                    // try +s0 and p - s0 to prefer B_M = 1 (when s0 is a square) if available
                    for s_cand in [s0, p - s0] {
                        if let Some(al) = fp_sqrt(s_cand, p) {
                            chosen = Some((x0, s_cand, Some(al)));
                            break;
                        }
                    }
                    if chosen.is_none() {
                        chosen = Some((x0, s0, None));
                    } else {
                        break;
                    }
                }
            }
        }
        let (x0_2tor, s_val, opt_alpha) = chosen.expect("2-torsion Montgomery root exists");
        // General Montgomery: B_M * Y_M^2 = X_M^3 + A_M X_M^2 + X_M with:
        // x_W = x0_2tor + s_val * X_M, y_W = s_val * Y_M, B_M = 1 / s_val (or if s_val = al^2, B_M = 1 with y_W = al^3 Y_M!)
        let (alpha_m, mont_b) = if let Some(al) = opt_alpha {
            (al, 1u64)
        } else {
            (s_val, fp_inv(s_val, p))
        };
        let inv_s = fp_inv(s_val, p);
        let mont_a = fp_mul(fp_mul(3 % p, x0_2tor, p), inv_s, p);
        let inv_bm = fp_inv(mont_b, p);
        let ed_a = fp_mul(fp_add(mont_a, 2 % p, p), inv_bm, p);
        let ed_d = fp_mul(fp_sub(mont_a, 2 % p, p), inv_bm, p);
        // For Jacobi quartic with general B_M: set Y_bar_sq = B_M * Y_M^2 = X_M^3 + A_M X_M^2 + X_M.
        // In terms of X = X_M + A_M/2: B_M * Y_M^2 = (X - A_M/2)(X^2 - (A_M^2 - 4)/4).
        // So d_J = -A_M / 4, e_J = (A_M^2 - 4) / 16, and with u_J_bar^2 = B_M * u_J^2:
        // specifically u_J = 2 X_M / Y_M gives B_M * v_J_rel:
        // (1/2 (X_M + A_M/2? No: X = X_M + A_M/2 => X + 2 d_J = X_M!)):
        // Check: X = X_M + A_M/2, 2 d_J = -A_M/2 => X + 2 d_J = X_M!
        // And X^2 - 4 e_J = (X_M + A_M/2)^2 - (A_M^2/4 - 1) = X_M^2 + A_M X_M + 1!
        // So B_M * Y_M^2 = X_M * (X_M^2 + A_M X_M + 1) = (X + 2 d_J)(X^2 - 4 e_J)!
        // Now set u_J = 2 X_M / Y_M => u_J^2 = 4 X_M^2 / Y_M^2 = 4 B_M X_M / (X_M^2 + A_M X_M + 1)!
        // Hence v_J = (1 / (2 B_M)) * X * u_J^2 - 1 satisfies:
        // v_J^2 = (e_J / B_M^2) u_J^4 + (2 d_J / B_M) u_J^2 + 1!
        // Look how exact that is for ANY B_M != 0 (and reduces to e_J, d_J when B_M = 1)!
        let inv4 = fp_inv(4 % p, p);
        let inv16 = fp_inv(16 % p, p);
        let d_j0 = fp_neg(fp_mul(mont_a, inv4, p), p);
        let e_j0 = fp_mul(fp_sub(fp_mul(mont_a, mont_a, p), 4 % p, p), inv16, p);
        let jac_d = fp_mul(d_j0, inv_bm, p);
        let jac_e = fp_mul(e_j0, fp_mul(inv_bm, inv_bm, p), p);

        // Find deterministic generator of prime subgroup of order `sub_n`:
        assert_eq!(expected_order % sub_n, 0);
        let cofactor = expected_order / sub_n;
        let mut generator = None;
        for pt_opt in &all_pts {
            let Some(pt) = *pt_opt else { continue };
            if let Some(g_cand) = weier.scalar_mul(cofactor, Some(pt)) {
                assert!(weier.scalar_mul(sub_n, Some(g_cand)).is_none());
                generator = Some(g_cand);
                break;
            }
        }
        let generator = generator.expect("prime-order subgroup generator exists");
        let mut subgroup_points = Vec::with_capacity((sub_n - 1) as usize);
        for k in 1..sub_n {
            subgroup_points.push(weier.scalar_mul(k, Some(generator)).unwrap());
        }

        // encode alpha_m vs mont_b cleanly: store mont_b in high bits? Better: keep alpha_m as (mont_b)
        // Let's store `alpha_m` as `mont_b` directly and `x0_2tor` + `s_val`? Wait: we already know `s_val`!
        // Let's verify: if `mont_b == 1`, `s_val = alpha_m^2`; if `mont_b != 1`, `s_val = 1 / mont_b`!
        Self {
            p,
            hesse_mu: mu,
            hesse_a3: a3,
            hesse_c2: c2,
            weier,
            x0_2tor,
            alpha_m: if mont_b == 1 { alpha_m } else { 0 }, // 0 signals s_val = inv(mont_b), wait let's compute s_val via helper!
            mont_a,
            ed_a,
            ed_d,
            jac_e,
            jac_d,
            sub_n,
            generator,
            subgroup_points,
        }
    }

    /// `s_val` and `mont_b` such that `x_W = x0_2tor + s_val * X_M` and `B_M * Y_M^2 = X_M^3 + A_M X_M^2 + X_M`.
    pub fn mont_scale_and_b(&self) -> (u64, u64) {
        let p = self.p;
        if self.alpha_m != 0 {
            let s = fp_mul(self.alpha_m, self.alpha_m, p);
            (s, 1)
        } else {
            // B_M = 4 / (ed_a - ed_d) since ed_a - ed_d = 4 / B_M!
            let diff = fp_sub(self.ed_a, self.ed_d, p);
            let bm = fp_mul(4 % p, fp_inv(diff, p), p);
            let s = fp_inv(bm, p);
            (s, bm)
        }
    }

    /// Map odd-order Weierstrass point `P` to Montgomery `(X_M, Y_M)`.
    pub fn to_montgomery(&self, pt: EcPoint) -> (u64, u64) {
        let p = self.p;
        let (s, bm) = self.mont_scale_and_b();
        let xm = fp_mul(fp_sub(pt.x, self.x0_2tor, p), fp_inv(s, p), p);
        let ym = if bm == 1 {
            let al3 = fp_mul(fp_mul(self.alpha_m, self.alpha_m, p), self.alpha_m, p);
            fp_mul(pt.y, fp_inv(al3, p), p)
        } else {
            fp_mul(pt.y, fp_inv(s, p), p)
        };
        (xm, ym)
    }

    /// Map odd-order Weierstrass point `P` to Twisted Edwards `(u_E, v_E)`.
    pub fn to_twisted_edwards(&self, pt: EcPoint) -> (u64, u64) {
        let p = self.p;
        let (xm, ym) = self.to_montgomery(pt);
        let ue = fp_mul(xm, fp_inv(ym, p), p);
        let ve = fp_mul(fp_sub(xm, 1, p), fp_inv(fp_add(xm, 1, p), p), p);
        (ue, ve)
    }

    /// Native Twisted Edwards unified group addition `(u1, v1) +_Ed (u2, v2)`.
    pub fn edwards_add(&self, p1: (u64, u64), p2: (u64, u64)) -> (u64, u64) {
        let p = self.p;
        let (u1, v1) = p1;
        let (u2, v2) = p2;
        let u1u2 = fp_mul(u1, u2, p);
        let v1v2 = fp_mul(v1, v2, p);
        let duuvv = fp_mul(self.ed_d, fp_mul(u1u2, v1v2, p), p);
        let num_u = fp_add(fp_mul(u1, v2, p), fp_mul(v1, u2, p), p);
        let den_u = fp_inv(fp_add(1, duuvv, p), p);
        let num_v = fp_sub(v1v2, fp_mul(self.ed_a, u1u2, p), p);
        let den_v = fp_inv(fp_sub(1, duuvv, p), p);
        (fp_mul(num_u, den_u, p), fp_mul(num_v, den_v, p))
    }

    /// Map odd-order Weierstrass point `P` to Jacobi Quartic `(u_J, v_J)` on `v_J^2 = e_J u_J^4 + 2 d_J u_J^2 + 1`.
    pub fn to_jacobi_quartic(&self, pt: EcPoint) -> (u64, u64) {
        let p = self.p;
        let (_, bm) = self.mont_scale_and_b();
        let (xm, ym) = self.to_montgomery(pt);
        let uj = fp_mul(fp_mul(2 % p, xm, p), fp_inv(ym, p), p);
        let x_shift = fp_add(xm, fp_mul(self.mont_a, fp_inv(2 % p, p), p), p);
        let inv_2bm = fp_inv(fp_mul(2 % p, bm, p), p);
        let vj = fp_sub(fp_mul(fp_mul(x_shift, fp_mul(uj, uj, p), p), inv_2bm, p), 1, p);
        (uj, vj)
    }

    /// Native Billet-Joye Jacobi Quartic group addition `(u1, v1) +_J (u2, v2)` on `v^2 = e u^4 + 2 d u^2 + 1`.
    pub fn jacobi_add(&self, p1: (u64, u64), p2: (u64, u64)) -> (u64, u64) {
        let p = self.p;
        let (u1, v1) = p1;
        let (u2, v2) = p2;
        let u1_2 = fp_mul(u1, u1, p);
        let u2_2 = fp_mul(u2, u2, p);
        let e_u12_u22 = fp_mul(self.jac_e, fp_mul(u1_2, u2_2, p), p);
        let den = fp_inv(fp_sub(1, e_u12_u22, p), p);
        let num_u = fp_add(fp_mul(u1, v2, p), fp_mul(u2, v1, p), p);
        let u3 = fp_mul(num_u, den, p);

        let u1u2 = fp_mul(u1, u2, p);
        let v1v2 = fp_mul(v1, v2, p);
        let term2 = fp_mul(
            fp_mul(2 % p, self.jac_e, p),
            fp_mul(u1u2, fp_add(u1_2, u2_2, p), p),
            p,
        );
        // Exact Billet-Joye (2003) unified addition formula on `v^2 = e u^4 + 2 d u^2 + 1`:
        // u3 = (u1 v2 + u2 v1) / (1 - e u1^2 u2^2)
        // v3 = ((1 + e u1^2 u2^2)(v1 v2 + 2 d u1 u2) + 2 e u1 u2 (u1^2 + u2^2)) / (1 - e u1^2 u2^2)^2 !
        let num_v = fp_add(
            fp_mul(
                fp_add(1, e_u12_u22, p),
                fp_add(v1v2, fp_mul(fp_mul(2 % p, self.jac_d, p), u1u2, p), p),
                p,
            ),
            term2,
            p,
        );
        let v3 = fp_mul(num_v, fp_mul(den, den, p), p);
        (u3, v3)
    }

    /// Map Weierstrass point `P` to Hesse inflection coordinate `(z_H, T_0)`.
    pub fn to_hesse_inflection(&self, pt: EcPoint) -> (u64, u64) {
        let p = self.p;
        let inv_a3 = fp_inv(self.hesse_a3, p);
        let z_big = fp_sub(pt.x, self.hesse_c2, p);
        let zh = fp_mul(z_big, inv_a3, p);
        let t0 = fp_mul(pt.y, inv_a3, p);
        (zh, t0)
    }
}
