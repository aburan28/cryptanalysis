//! Exact prime-field arithmetic, elliptic-curve operations, univariate polynomial
//! algebra, Cantor-Zassenhaus root extraction, completely split degree-d ordinate
//! factor-base construction, and incremental mod-r linear algebra.

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub fr_mul: u64,
    pub fr_inv: u64,
    pub table_ops: u64,
}

impl OpCounter {
    pub fn ops30(self) -> u64 {
        self.fp_mul + self.fp_sqr + self.fr_mul + 30 * (self.fp_inv + self.fr_inv) + self.table_ops
    }

    pub fn add_assign(&mut self, other: Self) {
        self.fp_mul += other.fp_mul;
        self.fp_sqr += other.fp_sqr;
        self.fp_inv += other.fp_inv;
        self.fr_mul += other.fr_mul;
        self.fr_inv += other.fr_inv;
        self.table_ops += other.table_ops;
    }
}

#[derive(Clone, Copy, Debug)]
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
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_mul += 1;
    (a * b) % p
}

#[inline]
pub fn fp_sqr(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.fp_sqr += 1;
    (a * a) % p
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = (res * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    res
}

pub fn fp_inv(a: u64, p: u64, ops: &mut OpCounter) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    ops.fp_inv += 1;
    fp_pow_raw(a, p - 2, p)
}

pub fn fr_inv(a: u64, r: u64, ops: &mut OpCounter) -> u64 {
    debug_assert!(!a.is_multiple_of(r));
    ops.fr_inv += 1;
    fp_pow_raw(a, r - 2, r)
}

/// Montgomery batch inversion over `F_p` (`1` inversion + `3*(k-1)` multiplications for `k` nonzeros).
pub fn batch_inv(vals: &[u64], p: u64, out: &mut [u64], ops: &mut OpCounter) {
    debug_assert_eq!(vals.len(), out.len());
    let mut prefix = Vec::with_capacity(vals.len());
    let mut acc = 1u64;
    let mut nz_count = 0usize;
    for &v in vals {
        prefix.push(acc);
        if v != 0 {
            if nz_count > 0 {
                acc = fp_mul(acc, v, p, ops);
            } else {
                acc = v;
            }
            nz_count += 1;
        }
    }
    if nz_count == 0 {
        out.fill(0);
        return;
    }
    let mut inv_acc = fp_inv(acc, p, ops);
    let mut rem_nz = nz_count;
    for i in (0..vals.len()).rev() {
        let v = vals[i];
        if v == 0 {
            out[i] = 0;
        } else {
            rem_nz -= 1;
            if rem_nz > 0 {
                out[i] = fp_mul(inv_acc, prefix[i], p, ops);
                inv_acc = fp_mul(inv_acc, v, p, ops);
            } else {
                out[i] = inv_acc;
            }
        }
    }
}

/// Tonelli-Shanks square root over `F_p` (unpriced fixture helper for curve point pool setup).
pub fn fp_sqrt_raw(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_pow_raw(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let y = fp_pow_raw(a, (p + 1) / 4, p);
        return Some(y.min(p - y));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(a, q, p);
    let mut r = fp_pow_raw(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = (t * t) % p;
        while tmp != 1 {
            tmp = (tmp * tmp) % p;
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = (b * b) % p;
        t = (((t * b) % p) * b) % p;
        r = (r * b) % p;
    }
    Some(r.min(p - r))
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct AffinePoint {
    pub x: u64,
    pub y: u64,
}

#[derive(Clone, Debug)]
pub struct CurveConfig {
    pub id: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub g: AffinePoint,
    pub dp_bits: u32,
}

impl CurveConfig {
    pub fn on_curve(&self, pt: AffinePoint) -> bool {
        let p = self.p;
        let lhs = (pt.y * pt.y) % p;
        let x2 = (pt.x * pt.x) % p;
        let x3 = (x2 * pt.x) % p;
        let rhs = (x3 + (self.a * pt.x) % p + self.b) % p;
        lhs == rhs
    }

    pub fn add(
        &self,
        p1: Option<AffinePoint>,
        p2: Option<AffinePoint>,
        ops: &mut OpCounter,
    ) -> Option<AffinePoint> {
        let Some(pt1) = p1 else { return p2 };
        let Some(pt2) = p2 else { return p1 };
        let p = self.p;
        let lam = if pt1.x == pt2.x {
            if fp_add(pt1.y, pt2.y, p) == 0 {
                return None;
            }
            let x1_sq = fp_sqr(pt1.x, p, ops);
            let three_x2 = fp_add(fp_add(x1_sq, x1_sq, p), x1_sq, p);
            let num = fp_add(three_x2, self.a, p);
            let den = fp_inv(fp_add(pt1.y, pt1.y, p), p, ops);
            fp_mul(num, den, p, ops)
        } else {
            let num = fp_sub(pt2.y, pt1.y, p);
            let den = fp_inv(fp_sub(pt2.x, pt1.x, p), p, ops);
            fp_mul(num, den, p, ops)
        };
        let lam_sq = fp_sqr(lam, p, ops);
        let x3 = fp_sub(fp_sub(lam_sq, pt1.x, p), pt2.x, p);
        let y3 = fp_sub(fp_mul(lam, fp_sub(pt1.x, x3, p), p, ops), pt1.y, p);
        Some(AffinePoint { x: x3, y: y3 })
    }

    pub fn neg(&self, pt: Option<AffinePoint>) -> Option<AffinePoint> {
        pt.map(|q| AffinePoint {
            x: q.x,
            y: fp_neg(q.y, self.p),
        })
    }

    pub fn scalar_mul(
        &self,
        mut base: Option<AffinePoint>,
        mut k: u64,
        ops: &mut OpCounter,
    ) -> Option<AffinePoint> {
        let mut acc = None;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    pub fn scalar_mul_raw(&self, base: AffinePoint, k: u64) -> Option<AffinePoint> {
        let mut dummy = OpCounter::default();
        self.scalar_mul(Some(base), k, &mut dummy)
    }

    /// Enumerate distinct non-2-torsion curve abscissa pairs `(x, y_pos)` once per curve fixture.
    pub fn non_two_torsion_pool(&self) -> Vec<AffinePoint> {
        let p = self.p;
        let mut pool = Vec::with_capacity((p as usize) / 2 + 4);
        for x in 0..p {
            let rhs = ((((x * x) % p) * x) % p + (self.a * x) % p + self.b) % p;
            if let Some(y) = fp_sqrt_raw(rhs, p) {
                if y != 0 {
                    pool.push(AffinePoint { x, y });
                }
            }
        }
        pool
    }
}

/* ==========================================================================
   Univariate F_p[X] Algebra & Operational Cantor-Zassenhaus Root Extraction
   ========================================================================== */

pub fn poly_trim(v: &mut Vec<u64>) {
    while v.len() > 1 && *v.last().unwrap_or(&1) == 0 {
        v.pop();
    }
    if v.is_empty() {
        v.push(0);
    }
}

pub fn poly_eval(poly: &[u64], x: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = fp_add(fp_mul(acc, x, p, ops), c, p);
    }
    acc
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if (a.len() == 1 && a[0] == 0) || (b.len() == 1 && b[0] == 0) {
        return vec![0];
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai != 0 {
            for (j, &bj) in b.iter().enumerate() {
                if bj != 0 {
                    let prod = fp_mul(ai, bj, p, ops);
                    out[i + j] = fp_add(out[i + j], prod, p);
                }
            }
        }
    }
    poly_trim(&mut out);
    out
}

pub fn poly_divmod(a: &[u64], b: &[u64], p: u64, ops: &mut OpCounter) -> (Vec<u64>, Vec<u64>) {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut bv = b.to_vec();
    poly_trim(&mut bv);
    debug_assert!(!(bv.len() == 1 && bv[0] == 0));
    if r.len() < bv.len() || (r.len() == 1 && r[0] == 0) {
        return (vec![0], r);
    }
    let lead_b = *bv.last().unwrap();
    let inv_b = if lead_b == 1 { 1 } else { fp_inv(lead_b, p, ops) };
    let mut q = vec![0u64; r.len() - bv.len() + 1];
    while r.len() >= bv.len() && !(r.len() == 1 && r[0] == 0) {
        let shift = r.len() - bv.len();
        let top = *r.last().unwrap();
        let coef = if inv_b == 1 {
            top
        } else {
            fp_mul(top, inv_b, p, ops)
        };
        q[shift] = coef;
        for (i, &bi) in bv.iter().enumerate() {
            if bi != 0 {
                let sub = fp_mul(coef, bi, p, ops);
                r[shift + i] = fp_sub(r[shift + i], sub, p);
            }
        }
        poly_trim(&mut r);
    }
    poly_trim(&mut q);
    (q, r)
}

pub fn poly_make_monic(mut a: Vec<u64>, p: u64, ops: &mut OpCounter) -> Vec<u64> {
    poly_trim(&mut a);
    let lead = *a.last().unwrap();
    if lead != 0 && lead != 1 {
        let inv = fp_inv(lead, p, ops);
        for c in &mut a {
            if *c != 0 {
                *c = fp_mul(*c, inv, p, ops);
            }
        }
    }
    a
}

pub fn poly_gcd(mut a: Vec<u64>, mut b: Vec<u64>, p: u64, ops: &mut OpCounter) -> Vec<u64> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !(b.len() == 1 && b[0] == 0) {
        let (_, r) = poly_divmod(&a, &b, p, ops);
        a = b;
        b = r;
    }
    poly_make_monic(a, p, ops)
}

pub fn poly_powmod(
    base: &[u64],
    mut exp: u64,
    modulus: &[u64],
    p: u64,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let mut res = vec![1u64];
    let mut b = poly_divmod(base, modulus, p, ops).1;
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&res, &b, p, ops);
            res = poly_divmod(&prod, modulus, p, ops).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(&b, &b, p, ops);
            b = poly_divmod(&sq, modulus, p, ops).1;
        }
    }
    res
}

pub fn poly_deriv(a: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    if a.len() <= 1 {
        return vec![0];
    }
    let mut out = vec![0u64; a.len() - 1];
    for (i, &c) in a.iter().enumerate().skip(1) {
        if c != 0 {
            out[i - 1] = fp_mul(c, (i as u64) % p, p, ops);
        }
    }
    poly_trim(&mut out);
    out
}

/// Extract ALL distinct `F_p`-rational roots of an arbitrary nonzero polynomial `poly` in
/// `O(deg^2 log p)` field operations via `gcd(X^p - X, poly)` + Cantor-Zassenhaus equal-degree
/// splitting (zero `O(p)` coordinate-cube search!).
pub fn cz_extract_fp_roots(
    poly: &[u64],
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
) -> Vec<u64> {
    let f = poly_make_monic(poly.to_vec(), p, ops);
    let deg = f.len() - 1;
    if deg == 0 {
        return Vec::new();
    }
    if deg == 1 {
        return vec![fp_neg(f[0], p)];
    }
    // Project onto distinct F_p-rational roots: g(X) = gcd(X^p - X mod f(X), f(X))
    let mut xp = poly_powmod(&[0, 1], p, &f, p, ops);
    if xp.len() < 2 {
        xp.resize(2, 0);
    }
    xp[1] = fp_sub(xp[1], 1, p);
    poly_trim(&mut xp);
    let g = poly_gcd(f, xp, p, ops);
    let mut roots = Vec::with_capacity(g.len() - 1);
    cz_split_squarefree_split_poly(g, p, rng, ops, &mut roots);
    roots.sort_unstable();
    roots.dedup();
    roots
}

/// Recursively split a monic squarefree polynomial `g` known to split completely over `F_p`.
pub fn cz_split_squarefree_split_poly(
    g: Vec<u64>,
    p: u64,
    rng: &mut SplitMix64,
    ops: &mut OpCounter,
    roots: &mut Vec<u64>,
) {
    let deg = g.len() - 1;
    if deg == 0 {
        return;
    }
    if deg == 1 {
        roots.push(fp_neg(g[0], p));
        return;
    }
    if deg == 2 {
        // Direct quadratic formula over odd prime F_p: X^2 + b1*X + b0 = 0
        let b1 = g[1];
        let b0 = g[0];
        let inv2 = p.div_ceil(2);
        let half_b1 = fp_mul(b1, inv2, p, ops);
        let disc = fp_sub(fp_sqr(half_b1, p, ops), b0, p);
        // Priced Tonelli-Shanks / Legendre check via fp_sqrt_priced
        if let Some(s) = fp_sqrt_priced(disc, p, ops) {
            let r1 = fp_sub(s, half_b1, p);
            let r2 = fp_sub(fp_neg(s, p), half_b1, p);
            roots.push(r1);
            if r2 != r1 {
                roots.push(r2);
            }
            return;
        }
    }
    // Equal-degree Cantor-Zassenhaus: gcd((X + c)^((p-1)/2) - 1, g(X))
    let mut shift = rng.next_u64() % p;
    loop {
        if g[0] == 0 {
            roots.push(0);
            let (q0, _) = poly_divmod(&g, &[0, 1], p, ops);
            cz_split_squarefree_split_poly(q0, p, rng, ops, roots);
            return;
        }
        let lin = [shift, 1u64];
        let mut h = poly_powmod(&lin, (p - 1) / 2, &g, p, ops);
        h[0] = fp_sub(h[0], 1, p);
        poly_trim(&mut h);
        let factor = poly_gcd(g.clone(), h, p, ops);
        let df = factor.len() - 1;
        if df > 0 && df < deg {
            let (cofac, _) = poly_divmod(&g, &factor, p, ops);
            cz_split_squarefree_split_poly(factor, p, rng, ops, roots);
            cz_split_squarefree_split_poly(cofac, p, rng, ops, roots);
            return;
        }
        shift = (shift + 1 + (rng.next_u64() % (p - 1))) % p;
    }
}

pub fn fp_pow_priced(mut base: u64, mut exp: u64, p: u64, ops: &mut OpCounter) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p, ops);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_sqr(base, p, ops);
        }
    }
    res
}

pub fn fp_sqrt_priced(a: u64, p: u64, ops: &mut OpCounter) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_pow_priced(a, (p - 1) / 2, p, ops) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_priced(a, (p + 1) / 4, p, ops));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_priced(z, (p - 1) / 2, p, ops) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_priced(z, q, p, ops);
    let mut t = fp_pow_priced(a, q, p, ops);
    let mut r = fp_pow_priced(a, q.div_ceil(2), p, ops);
    while t != 1 {
        let mut i = 1u32;
        let mut tmp = fp_sqr(t, p, ops);
        while tmp != 1 {
            tmp = fp_sqr(tmp, p, ops);
            i += 1;
        }
        let mut b = c;
        for _ in 0..(m - i - 1) {
            b = fp_sqr(b, p, ops);
        }
        m = i;
        c = fp_sqr(b, p, ops);
        t = fp_mul(t, c, p, ops);
        r = fp_mul(r, b, p, ops);
    }
    Some(r)
}

/* ==========================================================================
   Completely Split Degree-d Ordinate Factor Base Construction
   ========================================================================== */

#[derive(Clone, Debug)]
pub struct SplitGraphBase {
    pub d: usize,
    pub h_poly: Vec<u64>,      // degree d: h(x) = sum_{k=0}^d h_poly[k] x^k
    pub v_abscissae: Vec<u64>, // sorted |V| = 2d distinct abscissae
    pub h_vals: Vec<u64>,      // h(v_i) != 0 for each v_i in v_abscissae
    pub fv_poly: Vec<u64>,     // monic degree 2d: prod_{v in V} (T - v)
    pub attempts: u64,
}

impl SplitGraphBase {
    pub fn construct(
        curve: &CurveConfig,
        pool: &[AffinePoint],
        d: usize,
        rng: &mut SplitMix64,
        cz_rng: &mut SplitMix64,
        ops: &mut OpCounter,
    ) -> Self {
        let p = curve.p;
        assert!(pool.len() >= 2 * d, "curve pool too small for 2d abscissae");
        let mut idx_pool: Vec<usize> = (0..pool.len()).collect();
        let mut attempts = 0u64;

        loop {
            attempts += 1;
            for i in 0..(d + 1) {
                let j = i + ((rng.next_u64() as usize) % (idx_pool.len() - i));
                idx_pool.swap(i, j);
            }
            let mut xs = Vec::with_capacity(d + 1);
            let mut ys = Vec::with_capacity(d + 1);
            for &idx in &idx_pool[..(d + 1)] {
                let pt = pool[idx];
                xs.push(pt.x);
                let y = if rng.next_u64() & 1 == 0 {
                    pt.y
                } else {
                    fp_neg(pt.y, p)
                };
                ys.push(y);
            }

            let h = newton_interp_priced(&xs, &ys, p, ops);
            if h.len() != d + 1 || h[d] == 0 {
                continue;
            }

            // Form H(x)^2 - (x^3 + a*x + b) of exact degree 2*d
            let mut h2 = poly_mul(&h, &h, p, ops);
            if h2.len() < 4 {
                h2.resize(4, 0);
            }
            h2[0] = fp_sub(h2[0], curve.b, p);
            h2[1] = fp_sub(h2[1], curve.a, p);
            h2[3] = fp_sub(h2[3], 1, p);
            poly_trim(&mut h2);

            // Synthetic Horner division by known roots xs[0..d+1] -> residual q(x) of degree d - 1
            let mut q = h2;
            for &xk in &xs {
                let mut next_q = vec![0u64; q.len() - 1];
                let mut carry = 0u64;
                for idx in (1..q.len()).rev() {
                    let prod = if carry == 0 {
                        0
                    } else {
                        fp_mul(carry, xk, p, ops)
                    };
                    carry = fp_add(q[idx], prod, p);
                    next_q[idx - 1] = carry;
                }
                q = next_q;
            }
            let q_monic = poly_make_monic(q, p, ops);
            if q_monic.len() != d {
                continue;
            }

            // Check squarefree + complete F_p splitting: X^p == X (mod q) and gcd(q, q') == 1
            let xp = poly_powmod(&[0, 1], p, &q_monic, p, ops);
            if xp.len() != 2 || xp[0] != 0 || xp[1] != 1 {
                continue;
            }
            let dq = poly_deriv(&q_monic, p, ops);
            let g_sq = poly_gcd(q_monic.clone(), dq, p, ops);
            if g_sq.len() != 1 {
                continue;
            }

            // Extract the d - 1 remaining F_p roots via operational Cantor-Zassenhaus!
            let mut extra = Vec::with_capacity(d - 1);
            cz_split_squarefree_split_poly(q_monic, p, cz_rng, ops, &mut extra);
            if extra.len() != d - 1 {
                continue;
            }

            // Verify disjointness from xs and non-2-torsion h(v) != 0
            if extra.iter().any(|rv| xs.contains(rv)) {
                continue;
            }
            let mut v_all = xs;
            v_all.extend(extra);
            v_all.sort_unstable();
            v_all.dedup();
            if v_all.len() != 2 * d {
                continue;
            }

            let mut h_vals = Vec::with_capacity(2 * d);
            let mut all_nz = true;
            for &v in &v_all {
                let hv = poly_eval(&h, v, p, ops);
                if hv == 0 || !curve.on_curve(AffinePoint { x: v, y: hv }) {
                    all_nz = false;
                    break;
                }
                h_vals.push(hv);
            }
            if !all_nz {
                continue;
            }

            // Build monic F_V(T) = prod_{v in V} (T - v)
            let mut fv = vec![1u64];
            for &v in &v_all {
                let lin = [fp_neg(v, p), 1u64];
                fv = poly_mul(&fv, &lin, p, ops);
            }

            return Self {
                d,
                h_poly: h,
                v_abscissae: v_all,
                h_vals,
                fv_poly: fv,
                attempts,
            };
        }
    }

    #[inline]
    pub fn col_of_x(&self, x: u64) -> Option<usize> {
        self.v_abscissae.binary_search(&x).ok()
    }
}

fn newton_interp_priced(xs: &[u64], ys: &[u64], p: u64, ops: &mut OpCounter) -> Vec<u64> {
    let k = xs.len();
    let mut dd = ys.to_vec();
    let mut dens = Vec::with_capacity(k);
    let mut invs = Vec::with_capacity(k);
    for j in 1..k {
        dens.clear();
        for i in j..k {
            dens.push(fp_sub(xs[i], xs[i - j], p));
        }
        invs.resize(dens.len(), 0);
        batch_inv(&dens, p, &mut invs, ops);
        for (offset, i) in (j..k).enumerate().rev() {
            let num = fp_sub(dd[i], dd[i - 1], p);
            dd[i] = fp_mul(num, invs[offset], p, ops);
        }
    }
    let mut poly = vec![dd[k - 1]];
    for i in (0..(k - 1)).rev() {
        let mut next = vec![0u64; poly.len() + 1];
        let neg_x = fp_neg(xs[i], p);
        for (idx, &c) in poly.iter().enumerate() {
            if c != 0 {
                let prod = fp_mul(c, neg_x, p, ops);
                next[idx] = fp_add(next[idx], prod, p);
                next[idx + 1] = fp_add(next[idx + 1], c, p);
            }
        }
        next[0] = fp_add(next[0], dd[i], p);
        poly = next;
    }
    poly_trim(&mut poly);
    poly
}

/* ==========================================================================
   Incremental Exact Mod-r Echelon Linear Solver
   ========================================================================== */

pub struct ModEchelon {
    pub fb_cols: usize,
    pub m_vars: usize, // fb_cols + 1 (last variable column is log_G(Q))
    pub r_mod: u64,
    pivots: Vec<Option<Vec<u64>>>,
    pub rank: usize,
}

impl ModEchelon {
    pub fn new_with_principal_divisor(fb_cols: usize, r_mod: u64, ops: &mut OpCounter) -> Self {
        let m_vars = fb_cols + 1;
        let mut ech = Self {
            fb_cols,
            m_vars,
            r_mod,
            pivots: vec![None; m_vars],
            rank: 0,
        };
        // Free exact principal-divisor relation of div(y - h(x)): sum_{i=0}^{2d-1} (v_i, h(v_i)) = O
        let mut div_row = vec![1u64; m_vars + 1];
        div_row[fb_cols] = 0;
        div_row[m_vars] = 0;
        ech.insert_row(div_row, ops);
        ech
    }

    /// Insert relation `sum_i c_i L_i - b_k * x_Q = a_k (mod r)`.
    #[allow(clippy::too_many_arguments)]
    pub fn insert_two_term_relation(
        &mut self,
        col1: usize,
        sign1: i64,
        col2: usize,
        sign2: i64,
        ak: u64,
        bk: u64,
        ops: &mut OpCounter,
    ) -> bool {
        let r = self.r_mod;
        let mut row = vec![0u64; self.m_vars + 1];
        let add_signed = |cur: u64, s: i64| -> u64 {
            if s >= 0 {
                (cur + (s as u64)) % r
            } else {
                let mag = ((-s) as u64) % r;
                (cur + r - mag) % r
            }
        };
        row[col1] = add_signed(row[col1], sign1);
        row[col2] = add_signed(row[col2], sign2);
        row[self.fb_cols] = if bk.is_multiple_of(r) { 0 } else { r - (bk % r) };
        row[self.m_vars] = ak % r;
        self.insert_row(row, ops)
    }

    pub fn insert_row(&mut self, mut row: Vec<u64>, ops: &mut OpCounter) -> bool {
        let r = self.r_mod;
        let ncols = self.m_vars + 1;
        for col in 0..self.m_vars {
            let lead = row[col];
            if lead == 0 {
                continue;
            }
            if let Some(ref prow) = self.pivots[col] {
                row[col] = 0;
                for c in (col + 1)..ncols {
                    let pv = prow[c];
                    if pv != 0 {
                        ops.fr_mul += 1;
                        let sub = (lead * pv) % r;
                        row[c] = if row[c] >= sub {
                            row[c] - sub
                        } else {
                            row[c] + r - sub
                        };
                    }
                }
            } else {
                if lead != 1 {
                    let inv = fr_inv(lead, r, ops);
                    row[col] = 1;
                    for val in row.iter_mut().take(ncols).skip(col + 1) {
                        if *val != 0 {
                            ops.fr_mul += 1;
                            *val = (*val * inv) % r;
                        }
                    }
                }
                for prev in 0..col {
                    if let Some(ref mut urow) = self.pivots[prev] {
                        let f = urow[col];
                        if f != 0 {
                            urow[col] = 0;
                            for c in (col + 1)..ncols {
                                if row[c] != 0 {
                                    ops.fr_mul += 1;
                                    let sub = (f * row[c]) % r;
                                    urow[c] = if urow[c] >= sub {
                                        urow[c] - sub
                                    } else {
                                        urow[c] + r - sub
                                    };
                                }
                            }
                        }
                    }
                }
                self.pivots[col] = Some(row);
                self.rank += 1;
                return true;
            }
        }
        false
    }

    pub fn recovered_target_log(&self) -> Option<u64> {
        if self.rank < self.m_vars {
            return None;
        }
        self.pivots[self.fb_cols]
            .as_ref()
            .map(|prow| prow[self.m_vars] % self.r_mod)
    }
}
