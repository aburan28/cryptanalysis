//! Exact finite-field (`F_p`, `F_{q^3}`), polynomial (`F_p[x]`), elliptic-curve (`E(F_p)`),
//! deterministic PRNG (`SplitMix64`), and primality primitives.

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounters {
    pub fmul: u64,
    pub finv: u64,
}

impl FieldCounters {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
    pub fn add_assign(&mut self, other: &FieldCounters) {
        self.fmul += other.fmul;
        self.finv += other.finv;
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    pub fn next_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ctr: &mut FieldCounters) -> u64 {
    ctr.fmul += 1;
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64, ctr: &mut FieldCounters) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul(res, base, p, ctr);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul(base, base, p, ctr);
        }
    }
    res
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut res = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            res = fp_mul_raw(res, base, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_mul_raw(base, base, p);
        }
    }
    res
}

pub fn fp_inv(a: u64, p: u64, ctr: &mut FieldCounters) -> u64 {
    ctr.finv += 1;
    fp_inv_raw(a, p)
}

pub fn fp_inv_raw(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "division by zero mod {p}");
    let mut t = 0i128;
    let mut new_t = 1i128;
    let mut r = i128::from(p);
    let mut new_r = i128::from(a % p);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    assert_eq!(r, 1, "element not invertible mod {p}");
    if t < 0 {
        t += i128::from(p);
    }
    t as u64
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d & 1 == 0 {
        d >>= 1;
        s += 1;
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = fp_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = fp_mul_raw(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

pub fn legendre_raw(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    if fp_pow_raw(a, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

pub fn fp_sqrt(a: u64, p: u64, ctr: &mut FieldCounters) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if fp_pow(a, (p - 1) / 2, p, ctr) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(a, (p + 1) / 4, p, ctr));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q & 1 == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while fp_pow_raw(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p, ctr);
    let mut t = fp_pow(a, q, p, ctr);
    let mut r = fp_pow(a, q.div_ceil(2), p, ctr);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = fp_mul(t, t, p, ctr);
        while tt != 1 {
            tt = fp_mul(tt, tt, p, ctr);
            i += 1;
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p, ctr);
        let b2 = fp_mul(b, b, p, ctr);
        m = i;
        c = b2;
        t = fp_mul(t, b2, p, ctr);
        r = fp_mul(r, b, p, ctr);
    }
    Some(r)
}

pub fn fp_sqrt_raw(a: u64, p: u64) -> Option<u64> {
    let mut dummy = FieldCounters::default();
    fp_sqrt(a, p, &mut dummy)
}

// ---------------------------------------------------------------------------
// Univariate polynomials over F_p (lowest-degree-first, no trailing zeros)
// ---------------------------------------------------------------------------

pub type PolyFp = Vec<u64>;

pub fn poly_strip(mut a: PolyFp) -> PolyFp {
    while matches!(a.last(), Some(&0)) {
        a.pop();
    }
    a
}

pub fn poly_deg(a: &[u64]) -> isize {
    a.len() as isize - 1
}

pub fn poly_add(a: &[u64], b: &[u64], p: u64) -> PolyFp {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = fp_add(av, bv, p);
    }
    poly_strip(out)
}

pub fn poly_sub(a: &[u64], b: &[u64], p: u64) -> PolyFp {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = if i < a.len() { a[i] } else { 0 };
        let bv = if i < b.len() { b[i] } else { 0 };
        *slot = fp_sub(av, bv, p);
    }
    poly_strip(out)
}

pub fn poly_neg(a: &[u64], p: u64) -> PolyFp {
    poly_strip(a.iter().map(|&c| fp_neg(c, p)).collect())
}

pub fn poly_mul(a: &[u64], b: &[u64], p: u64, ctr: &mut FieldCounters) -> PolyFp {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &av) in a.iter().enumerate() {
        if av == 0 {
            continue;
        }
        for (j, &bv) in b.iter().enumerate() {
            if bv == 0 {
                continue;
            }
            let prod = fp_mul(av, bv, p, ctr);
            out[i + j] = fp_add(out[i + j], prod, p);
        }
    }
    poly_strip(out)
}

pub fn poly_divmod(
    a: &[u64],
    b: &[u64],
    p: u64,
    ctr: &mut FieldCounters,
) -> (PolyFp, PolyFp) {
    assert!(!b.is_empty(), "polynomial division by zero");
    if a.len() < b.len() {
        return (Vec::new(), a.to_vec());
    }
    let mut rem = a.to_vec();
    let deg_q = a.len() - b.len();
    let mut q = vec![0u64; deg_q + 1];
    let lc_b = *b.last().unwrap();
    let inv_lc = if lc_b == 1 { 1 } else { fp_inv(lc_b, p, ctr) };
    for k in (0..=deg_q).rev() {
        let lead = rem[k + b.len() - 1];
        if lead == 0 {
            continue;
        }
        let c = if inv_lc == 1 {
            lead
        } else {
            fp_mul(lead, inv_lc, p, ctr)
        };
        q[k] = c;
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            let sub = fp_mul(c, bj, p, ctr);
            rem[k + j] = fp_sub(rem[k + j], sub, p);
        }
    }
    (poly_strip(q), poly_strip(rem))
}

pub fn poly_monic(a: &[u64], p: u64, ctr: &mut FieldCounters) -> PolyFp {
    let a = poly_strip(a.to_vec());
    if a.is_empty() {
        return a;
    }
    let lc = *a.last().unwrap();
    if lc == 1 {
        return a;
    }
    let il = fp_inv(lc, p, ctr);
    a.into_iter().map(|c| fp_mul(c, il, p, ctr)).collect()
}

pub fn poly_xgcd(
    a: &[u64],
    b: &[u64],
    p: u64,
    ctr: &mut FieldCounters,
) -> (PolyFp, PolyFp, PolyFp) {
    let mut r0 = poly_strip(a.to_vec());
    let mut r1 = poly_strip(b.to_vec());
    let mut s0 = vec![1u64];
    let mut s1 = Vec::new();
    let mut t0 = Vec::new();
    let mut t1 = vec![1u64];
    while !r1.is_empty() {
        let (q, r2) = poly_divmod(&r0, &r1, p, ctr);
        let qs1 = poly_mul(&q, &s1, p, ctr);
        let qt1 = poly_mul(&q, &t1, p, ctr);
        let s2 = poly_sub(&s0, &qs1, p);
        let t2 = poly_sub(&t0, &qt1, p);
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    if let Some(&lc) = r0.last() {
        if lc != 1 {
            let il = fp_inv(lc, p, ctr);
            for x in &mut r0 {
                *x = fp_mul(*x, il, p, ctr);
            }
            for x in &mut s0 {
                *x = fp_mul(*x, il, p, ctr);
            }
            for x in &mut t0 {
                *x = fp_mul(*x, il, p, ctr);
            }
        }
    }
    (poly_strip(r0), poly_strip(s0), poly_strip(t0))
}

pub fn poly_gcd(a: &[u64], b: &[u64], p: u64, ctr: &mut FieldCounters) -> PolyFp {
    let mut r0 = poly_strip(a.to_vec());
    let mut r1 = poly_strip(b.to_vec());
    while !r1.is_empty() {
        let (_, r2) = poly_divmod(&r0, &r1, p, ctr);
        r0 = r1;
        r1 = r2;
    }
    poly_monic(&r0, p, ctr)
}

pub fn poly_deriv(a: &[u64], p: u64) -> PolyFp {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut out = Vec::with_capacity(a.len() - 1);
    for (i, &c) in a.iter().enumerate().skip(1) {
        out.push(fp_mul_raw(c, (i as u64) % p, p));
    }
    poly_strip(out)
}

pub fn poly_is_squarefree(a: &[u64], p: u64) -> bool {
    let a = poly_strip(a.to_vec());
    if a.len() <= 1 {
        return false;
    }
    let da = poly_deriv(&a, p);
    if da.is_empty() {
        return false;
    }
    let mut ctr = FieldCounters::default();
    poly_gcd(&a, &da, p, &mut ctr).len() == 1
}

pub fn poly_eval(a: &[u64], x: u64, p: u64, ctr: &mut FieldCounters) -> u64 {
    let mut acc = 0u64;
    for &c in a.iter().rev() {
        acc = fp_mul(acc, x, p, ctr);
        acc = fp_add(acc, c, p);
    }
    acc
}

pub fn poly_pow_mod(
    base: &[u64],
    mut exp: u64,
    modulus: &[u64],
    p: u64,
    ctr: &mut FieldCounters,
) -> PolyFp {
    let mut res = vec![1u64];
    let mut b = poly_divmod(base, modulus, p, ctr).1;
    while exp > 0 {
        if exp & 1 == 1 {
            let prod = poly_mul(&res, &b, p, ctr);
            res = poly_divmod(&prod, modulus, p, ctr).1;
        }
        exp >>= 1;
        if exp > 0 {
            let sq = poly_mul(&b, &b, p, ctr);
            b = poly_divmod(&sq, modulus, p, ctr).1;
        }
    }
    res
}

/// Returns `Some(roots)` (with multiplicity) iff monic polynomial `u` (`deg <= 3`)
/// splits completely into linear factors over `F_p`.
pub fn poly_split_linear_roots(
    u: &[u64],
    p: u64,
    ctr: &mut FieldCounters,
    rng: &mut SplitMix64,
) -> Option<Vec<u64>> {
    let d = poly_deg(u);
    if d <= 0 {
        return Some(Vec::new());
    }
    if d == 1 {
        return Some(vec![fp_neg(u[0], p)]);
    }
    if d == 2 {
        let u0 = u[0];
        let u1 = u[1];
        let u1_sq = fp_mul(u1, u1, p, ctr);
        let four_u0 = fp_mul(4 % p, u0, p, ctr);
        let disc = fp_sub(u1_sq, four_u0, p);
        let sd = fp_sqrt(disc, p, ctr)?;
        let inv2 = p.div_ceil(2);
        let r1 = fp_mul(fp_add(fp_neg(u1, p), sd, p), inv2, p, ctr);
        let r2 = fp_mul(fp_sub(fp_neg(u1, p), sd, p), inv2, p, ctr);
        return Some(vec![r1, r2]);
    }
    // General deg >= 3: check x^p - x mod u == 0 first (splits completely iff every irreducible factor has deg 1,
    // handling repeated roots via gcd with derivative!).
    let mut roots = Vec::with_capacity(d as usize);
    let mut f = poly_monic(u, p, ctr);
    // Repeatedly strip squarefree part or split using Cantor-Zassenhaus
    let mut stack = vec![f];
    while let Some(cur) = stack.pop() {
        let dc = poly_deg(&cur);
        if dc <= 0 {
            continue;
        }
        if dc == 1 {
            roots.push(fp_neg(cur[0], p));
            continue;
        }
        if dc == 2 {
            let mut r2 = poly_split_linear_roots(&cur, p, ctr, rng)?;
            roots.append(&mut r2);
            continue;
        }
        // Check repeated factors via gcd(cur, cur')
        let dcur = poly_deriv(&cur, p);
        if !dcur.is_empty() {
            let g = poly_gcd(&cur, &dcur, p, ctr);
            if poly_deg(&g) >= 1 {
                let (q_part, _) = poly_divmod(&cur, &g, p, ctr);
                stack.push(poly_monic(&g, p, ctr));
                stack.push(poly_monic(&q_part, p, ctr));
                continue;
            }
        }
        // cur is squarefree of deg >= 3: check x^p == x mod cur
        let xp = poly_pow_mod(&[0, 1], p, &cur, p, ctr);
        let x_poly = vec![0u64, 1u64];
        let diff = poly_sub(&xp, &x_poly, p);
        if !diff.is_empty() {
            return None;
        }
        // Split squarefree completely-splitting cur via Cantor-Zassenhaus
        let mut split_ok = false;
        for _ in 0..64 {
            let a = rng.next_range(p);
            let shifted = vec![a, 1u64];
            let pow_half = poly_pow_mod(&shifted, (p - 1) / 2, &cur, p, ctr);
            let minus_one = poly_sub(&pow_half, &[1u64], p);
            let g = poly_gcd(&cur, &minus_one, p, ctr);
            let dg = poly_deg(&g);
            if dg >= 1 && dg < dc {
                let (q_part, _) = poly_divmod(&cur, &g, p, ctr);
                stack.push(poly_monic(&g, p, ctr));
                stack.push(poly_monic(&q_part, p, ctr));
                split_ok = true;
                break;
            }
        }
        if !split_ok {
            return None;
        }
    }
    f = poly_strip(vec![1]);
    let _ = f;
    if roots.len() == d as usize {
        Some(roots)
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// Short Weierstrass Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl EcFp {
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = fp_mul_raw(y, y, self.p);
                let x2 = fp_mul_raw(x, x, self.p);
                let x3 = fp_mul_raw(x2, x, self.p);
                let ax = fp_mul_raw(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => EcPoint::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint, ctr: &mut FieldCounters) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) | (q, EcPoint::Inf) => q,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return EcPoint::Inf;
                    }
                    let x1_sq = fp_mul(x1, x1, self.p, ctr);
                    let num = fp_add(
                        fp_add(x1_sq, fp_add(x1_sq, x1_sq, self.p), self.p),
                        self.a,
                        self.p,
                    );
                    let den = fp_add(y1, y1, self.p);
                    let inv_den = fp_inv(den, self.p, ctr);
                    let lam = fp_mul(num, inv_den, self.p, ctr);
                    let lam2 = fp_mul(lam, lam, self.p, ctr);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ctr), y1, self.p);
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_sub(x2, x1, self.p);
                    let inv_den = fp_inv(den, self.p, ctr);
                    let lam = fp_mul(num, inv_den, self.p, ctr);
                    let lam2 = fp_mul(lam, lam, self.p, ctr);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, self.p), self.p, ctr), y1, self.p);
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, pt: EcPoint, ctr: &mut FieldCounters) -> EcPoint {
        let mut res = EcPoint::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ctr);
            }
        }
        res
    }

    pub fn find_generator(&self) -> EcPoint {
        for x in 1..self.p {
            let x2 = fp_mul_raw(x, x, self.p);
            let rhs = fp_add(
                fp_add(fp_mul_raw(x2, x, self.p), fp_mul_raw(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = fp_sqrt_raw(rhs, self.p) {
                if y != 0 {
                    return EcPoint::Aff(x, y);
                }
            }
        }
        panic!("no affine point found on curve");
    }
}

/// Fast exact point count on `E: y^2 = x^3 + a x + b mod p` via quadratic-character table (`O(p)`).
pub fn count_points_weierstrass(p: u64, a: u64, b: u64) -> u64 {
    let mut is_sq = vec![-1i8; p as usize];
    is_sq[0] = 0;
    for y in 1..=((p - 1) / 2) {
        let sq = ((y * y) % p) as usize;
        is_sq[sq] = 1;
    }
    let mut cnt = 1i64;
    for x in 0..p {
        let x2 = (x * x) % p;
        let rhs = ((x2 * x + a * x + b) % p) as usize;
        cnt += 1 + i64::from(is_sq[rhs]);
    }
    cnt as u64
}

/// Fast exact point count on complementary bielliptic quotient `E_2: y^2 = b x^3 + a x^2 + 1 mod p`.
pub fn count_points_bielliptic_e2(p: u64, a: u64, b: u64) -> u64 {
    let mut is_sq = vec![-1i8; p as usize];
    is_sq[0] = 0;
    for y in 1..=((p - 1) / 2) {
        let sq = ((y * y) % p) as usize;
        is_sq[sq] = 1;
    }
    let mut cnt = 1i64;
    for x in 0..p {
        let x2 = (x * x) % p;
        let rhs = ((b * ((x2 * x) % p) + a * x2 + 1) % p) as usize;
        cnt += 1 + i64::from(is_sq[rhs]);
    }
    cnt as u64
}

/// J-invariant check (`j != 0, 1728` iff `a != 0 && b != 0`).
pub fn is_ordinary_generic_sw(p: u64, a: u64, b: u64) -> bool {
    if a.is_multiple_of(p) || b.is_multiple_of(p) {
        return false;
    }
    let a3 = fp_mul_raw(fp_mul_raw(a, a, p), a, p);
    let b2 = fp_mul_raw(b, b, p);
    let disc = fp_add(fp_mul_raw(4 % p, a3, p), fp_mul_raw(27 % p, b2, p), p);
    disc != 0
}

// ---------------------------------------------------------------------------
// Cubic extension field F_{q^3} = F_q[t] / (t^3 - c1*t - c0)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fq3(pub u64, pub u64, pub u64);

#[derive(Clone, Copy, Debug)]
pub struct Fq3Ctx {
    pub q: u64,
    pub c0: u64,
    pub c1: u64,
    pub t_frob: Fq3,
    pub t2_frob: Fq3,
}

impl Fq3Ctx {
    /// Deterministically finds an irreducible cubic `t^3 - c1*t - c0` over `F_q`
    /// and precomputes the exact linear Frobenius basis `t^q` and `t^{2q}`.
    pub fn new(q: u64) -> Self {
        for c1 in 0..q {
            for c0 in 1..q {
                let mut has_root = false;
                for x in 0..q {
                    let x3 = fp_mul_raw(fp_mul_raw(x, x, q), x, q);
                    let rhs = fp_add(fp_mul_raw(c1, x, q), c0, q);
                    if x3 == rhs {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    let mut ctx = Self {
                        q,
                        c0,
                        c1,
                        t_frob: Fq3(0, 1, 0),
                        t2_frob: Fq3(0, 0, 1),
                    };
                    let mut dummy = FieldCounters::default();
                    let tf = ctx.pow(Fq3(0, 1, 0), q, &mut dummy);
                    let t2f = ctx.mul(tf, tf, &mut dummy);
                    ctx.t_frob = tf;
                    ctx.t2_frob = t2f;
                    return ctx;
                }
            }
        }
        panic!("no irreducible cubic found over F_{q}");
    }

    pub fn zero(&self) -> Fq3 {
        Fq3(0, 0, 0)
    }
    pub fn one(&self) -> Fq3 {
        Fq3(1, 0, 0)
    }
    pub fn from_fq(&self, c: u64) -> Fq3 {
        Fq3(c % self.q, 0, 0)
    }
    pub fn is_zero(&self, a: Fq3) -> bool {
        a.0 == 0 && a.1 == 0 && a.2 == 0
    }
    pub fn is_in_fq(&self, a: Fq3) -> bool {
        a.1 == 0 && a.2 == 0
    }
    pub fn add(&self, a: Fq3, b: Fq3) -> Fq3 {
        Fq3(
            fp_add(a.0, b.0, self.q),
            fp_add(a.1, b.1, self.q),
            fp_add(a.2, b.2, self.q),
        )
    }
    pub fn sub(&self, a: Fq3, b: Fq3) -> Fq3 {
        Fq3(
            fp_sub(a.0, b.0, self.q),
            fp_sub(a.1, b.1, self.q),
            fp_sub(a.2, b.2, self.q),
        )
    }
    pub fn neg(&self, a: Fq3) -> Fq3 {
        Fq3(
            fp_neg(a.0, self.q),
            fp_neg(a.1, self.q),
            fp_neg(a.2, self.q),
        )
    }
    pub fn scale(&self, s: u64, a: Fq3, ctr: &mut FieldCounters) -> Fq3 {
        Fq3(
            fp_mul(s, a.0, self.q, ctr),
            fp_mul(s, a.1, self.q, ctr),
            fp_mul(s, a.2, self.q, ctr),
        )
    }
    pub fn mul(&self, a: Fq3, b: Fq3, ctr: &mut FieldCounters) -> Fq3 {
        let q = self.q;
        let d0 = fp_mul(a.0, b.0, q, ctr);
        let d1 = fp_add(fp_mul(a.0, b.1, q, ctr), fp_mul(a.1, b.0, q, ctr), q);
        let d2 = fp_add(
            fp_add(fp_mul(a.0, b.2, q, ctr), fp_mul(a.1, b.1, q, ctr), q),
            fp_mul(a.2, b.0, q, ctr),
            q,
        );
        let d3 = fp_add(fp_mul(a.1, b.2, q, ctr), fp_mul(a.2, b.1, q, ctr), q);
        let d4 = fp_mul(a.2, b.2, q, ctr);
        // Reduce t^4 = c1*t^2 + c0*t, t^3 = c1*t + c0
        let r2 = fp_add(d2, fp_mul(self.c1, d4, q, ctr), q);
        let r1 = fp_add(
            fp_add(d1, fp_mul(self.c0, d4, q, ctr), q),
            fp_mul(self.c1, d3, q, ctr),
            q,
        );
        let r0 = fp_add(d0, fp_mul(self.c0, d3, q, ctr), q);
        Fq3(r0, r1, r2)
    }
    pub fn pow(&self, mut base: Fq3, mut exp: u64, ctr: &mut FieldCounters) -> Fq3 {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base, ctr);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base, ctr);
            }
        }
        res
    }
    #[inline]
    pub fn frob(&self, a: Fq3, ctr: &mut FieldCounters) -> Fq3 {
        let q = self.q;
        let r0 = fp_add(
            a.0,
            fp_add(
                fp_mul(a.1, self.t_frob.0, q, ctr),
                fp_mul(a.2, self.t2_frob.0, q, ctr),
                q,
            ),
            q,
        );
        let r1 = fp_add(
            fp_mul(a.1, self.t_frob.1, q, ctr),
            fp_mul(a.2, self.t2_frob.1, q, ctr),
            q,
        );
        let r2 = fp_add(
            fp_mul(a.1, self.t_frob.2, q, ctr),
            fp_mul(a.2, self.t2_frob.2, q, ctr),
            q,
        );
        Fq3(r0, r1, r2)
    }
    pub fn norm(&self, a: Fq3, ctr: &mut FieldCounters) -> u64 {
        let af = self.frob(a, ctr);
        let af2 = self.frob(af, ctr);
        let n = self.mul(self.mul(a, af, ctr), af2, ctr);
        debug_assert!(self.is_in_fq(n));
        n.0
    }
    pub fn inv(&self, a: Fq3, ctr: &mut FieldCounters) -> Fq3 {
        assert!(!self.is_zero(a), "Fq3 division by zero");
        let af = self.frob(a, ctr);
        let af2 = self.frob(af, ctr);
        let adj = self.mul(af, af2, ctr);
        let nrm = self.mul(a, adj, ctr);
        debug_assert!(self.is_in_fq(nrm));
        let inv_n = fp_inv(nrm.0, self.q, ctr);
        self.scale(inv_n, adj, ctr)
    }
    pub fn is_square(&self, a: Fq3, ctr: &mut FieldCounters) -> i32 {
        if self.is_zero(a) {
            return 0;
        }
        let q3 = self.q * self.q * self.q;
        if self.pow(a, (q3 - 1) / 2, ctr) == self.one() {
            1
        } else {
            -1
        }
    }
    pub fn sqrt(&self, a: Fq3, ctr: &mut FieldCounters) -> Option<Fq3> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        let q3 = self.q * self.q * self.q;
        if self.pow(a, (q3 - 1) / 2, ctr) != self.one() {
            return None;
        }
        if q3 % 4 == 3 {
            return Some(self.pow(a, (q3 + 1) / 4, ctr));
        }
        let mut s = 0u32;
        let mut d = q3 - 1;
        while d & 1 == 0 {
            d >>= 1;
            s += 1;
        }
        // Find non-square z in F_{q^3}
        let mut z = Fq3(0, 1, 0);
        'search: for a2 in 0..self.q {
            for a1 in 0..self.q {
                for a0 in 0..self.q {
                    let cand = Fq3(a0, a1, a2);
                    if !self.is_zero(cand) && self.is_square(cand, ctr) == -1 {
                        z = cand;
                        break 'search;
                    }
                }
            }
        }
        let mut m = s;
        let mut c = self.pow(z, d, ctr);
        let mut t = self.pow(a, d, ctr);
        let mut r = self.pow(a, d.div_ceil(2), ctr);
        while t != self.one() {
            let mut i = 1u32;
            let mut tt = self.mul(t, t, ctr);
            while tt != self.one() {
                tt = self.mul(tt, tt, ctr);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1), ctr);
            let b2 = self.mul(b, b, ctr);
            m = i;
            c = b2;
            t = self.mul(t, b2, ctr);
            r = self.mul(r, b, ctr);
        }
        Some(r)
    }
}
