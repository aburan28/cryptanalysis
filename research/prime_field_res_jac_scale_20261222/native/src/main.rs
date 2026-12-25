#![forbid(unsafe_code)]

use std::collections::BTreeMap;
use std::env;
use std::fs;
use std::thread;
use std::time::Instant;

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Copy)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, bound: u32) -> u32 {
        debug_assert!(bound > 0);
        // Rejection-free enough for tiny bounds via Lemire's method
        let b = u64::from(bound);
        let threshold = b.wrapping_neg() % b;
        loop {
            let x = self.next_u64();
            if x >= threshold {
                return (x % b) as u32;
            }
        }
    }
}

/// Prime-field arithmetic F_p for small primes p <= 13.
fn fp_add(p: u32, a: u32, b: u32) -> u32 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

fn fp_sub(p: u32, a: u32, b: u32) -> u32 {
    if a >= b { a - b } else { a + p - b }
}

fn fp_pow(p: u32, mut base: u32, mut exp: u32) -> u32 {
    let mut acc = 1u32;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = (acc * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    acc
}

fn fp_inv(p: u32, a: u32) -> u32 {
    debug_assert!(a != 0);
    fp_pow(p, a, p - 2)
}

/// Polynomial helpers over F_p (coefficients low-to-high).
fn poly_trim(v: &mut Vec<u32>) {
    while v.last() == Some(&0) {
        v.pop();
    }
}

fn poly_mul(p: u32, a: &[u32], b: &[u32]) -> Vec<u32> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = (out[i + j] + ai * bj) % p;
        }
    }
    poly_trim(&mut out);
    out
}

fn poly_rem(p: u32, a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut m = b.to_vec();
    poly_trim(&mut m);
    assert!(!m.is_empty());
    let db = m.len() - 1;
    let inv_lc = fp_inv(p, m[db]);
    while r.len() >= m.len() {
        let shift = r.len() - m.len();
        let coeff = (r[r.len() - 1] * inv_lc) % p;
        if coeff != 0 {
            for (j, &mj) in m.iter().enumerate() {
                let sub = (coeff * mj) % p;
                r[shift + j] = fp_sub(p, r[shift + j], sub);
            }
        }
        r.pop();
    }
    poly_trim(&mut r);
    r
}

fn poly_gcd(p: u32, a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut x = a.to_vec();
    let mut y = b.to_vec();
    poly_trim(&mut x);
    poly_trim(&mut y);
    while !y.is_empty() {
        let r = poly_rem(p, &x, &y);
        x = y;
        y = r;
    }
    if let Some(&lc) = x.last() {
        let inv = fp_inv(p, lc);
        for c in &mut x {
            *c = (*c * inv) % p;
        }
    }
    x
}

fn poly_div_exact(p: u32, a: &[u32], b: &[u32]) -> Vec<u32> {
    let mut r = a.to_vec();
    poly_trim(&mut r);
    let mut m = b.to_vec();
    poly_trim(&mut m);
    assert!(!m.is_empty());
    let db = m.len() - 1;
    let inv_lc = fp_inv(p, m[db]);
    let mut q = if r.len() >= m.len() {
        vec![0u32; r.len() - m.len() + 1]
    } else {
        Vec::new()
    };
    while r.len() >= m.len() {
        let shift = r.len() - m.len();
        let coeff = (r[r.len() - 1] * inv_lc) % p;
        q[shift] = coeff;
        if coeff != 0 {
            for (j, &mj) in m.iter().enumerate() {
                let sub = (coeff * mj) % p;
                r[shift + j] = fp_sub(p, r[shift + j], sub);
            }
        }
        r.pop();
    }
    poly_trim(&mut r);
    assert!(r.is_empty(), "non-exact poly division");
    poly_trim(&mut q);
    q
}

fn poly_deriv(p: u32, a: &[u32]) -> Vec<u32> {
    if a.len() <= 1 {
        return Vec::new();
    }
    let mut out = vec![0u32; a.len() - 1];
    for i in 1..a.len() {
        out[i - 1] = ((i as u32) % p * a[i]) % p;
    }
    poly_trim(&mut out);
    out
}

fn poly_pow_mod(p: u32, base: &[u32], mut exp: u64, modulus: &[u32]) -> Vec<u32> {
    let mut res = vec![1u32];
    let mut b = poly_rem(p, base, modulus);
    while exp > 0 {
        if exp & 1 == 1 {
            res = poly_rem(p, &poly_mul(p, &res, &b), modulus);
        }
        exp >>= 1;
        if exp > 0 {
            b = poly_rem(p, &poly_mul(p, &b, &b), modulus);
        }
    }
    res
}

fn is_squarefree(p: u32, f: &[u32]) -> bool {
    let df = poly_deriv(p, f);
    if df.is_empty() {
        return false;
    }
    let g = poly_gcd(p, f, &df);
    g.len() == 1
}

/// Distinct-degree factorization returning sorted tuple of irreducible factor degrees.
fn factor_degree_pattern(p: u32, f_in: &[u32]) -> Vec<u32> {
    let mut f = f_in.to_vec();
    poly_trim(&mut f);
    let mut degs = Vec::new();
    let mut h = vec![0u32, 1u32]; // x
    let mut d: u32 = 1;
    while f.len() > 1 {
        let cur_deg = (f.len() - 1) as u32;
        if 2 * d > cur_deg {
            degs.push(cur_deg);
            break;
        }
        h = poly_pow_mod(p, &h, u64::from(p), &f);
        let mut h_minus_x = h.clone();
        if h_minus_x.len() < 2 {
            h_minus_x.resize(2, 0);
        }
        h_minus_x[1] = fp_sub(p, h_minus_x[1], 1);
        poly_trim(&mut h_minus_x);
        let g = poly_gcd(p, &f, &h_minus_x);
        let gd = if g.is_empty() { 0 } else { (g.len() - 1) as u32 };
        if gd > 0 {
            let count = gd / d;
            assert_eq!(gd % d, 0);
            for _ in 0..count {
                degs.push(d);
            }
            f = poly_div_exact(p, &f, &g);
            h = poly_rem(p, &h, &f);
        }
        d += 1;
    }
    degs.sort_unstable();
    degs
}

fn is_irreducible(p: u32, f: &[u32]) -> bool {
    let d = f.len() - 1;
    if d <= 1 {
        return d == 1;
    }
    let mut h = vec![0u32, 1u32];
    for k in 1..=(d / 2) {
        h = poly_pow_mod(p, &h, u64::from(p), f);
        let mut hx = h.clone();
        if hx.len() < 2 {
            hx.resize(2, 0);
        }
        hx[1] = fp_sub(p, hx[1], 1);
        poly_trim(&mut hx);
        let g = poly_gcd(p, f, &hx);
        if g.len() > 1 {
            return false;
        }
        let _ = k;
    }
    true
}

fn find_irreducible_poly(p: u32, k: usize) -> Vec<u32> {
    if k == 1 {
        return vec![0, 1];
    }
    let total = p.pow(k as u32);
    for code in 1..total {
        let mut poly = vec![0u32; k + 1];
        poly[k] = 1;
        let mut tmp = code;
        for c in poly.iter_mut().take(k) {
            *c = tmp % p;
            tmp /= p;
        }
        if poly[0] == 0 {
            continue;
        }
        if is_irreducible(p, &poly) {
            return poly;
        }
    }
    panic!("no irreducible polynomial found for p={p}, k={k}");
}

/// Finite field F_{p^k} represented in log/exp/Zech form for cache-local arithmetic.
/// Element `0` is zero; nonzero elements are `1..q` (indexed by standard integer encoding).
/// Wait: storing `exp` (length 2*qm1), `log` (length q), `zech` (length qm1),
/// and `base_elem[c]` (encoding of c in F_p).
struct Gf {
    p: u32,
    q: usize,
    qm1: usize,
    /// `exp[i]` gives the canonical integer representation of g^i (0 <= i < 2*(q-1)).
    exp: Vec<u16>,
    /// `log[x]` gives the discrete log in 0..q-1 for x != 0; sentinel `u16::MAX` for x == 0.
    log: Vec<u16>,
    /// `add_log[i]` gives `log(1 + g^i)` or `u16::MAX` if `1 + g^i == 0`.
    zech: Vec<u16>,
    /// `base[c]` gives canonical representation of prime-field element c in 0..p.
    base: Vec<u16>,
    /// `trace_zero[x]` is true iff Tr_{F_{2^k}/F_2}(x) == 0 (used for Artin-Schreier at p=2).
    trace_zero: Vec<bool>,
    /// `chi[x]` is Legendre symbol for odd p: -1, 0, +1.
    chi: Vec<i8>,
    /// Precomputed `add_tbl` only when q <= 400 (fast direct addition for small fields).
    add_small: Vec<u16>,
    mul_small: Vec<u16>,
}

impl Gf {
    fn new(p: u32, k: usize) -> Self {
        let q = (p as usize).pow(k as u32);
        assert!(q < u16::MAX as usize);
        let qm1 = q - 1;
        let modulus = find_irreducible_poly(p, k);

        let encode = |v: &[u32]| -> usize {
            let mut acc = 0usize;
            for &c in v.iter().rev() {
                acc = acc * (p as usize) + (c as usize);
            }
            acc
        };
        let decode = |mut x: usize| -> Vec<u32> {
            let mut v = vec![0u32; k];
            for c in &mut v {
                *c = (x % (p as usize)) as u32;
                x /= p as usize;
            }
            v
        };

        let raw_add = |a: usize, b: usize| -> usize {
            let da = decode(a);
            let db = decode(b);
            let mut dc = vec![0u32; k];
            for i in 0..k {
                dc[i] = fp_add(p, da[i], db[i]);
            }
            encode(&dc)
        };
        let raw_mul = |a: usize, b: usize| -> usize {
            if a == 0 || b == 0 {
                return 0;
            }
            let da = decode(a);
            let db = decode(b);
            let prod = poly_mul(p, &da, &db);
            let rem = poly_rem(p, &prod, &modulus);
            let mut dc = vec![0u32; k];
            for (i, &c) in rem.iter().enumerate() {
                dc[i] = c;
            }
            encode(&dc)
        };

        // Find primitive element g of F_q^*
        let mut prime_factors = Vec::new();
        {
            let mut n = qm1;
            let mut d = 2usize;
            while d * d <= n {
                if n.is_multiple_of(d) {
                    prime_factors.push(d);
                    while n.is_multiple_of(d) {
                        n /= d;
                    }
                }
                d += 1;
            }
            if n > 1 {
                prime_factors.push(n);
            }
        }
        let raw_pow = |mut base: usize, mut exp: usize| -> usize {
            let mut acc = 1usize;
            while exp > 0 {
                if exp & 1 == 1 {
                    acc = raw_mul(acc, base);
                }
                base = raw_mul(base, base);
                exp >>= 1;
            }
            acc
        };
        let mut prim = 1usize;
        if qm1 > 1 {
            'outer: for cand in 2..q {
                for &pf in &prime_factors {
                    if raw_pow(cand, qm1 / pf) == 1 {
                        continue 'outer;
                    }
                }
                prim = cand;
                break;
            }
        }

        let mut exp = vec![0u16; 2 * qm1];
        let mut log = vec![u16::MAX; q];
        let mut cur = 1usize;
        for i in 0..qm1 {
            exp[i] = cur as u16;
            exp[i + qm1] = cur as u16;
            log[cur] = i as u16;
            cur = raw_mul(cur, prim);
        }
        assert_eq!(cur, 1);

        let mut zech = vec![u16::MAX; qm1];
        for i in 0..qm1 {
            let s = raw_add(1, exp[i] as usize);
            if s != 0 {
                zech[i] = log[s];
            }
        }

        let base = (0..p as usize).map(|c| c as u16).collect();

        let mut trace_zero = vec![false; q];
        if p == 2 {
            for (x, slot) in trace_zero.iter_mut().enumerate() {
                let mut acc = 0usize;
                let mut pw = x;
                for _ in 0..k {
                    acc = raw_add(acc, pw);
                    pw = raw_mul(pw, pw);
                }
                *slot = acc == 0;
            }
        }

        let mut chi = vec![0i8; q];
        if p % 2 == 1 {
            for x in 1..q {
                chi[x] = if log[x] % 2 == 0 { 1 } else { -1 };
            }
        }

        let (add_small, mul_small) = if q <= 400 {
            let mut at = vec![0u16; q * q];
            let mut mt = vec![0u16; q * q];
            for a in 0..q {
                for b in 0..q {
                    at[a * q + b] = raw_add(a, b) as u16;
                    mt[a * q + b] = raw_mul(a, b) as u16;
                }
            }
            (at, mt)
        } else {
            (Vec::new(), Vec::new())
        };

        Self {
            p,
            q,
            qm1,
            exp,
            log,
            zech,
            base,
            trace_zero,
            chi,
            add_small,
            mul_small,
        }
    }

    #[inline(always)]
    fn add(&self, a: u16, b: u16) -> u16 {
        if !self.add_small.is_empty() {
            return self.add_small[a as usize * self.q + b as usize];
        }
        if a == 0 {
            return b;
        }
        if b == 0 {
            return a;
        }
        let la = self.log[a as usize] as usize;
        let lb = self.log[b as usize] as usize;
        let diff = if lb >= la {
            lb - la
        } else {
            lb + self.qm1 - la
        };
        let z = self.zech[diff];
        if z == u16::MAX {
            0
        } else {
            self.exp[la + z as usize]
        }
    }

    #[inline(always)]
    fn mul(&self, a: u16, b: u16) -> u16 {
        if !self.mul_small.is_empty() {
            return self.mul_small[a as usize * self.q + b as usize];
        }
        if a == 0 || b == 0 {
            return 0;
        }
        let la = self.log[a as usize] as usize;
        let lb = self.log[b as usize] as usize;
        self.exp[la + lb]
    }

    #[inline(always)]
    fn eval_fp_poly(&self, coeffs_base: &[u16], x: u16) -> u16 {
        let mut acc = 0u16;
        for &c in coeffs_base.iter().rev() {
            acc = self.add(self.mul(acc, x), c);
        }
        acc
    }
}

/// Convert point counts N_1..N_k to L-polynomial coefficients a_1..a_k via Newton identities.
fn newton_coeffs(q: i64, ns: &[i64]) -> Vec<i64> {
    let mut a = vec![0i64; ns.len()];
    let mut s = vec![0i64; ns.len()];
    let mut qpow = 1i64;
    for k in 0..ns.len() {
        qpow *= q;
        s[k] = ns[k] - (qpow + 1);
        let mut sum = s[k];
        for j in 0..k {
            // s[j] * a[k - 1 - j]
            sum += s[j] * a[k - 1 - j];
        }
        let denom = (k + 1) as i64;
        assert_eq!(
            sum % denom,
            0,
            "Newton divisibility failed at k={}, sum={}, q={}",
            k + 1,
            sum,
            q
        );
        a[k] = sum / denom;
    }
    a
}

fn isqrt_u64(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    while x * x > n {
        x -= 1;
    }
    x
}

fn ordinary_nonsubfield_n3_targets(q: i64) -> Vec<i64> {
    let bound = isqrt_u64(4 * (q as u64).pow(3)) as i64;
    let b0 = isqrt_u64(4 * (q as u64)) as i64;
    let mut subfield = Vec::new();
    for t0 in -b0..=b0 {
        let t3 = t0 * t0 * t0 - 3 * q * t0;
        subfield.push(t3);
    }
    let mut out = Vec::new();
    for t in -bound..=bound {
        if t % q == 0 {
            continue; // supersingular
        }
        if subfield.contains(&t) {
            continue; // subfield trace
        }
        out.push(t);
    }
    out
}

fn is_ordinary_nonsubfield_n3(_q: i64, t_e: i64, targets_set: &[i64]) -> bool {
    targets_set.binary_search(&t_e).is_ok()
}

/// Evaluate homogeneous quartic F(X, Y, Z) = 0 with 15 monomials ordered as:
/// 0: X^4, 1: X^3 Y, 2: X^2 Y^2, 3: X Y^3, 4: Y^4,
/// 5: X^3 Z, 6: X^2 Y Z, 7: X Y^2 Z, 8: Y^3 Z,
/// 9: X^2 Z^2, 10: X Y Z^2, 11: Y^2 Z^2,
/// 12: X Z^3, 13: Y Z^3,
/// 14: Z^4.
#[derive(Clone)]
struct Quartic {
    c: [u32; 15],
    cb: [u16; 15],
}

impl Quartic {
    fn from_coeffs(c: [u32; 15]) -> Self {
        let cb = c.map(|v| v as u16);
        Self { c, cb }
    }

    fn is_singular_at(&self, gf: &Gf, x: u16, y: u16, z: u16) -> bool {
        let p = gf.p;
        let scale = |m: u32, idx: usize| -> u16 { gf.base[((m * self.c[idx]) % p) as usize] };
        let x2 = gf.mul(x, x);
        let x3 = gf.mul(x2, x);
        let y2 = gf.mul(y, y);
        let y3 = gf.mul(y2, y);
        let z2 = gf.mul(z, z);
        let z3 = gf.mul(z2, z);

        // dF/dX
        let mut fx = 0u16;
        fx = gf.add(fx, gf.mul(scale(4, 0), x3));
        fx = gf.add(fx, gf.mul(scale(3, 1), gf.mul(x2, y)));
        fx = gf.add(fx, gf.mul(scale(2, 2), gf.mul(x, y2)));
        fx = gf.add(fx, gf.mul(scale(1, 3), y3));
        fx = gf.add(fx, gf.mul(scale(3, 5), gf.mul(x2, z)));
        fx = gf.add(fx, gf.mul(scale(2, 6), gf.mul(gf.mul(x, y), z)));
        fx = gf.add(fx, gf.mul(scale(1, 7), gf.mul(y2, z)));
        fx = gf.add(fx, gf.mul(scale(2, 9), gf.mul(x, z2)));
        fx = gf.add(fx, gf.mul(scale(1, 10), gf.mul(y, z2)));
        fx = gf.add(fx, gf.mul(scale(1, 12), z3));
        if fx != 0 {
            return false;
        }

        // dF/dY
        let mut fy = 0u16;
        fy = gf.add(fy, gf.mul(scale(1, 1), x3));
        fy = gf.add(fy, gf.mul(scale(2, 2), gf.mul(x2, y)));
        fy = gf.add(fy, gf.mul(scale(3, 3), gf.mul(x, y2)));
        fy = gf.add(fy, gf.mul(scale(4, 4), y3));
        fy = gf.add(fy, gf.mul(scale(1, 6), gf.mul(x2, z)));
        fy = gf.add(fy, gf.mul(scale(2, 7), gf.mul(gf.mul(x, y), z)));
        fy = gf.add(fy, gf.mul(scale(3, 8), gf.mul(y2, z)));
        fy = gf.add(fy, gf.mul(scale(1, 10), gf.mul(x, z2)));
        fy = gf.add(fy, gf.mul(scale(2, 11), gf.mul(y, z2)));
        fy = gf.add(fy, gf.mul(scale(1, 13), z3));
        if fy != 0 {
            return false;
        }

        // dF/dZ
        let mut fz = 0u16;
        fz = gf.add(fz, gf.mul(scale(1, 5), x3));
        fz = gf.add(fz, gf.mul(scale(1, 6), gf.mul(x2, y)));
        fz = gf.add(fz, gf.mul(scale(1, 7), gf.mul(x, y2)));
        fz = gf.add(fz, gf.mul(scale(1, 8), y3));
        fz = gf.add(fz, gf.mul(scale(2, 9), gf.mul(x2, z)));
        fz = gf.add(fz, gf.mul(scale(2, 10), gf.mul(gf.mul(x, y), z)));
        fz = gf.add(fz, gf.mul(scale(2, 11), gf.mul(y2, z)));
        fz = gf.add(fz, gf.mul(scale(3, 12), gf.mul(x, z2)));
        fz = gf.add(fz, gf.mul(scale(3, 13), gf.mul(y, z2)));
        fz = gf.add(fz, gf.mul(scale(4, 14), z3));
        fz == 0
    }

    /// Count P^2(F_{q^k}) points and simultaneously check non-singularity over F_{q^k}.
    /// Returns `None` if a singular point is found.
    fn count_and_check_smooth(&self, gf: &Gf) -> Option<i64> {
        let q = gf.q;
        let cb = &self.cb;
        let mut count = 0i64;

        // Point (0, 1, 0)
        if cb[4] == 0 {
            if self.is_singular_at(gf, 0, 1, 0) {
                return None;
            }
            count += 1;
        }

        // Line Z = 0, X = 1, Y = y
        let c0_inf = cb[0];
        let c1_inf = cb[1];
        let c2_inf = cb[2];
        let c3_inf = cb[3];
        let c4_inf = cb[4];
        for y in 0..q as u16 {
            let mut v = gf.add(gf.mul(c4_inf, y), c3_inf);
            v = gf.add(gf.mul(v, y), c2_inf);
            v = gf.add(gf.mul(v, y), c1_inf);
            v = gf.add(gf.mul(v, y), c0_inf);
            if v == 0 {
                if self.is_singular_at(gf, 1, y, 0) {
                    return None;
                }
                count += 1;
            }
        }

        // Affine patch Z = 1, group by x
        let p4 = cb[4];
        for x in 0..q as u16 {
            let x2 = gf.mul(x, x);
            let x3 = gf.mul(x2, x);
            let x4 = gf.mul(x2, x2);

            let p3 = gf.add(gf.mul(cb[3], x), cb[8]);
            let p2 = gf.add(
                gf.add(gf.mul(cb[2], x2), gf.mul(cb[7], x)),
                cb[11],
            );
            let p1 = gf.add(
                gf.add(gf.mul(cb[1], x3), gf.mul(cb[6], x2)),
                gf.add(gf.mul(cb[10], x), cb[13]),
            );
            let p0 = gf.add(
                gf.add(gf.mul(cb[0], x4), gf.mul(cb[5], x3)),
                gf.add(
                    gf.add(gf.mul(cb[9], x2), gf.mul(cb[12], x)),
                    cb[14],
                ),
            );

            // Fast path: use Zech tables directly for large fields (q > 400)
            if gf.add_small.is_empty() {
                let p0_z = p0;
                let l4 = gf.log[p4 as usize];
                let l3 = gf.log[p3 as usize];
                let l2 = gf.log[p2 as usize];
                let l1 = gf.log[p1 as usize];
                let exp = &gf.exp;
                let log = &gf.log;
                let zech = &gf.zech;
                let qm1 = gf.qm1;

                // Helper closure for fast Zech add
                let zadd = |a: u16, b: u16| -> u16 {
                    if a == 0 {
                        return b;
                    }
                    if b == 0 {
                        return a;
                    }
                    let la = log[a as usize] as usize;
                    let lb = log[b as usize] as usize;
                    let diff = if lb >= la { lb - la } else { lb + qm1 - la };
                    let z = zech[diff];
                    if z == u16::MAX {
                        0
                    } else {
                        exp[la + z as usize]
                    }
                };
                let zmul = |la: u16, b: u16| -> u16 {
                    if la == u16::MAX || b == 0 {
                        0
                    } else {
                        exp[la as usize + log[b as usize] as usize]
                    }
                };

                // y = 0
                if p0_z == 0 {
                    if self.is_singular_at(gf, x, 0, 1) {
                        return None;
                    }
                    count += 1;
                }
                for ly in 0..qm1 {
                    let ly2 = {
                        let s = ly + ly;
                        if s >= qm1 { s - qm1 } else { s }
                    };
                    let ly3 = {
                        let s = ly2 + ly;
                        if s >= qm1 { s - qm1 } else { s }
                    };
                    let ly4 = {
                        let s = ly2 + ly2;
                        if s >= qm1 { s - qm1 } else { s }
                    };
                    let t4 = if l4 == u16::MAX { 0 } else { exp[l4 as usize + ly4] };
                    let t3 = if l3 == u16::MAX { 0 } else { exp[l3 as usize + ly3] };
                    let t2 = if l2 == u16::MAX { 0 } else { exp[l2 as usize + ly2] };
                    let t1 = if l1 == u16::MAX { 0 } else { exp[l1 as usize + ly] };
                    let s = zadd(zadd(t4, t3), zadd(zadd(t2, t1), p0_z));
                    let _ = zmul;
                    if s == 0 {
                        let y = exp[ly];
                        if self.is_singular_at(gf, x, y, 1) {
                            return None;
                        }
                        count += 1;
                    }
                }
            } else {
                let add_tbl = &gf.add_small;
                let mul_tbl = &gf.mul_small;
                let qsz = q;
                let p4u = p4 as usize;
                let p3u = p3 as usize;
                let p2u = p2 as usize;
                let p1u = p1 as usize;
                let p0u = p0 as usize;
                for y in 0..qsz {
                    let mut v = add_tbl[mul_tbl[p4u * qsz + y] as usize * qsz + p3u] as usize;
                    v = add_tbl[mul_tbl[v * qsz + y] as usize * qsz + p2u] as usize;
                    v = add_tbl[mul_tbl[v * qsz + y] as usize * qsz + p1u] as usize;
                    v = add_tbl[mul_tbl[v * qsz + y] as usize * qsz + p0u] as usize;
                    if v == 0 {
                        if self.is_singular_at(gf, x, y as u16, 1) {
                            return None;
                        }
                        count += 1;
                    }
                }
            }
        }
        Some(count)
    }

    /// Count affine + infinity points over F_q for fast N_1 (no smoothness check beyond F_q).
    fn count_n1_only(&self, gf: &Gf) -> Option<i64> {
        self.count_and_check_smooth(gf)
    }

    fn fmt_poly(&self) -> String {
        let names = [
            "x^4", "x^3y", "x^2y^2", "xy^3", "y^4", "x^3z", "x^2yz", "xy^2z", "y^3z", "x^2z^2",
            "xyz^2", "y^2z^2", "xz^3", "yz^3", "z^4",
        ];
        let mut parts = Vec::new();
        for (i, &coeff) in self.c.iter().enumerate() {
            if coeff != 0 {
                parts.push(format!("{coeff}*{}", names[i]));
            }
        }
        parts.join(" + ")
    }
}

fn hyperelliptic_count(gf: &Gf, coeffs: &[u32], deg: usize) -> i64 {
    let mut cb = [0u16; 16];
    for (i, &c) in coeffs.iter().enumerate() {
        cb[i] = gf.base[c as usize];
    }
    let slice = &cb[..=deg];
    let q = gf.q;
    let mut n = 0i64;
    if deg % 2 == 1 {
        n += 1; // single Weierstrass point at infinity
    } else {
        // monic leading coeff 1 is always a square -> 2 points at infinity
        n += 2;
    }
    for x in 0..q as u16 {
        let y2 = gf.eval_fp_poly(slice, x);
        n += i64::from(1 + gf.chi[y2 as usize]);
    }
    n
}

fn hyperelliptic_w_count(gf: &Gf, coeffs: &[u32], deg: usize) -> i64 {
    let mut cb = [0u16; 16];
    for (i, &c) in coeffs.iter().enumerate() {
        cb[i] = gf.base[c as usize];
    }
    let slice = &cb[..=deg];
    let mut w = if deg % 2 == 1 { 1i64 } else { 0i64 };
    for x in 0..gf.q as u16 {
        if gf.eval_fp_poly(slice, x) == 0 {
            w += 1;
        }
    }
    w
}

#[derive(Default)]
struct FamilyResult {
    samples: u64,
    rejected_singular_f1: u64,
    rejected_singular_f2: u64,
    rejected_singular_f3: u64,
    a1_zero: u64,
    slice_a1a2_zero: u64,
    weil_matches: u64,
    even_match_curves: u64,
    odd_match_curves: u64,
    parity_violations: u64,
    slice_patterns: BTreeMap<String, u64>,
    match_patterns: BTreeMap<String, u64>,
    hit_even_targets: BTreeMap<i64, u64>,
    hit_odd_targets: BTreeMap<i64, u64>,
    first_odd_witness: Option<String>,
    first_even_witness: Option<String>,
}

impl FamilyResult {
    fn merge(&mut self, o: FamilyResult) {
        self.samples += o.samples;
        self.rejected_singular_f1 += o.rejected_singular_f1;
        self.rejected_singular_f2 += o.rejected_singular_f2;
        self.rejected_singular_f3 += o.rejected_singular_f3;
        self.a1_zero += o.a1_zero;
        self.slice_a1a2_zero += o.slice_a1a2_zero;
        self.weil_matches += o.weil_matches;
        self.even_match_curves += o.even_match_curves;
        self.odd_match_curves += o.odd_match_curves;
        self.parity_violations += o.parity_violations;
        for (k, v) in o.slice_patterns {
            *self.slice_patterns.entry(k).or_insert(0) += v;
        }
        for (k, v) in o.match_patterns {
            *self.match_patterns.entry(k).or_insert(0) += v;
        }
        for (k, v) in o.hit_even_targets {
            *self.hit_even_targets.entry(k).or_insert(0) += v;
        }
        for (k, v) in o.hit_odd_targets {
            *self.hit_odd_targets.entry(k).or_insert(0) += v;
        }
        if self.first_odd_witness.is_none() {
            self.first_odd_witness = o.first_odd_witness;
        }
        if self.first_even_witness.is_none() {
            self.first_even_witness = o.first_even_witness;
        }
    }
}

fn fmt_pattern(pat: &[u32]) -> String {
    let mut s = String::from("(");
    for (i, d) in pat.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push_str(&d.to_string());
    }
    s.push(')');
    s
}

fn run_hyperelliptic_n3(q: u32, seed: u64, samples: u64) -> (FamilyResult, Vec<i64>) {
    let gf1 = Gf::new(q, 1);
    let gf2 = Gf::new(q, 2);
    let gf3 = Gf::new(q, 3);
    let targets = ordinary_nonsubfield_n3_targets(i64::from(q));

    let mut rng = SplitMix64(seed);
    let mut res = FamilyResult {
        samples,
        ..Default::default()
    };

    let mut poly = vec![0u32; 9];
    for _ in 0..samples {
        let deg = if rng.next_u64() & 1 == 0 { 7 } else { 8 };
        loop {
            for c in poly.iter_mut().take(deg) {
                *c = rng.gen_range(q);
            }
            poly[deg] = 1;
            if is_squarefree(q, &poly[..=deg]) {
                break;
            }
            res.rejected_singular_f1 += 1;
        }

        let n1 = hyperelliptic_count(&gf1, &poly, deg);
        let a1 = n1 - (i64::from(q) + 1);
        // Lean-verified invariant check: a_1 mod 2 == W_1 mod 2
        let w1 = hyperelliptic_w_count(&gf1, &poly, deg);
        assert_eq!(a1.rem_euclid(2), w1.rem_euclid(2));
        if a1 != 0 {
            continue;
        }
        res.a1_zero += 1;

        let n2 = hyperelliptic_count(&gf2, &poly, deg);
        let a2 = newton_coeffs(i64::from(q), &[n1, n2])[1];
        if a2 != 0 {
            continue;
        }
        res.slice_a1a2_zero += 1;

        let pat = factor_degree_pattern(q, &poly[..=deg]);
        let pat_str = fmt_pattern(&pat);
        *res.slice_patterns.entry(pat_str.clone()).or_insert(0) += 1;

        let n3 = hyperelliptic_count(&gf3, &poly, deg);
        let coeffs = newton_coeffs(i64::from(q), &[n1, n2, n3]);
        let a3 = coeffs[2];
        let t_e = -a3;
        // Lean-verified invariant check: t_E mod 2 == N_3 mod 2 == W_3 mod 2
        let w3 = hyperelliptic_w_count(&gf3, &poly, deg);
        assert_eq!(t_e.rem_euclid(2), n3.rem_euclid(2));
        assert_eq!(t_e.rem_euclid(2), w3.rem_euclid(2));

        if is_ordinary_nonsubfield_n3(i64::from(q), t_e, &targets) {
            res.weil_matches += 1;
            *res.match_patterns.entry(pat_str.clone()).or_insert(0) += 1;
            if t_e.rem_euclid(2) == 0 {
                res.even_match_curves += 1;
                *res.hit_even_targets.entry(t_e).or_insert(0) += 1;
                if res.first_even_witness.is_none() {
                    res.first_even_witness =
                        Some(format!("deg={deg} pat={pat_str} t_E={t_e} coeffs={:?}", &poly[..=deg]));
                }
            } else {
                res.odd_match_curves += 1;
                res.parity_violations += 1;
                *res.hit_odd_targets.entry(t_e).or_insert(0) += 1;
                if res.first_odd_witness.is_none() {
                    res.first_odd_witness =
                        Some(format!("deg={deg} pat={pat_str} t_E={t_e} coeffs={:?}", &poly[..=deg]));
                }
            }
        }
    }
    (res, targets)
}

fn run_quartic_n3(q: u32, seed: u64, samples: u64) -> (FamilyResult, Vec<i64>) {
    let gf1 = Gf::new(q, 1);
    let gf2 = Gf::new(q, 2);
    let gf3 = Gf::new(q, 3);
    let targets = ordinary_nonsubfield_n3_targets(i64::from(q));

    // Pre-generate candidate smooth-over-F_q quartics deterministically on the main thread
    // so parallel N_2 / N_3 checking is 100% deterministic.
    let mut rng = SplitMix64(seed);
    let mut a1_zero_candidates: Vec<(Quartic, i64)> = Vec::new();
    let mut rejected_f1 = 0u64;
    let mut drawn = 0u64;
    while drawn < samples {
        let mut c = [0u32; 15];
        for v in &mut c {
            *v = rng.gen_range(q);
        }
        if c.iter().all(|&v| v == 0) {
            continue;
        }
        let quart = Quartic::from_coeffs(c);
        match quart.count_n1_only(&gf1) {
            None => {
                rejected_f1 += 1;
            }
            Some(n1) => {
                drawn += 1;
                let a1 = n1 - (i64::from(q) + 1);
                if a1 == 0 {
                    a1_zero_candidates.push((quart, n1));
                }
            }
        }
    }

    let nthreads = thread::available_parallelism().map(|n| n.get()).unwrap_or(1).min(8);
    let chunk_size = (a1_zero_candidates.len() + nthreads - 1) / nthreads.max(1);
    let mut total = FamilyResult {
        samples,
        rejected_singular_f1: rejected_f1,
        a1_zero: a1_zero_candidates.len() as u64,
        ..Default::default()
    };

    if !a1_zero_candidates.is_empty() {
        let chunk_results: Vec<FamilyResult> = thread::scope(|s| {
            let mut handles = Vec::new();
            for chunk in a1_zero_candidates.chunks(chunk_size.max(1)) {
                let gf2_ref = &gf2;
                let gf3_ref = &gf3;
                let targets_ref = &targets;
                handles.push(s.spawn(move || {
                    let mut local = FamilyResult::default();
                    for (quart, n1) in chunk {
                        let Some(n2) = quart.count_and_check_smooth(gf2_ref) else {
                            local.rejected_singular_f2 += 1;
                            continue;
                        };
                        let a2 = newton_coeffs(i64::from(q), &[*n1, n2])[1];
                        if a2 != 0 {
                            continue;
                        }
                        let Some(n3) = quart.count_and_check_smooth(gf3_ref) else {
                            local.rejected_singular_f3 += 1;
                            continue;
                        };
                        local.slice_a1a2_zero += 1;
                        let a3 = newton_coeffs(i64::from(q), &[*n1, n2, n3])[2];
                        let t_e = -a3;
                        if is_ordinary_nonsubfield_n3(i64::from(q), t_e, targets_ref) {
                            local.weil_matches += 1;
                            if t_e.rem_euclid(2) == 0 {
                                local.even_match_curves += 1;
                                *local.hit_even_targets.entry(t_e).or_insert(0) += 1;
                                if local.first_even_witness.is_none() {
                                    local.first_even_witness =
                                        Some(format!("t_E={t_e} F={}", quart.fmt_poly()));
                                }
                            } else {
                                local.odd_match_curves += 1;
                                *local.hit_odd_targets.entry(t_e).or_insert(0) += 1;
                                if local.first_odd_witness.is_none() {
                                    local.first_odd_witness =
                                        Some(format!("t_E={t_e} F={}", quart.fmt_poly()));
                                }
                            }
                        }
                    }
                    local
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for cr in chunk_results {
            total.merge(cr);
        }
    }
    (total, targets)
}

#[derive(Default)]
struct Genus5Result {
    samples: u64,
    rejected_singular: u64,
    a1_zero: u64,
    a12_zero: u64,
    a123_zero: u64,
    slice_a1234_zero: u64,
    weil_matches: u64,
    hit_targets: BTreeMap<i64, u64>,
}

fn ordinary_n5_targets(q: i64) -> Vec<i64> {
    let bound = isqrt_u64(4 * (q as u64).pow(5)) as i64;
    let mut out = Vec::new();
    for t in -bound..=bound {
        if t % q == 0 {
            continue;
        }
        out.push(t);
    }
    out
}

fn run_genus5_q2_artin_schreier(seed: u64, samples: u64) -> Genus5Result {
    let gfs: Vec<Gf> = (1..=5).map(|k| Gf::new(2, k)).collect();
    let targets = ordinary_n5_targets(2);
    let mut rng = SplitMix64(seed);
    let mut res = Genus5Result {
        samples,
        ..Default::default()
    };

    let mut poly = [0u16; 12];
    for _ in 0..samples {
        for c in poly.iter_mut().take(11) {
            *c = (rng.next_u64() & 1) as u16;
        }
        poly[11] = 1; // deg 11 -> genus 5 smooth Artin-Schreier

        let count_as = |gf: &Gf| -> i64 {
            let mut n = 1i64; // single smooth branch at infinity
            for x in 0..gf.q as u16 {
                let fx = gf.eval_fp_poly(&poly, x);
                if gf.trace_zero[fx as usize] {
                    n += 2;
                }
            }
            n
        };

        let n1 = count_as(&gfs[0]);
        let a1 = n1 - 3;
        if a1 != 0 {
            continue;
        }
        res.a1_zero += 1;

        let n2 = count_as(&gfs[1]);
        let a2 = newton_coeffs(2, &[n1, n2])[1];
        if a2 != 0 {
            continue;
        }
        res.a12_zero += 1;

        let n3 = count_as(&gfs[2]);
        let a3 = newton_coeffs(2, &[n1, n2, n3])[2];
        if a3 != 0 {
            continue;
        }
        res.a123_zero += 1;

        let n4 = count_as(&gfs[3]);
        let a4 = newton_coeffs(2, &[n1, n2, n3, n4])[3];
        if a4 != 0 {
            continue;
        }
        res.slice_a1234_zero += 1;

        let n5 = count_as(&gfs[4]);
        let a5 = newton_coeffs(2, &[n1, n2, n3, n4, n5])[4];
        let t_e = -a5;
        if targets.binary_search(&t_e).is_ok() {
            res.weil_matches += 1;
            *res.hit_targets.entry(t_e).or_insert(0) += 1;
        }
    }
    res
}

fn run_genus5_q3_hyperelliptic(seed: u64, samples: u64) -> Genus5Result {
    let gfs: Vec<Gf> = (1..=5).map(|k| Gf::new(3, k)).collect();
    let targets = ordinary_n5_targets(3);
    let mut rng = SplitMix64(seed);
    let mut res = Genus5Result {
        samples,
        ..Default::default()
    };

    let mut poly = vec![0u32; 13];
    for _ in 0..samples {
        let deg = if rng.next_u64() & 1 == 0 { 11 } else { 12 };
        loop {
            for c in poly.iter_mut().take(deg) {
                *c = rng.gen_range(3);
            }
            poly[deg] = 1;
            if is_squarefree(3, &poly[..=deg]) {
                break;
            }
            res.rejected_singular += 1;
        }

        let n1 = hyperelliptic_count(&gfs[0], &poly, deg);
        let a1 = n1 - 4;
        if a1 != 0 {
            continue;
        }
        res.a1_zero += 1;

        let n2 = hyperelliptic_count(&gfs[1], &poly, deg);
        let a2 = newton_coeffs(3, &[n1, n2])[1];
        if a2 != 0 {
            continue;
        }
        res.a12_zero += 1;

        let n3 = hyperelliptic_count(&gfs[2], &poly, deg);
        let a3 = newton_coeffs(3, &[n1, n2, n3])[2];
        if a3 != 0 {
            continue;
        }
        res.a123_zero += 1;

        let n4 = hyperelliptic_count(&gfs[3], &poly, deg);
        let a4 = newton_coeffs(3, &[n1, n2, n3, n4])[3];
        if a4 != 0 {
            continue;
        }
        res.slice_a1234_zero += 1;

        let n5 = hyperelliptic_count(&gfs[4], &poly, deg);
        let a5 = newton_coeffs(3, &[n1, n2, n3, n4, n5])[4];
        let t_e = -a5;
        if targets.binary_search(&t_e).is_ok() {
            res.weil_matches += 1;
            *res.hit_targets.entry(t_e).or_insert(0) += 1;
        }
    }
    res
}

fn json_escape(s: &str) -> String {
    s.replace('\\', "\\\\").replace('"', "\\\"")
}

fn json_opt_str(o: &Option<String>) -> String {
    match o {
        Some(s) => format!("\"{}\"", json_escape(s)),
        None => "null".to_string(),
    }
}

fn json_map_str_u64(m: &BTreeMap<String, u64>) -> String {
    let mut parts = Vec::new();
    for (k, v) in m {
        parts.push(format!("\"{}\": {}", json_escape(k), v));
    }
    format!("{{{}}}", parts.join(", "))
}

fn format_family_json(q: u32, name: &str, r: &FamilyResult, targets: &[i64]) -> String {
    let total_even = targets.iter().filter(|&&t| t.rem_euclid(2) == 0).count();
    let total_odd = targets.len() - total_even;
    let slice_density = r.slice_a1a2_zero as f64 / r.samples as f64;
    let hit_even = r.hit_even_targets.len();
    let hit_odd = r.hit_odd_targets.len();
    let hit_total = hit_even + hit_odd;
    let coverage = hit_total as f64 / targets.len() as f64;
    let even_cov = hit_even as f64 / total_even as f64;
    let odd_cov = hit_odd as f64 / total_odd as f64;

    format!(
        "    \"{name}\": {{\n\
         \x20     \"q\": {q},\n\
         \x20     \"samples\": {},\n\
         \x20     \"rejected_singular_f1\": {},\n\
         \x20     \"rejected_singular_f2\": {},\n\
         \x20     \"rejected_singular_f3\": {},\n\
         \x20     \"a1_zero\": {},\n\
         \x20     \"slice_a1a2_zero\": {},\n\
         \x20     \"slice_density\": {:.8},\n\
         \x20     \"weil_matches\": {},\n\
         \x20     \"even_match_curves\": {},\n\
         \x20     \"odd_match_curves\": {},\n\
         \x20     \"parity_violations\": {},\n\
         \x20     \"total_targets\": {},\n\
         \x20     \"total_even_targets\": {total_even},\n\
         \x20     \"total_odd_targets\": {total_odd},\n\
         \x20     \"hit_targets\": {hit_total},\n\
         \x20     \"hit_even_targets\": {hit_even},\n\
         \x20     \"hit_odd_targets\": {hit_odd},\n\
         \x20     \"target_coverage\": {:.6},\n\
         \x20     \"even_target_coverage\": {:.6},\n\
         \x20     \"odd_target_coverage\": {:.6},\n\
         \x20     \"slice_patterns\": {},\n\
         \x20     \"match_patterns\": {},\n\
         \x20     \"first_even_witness\": {},\n\
         \x20     \"first_odd_witness\": {}\n\
         \x20   }}",
        r.samples,
        r.rejected_singular_f1,
        r.rejected_singular_f2,
        r.rejected_singular_f3,
        r.a1_zero,
        r.slice_a1a2_zero,
        slice_density,
        r.weil_matches,
        r.even_match_curves,
        r.odd_match_curves,
        r.parity_violations,
        targets.len(),
        coverage,
        even_cov,
        odd_cov,
        json_map_str_u64(&r.slice_patterns),
        json_map_str_u64(&r.match_patterns),
        json_opt_str(&r.first_even_witness),
        json_opt_str(&r.first_odd_witness),
    )
}

fn format_g5_json(q: u32, name: &str, r: &Genus5Result) -> String {
    let slice_density = r.slice_a1234_zero as f64 / r.samples as f64;
    let q_minus_4 = 1.0f64 / (f64::from(q).powi(4));
    format!(
        "    \"{name}\": {{\n\
         \x20     \"q\": {q},\n\
         \x20     \"samples\": {},\n\
         \x20     \"rejected_singular\": {},\n\
         \x20     \"a1_zero\": {},\n\
         \x20     \"a12_zero\": {},\n\
         \x20     \"a123_zero\": {},\n\
         \x20     \"slice_a1234_zero\": {},\n\
         \x20     \"slice_density\": {:.8},\n\
         \x20     \"q_pow_minus_4\": {:.8},\n\
         \x20     \"ratio_to_q_minus_4\": {:.6},\n\
         \x20     \"weil_matches\": {},\n\
         \x20     \"hit_targets\": {}\n\
         \x20   }}",
        r.samples,
        r.rejected_singular,
        r.a1_zero,
        r.a12_zero,
        r.a123_zero,
        r.slice_a1234_zero,
        slice_density,
        q_minus_4,
        slice_density / q_minus_4,
        r.weil_matches,
        r.hit_targets.len(),
    )
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results.json");
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else {
            panic!("unknown argument: {}", args[i]);
        }
    }

    let t0 = Instant::now();

    // Part A: n=3 exact seeds matching SEEDS.json
    let n3_configs: &[(u32, u64, u64, u64, u64)] = &[
        (5, 202612220501, 200_000, 202612220502, 200_000),
        (7, 202612220701, 200_000, 202612220702, 200_000),
        (11, 202612221101, 250_000, 202612221102, 150_000),
        (13, 202612221301, 250_000, 202612221302, 100_000),
    ];

    let mut part_a_entries = Vec::new();
    let mut parity_falsified = false;
    let mut density_falsified = false;
    let mut q13_quartic_density = 0.0f64;

    for &(q, h_seed, h_n, pq_seed, pq_n) in n3_configs {
        let ts = Instant::now();
        let (h_res, targets) = run_hyperelliptic_n3(q, h_seed, h_n);
        let h_sec = ts.elapsed().as_secs_f64();
        eprintln!(
            "[n=3 q={q} hyper] samples={h_n} slice={} ({:.4}%) matches={} even={} odd={} targets={}/{} ({:.2}%) ({:.2}s)",
            h_res.slice_a1a2_zero,
            100.0 * h_res.slice_a1a2_zero as f64 / h_n as f64,
            h_res.weil_matches,
            h_res.even_match_curves,
            h_res.odd_match_curves,
            h_res.hit_even_targets.len() + h_res.hit_odd_targets.len(),
            targets.len(),
            100.0 * (h_res.hit_even_targets.len() + h_res.hit_odd_targets.len()) as f64 / targets.len() as f64,
            h_sec
        );
        if (q == 11 || q == 13) && h_res.odd_match_curves > 0 {
            parity_falsified = true;
        }
        part_a_entries.push(format_family_json(q, &format!("q{q}_hyperelliptic"), &h_res, &targets));

        let ts2 = Instant::now();
        let (pq_res, targets2) = run_quartic_n3(q, pq_seed, pq_n);
        let pq_sec = ts2.elapsed().as_secs_f64();
        let pq_dens = pq_res.slice_a1a2_zero as f64 / pq_n as f64;
        eprintln!(
            "[n=3 q={q} quart] samples={pq_n} slice={} ({:.4}%) matches={} even={} odd={} targets={}/{} ({:.2}%) rej_f2={} rej_f3={} ({:.2}s)",
            pq_res.slice_a1a2_zero,
            100.0 * pq_dens,
            pq_res.weil_matches,
            pq_res.even_match_curves,
            pq_res.odd_match_curves,
            pq_res.hit_even_targets.len() + pq_res.hit_odd_targets.len(),
            targets2.len(),
            100.0 * (pq_res.hit_even_targets.len() + pq_res.hit_odd_targets.len()) as f64 / targets2.len() as f64,
            pq_res.rejected_singular_f2,
            pq_res.rejected_singular_f3,
            pq_sec
        );
        if q == 13 {
            q13_quartic_density = pq_dens;
            if pq_dens > 0.01 {
                density_falsified = true;
            }
        }
        part_a_entries.push(format_family_json(q, &format!("q{q}_plane_quartic"), &pq_res, &targets2));
    }

    // Part B: n=5 exact seeds matching SEEDS.json
    let ts_g2 = Instant::now();
    let g5_q2 = run_genus5_q2_artin_schreier(202612220205, 100_000);
    eprintln!(
        "[n=5 q=2 artin-schreier] samples=100000 slice={} ({:.4}%, q^-4={:.4}%) matches={} targets={} ({:.2}s)",
        g5_q2.slice_a1234_zero,
        100.0 * g5_q2.slice_a1234_zero as f64 / 100_000.0,
        100.0 / 16.0,
        g5_q2.weil_matches,
        g5_q2.hit_targets.len(),
        ts_g2.elapsed().as_secs_f64()
    );
    let ts_g3 = Instant::now();
    let g5_q3 = run_genus5_q3_hyperelliptic(202612220305, 100_000);
    eprintln!(
        "[n=5 q=3 hyperelliptic]  samples=100000 slice={} ({:.4}%, q^-4={:.4}%) matches={} targets={} ({:.2}s)",
        g5_q3.slice_a1234_zero,
        100.0 * g5_q3.slice_a1234_zero as f64 / 100_000.0,
        100.0 / 81.0,
        g5_q3.weil_matches,
        g5_q3.hit_targets.len(),
        ts_g3.elapsed().as_secs_f64()
    );

    let elapsed = t0.elapsed().as_secs_f64();
    let falsifier_triggered = parity_falsified || density_falsified;

    let json = format!(
        "{{\n\
         \x20 \"experiment_id\": \"RES-JAC-SCALE-N3-N5-20261222\",\n\
         \x20 \"prng\": \"SplitMix64\",\n\
         \x20 \"elapsed_seconds\": {elapsed:.3},\n\
         \x20 \"part_a_n3\": {{\n{}\n  }},\n\
         \x20 \"part_b_n5\": {{\n{},\n{}\n  }},\n\
         \x20 \"falsifier\": {{\n\
         \x20   \"parity_falsified_q11_q13\": {parity_falsified},\n\
         \x20   \"density_falsified_q13\": {density_falsified},\n\
         \x20   \"q13_quartic_slice_density\": {q13_quartic_density:.8},\n\
         \x20   \"triggered\": {falsifier_triggered}\n\
         \x20 }}\n\
         }}\n",
        part_a_entries.join(",\n"),
        format_g5_json(2, "q2_artin_schreier", &g5_q2),
        format_g5_json(3, "q3_hyperelliptic", &g5_q3),
    );

    fs::write(&out_path, json).expect("failed to write output json");
    eprintln!("Wrote {out_path} in {elapsed:.2}s; falsifier_triggered={falsifier_triggered}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gf_roundtrip_all_sizes() {
        for &(p, k) in &[(2u32, 5usize), (3, 5), (5, 3), (7, 3), (11, 3), (13, 3)] {
            let gf = Gf::new(p, k);
            assert_eq!(gf.q, (p as usize).pow(k as u32));
            let one = 1u16;
            for x in [0u16, 1, (gf.q - 1) as u16, (gf.q / 2) as u16] {
                assert_eq!(gf.add(x, 0), x);
                assert_eq!(gf.add(0, x), x);
                assert_eq!(gf.mul(x, one), x);
                assert_eq!(gf.mul(x, 0), 0);
            }
            // Distributivity spot check
            let a = 3u16 % gf.q as u16;
            let b = 5u16 % gf.q as u16;
            let c = 7u16 % gf.q as u16;
            assert_eq!(gf.mul(a, gf.add(b, c)), gf.add(gf.mul(a, b), gf.mul(a, c)));
        }
    }

    #[test]
    fn klein_quartic_smooth_over_f5_and_singular_over_f7() {
        // X^3 Y + Y^3 Z + Z^3 X = 0
        // indices: 1 (X^3 Y), 8 (Y^3 Z), 12 (X Z^3)
        let mut c = [0u32; 15];
        c[1] = 1;
        c[8] = 1;
        c[12] = 1;
        let q = Quartic::from_coeffs(c);
        let gf5 = Gf::new(5, 1);
        let n5 = q.count_and_check_smooth(&gf5).expect("smooth over F_5");
        assert_eq!(n5, 6);
        let gf7 = Gf::new(7, 1);
        assert!(q.count_and_check_smooth(&gf7).is_none(), "singular over F_7");
    }

    #[test]
    fn newton_matches_weil_res_lpoly() {
        // n=3: t_E = -7, q = 5 -> N1=6, N2=26, N3=126-3*(-7)=147 -> a1=0,a2=0,a3=7
        let a = newton_coeffs(5, &[6, 26, 147]);
        assert_eq!(a, vec![0, 0, 7]);
        // n=5: t_E = 3, q = 2 -> N1=3, N2=5, N3=9, N4=17, N5=33-5*3=18 -> a1..a4=0, a5=-3
        let b = newton_coeffs(2, &[3, 5, 9, 17, 18]);
        assert_eq!(b, vec![0, 0, 0, 0, -3]);
    }

    #[test]
    fn hyperelliptic_ddf_pattern_sanity() {
        // x^2 + 1 is irreducible over F_3
        assert_eq!(factor_degree_pattern(3, &[1, 0, 1]), vec![2]);
        // x^2 - 1 = (x-1)(x+1) over F_5
        assert_eq!(factor_degree_pattern(5, &[4, 0, 1]), vec![1, 1]);
    }

    #[test]
    fn ordinary_nonsubfield_excludes_subfield_and_supersingular() {
        let targets = ordinary_nonsubfield_n3_targets(5);
        assert!(!targets.contains(&0));
        assert!(!targets.contains(&5));
        // t0 = 1 -> t3 = 1 - 15 = -14 (subfield)
        assert!(!targets.contains(&-14));
        // t0 = -1 -> t3 = 14 (subfield)
        assert!(!targets.contains(&14));
        // t = 1 is ordinary non-subfield
        assert!(targets.contains(&1));
    }

    #[test]
    fn hyperelliptic_determinism_smoke() {
        let (r1, _) = run_hyperelliptic_n3(5, 42, 500);
        let (r2, _) = run_hyperelliptic_n3(5, 42, 500);
        assert_eq!(r1.slice_a1a2_zero, r2.slice_a1a2_zero);
        assert_eq!(r1.weil_matches, r2.weil_matches);
        assert_eq!(r1.even_match_curves, r2.even_match_curves);
        assert_eq!(r1.odd_match_curves, r2.odd_match_curves);
    }
}
