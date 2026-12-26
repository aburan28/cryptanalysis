#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

/// Deterministic SplitMix64 PRNG.
#[derive(Clone, Debug)]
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

    pub fn next_mod(&mut self, m: u32) -> u32 {
        (self.next_u64() % u64::from(m)) as u32
    }
}

#[inline]
pub fn fp_add(a: u32, b: u32, q: u32) -> u32 {
    let s = a + b;
    if s >= q {
        s - q
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u32, b: u32, q: u32) -> u32 {
    if a >= b {
        a - b
    } else {
        a + q - b
    }
}

#[inline]
pub fn fp_mul(a: u32, b: u32, q: u32) -> u32 {
    (a * b) % q
}

pub fn fp_pow(mut base: u32, mut exp: u64, q: u32) -> u32 {
    let mut acc = 1u32;
    base %= q;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = fp_mul(acc, base, q);
        }
        base = fp_mul(base, base, q);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u32, q: u32) -> u32 {
    assert!(a != 0 && a < q, "cannot invert zero mod {q}");
    fp_pow(a, u64::from(q - 2), q)
}

/// Polynomial operations over F_q for separability testing (degree <= 4).
fn poly_trim(p: &mut Vec<u32>) {
    while p.last().copied() == Some(0) {
        p.pop();
    }
}

fn poly_gcd(mut a: Vec<u32>, mut b: Vec<u32>, q: u32) -> Vec<u32> {
    poly_trim(&mut a);
    poly_trim(&mut b);
    while !b.is_empty() {
        let mut r = a;
        let b_deg = b.len() - 1;
        let b_lead_inv = fp_inv(b[b_deg], q);
        while r.len() >= b.len() {
            let r_deg = r.len() - 1;
            let coeff = fp_mul(r[r_deg], b_lead_inv, q);
            let shift = r_deg - b_deg;
            for (i, &bi) in b.iter().enumerate() {
                let term = fp_mul(coeff, bi, q);
                r[shift + i] = fp_sub(r[shift + i], term, q);
            }
            poly_trim(&mut r);
        }
        a = b;
        b = r;
    }
    a
}

/// Returns true iff f(x) = c0 + c1*x + c2*x^2 + c3*x^3 + c4*x^4 is degree 4 and separable over F_q.
pub fn is_separable_quartic(c: [u32; 5], q: u32) -> bool {
    if c[4] == 0 {
        return false;
    }
    let f = c.to_vec();
    let df = vec![
        c[1] % q,
        fp_mul(2, c[2], q),
        fp_mul(3, c[3], q),
        fp_mul(4, c[4], q),
    ];
    poly_gcd(f, df, q).len() == 1
}

/// Depress a quartic f(x) = c0 + c1*x + c2*x^2 + c3*x^3 + c4*x^4 (c4 != 0, gcd(4, q) = 1)
/// into (lambda_class, [d0, d1, d2]) such that f(x - c3/(4*c4)) = c4 * (x^4 + d2*x^2 + d1*x + d0).
pub fn depress_quartic(c: [u32; 5], q: u32, g: u32) -> (u8, [u32; 3]) {
    let c4_inv = fp_inv(c[4], q);
    let a = [
        fp_mul(c[0], c4_inv, q),
        fp_mul(c[1], c4_inv, q),
        fp_mul(c[2], c4_inv, q),
        fp_mul(c[3], c4_inv, q),
    ];
    let shift = fp_sub(0, fp_mul(a[3], fp_inv(4 % q, q), q), q);
    let s2 = fp_mul(shift, shift, q);
    let s3 = fp_mul(s2, shift, q);
    let s4 = fp_mul(s2, s2, q);
    // x^4 + a3*x^3 + a2*x^2 + a1*x + a0 evaluated at (t + shift)
    let d0 = fp_add(
        fp_add(s4, fp_mul(a[3], s3, q), q),
        fp_add(
            fp_mul(a[2], s2, q),
            fp_add(fp_mul(a[1], shift, q), a[0], q),
            q,
        ),
        q,
    );
    let d1 = fp_add(
        fp_add(fp_mul(4 % q, s3, q), fp_mul(fp_mul(3, a[3], q), s2, q), q),
        fp_add(fp_mul(fp_mul(2, a[2], q), shift, q), a[1], q),
        q,
    );
    let d2 = fp_add(
        fp_add(fp_mul(6 % q, s2, q), fp_mul(fp_mul(3, a[3], q), shift, q), q),
        a[2],
        q,
    );
    let lambda_class = cubic_class_fq(c[4], q, g);
    (lambda_class, [d0, d1, d2])
}

/// Least primitive root mod prime q (for small primes).
pub fn primitive_root(q: u32) -> u32 {
    let phi = q - 1;
    let mut factors = Vec::new();
    let mut n = phi;
    let mut d = 2;
    while d * d <= n {
        if n.is_multiple_of(d) {
            factors.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        factors.push(n);
    }
    'outer: for g in 2..q {
        for &fac in &factors {
            if fp_pow(g, u64::from(phi / fac), q) == 1 {
                continue 'outer;
            }
        }
        return g;
    }
    unreachable!("no primitive root found for prime {q}");
}

/// Cubic character class s in {0, 1, 2} of nonzero a in F_q, such that a^((q-1)/3) = omega^s
/// where omega = g^((q-1)/3).
pub fn cubic_class_fq(a: u32, q: u32, g: u32) -> u8 {
    assert!(a != 0 && a < q);
    let omega = fp_pow(g, u64::from((q - 1) / 3), q);
    let omega2 = fp_mul(omega, omega, q);
    let v = fp_pow(a, u64::from((q - 1) / 3), q);
    if v == 1 {
        0
    } else if v == omega {
        1
    } else if v == omega2 {
        2
    } else {
        unreachable!("not a cube root of unity mod {q}: {v}");
    }
}

/// F_{q^2} = F_q[u] / (u^2 - non_sq) with q odd.
#[derive(Clone, Debug)]
pub struct Fq2 {
    pub q: u32,
    pub non_sq: u32,
}

impl Fq2 {
    pub fn new(q: u32) -> Self {
        let mut non_sq = 2;
        while fp_pow(non_sq, u64::from((q - 1) / 2), q) == 1 {
            non_sq += 1;
        }
        Self { q, non_sq }
    }

    #[inline]
    pub fn add(&self, a: [u32; 2], b: [u32; 2]) -> [u32; 2] {
        [fp_add(a[0], b[0], self.q), fp_add(a[1], b[1], self.q)]
    }

    #[inline]
    pub fn mul(&self, a: [u32; 2], b: [u32; 2]) -> [u32; 2] {
        let q = self.q;
        let c0 = fp_add(
            fp_mul(a[0], b[0], q),
            fp_mul(self.non_sq, fp_mul(a[1], b[1], q), q),
            q,
        );
        let c1 = fp_add(fp_mul(a[0], b[1], q), fp_mul(a[1], b[0], q), q);
        [c0, c1]
    }

    pub fn pow(&self, mut base: [u32; 2], mut exp: u64) -> [u32; 2] {
        let mut acc = [1, 0];
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    #[inline]
    pub fn idx(&self, a: [u32; 2]) -> usize {
        (a[0] + a[1] * self.q) as usize
    }
}

/// F_{q^3} = F_q[v] / (v^3 - non_cube) with q = 1 mod 3.
/// Since 3 | (q - 1), x^3 - non_cube is irreducible iff non_cube is a cubic non-residue in F_q.
#[derive(Clone, Debug)]
pub struct Fq3 {
    pub q: u32,
    pub non_cube: u32,
}

impl Fq3 {
    pub fn new(q: u32, g: u32) -> Self {
        assert_eq!((q - 1) % 3, 0);
        Self { q, non_cube: g }
    }

    #[inline]
    pub fn add(&self, a: [u32; 3], b: [u32; 3]) -> [u32; 3] {
        [
            fp_add(a[0], b[0], self.q),
            fp_add(a[1], b[1], self.q),
            fp_add(a[2], b[2], self.q),
        ]
    }

    #[inline]
    pub fn mul(&self, a: [u32; 3], b: [u32; 3]) -> [u32; 3] {
        let q = self.q;
        let nc = self.non_cube;
        let c0 = fp_add(
            fp_mul(a[0], b[0], q),
            fp_mul(
                nc,
                fp_add(fp_mul(a[1], b[2], q), fp_mul(a[2], b[1], q), q),
                q,
            ),
            q,
        );
        let c1 = fp_add(
            fp_add(fp_mul(a[0], b[1], q), fp_mul(a[1], b[0], q), q),
            fp_mul(nc, fp_mul(a[2], b[2], q), q),
            q,
        );
        let c2 = fp_add(
            fp_add(fp_mul(a[0], b[2], q), fp_mul(a[2], b[0], q), q),
            fp_mul(a[1], b[1], q),
            q,
        );
        [c0, c1, c2]
    }

    pub fn pow(&self, mut base: [u32; 3], mut exp: u64) -> [u32; 3] {
        let mut acc = [1, 0, 0];
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.mul(base, base);
            exp >>= 1;
        }
        acc
    }

    #[inline]
    pub fn idx(&self, a: [u32; 3]) -> usize {
        (a[0] + a[1] * self.q + a[2] * self.q * self.q) as usize
    }
}

/// Precomputed lookup tables for fast exact Picard curve point counting over F_q, F_{q^2}, F_{q^3}.
pub struct PicardCounter {
    pub q: u32,
    pub g: u32,
    pub omega: u32,
    pub omega2: u32,
    pub fq1_chi: Vec<u8>,
    pub fq1_x2: Vec<u32>,
    pub fq1_x4: Vec<u32>,
    pub fq2: Fq2,
    pub fq2_chi: Vec<u8>,
    pub fq2_x0: Vec<u32>,
    pub fq2_x1: Vec<u32>,
    pub fq2_x2_0: Vec<u32>,
    pub fq2_x2_1: Vec<u32>,
    pub fq2_x4_0: Vec<u32>,
    pub fq2_x4_1: Vec<u32>,
    pub fq3: Fq3,
    pub fq3_chi: Vec<u8>,
    pub fq3_x0: Vec<u32>,
    pub fq3_x1: Vec<u32>,
    pub fq3_x2: Vec<u32>,
    pub fq3_x2_0: Vec<u32>,
    pub fq3_x2_1: Vec<u32>,
    pub fq3_x2_2: Vec<u32>,
    pub fq3_x4_0: Vec<u32>,
    pub fq3_x4_1: Vec<u32>,
    pub fq3_x4_2: Vec<u32>,
}

impl PicardCounter {
    pub fn new(q: u32) -> Self {
        let g = primitive_root(q);
        let omega = fp_pow(g, u64::from((q - 1) / 3), q);
        let omega2 = fp_mul(omega, omega, q);

        // F_q tables
        let mut fq1_chi = vec![0u8; q as usize];
        let mut fq1_x2 = vec![0u32; q as usize];
        let mut fq1_x4 = vec![0u32; q as usize];
        fq1_chi[0] = 3;
        for x in 0..q {
            let x2 = fp_mul(x, x, q);
            let x4 = fp_mul(x2, x2, q);
            fq1_x2[x as usize] = x2;
            fq1_x4[x as usize] = x4;
            if x != 0 {
                fq1_chi[x as usize] = cubic_class_fq(x, q, g);
            }
        }

        // F_{q^2} tables
        let fq2 = Fq2::new(q);
        let n2 = (q * q) as usize;
        let exp2 = (u64::from(q) * u64::from(q) - 1) / 3;
        let mut fq2_chi = vec![0u8; n2];
        let mut fq2_x0 = vec![0u32; n2];
        let mut fq2_x1 = vec![0u32; n2];
        let mut fq2_x2_0 = vec![0u32; n2];
        let mut fq2_x2_1 = vec![0u32; n2];
        let mut fq2_x4_0 = vec![0u32; n2];
        let mut fq2_x4_1 = vec![0u32; n2];
        for c1 in 0..q {
            for c0 in 0..q {
                let x = [c0, c1];
                let id = fq2.idx(x);
                let x2 = fq2.mul(x, x);
                let x4 = fq2.mul(x2, x2);
                fq2_x0[id] = c0;
                fq2_x1[id] = c1;
                fq2_x2_0[id] = x2[0];
                fq2_x2_1[id] = x2[1];
                fq2_x4_0[id] = x4[0];
                fq2_x4_1[id] = x4[1];
                if c0 == 0 && c1 == 0 {
                    fq2_chi[id] = 3;
                } else {
                    let v = fq2.pow(x, exp2);
                    debug_assert_eq!(v[1], 0);
                    fq2_chi[id] = if v[0] == 1 {
                        0
                    } else if v[0] == omega {
                        1
                    } else if v[0] == omega2 {
                        2
                    } else {
                        unreachable!("bad F_q^2 cubic character");
                    };
                }
            }
        }

        // F_{q^3} tables
        let fq3 = Fq3::new(q, g);
        let n3 = (q * q * q) as usize;
        let exp3 = (u64::from(q) * u64::from(q) * u64::from(q) - 1) / 3;
        let mut fq3_chi = vec![0u8; n3];
        let mut fq3_x0 = vec![0u32; n3];
        let mut fq3_x1 = vec![0u32; n3];
        let mut fq3_x2 = vec![0u32; n3];
        let mut fq3_x2_0 = vec![0u32; n3];
        let mut fq3_x2_1 = vec![0u32; n3];
        let mut fq3_x2_2 = vec![0u32; n3];
        let mut fq3_x4_0 = vec![0u32; n3];
        let mut fq3_x4_1 = vec![0u32; n3];
        let mut fq3_x4_2 = vec![0u32; n3];
        for c2 in 0..q {
            for c1 in 0..q {
                for c0 in 0..q {
                    let x = [c0, c1, c2];
                    let id = fq3.idx(x);
                    let x2 = fq3.mul(x, x);
                    let x4 = fq3.mul(x2, x2);
                    fq3_x0[id] = c0;
                    fq3_x1[id] = c1;
                    fq3_x2[id] = c2;
                    fq3_x2_0[id] = x2[0];
                    fq3_x2_1[id] = x2[1];
                    fq3_x2_2[id] = x2[2];
                    fq3_x4_0[id] = x4[0];
                    fq3_x4_1[id] = x4[1];
                    fq3_x4_2[id] = x4[2];
                    if c0 == 0 && c1 == 0 && c2 == 0 {
                        fq3_chi[id] = 3;
                    } else {
                        let v = fq3.pow(x, exp3);
                        debug_assert!(v[1] == 0 && v[2] == 0);
                        fq3_chi[id] = if v[0] == 1 {
                            0
                        } else if v[0] == omega {
                            1
                        } else if v[0] == omega2 {
                            2
                        } else {
                            unreachable!("bad F_q^3 cubic character");
                        };
                    }
                }
            }
        }

        Self {
            q,
            g,
            omega,
            omega2,
            fq1_chi,
            fq1_x2,
            fq1_x4,
            fq2,
            fq2_chi,
            fq2_x0,
            fq2_x1,
            fq2_x2_0,
            fq2_x2_1,
            fq2_x4_0,
            fq2_x4_1,
            fq3,
            fq3_chi,
            fq3_x0,
            fq3_x1,
            fq3_x2,
            fq3_x2_0,
            fq3_x2_1,
            fq3_x2_2,
            fq3_x4_0,
            fq3_x4_1,
            fq3_x4_2,
        }
    }

    /// Histogram of cubic characters [count(omega^0), count(omega^1), count(omega^2), count(0)]
    /// for depressed monic quartic f(x) = x^4 + d2*x^2 + d1*x + d0 over F_q.
    #[inline]
    pub fn hist_fq1(&self, d0: u32, d1: u32, d2: u32) -> [u32; 4] {
        let q = self.q;
        let mut h = [0u32; 4];
        for x in 0..q {
            let xi = x as usize;
            let v = (self.fq1_x4[xi] + d2 * self.fq1_x2[xi] + d1 * x + d0) % q;
            h[self.fq1_chi[v as usize] as usize] += 1;
        }
        h
    }

    /// Histogram over F_{q^2} for depressed monic quartic f(x) = x^4 + d2*x^2 + d1*x + d0.
    #[inline]
    pub fn hist_fq2(&self, d0: u32, d1: u32, d2: u32) -> [u32; 4] {
        let q = self.q;
        let n = (q * q) as usize;
        let mut h = [0u32; 4];
        for i in 0..n {
            let v0 = (self.fq2_x4_0[i] + d2 * self.fq2_x2_0[i] + d1 * self.fq2_x0[i] + d0) % q;
            let v1 = (self.fq2_x4_1[i] + d2 * self.fq2_x2_1[i] + d1 * self.fq2_x1[i]) % q;
            let idx = (v0 + v1 * q) as usize;
            h[self.fq2_chi[idx] as usize] += 1;
        }
        h
    }

    /// Histogram over F_{q^3} for depressed monic quartic f(x) = x^4 + d2*x^2 + d1*x + d0.
    #[inline]
    pub fn hist_fq3(&self, d0: u32, d1: u32, d2: u32) -> [u32; 4] {
        let q = self.q;
        let n = (q * q * q) as usize;
        let q2 = q * q;
        let mut h = [0u32; 4];
        for i in 0..n {
            let v0 = (self.fq3_x4_0[i] + d2 * self.fq3_x2_0[i] + d1 * self.fq3_x0[i] + d0) % q;
            let v1 = (self.fq3_x4_1[i] + d2 * self.fq3_x2_1[i] + d1 * self.fq3_x1[i]) % q;
            let v2 = (self.fq3_x4_2[i] + d2 * self.fq3_x2_2[i] + d1 * self.fq3_x2[i]) % q;
            let idx = (v0 + v1 * q + v2 * q2) as usize;
            h[self.fq3_chi[idx] as usize] += 1;
        }
        h
    }

    /// Exact point count #C_lambda(F_q) for twist class s in {0, 1, 2}.
    #[inline]
    pub fn count_fq1(&self, h1: [u32; 4], s: u8) -> i64 {
        let r = ((3 - s) % 3) as usize;
        i64::from(1 + h1[3] + 3 * h1[r])
    }

    /// Exact point count #C_lambda(F_{q^2}) for twist class s in {0, 1, 2}.
    /// Since q + 1 == 2 (mod 3), the character of lambda over F_{q^2} is 2*s (mod 3).
    #[inline]
    pub fn count_fq2(&self, h2: [u32; 4], s: u8) -> i64 {
        let r = ((3 - (2 * s) % 3) % 3) as usize;
        i64::from(1 + h2[3] + 3 * h2[r])
    }

    /// Exact point count #C_lambda(F_{q^3}).
    /// Since q^2 + q + 1 == 0 (mod 3), every lambda in F_q^* is a cube in F_{q^3}^*.
    #[inline]
    pub fn count_fq3(&self, h3: [u32; 4]) -> i64 {
        i64::from(1 + h3[3] + 3 * h3[0])
    }

    /// Compute exact (a1, a2, a3) of L(T) = 1 + a1*T + a2*T^2 + a3*T^3 + q*a2*T^4 + q^2*a1*T^5 + q^3*T^6.
    pub fn lpoly_coeffs(&self, n1: i64, n2: i64, n3: i64) -> (i64, i64, i64) {
        let q = i64::from(self.q);
        let q2 = q * q;
        let q3 = q2 * q;
        let s1 = q + 1 - n1;
        let s2 = q2 + 1 - n2;
        let s3 = q3 + 1 - n3;
        let a1 = -s1;
        let num2 = a1 * a1 - s2;
        assert_eq!(num2 % 2, 0, "a2 divisibility failed");
        let a2 = num2 / 2;
        let num3 = a1 * a1 * a1 - 3 * a1 * s2 - 2 * s3;
        assert_eq!(num3 % 6, 0, "a3 divisibility failed");
        let a3 = num3 / 6;
        (a1, a2, a3)
    }

    /// Compute exact (a1, a2) only.
    #[inline]
    pub fn a1_a2(&self, n1: i64, n2: i64) -> (i64, i64) {
        let q = i64::from(self.q);
        let s1 = q + 1 - n1;
        let s2 = q * q + 1 - n2;
        let a1 = -s1;
        let num2 = a1 * a1 - s2;
        debug_assert_eq!(num2 % 2, 0);
        (a1, num2 / 2)
    }
}

/// Exact set of distinct ordinary non-subfield Res_{F_{q^3}/F_q}(E) traces t_E.
pub fn ordinary_nonsubfield_traces(q: u32) -> BTreeSet<i64> {
    let qi = i64::from(q);
    let q3 = qi * qi * qi;
    let bound3 = (2.0 * (q3 as f64).sqrt()).floor() as i64;
    let bound1 = (2.0 * (qi as f64).sqrt()).floor() as i64;

    let mut subfield = BTreeSet::new();
    for t0 in -bound1..=bound1 {
        let t3 = t0 * t0 * t0 - 3 * qi * t0;
        subfield.insert(t3);
    }

    let mut targets = BTreeSet::new();
    for t in -bound3..=bound3 {
        if t * t <= 4 * q3 && t % qi != 0 && !subfield.contains(&t) {
            targets.insert(t);
        }
    }
    targets
}

/// Classify affine automorphism stabilizer fixing infinity for depressed y^3 = lambda*(x^4 + d2*x^2 + d1*x + d0).
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum AutClass {
    C3Generic,
    C6ExtraC2,
    C9ExtraC3,
    C12ExtraC4,
}

pub fn classify_aut(d0: u32, d1: u32, d2: u32) -> AutClass {
    if d1 == 0 && d2 == 0 {
        AutClass::C12ExtraC4
    } else if d2 == 0 && d0 == 0 {
        AutClass::C9ExtraC3
    } else if d1 == 0 {
        AutClass::C6ExtraC2
    } else {
        AutClass::C3Generic
    }
}

#[derive(Clone, Debug)]
pub struct PrimeSummary {
    pub q: u32,
    pub primitive_root: u32,
    pub exhaust_total_checked: u64,
    pub exhaust_smooth_curves: u64,
    pub exhaust_mod3_congruence_ok: u64,
    pub exhaust_slice_a1_a2_zero: u64,
    pub exhaust_slice_rate: f64,
    pub one_over_q2: f64,
    pub exhaust_slice_ratio_to_1_over_q2: f64,
    pub target_ordinary_nonsubfield_count: usize,
    pub matched_distinct_traces: usize,
    pub matched_coverage: f64,
    pub matched_curve_instances: u64,
    pub matched_distinct_mod3: [usize; 3],
    pub matched_curves_mod3: [u64; 3],
    pub target_distinct_mod3: [usize; 3],
    pub matched_aut_counts: BTreeMap<String, u64>,
    pub matched_aut_distinct_traces: BTreeMap<String, usize>,
    pub sample_curves_requested: u64,
    pub sample_trials: u64,
    pub sample_smooth_curves: u64,
    pub sample_mod3_congruence_ok: u64,
    pub sample_slice_a1_a2_zero: u64,
    pub sample_slice_rate: f64,
    pub sample_matched_distinct_traces: usize,
    pub sample_matched_curves_mod3: [u64; 3],
    pub sample_subset_of_exhaustive: bool,
    pub root_count_hist_on_slice: BTreeMap<u32, u64>,
    pub slice_t_e_min: Option<i64>,
    pub slice_t_e_max: Option<i64>,
    pub sample_slice_matched_curves: u64,
}

fn aut_name(c: AutClass) -> &'static str {
    match c {
        AutClass::C3Generic => "C3_generic",
        AutClass::C6ExtraC2 => "C6_extra_C2",
        AutClass::C9ExtraC3 => "C9_extra_C3",
        AutClass::C12ExtraC4 => "C12_extra_C4",
    }
}

pub fn run_prime(q: u32, samples_per_prime: u64, seed: u64) -> PrimeSummary {
    let counter = PicardCounter::new(q);
    let targets = ordinary_nonsubfield_traces(q);
    let mut target_distinct_mod3 = [0usize; 3];
    for &t in &targets {
        target_distinct_mod3[t.rem_euclid(3) as usize] += 1;
    }

    let mut exhaust_total_checked = 0u64;
    let mut exhaust_smooth_curves = 0u64;
    let mut exhaust_mod3_congruence_ok = 0u64;
    let mut exhaust_slice_a1_a2_zero = 0u64;
    let mut matched_curves_mod3 = [0u64; 3];
    let mut matched_curve_instances = 0u64;
    let mut matched_traces: BTreeSet<i64> = BTreeSet::new();
    let mut matched_aut_counts: BTreeMap<String, u64> = BTreeMap::new();
    let mut matched_aut_traces: BTreeMap<String, BTreeSet<i64>> = BTreeMap::new();
    let mut root_count_hist_on_slice: BTreeMap<u32, u64> = BTreeMap::new();
    let mut slice_t_e_min: Option<i64> = None;
    let mut slice_t_e_max: Option<i64> = None;

    for name in ["C3_generic", "C6_extra_C2", "C9_extra_C3", "C12_extra_C4"] {
        matched_aut_counts.insert(name.to_string(), 0);
        matched_aut_traces.insert(name.to_string(), BTreeSet::new());
    }

    // Exhaustive over all depressed monic quartics x^4 + d2*x^2 + d1*x + d0 and all 3 cubic twists.
    for d2 in 0..q {
        for d1 in 0..q {
            for d0 in 0..q {
                exhaust_total_checked += 3;
                if !is_separable_quartic([d0, d1, d2, 0, 1], q) {
                    continue;
                }
                let h1 = counter.hist_fq1(d0, d1, d2);
                let h2 = counter.hist_fq2(d0, d1, d2);
                let mut slice_hits = [false; 3];
                for s in 0u8..3 {
                    exhaust_smooth_curves += 1;
                    let n1 = counter.count_fq1(h1, s);
                    if n1.rem_euclid(3) == i64::from((1 + h1[3]) % 3) {
                        exhaust_mod3_congruence_ok += 1;
                    }
                    let n2 = counter.count_fq2(h2, s);
                    let (a1, a2) = counter.a1_a2(n1, n2);
                    if a1 == 0 && a2 == 0 {
                        exhaust_slice_a1_a2_zero += 1;
                        slice_hits[s as usize] = true;
                        *root_count_hist_on_slice.entry(h1[3]).or_insert(0) += 1;
                    }
                }
                if slice_hits.iter().any(|&b| b) {
                    let h3 = counter.hist_fq3(d0, d1, d2);
                    let n3 = counter.count_fq3(h3);
                    let aut = aut_name(classify_aut(d0, d1, d2));
                    for s in 0u8..3 {
                        if !slice_hits[s as usize] {
                            continue;
                        }
                        let n1 = counter.count_fq1(h1, s);
                        let n2 = counter.count_fq2(h2, s);
                        let (a1, a2, a3) = counter.lpoly_coeffs(n1, n2, n3);
                        debug_assert_eq!(a1, 0);
                        debug_assert_eq!(a2, 0);
                        let t_e = -a3;
                        slice_t_e_min = Some(slice_t_e_min.map_or(t_e, |m| m.min(t_e)));
                        slice_t_e_max = Some(slice_t_e_max.map_or(t_e, |m| m.max(t_e)));
                        if targets.contains(&t_e) {
                            matched_curve_instances += 1;
                            matched_traces.insert(t_e);
                            matched_curves_mod3[t_e.rem_euclid(3) as usize] += 1;
                            *matched_aut_counts.entry(aut.to_string()).or_insert(0) += 1;
                            matched_aut_traces
                                .entry(aut.to_string())
                                .or_default()
                                .insert(t_e);
                        }
                    }
                }
            }
        }
    }

    let mut matched_distinct_mod3 = [0usize; 3];
    for &t in &matched_traces {
        matched_distinct_mod3[t.rem_euclid(3) as usize] += 1;
    }
    let matched_aut_distinct_traces = matched_aut_traces
        .into_iter()
        .map(|(k, v)| (k, v.len()))
        .collect();

    // Sampled verification arm over general y^3 = c4*x^4 + c3*x^3 + c2*x^2 + c1*x + c0 (c4 != 0).
    let mut rng = SplitMix64::new(seed);
    let mut sample_trials = 0u64;
    let mut sample_smooth_curves = 0u64;
    let mut sample_mod3_congruence_ok = 0u64;
    let mut sample_slice_a1_a2_zero = 0u64;
    let mut sample_slice_matched_curves = 0u64;
    let mut sample_matched_curves_mod3 = [0u64; 3];
    let mut sample_matched_traces: BTreeSet<i64> = BTreeSet::new();

    // Cache h1/h2/n3 by (d0, d1, d2) so the 200,000-curve general sampling arm runs in milliseconds.
    let cache_len = (q * q * q) as usize;
    let mut h1_cache: Vec<Option<[u32; 4]>> = vec![None; cache_len];
    let mut h2_cache: Vec<Option<[u32; 4]>> = vec![None; cache_len];
    let mut n3_cache: Vec<Option<i64>> = vec![None; cache_len];

    while sample_smooth_curves < samples_per_prime {
        sample_trials += 1;
        let c0 = rng.next_mod(q);
        let c1 = rng.next_mod(q);
        let c2 = rng.next_mod(q);
        let c3 = rng.next_mod(q);
        let c4 = 1 + rng.next_mod(q - 1);
        let (s, [d0, d1, d2]) = depress_quartic([c0, c1, c2, c3, c4], q, counter.g);
        let key = (d0 + d1 * q + d2 * q * q) as usize;
        let h1 = if let Some(h) = h1_cache[key] {
            h
        } else {
            if !is_separable_quartic([d0, d1, d2, 0, 1], q) {
                continue;
            }
            let h = counter.hist_fq1(d0, d1, d2);
            h1_cache[key] = Some(h);
            h
        };
        sample_smooth_curves += 1;
        let n1 = counter.count_fq1(h1, s);
        if n1.rem_euclid(3) == i64::from((1 + h1[3]) % 3) {
            sample_mod3_congruence_ok += 1;
        }
        let h2 = if let Some(h) = h2_cache[key] {
            h
        } else {
            let h = counter.hist_fq2(d0, d1, d2);
            h2_cache[key] = Some(h);
            h
        };
        let n2 = counter.count_fq2(h2, s);
        let (a1, a2) = counter.a1_a2(n1, n2);
        if a1 == 0 && a2 == 0 {
            sample_slice_a1_a2_zero += 1;
            let n3 = if let Some(v) = n3_cache[key] {
                v
            } else {
                let v = counter.count_fq3(counter.hist_fq3(d0, d1, d2));
                n3_cache[key] = Some(v);
                v
            };
            let (_, _, a3) = counter.lpoly_coeffs(n1, n2, n3);
            let t_e = -a3;
            if targets.contains(&t_e) {
                sample_slice_matched_curves += 1;
                sample_matched_traces.insert(t_e);
                sample_matched_curves_mod3[t_e.rem_euclid(3) as usize] += 1;
            }
        }
    }

    let exhaust_slice_rate = (exhaust_slice_a1_a2_zero as f64) / (exhaust_smooth_curves as f64);
    let one_over_q2 = 1.0 / f64::from(q * q);
    let matched_coverage = (matched_traces.len() as f64) / (targets.len() as f64);
    let sample_slice_rate = (sample_slice_a1_a2_zero as f64) / (sample_smooth_curves as f64);
    let sample_subset_of_exhaustive = sample_matched_traces.is_subset(&matched_traces);

    PrimeSummary {
        q,
        primitive_root: counter.g,
        exhaust_total_checked,
        exhaust_smooth_curves,
        exhaust_mod3_congruence_ok,
        exhaust_slice_a1_a2_zero,
        exhaust_slice_rate,
        one_over_q2,
        exhaust_slice_ratio_to_1_over_q2: exhaust_slice_rate / one_over_q2,
        target_ordinary_nonsubfield_count: targets.len(),
        matched_distinct_traces: matched_traces.len(),
        matched_coverage,
        matched_curve_instances,
        matched_distinct_mod3,
        matched_curves_mod3,
        target_distinct_mod3,
        matched_aut_counts,
        matched_aut_distinct_traces,
        sample_curves_requested: samples_per_prime,
        sample_trials,
        sample_smooth_curves,
        sample_mod3_congruence_ok,
        sample_slice_a1_a2_zero,
        sample_slice_rate,
        sample_matched_distinct_traces: sample_matched_traces.len(),
        sample_matched_curves_mod3,
        sample_subset_of_exhaustive,
        root_count_hist_on_slice,
        slice_t_e_min,
        slice_t_e_max,
        sample_slice_matched_curves,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute_fq1(q: u32, lambda: u32, d0: u32, d1: u32, d2: u32) -> i64 {
        let mut count = 1i64; // point at infinity
        for x in 0..q {
            let x2 = fp_mul(x, x, q);
            let x4 = fp_mul(x2, x2, q);
            let rhs = fp_mul(
                lambda,
                fp_add(fp_add(x4, fp_mul(d2, x2, q), q), fp_add(fp_mul(d1, x, q), d0, q), q),
                q,
            );
            for y in 0..q {
                let y3 = fp_mul(fp_mul(y, y, q), y, q);
                if y3 == rhs {
                    count += 1;
                }
            }
        }
        count
    }

    fn brute_fq2(q: u32, lambda: u32, d0: u32, d1: u32, d2: u32) -> i64 {
        let f = Fq2::new(q);
        let mut count = 1i64;
        let lam = [lambda, 0];
        let dd0 = [d0, 0];
        let dd1 = [d1, 0];
        let dd2 = [d2, 0];
        for x1 in 0..q {
            for x0 in 0..q {
                let x = [x0, x1];
                let x2 = f.mul(x, x);
                let x4 = f.mul(x2, x2);
                let inner = f.add(f.add(x4, f.mul(dd2, x2)), f.add(f.mul(dd1, x), dd0));
                let rhs = f.mul(lam, inner);
                for y1 in 0..q {
                    for y0 in 0..q {
                        let y = [y0, y1];
                        let y3 = f.mul(f.mul(y, y), y);
                        if y3 == rhs {
                            count += 1;
                        }
                    }
                }
            }
        }
        count
    }

    fn brute_fq3(q: u32, g: u32, lambda: u32, d0: u32, d1: u32, d2: u32) -> i64 {
        let f = Fq3::new(q, g);
        let lam = [lambda, 0, 0];
        let dd0 = [d0, 0, 0];
        let dd1 = [d1, 0, 0];
        let dd2 = [d2, 0, 0];
        // Precompute cube counts in F_{q^3}
        let n3 = (q * q * q) as usize;
        let mut cube_mult = vec![0i64; n3];
        for y2 in 0..q {
            for y1 in 0..q {
                for y0 in 0..q {
                    let y = [y0, y1, y2];
                    let y3 = f.mul(f.mul(y, y), y);
                    cube_mult[f.idx(y3)] += 1;
                }
            }
        }
        let mut count = 1i64;
        for x2 in 0..q {
            for x1 in 0..q {
                for x0 in 0..q {
                    let x = [x0, x1, x2];
                    let x2p = f.mul(x, x);
                    let x4 = f.mul(x2p, x2p);
                    let inner = f.add(f.add(x4, f.mul(dd2, x2p)), f.add(f.mul(dd1, x), dd0));
                    let rhs = f.mul(lam, inner);
                    count += cube_mult[f.idx(rhs)];
                }
            }
        }
        count
    }

    #[test]
    fn fast_counts_match_brute_force_q7_and_q13() {
        for q in [7u32, 13u32] {
            let c = PicardCounter::new(q);
            let mut rng = SplitMix64::new(0x1234_5678 + u64::from(q));
            let mut checked = 0;
            while checked < 8 {
                let d0 = rng.next_mod(q);
                let d1 = rng.next_mod(q);
                let d2 = rng.next_mod(q);
                if !is_separable_quartic([d0, d1, d2, 0, 1], q) {
                    continue;
                }
                let h1 = c.hist_fq1(d0, d1, d2);
                let h2 = c.hist_fq2(d0, d1, d2);
                let h3 = c.hist_fq3(d0, d1, d2);
                for s in 0u8..3 {
                    let lambda = fp_pow(c.g, u64::from(s), q);
                    let n1 = c.count_fq1(h1, s);
                    let n2 = c.count_fq2(h2, s);
                    let n3 = c.count_fq3(h3);
                    assert_eq!(n1, brute_fq1(q, lambda, d0, d1, d2));
                    assert_eq!(n2, brute_fq2(q, lambda, d0, d1, d2));
                    assert_eq!(n3, brute_fq3(q, c.g, lambda, d0, d1, d2));
                    assert_eq!(n1.rem_euclid(3), i64::from((1 + h1[3]) % 3));
                    let _ = c.lpoly_coeffs(n1, n2, n3);
                }
                checked += 1;
            }
        }
    }

    #[test]
    fn depress_quartic_preserves_counts() {
        let q = 13u32;
        let c = PicardCounter::new(q);
        let raw = [5u32, 3, 11, 7, 4];
        assert!(is_separable_quartic(raw, q));
        let (s, [d0, d1, d2]) = depress_quartic(raw, q, c.g);
        let h1 = c.hist_fq1(d0, d1, d2);
        let fast = c.count_fq1(h1, s);
        let mut brute = 1i64;
        for x in 0..q {
            let x2 = fp_mul(x, x, q);
            let x3 = fp_mul(x2, x, q);
            let x4 = fp_mul(x2, x2, q);
            let rhs = (raw[0] + raw[1] * x + raw[2] * x2 + raw[3] * x3 + raw[4] * x4) % q;
            for y in 0..q {
                if fp_mul(fp_mul(y, y, q), y, q) == rhs {
                    brute += 1;
                }
            }
        }
        assert_eq!(fast, brute);
    }

    #[test]
    fn target_counts_sanity() {
        let t7 = ordinary_nonsubfield_traces(7);
        assert!(!t7.is_empty());
        for &t in &t7 {
            assert_ne!(t % 7, 0);
            assert!(t * t <= 4 * 343);
        }
    }

    #[test]
    fn aut_classification() {
        assert_eq!(classify_aut(1, 0, 0), AutClass::C12ExtraC4);
        assert_eq!(classify_aut(0, 1, 0), AutClass::C9ExtraC3);
        assert_eq!(classify_aut(2, 0, 3), AutClass::C6ExtraC2);
        assert_eq!(classify_aut(2, 1, 3), AutClass::C3Generic);
    }
}
