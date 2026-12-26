#![forbid(unsafe_code)]

use std::collections::BTreeMap;

/// Deterministic SplitMix64 PRNG (frozen in SEEDS.json).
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

    pub fn next_usize(&mut self, bound: usize) -> usize {
        if bound <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % bound
    }
}

/// Binary field GF(2^n) defined by an irreducible polynomial `modulus` of degree `n`.
#[derive(Clone, Copy, Debug)]
pub struct Gf2n {
    pub n: usize,
    pub modulus: u32,
}

impl Gf2n {
    pub fn new(n: usize, modulus: u32) -> Self {
        assert!((1..=16).contains(&n));
        assert_eq!((modulus >> n), 1);
        Self { n, modulus }
    }

    #[cfg(test)]
    #[inline]
    pub fn add(self, a: u32, b: u32) -> u32 {
        a ^ b
    }

    #[inline]
    pub fn mul(self, a: u32, b: u32) -> u32 {
        let mut raw: u32 = 0;
        for i in 0..self.n {
            if ((b >> i) & 1) != 0 {
                raw ^= a << i;
            }
        }
        for i in (self.n..=(2 * self.n - 2)).rev() {
            if ((raw >> i) & 1) != 0 {
                raw ^= self.modulus << (i - self.n);
            }
        }
        raw
    }

    #[inline]
    pub fn sq(self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(self, mut base: u32, mut exp: u32) -> u32 {
        let mut acc: u32 = 1;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    pub fn inv(self, a: u32) -> u32 {
        assert!(a != 0);
        let exp = (1u32 << self.n) - 2;
        self.pow(a, exp)
    }

    pub fn trace(self, a: u32) -> u32 {
        let mut acc = 0u32;
        let mut cur = a;
        for _ in 0..self.n {
            acc ^= cur;
            cur = self.sq(cur);
        }
        acc & 1
    }

    /// Check if `x` is the x-coordinate of a rational point on y^2 + x*y = x^3 + a2*x^2 + a6.
    pub fn has_curve_y(self, a2: u32, a6: u32, x: u32) -> bool {
        if x == 0 {
            return true;
        }
        let x2 = self.sq(x);
        let x3 = self.mul(x2, x);
        let rhs = x3 ^ self.mul(a2, x2) ^ a6;
        // y^2 + x*y = rhs <=> (y/x)^2 + (y/x) = rhs / x^2 <=> Tr(rhs / x^2) == 0.
        let z = self.mul(rhs, self.inv(x2));
        self.trace(z) == 0
    }

    pub fn curve_ys(self, a2: u32, a6: u32, x: u32) -> Vec<u32> {
        let x2 = self.sq(x);
        let rhs = self.mul(x2, x) ^ self.mul(a2, x2) ^ a6;
        let mut out = Vec::new();
        for y in 0..(1u32 << self.n) {
            if (self.sq(y) ^ self.mul(x, y)) == rhs {
                out.push(y);
            }
        }
        out
    }

    /// Evaluate S_3(x1, x2, x3) = (x1*x2 + x1*x3 + x2*x3)^2 + x1*x2*x3 + a6.
    #[cfg(test)]
    pub fn eval_s3(self, a6: u32, x1: u32, x2: u32, x3: u32) -> u32 {
        let e2 = self.mul(x1, x2) ^ self.mul(x1, x3) ^ self.mul(x2, x3);
        let e3 = self.mul(self.mul(x1, x2), x3);
        self.sq(e2) ^ e3 ^ a6
    }

    /// Evaluate symmetrized S_4(x1, x2, x3, x4) via resultant Res_X(S_3(x1,x2,X), S_3(x3,x4,X)).
    #[cfg(test)]
    pub fn eval_s4_resultant(self, a6: u32, x1: u32, x2: u32, x3: u32, x4: u32) -> u32 {
        let a = self.sq(x1 ^ x2);
        let b = self.mul(x1, x2);
        let c = self.sq(b) ^ a6;
        let d = self.sq(x3 ^ x4);
        let e = self.mul(x3, x4);
        let f = self.sq(e) ^ a6;
        let t1 = self.sq(self.mul(a, f) ^ self.mul(c, d));
        let t2 = self.mul(self.mul(a, e) ^ self.mul(b, d), self.mul(b, f) ^ self.mul(c, e));
        t1 ^ t2
    }
}

/// Polynomial with Boolean monomial masks (u16) and GF(2^n) coefficients (u32).
type FieldBoolPoly = BTreeMap<u16, u32>;

fn fbp_add(p: &FieldBoolPoly, q: &FieldBoolPoly) -> FieldBoolPoly {
    let mut r = p.clone();
    for (&m, &v) in q {
        let nv = r.get(&m).copied().unwrap_or(0) ^ v;
        if nv == 0 {
            r.remove(&m);
        } else {
            r.insert(m, nv);
        }
    }
    r
}

fn fbp_scale(gf: Gf2n, p: &FieldBoolPoly, c: u32) -> FieldBoolPoly {
    if c == 0 {
        return BTreeMap::new();
    }
    let mut r = BTreeMap::new();
    for (&m, &v) in p {
        let nv = gf.mul(v, c);
        if nv != 0 {
            r.insert(m, nv);
        }
    }
    r
}

fn fbp_mul(gf: Gf2n, p: &FieldBoolPoly, q: &FieldBoolPoly) -> FieldBoolPoly {
    let mut r: FieldBoolPoly = BTreeMap::new();
    for (&m1, &v1) in p {
        for (&m2, &v2) in q {
            let m = m1 | m2;
            let prod = gf.mul(v1, v2);
            let nv = r.get(&m).copied().unwrap_or(0) ^ prod;
            if nv == 0 {
                r.remove(&m);
            } else {
                r.insert(m, nv);
            }
        }
    }
    r
}

/// In characteristic 2 over a Boolean ring, (sum v_m m)^2 = sum v_m^2 m.
fn fbp_sq(gf: Gf2n, p: &FieldBoolPoly) -> FieldBoolPoly {
    let mut r = BTreeMap::new();
    for (&m, &v) in p {
        let nv = gf.sq(v);
        if nv != 0 {
            r.insert(m, nv);
        }
    }
    r
}

/// Weil descent of S_3(x_1, x_2, x_R) = 0 with x_1, x_2 in (shift + span(basis)).
/// Returns `n` Boolean component equations (each a sorted Vec<u16> of monomial masks).
/// Variable layout: bits `0..n'` are `u_0..u_{n'-1}` (x_1), bits `n'..2n'` are `w_0..w_{n'-1}` (x_2).
pub fn weil_descend_s3(
    gf: Gf2n,
    a6: u32,
    basis: &[u32],
    x_r: u32,
    shift: u32,
) -> (usize, Vec<Vec<u16>>) {
    let np = basis.len();
    let nvars = 2 * np;
    assert!(nvars <= 14);
    let mut x1 = FieldBoolPoly::new();
    let mut x2 = FieldBoolPoly::new();
    if shift != 0 {
        x1.insert(0, shift);
        x2.insert(0, shift);
    }
    for (j, &bj) in basis.iter().enumerate() {
        if bj != 0 {
            x1.insert(1u16 << j, bj);
            x2.insert(1u16 << (j + np), bj);
        }
    }
    let x1x2 = fbp_mul(gf, &x1, &x2);
    let x1_plus_x2 = fbp_add(&x1, &x2);
    let e2 = fbp_add(&x1x2, &fbp_scale(gf, &x1_plus_x2, x_r));
    let mut s3 = fbp_add(&fbp_sq(gf, &e2), &fbp_scale(gf, &x1x2, x_r));
    if a6 != 0 {
        let mut c = FieldBoolPoly::new();
        c.insert(0, a6);
        s3 = fbp_add(&s3, &c);
    }
    let mut eqs = Vec::with_capacity(gf.n);
    for bit in 0..gf.n {
        let terms: Vec<u16> = s3
            .iter()
            .filter_map(|(&m, &v)| if ((v >> bit) & 1) != 0 { Some(m) } else { None })
            .collect();
        eqs.push(terms);
    }
    (nvars, eqs)
}

/// Weil descent of symmetrized S_4(sigma_1, sigma_2, sigma_3; x_R) = 0
/// where e1 = sigma_1 + x_R, e3 = sigma_3 + x_R * sigma_2, e4 = x_R * sigma_3,
/// S_4 = e3^4 + e3^2*e4 + a6*e3^2 + e1^2*e4^2 + a6*e1^2*e4 + a6^2*e1^4.
/// Each sigma_k ranges over (shift + span(basis)), giving N = 3*n' Boolean variables and degree <= 2.
pub fn weil_descend_s4_sym(
    gf: Gf2n,
    a6: u32,
    basis: &[u32],
    x_r: u32,
    shift: u32,
) -> (usize, Vec<Vec<u16>>) {
    let np = basis.len();
    let nvars = 3 * np;
    assert!(nvars <= 14);
    let mut sig = [
        FieldBoolPoly::new(),
        FieldBoolPoly::new(),
        FieldBoolPoly::new(),
    ];
    for (k, sk) in sig.iter_mut().enumerate() {
        if shift != 0 {
            sk.insert(0, shift);
        }
        for (j, &bj) in basis.iter().enumerate() {
            if bj != 0 {
                sk.insert(1u16 << (k * np + j), bj);
            }
        }
    }
    let mut c_xr = FieldBoolPoly::new();
    if x_r != 0 {
        c_xr.insert(0, x_r);
    }
    let e1 = fbp_add(&sig[0], &c_xr);
    let e3 = fbp_add(&sig[2], &fbp_scale(gf, &sig[1], x_r));
    let e4 = fbp_scale(gf, &sig[2], x_r);

    let e1_2 = fbp_sq(gf, &e1);
    let e1_4 = fbp_sq(gf, &e1_2);
    let e3_2 = fbp_sq(gf, &e3);
    let e3_4 = fbp_sq(gf, &e3_2);
    let e4_2 = fbp_sq(gf, &e4);
    let a6_2 = gf.sq(a6);

    let mut res = e3_4;
    res = fbp_add(&res, &fbp_mul(gf, &e3_2, &e4));
    res = fbp_add(&res, &fbp_scale(gf, &e3_2, a6));
    res = fbp_add(&res, &fbp_mul(gf, &e1_2, &e4_2));
    res = fbp_add(&res, &fbp_scale(gf, &fbp_mul(gf, &e1_2, &e4), a6));
    res = fbp_add(&res, &fbp_scale(gf, &e1_4, a6_2));

    let mut eqs = Vec::with_capacity(gf.n);
    for bit in 0..gf.n {
        let terms: Vec<u16> = res
            .iter()
            .filter_map(|(&m, &v)| if ((v >> bit) & 1) != 0 { Some(m) } else { None })
            .collect();
        eqs.push(terms);
    }
    (nvars, eqs)
}

/// Sample a random linearly independent basis of dimension `n_prime` in GF(2^n).
pub fn sample_independent_basis(n: usize, n_prime: usize, rng: &mut SplitMix64) -> Vec<u32> {
    assert!(n_prime <= n);
    let mut basis = Vec::with_capacity(n_prime);
    let mut pivots: Vec<(usize, u32)> = Vec::new();
    let max_val = 1usize << n;
    for _ in 0..10_000 {
        if basis.len() == n_prime {
            break;
        }
        let cand = (rng.next_usize(max_val - 1) + 1) as u32;
        let mut v = cand;
        for &(bit, prow) in &pivots {
            if ((v >> bit) & 1) != 0 {
                v ^= prow;
            }
        }
        if v != 0 {
            let msb = 31 - v.leading_zeros() as usize;
            pivots.push((msb, v));
            basis.push(cand);
        }
    }
    assert_eq!(basis.len(), n_prime, "failed to sample independent basis");
    basis
}

/// Zero-dependency FIPS 180-4 SHA-256 implementation (for verifying frozen hashes).
pub fn sha256_hex(data: &[u8]) -> String {
    const K: [u32; 64] = [
        0x428a_2f98, 0x7137_4491, 0xb5c0_fbcf, 0xe9b5_dba5,
        0x3956_c25b, 0x59f1_11f1, 0x923f_82a4, 0xab1c_5ed5,
        0xd807_aa98, 0x1283_5b01, 0x2431_85be, 0x550c_7dc3,
        0x72be_5d74, 0x80de_b1fe, 0x9bdc_06a7, 0xc19b_f174,
        0xe49b_69c1, 0xefbe_4786, 0x0fc1_9dc6, 0x240c_a1cc,
        0x2de9_2c6f, 0x4a74_84aa, 0x5cb0_a9dc, 0x76f9_88da,
        0x983e_5152, 0xa831_c66d, 0xb003_27c8, 0xbf59_7fc7,
        0xc6e0_0bf3, 0xd5a7_9147, 0x06ca_6351, 0x1429_2967,
        0x27b7_0a85, 0x2e1b_2138, 0x4d2c_6dfc, 0x5338_0d13,
        0x650a_7354, 0x766a_0abb, 0x81c2_c92e, 0x9272_2c85,
        0xa2bf_e8a1, 0xa81a_664b, 0xc24b_8b70, 0xc76c_51a3,
        0xd192_e819, 0xd699_0624, 0xf40e_3585, 0x106a_a070,
        0x19a4_c116, 0x1e37_6c08, 0x2748_774c, 0x34b0_bcb5,
        0x391c_0cb3, 0x4ed8_aa4a, 0x5b9c_ca4f, 0x682e_6ff3,
        0x748f_82ee, 0x78a5_636f, 0x84c8_7814, 0x8cc7_0208,
        0x90be_fffa, 0xa450_6ceb, 0xbef9_a3f7, 0xc671_78f2,
    ];
    let mut h: [u32; 8] = [
        0x6a09_e667, 0xbb67_ae85, 0x3c6e_f372, 0xa54f_f53a,
        0x510e_527f, 0x9b05_688c, 0x1f83_d9ab, 0x5be0_cd19,
    ];
    let bit_len = (data.len() as u64) * 8;
    let mut msg = data.to_vec();
    msg.push(0x80);
    while (msg.len() % 64) != 56 {
        msg.push(0);
    }
    msg.extend_from_slice(&bit_len.to_be_bytes());

    for chunk in msg.as_chunks::<64>().0 {
        let mut w = [0u32; 64];
        for i in 0..16 {
            w[i] = u32::from_be_bytes([
                chunk[4 * i],
                chunk[4 * i + 1],
                chunk[4 * i + 2],
                chunk[4 * i + 3],
            ]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16].wrapping_add(s0).wrapping_add(w[i - 7]).wrapping_add(s1);
        }
        let [mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh] = h;
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ ((!e) & g);
            let temp1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let temp2 = s0.wrapping_add(maj);

            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(temp1);
            d = c;
            c = b;
            b = a;
            a = temp1.wrapping_add(temp2);
        }
        h[0] = h[0].wrapping_add(a);
        h[1] = h[1].wrapping_add(b);
        h[2] = h[2].wrapping_add(c);
        h[3] = h[3].wrapping_add(d);
        h[4] = h[4].wrapping_add(e);
        h[5] = h[5].wrapping_add(f);
        h[6] = h[6].wrapping_add(g);
        h[7] = h[7].wrapping_add(hh);
    }
    let mut out = String::with_capacity(64);
    for word in h {
        out.push_str(&format!("{word:08x}"));
    }
    out
}

/// Format equations in compact JSON (`[[...],[...]]`) to match archived SHA-256 format.
pub fn equations_compact_json(eqs: &[Vec<u16>]) -> String {
    let mut s = String::from("[");
    for (i, eq) in eqs.iter().enumerate() {
        if i > 0 {
            s.push(',');
        }
        s.push('[');
        for (j, &m) in eq.iter().enumerate() {
            if j > 0 {
                s.push(',');
            }
            s.push_str(&m.to_string());
        }
        s.push(']');
    }
    s.push(']');
    s
}
