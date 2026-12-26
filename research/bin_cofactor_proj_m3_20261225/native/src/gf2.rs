#![forbid(unsafe_code)]

/// SplitMix64 deterministic PRNG (`splitmix64-v1`).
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        if upper <= 1 {
            return 0;
        }
        let zone = u64::MAX - (u64::MAX % upper);
        loop {
            let x = self.next_u64();
            if x < zone {
                return x % upper;
            }
        }
    }
}

/// Finite field GF(2^n) for 2 <= n <= 32 represented in a u64.
#[derive(Clone, Debug)]
pub struct Gf2Field {
    pub degree: u32,
    pub mod_poly: u64, // full polynomial including bit `degree`
    pub mask: u64,
    pub trace_mask: u64,
    /// Precomputed Artin-Schreier solver basis: for each bit position `i` in 0..n
    /// that is a pivot of the image of L(z) = z^2 + z, `as_row[i]` gives `z` with
    /// `z^2 + z` equal to row `i`, represented via triangular reduction.
    as_pivots: Vec<(u32, u64, u64)>, // (pivot_bit, rhs_val, sol_val)
}

impl Gf2Field {
    pub fn from_low_terms(degree: u32, low_terms: &[u32]) -> Self {
        assert!((2..=32).contains(&degree));
        let mut mod_poly = 1u64 << degree;
        for &t in low_terms {
            assert!(t < degree);
            mod_poly |= 1u64 << t;
        }
        let mask = (1u64 << degree) - 1;
        let mut field = Self {
            degree,
            mod_poly,
            mask,
            trace_mask: 0,
            as_pivots: Vec::new(),
        };
        // Precompute trace mask: bit i set iff Tr(z^i) = 1.
        let mut tmask = 0u64;
        for i in 0..degree {
            let mut cur = 1u64 << i;
            let mut acc = 0u64;
            for _ in 0..degree {
                acc ^= cur;
                cur = field.sq(cur);
            }
            if acc & 1 == 1 {
                tmask |= 1u64 << i;
            }
        }
        field.trace_mask = tmask;

        // Precompute linear solver for z^2 + z = c on the (n-1)-dim image ker(Tr).
        // Basis vectors z_j = 1 << j for j = 1..degree span a complement to ker(L) = {0, 1}.
        let mut basis: Vec<(u32, u64, u64)> = Vec::new();
        for j in 1..degree {
            let mut sol = 1u64 << j;
            let mut rhs = field.sq(sol) ^ sol;
            for &(pbit, brhs, bsol) in &basis {
                if (rhs >> pbit) & 1 == 1 {
                    rhs ^= brhs;
                    sol ^= bsol;
                }
            }
            assert!(rhs != 0, "polynomial must be irreducible so ker(z^2+z) = F_2");
            let pbit = 63 - rhs.leading_zeros();
            basis.push((pbit, rhs, sol));
        }
        // Sort pivots descending for clean reduction.
        basis.sort_by_key(|a| std::cmp::Reverse(a.0));
        field.as_pivots = basis;
        field
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64) -> u64 {
        a ^ b
    }

    #[inline]
    pub fn mul(&self, mut a: u64, mut b: u64) -> u64 {
        let mut res = 0u64;
        let high = 1u64 << self.degree;
        while b != 0 {
            if b & 1 == 1 {
                res ^= a;
            }
            b >>= 1;
            a <<= 1;
            if a & high != 0 {
                a ^= self.mod_poly;
            }
        }
        res & self.mask
    }

    #[inline]
    pub fn sq(&self, a: u64) -> u64 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u64, mut exp: u64) -> u64 {
        let mut res = 1u64;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        res
    }

    /// Multiplicative inverse in GF(2^n)* via extended Euclidean algorithm over F_2[z].
    pub fn inv(&self, a: u64) -> u64 {
        assert!(a != 0, "division by zero in GF(2^n)");
        let mut u = a;
        let mut v = self.mod_poly;
        let mut g1 = 1u64;
        let mut g2 = 0u64;
        while u != 1 {
            let deg_u = 63 - u.leading_zeros();
            let deg_v = 63 - v.leading_zeros();
            if deg_u < deg_v {
                core::mem::swap(&mut u, &mut v);
                core::mem::swap(&mut g1, &mut g2);
            }
            let shift = (63 - u.leading_zeros()) - (63 - v.leading_zeros());
            u ^= v << shift;
            g1 ^= g2 << shift;
        }
        g1 & self.mask
    }

    #[inline]
    pub fn sqrt(&self, a: u64) -> u64 {
        let mut cur = a;
        for _ in 0..(self.degree - 1) {
            cur = self.sq(cur);
        }
        cur
    }

    #[inline]
    pub fn fourth_root(&self, a: u64) -> u64 {
        let mut cur = a;
        for _ in 0..(self.degree - 2) {
            cur = self.sq(cur);
        }
        cur
    }

    #[inline]
    pub fn trace(&self, a: u64) -> u64 {
        ((a & self.trace_mask).count_ones() & 1) as u64
    }

    /// Solve z^2 + z = c in GF(2^n). Returns `Some(z)` iff `Tr(c) == 0`.
    #[inline]
    pub fn solve_artin_schreier(&self, c: u64) -> Option<u64> {
        if self.trace(c) != 0 {
            return None;
        }
        let mut rem = c & self.mask;
        let mut sol = 0u64;
        for &(pbit, brhs, bsol) in &self.as_pivots {
            if (rem >> pbit) & 1 == 1 {
                rem ^= brhs;
                sol ^= bsol;
            }
        }
        debug_assert_eq!(rem, 0);
        debug_assert_eq!(self.sq(sol) ^ sol, c & self.mask);
        Some(sol)
    }

    /// Exact Frobenius orbit length of `w` under `w -> w^2` (equals `[F_2(w) : F_2]`).
    pub fn frobenius_orbit_len(&self, w: u64) -> u32 {
        let mut cur = self.sq(w);
        let mut len = 1u32;
        while cur != w {
            cur = self.sq(cur);
            len += 1;
            debug_assert!(len <= self.degree);
        }
        len
    }
}

/// Multi-word GF(2^n) element up to n <= 600 bits (10 x u64 = 640 bits) for Panel 2
/// high-degree standardized prime degrees {113, 131, 163, 233, 283, 409, 571}.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BigGf2Elt {
    pub w: [u64; 10],
}

impl BigGf2Elt {
    pub const ZERO: Self = Self { w: [0; 10] };
    pub const ONE: Self = Self {
        w: [1, 0, 0, 0, 0, 0, 0, 0, 0, 0],
    };

    pub fn is_zero(&self) -> bool {
        self.w.iter().all(|&x| x == 0)
    }

    pub fn is_one(&self) -> bool {
        self.w[0] == 1 && self.w[1..].iter().all(|&x| x == 0)
    }

    pub fn bit(&self, idx: usize) -> bool {
        (self.w[idx / 64] >> (idx % 64)) & 1 == 1
    }

    pub fn set_bit(&mut self, idx: usize) {
        self.w[idx / 64] |= 1u64 << (idx % 64);
    }

    pub fn xor(&self, other: &Self) -> Self {
        let mut out = [0u64; 10];
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = self.w[i] ^ other.w[i];
        }
        Self { w: out }
    }

    pub fn shl1(&self) -> Self {
        let mut out = [0u64; 10];
        let mut carry = 0u64;
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = (self.w[i] << 1) | carry;
            carry = self.w[i] >> 63;
        }
        Self { w: out }
    }

    pub fn shl_bits(&self, shift: usize) -> Self {
        if shift == 0 {
            return *self;
        }
        let mut out = [0u64; 10];
        let ws = shift / 64;
        let bs = shift % 64;
        for i in 0..10 {
            if i + ws < 10 {
                out[i + ws] |= self.w[i] << bs;
            }
            if bs > 0 && i + ws + 1 < 10 {
                out[i + ws + 1] |= self.w[i] >> (64 - bs);
            }
        }
        Self { w: out }
    }

    pub fn highest_bit(&self) -> Option<usize> {
        for i in (0..10).rev() {
            if self.w[i] != 0 {
                return Some(i * 64 + (63 - self.w[i].leading_zeros() as usize));
            }
        }
        None
    }
}

#[derive(Clone, Debug)]
pub struct BigGf2Field {
    pub degree: usize,
    pub mod_poly: BigGf2Elt,
    pub low_terms: Vec<usize>,
}

impl BigGf2Field {
    pub fn from_low_terms(degree: usize, low_terms: &[usize]) -> Self {
        assert!(degree <= 600);
        let mut mod_poly = BigGf2Elt::ZERO;
        mod_poly.set_bit(degree);
        for &t in low_terms {
            assert!(t < degree);
            mod_poly.set_bit(t);
        }
        Self {
            degree,
            mod_poly,
            low_terms: low_terms.to_vec(),
        }
    }

    pub fn random_non_f2(&self, rng: &mut SplitMix64) -> BigGf2Elt {
        loop {
            let mut e = BigGf2Elt::ZERO;
            let full_words = self.degree / 64;
            let rem_bits = self.degree % 64;
            for i in 0..full_words {
                e.w[i] = rng.next_u64();
            }
            if rem_bits > 0 {
                e.w[full_words] = rng.next_u64() & ((1u64 << rem_bits) - 1);
            }
            if !e.is_zero() && !e.is_one() {
                return e;
            }
        }
    }

    pub fn mul(&self, a: &BigGf2Elt, b: &BigGf2Elt) -> BigGf2Elt {
        let mut cur = *a;
        let mut res = BigGf2Elt::ZERO;
        for bit_idx in 0..self.degree {
            if b.bit(bit_idx) {
                res = res.xor(&cur);
            }
            cur = cur.shl1();
            if cur.bit(self.degree) {
                cur = cur.xor(&self.mod_poly);
            }
        }
        res
    }

    /// Fast squaring in GF(2^n) via bit spreading + sparse reduction.
    pub fn sq(&self, a: &BigGf2Elt) -> BigGf2Elt {
        // Spread bits into a 20-word temporary buffer (up to 1200 bits).
        let mut buf = [0u64; 20];
        for i in 0..10 {
            let x = a.w[i];
            if x == 0 {
                continue;
            }
            let lo = spread_u32(x as u32);
            let hi = spread_u32((x >> 32) as u32);
            buf[2 * i] = lo;
            buf[2 * i + 1] = hi;
        }
        // Reduce bits from (2*degree - 2) down to degree.
        let top = 2 * self.degree;
        for b in (self.degree..top).rev() {
            if (buf[b / 64] >> (b % 64)) & 1 == 1 {
                let shift = b - self.degree;
                buf[b / 64] ^= 1u64 << (b % 64);
                for &t in &self.low_terms {
                    let pos = shift + t;
                    buf[pos / 64] ^= 1u64 << (pos % 64);
                }
            }
        }
        let mut out = [0u64; 10];
        out.copy_from_slice(&buf[..10]);
        BigGf2Elt { w: out }
    }

    pub fn inv(&self, a: &BigGf2Elt) -> BigGf2Elt {
        assert!(!a.is_zero());
        let mut u = *a;
        let mut v = self.mod_poly;
        let mut g1 = BigGf2Elt::ONE;
        let mut g2 = BigGf2Elt::ZERO;
        while !u.is_one() {
            let du = u.highest_bit().expect("nonzero u");
            let dv = v.highest_bit().expect("nonzero v");
            if du < dv {
                core::mem::swap(&mut u, &mut v);
                core::mem::swap(&mut g1, &mut g2);
            }
            let du2 = u.highest_bit().expect("nonzero u");
            let dv2 = v.highest_bit().expect("nonzero v");
            let shift = du2 - dv2;
            u = u.xor(&v.shl_bits(shift));
            g1 = g1.xor(&g2.shl_bits(shift));
        }
        g1
    }

    pub fn sqrt(&self, a: &BigGf2Elt) -> BigGf2Elt {
        let mut cur = *a;
        for _ in 0..(self.degree - 1) {
            cur = self.sq(&cur);
        }
        cur
    }

    pub fn fourth_root(&self, a: &BigGf2Elt) -> BigGf2Elt {
        let mut cur = *a;
        for _ in 0..(self.degree - 2) {
            cur = self.sq(&cur);
        }
        cur
    }

    pub fn frobenius_orbit_len(&self, w: &BigGf2Elt) -> usize {
        let mut cur = self.sq(w);
        let mut len = 1usize;
        while cur != *w {
            cur = self.sq(&cur);
            len += 1;
            debug_assert!(len <= self.degree);
        }
        len
    }
}

#[inline]
fn spread_u32(v: u32) -> u64 {
    let mut x = v as u64;
    x = (x | (x << 16)) & 0x0000_FFFF_0000_FFFF;
    x = (x | (x << 8)) & 0x00FF_00FF_00FF_00FF;
    x = (x | (x << 4)) & 0x0F0F_0F0F_0F0F_0F0F;
    x = (x | (x << 2)) & 0x3333_3333_3333_3333;
    (x | (x << 1)) & 0x5555_5555_5555_5555
}

/// Deterministic primality test for u64.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d <= n / d {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}
