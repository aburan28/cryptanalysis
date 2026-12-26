//! Binary finite field arithmetic:
//! 1. `Gf2Small` for GF(2^n), n in {23, 29, 37, 43} (polynomial basis, fast 4-bit comb mul,
//!    exact Itoh-Tsujii inversion, Montgomery batch inversion, exact op counters).
//! 2. `Poly131` for ECC2K-130 polynomial basis F_2[z] / (z^131 + z^13 + z^2 + z + 1).
//! 3. `Onb131` for ECC2K-130 Type-2 Optimal Normal Basis (2*131 + 1 = 263 prime,
//!    exact 1-bit cyclic rotation squaring `rotl_131`, exact 65-step shift-XOR mul,
//!    exact zero-run minimal cyclic-rotation canonicalizer `canon_onb131`).
//! 4. Explicit F_2-linear ring isomorphism `BasisIso131: Poly131 <-> Onb131`.

#[derive(Clone, Copy, Debug, Default)]
pub struct FieldCounters {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
}

impl FieldCounters {
    pub fn add_assign(&mut self, other: FieldCounters) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.finv += other.finv;
    }
}

/// GF(2^n) for n in {23, 29, 37, 43} stored in the low `n` bits of a `u64`.
#[derive(Clone, Copy, Debug)]
pub struct Gf2Small {
    pub n: u32,
    pub poly_mask: u64, // full polynomial including bit `n`
    pub low_mask: u64,  // (1 << n) - 1
    pub red_poly: u64,  // poly_mask without bit `n`
}

impl Gf2Small {
    pub fn new(n: u32, poly_mask: u64) -> Self {
        assert!(matches!(n, 23 | 29 | 37 | 43));
        let low_mask = (1u64 << n) - 1;
        let red_poly = poly_mask & low_mask;
        assert_eq!(poly_mask >> n, 1);
        let f = Self {
            n,
            poly_mask,
            low_mask,
            red_poly,
        };
        assert!(f.verify_irreducible_prime_deg(), "polynomial not irreducible");
        f
    }

    /// For prime degree `n`, `f` is irreducible over F_2 iff `z^{2^n} == z mod f` and `z != 0`.
    pub fn verify_irreducible_prime_deg(&self) -> bool {
        let mut x = 2u64;
        for _ in 0..self.n {
            x = self.sqr(x);
        }
        x == 2u64
    }

    #[inline]
    pub fn reduce_u128(&self, prod: u128) -> u64 {
        let n = self.n;
        let mask = self.low_mask;
        let lo = (prod as u64) & mask;
        let hi = (prod >> n) as u64;
        match n {
            23 => {
                // z^23 + z^5 + 1
                let t = lo ^ hi ^ (hi << 5);
                let hi2 = t >> 23;
                (t & mask) ^ hi2 ^ (hi2 << 5)
            }
            29 => {
                // z^29 + z^2 + 1
                let t = lo ^ hi ^ (hi << 2);
                let hi2 = t >> 29;
                (t & mask) ^ hi2 ^ (hi2 << 2)
            }
            37 => {
                // z^37 + z^6 + z^4 + z + 1
                let t = lo ^ hi ^ (hi << 1) ^ (hi << 4) ^ (hi << 6);
                let hi2 = t >> 37;
                (t & mask) ^ hi2 ^ (hi2 << 1) ^ (hi2 << 4) ^ (hi2 << 6)
            }
            43 => {
                // z^43 + z^6 + z^4 + z^3 + 1
                let t = lo ^ hi ^ (hi << 3) ^ (hi << 4) ^ (hi << 6);
                let hi2 = t >> 43;
                (t & mask) ^ hi2 ^ (hi2 << 3) ^ (hi2 << 4) ^ (hi2 << 6)
            }
            _ => unreachable!(),
        }
    }

    /// Fast 4-bit comb carry-less multiplication + exact low-weight reduction.
    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let a128 = a as u128;
        let mut tab = [0u128; 16];
        tab[1] = a128;
        tab[2] = a128 << 1;
        tab[3] = tab[2] ^ a128;
        tab[4] = a128 << 2;
        tab[5] = tab[4] ^ a128;
        tab[6] = tab[4] ^ tab[2];
        tab[7] = tab[6] ^ a128;
        tab[8] = a128 << 3;
        tab[9] = tab[8] ^ a128;
        tab[10] = tab[8] ^ tab[2];
        tab[11] = tab[10] ^ a128;
        tab[12] = tab[8] ^ tab[4];
        tab[13] = tab[12] ^ a128;
        tab[14] = tab[12] ^ tab[2];
        tab[15] = tab[14] ^ a128;

        let mut acc: u128 = 0;
        let mut shift = 0u32;
        let mut bb = b;
        while bb != 0 {
            acc ^= tab[(bb & 0xf) as usize] << shift;
            bb >>= 4;
            shift += 4;
        }
        self.reduce_u128(acc)
    }

    #[inline]
    pub fn sqr(&self, a: u64) -> u64 {
        // Bit-interleave `a` (expand 43 bits -> 86 bits) via SWAR magic masks.
        let lo = expand_u32_to_u64(a as u32) as u128;
        let hi = expand_u32_to_u64((a >> 32) as u32) as u128;
        self.reduce_u128(lo | (hi << 64))
    }

    #[inline]
    pub fn sqr_k(&self, mut a: u64, k: u32) -> u64 {
        for _ in 0..k {
            a = self.sqr(a);
        }
        a
    }

    /// Exact Itoh-Tsujii inversion: x^{-1} = (x^{2^{n-1}-1})^2.
    /// Returns `(inv, muls_used, sqrs_used)`.
    pub fn inv_counted(&self, a: u64) -> (u64, u64, u64) {
        if a == 0 {
            return (0, 0, 0);
        }
        // Addition chains for n - 1:
        // n=23: 22 = 1 -> 2 -> 4 -> 5 -> 10 -> 11 -> 22 (6 muls)
        // n=29: 28 = 1 -> 2 -> 3 -> 6 -> 7 -> 14 -> 28 (6 muls)
        // n=37: 36 = 1 -> 2 -> 4 -> 8 -> 9 -> 18 -> 36 (6 muls)
        // n=43: 42 = 1 -> 2 -> 4 -> 5 -> 10 -> 20 -> 21 -> 42 (7 muls)
        let mut muls = 0u64;
        let mut sqrs = 0u64;
        let mut step = |x: u64, y: u64, k: u32| -> u64 {
            let shifted = self.sqr_k(x, k);
            sqrs += k as u64;
            muls += 1;
            self.mul(shifted, y)
        };
        let res_half = match self.n {
            23 => {
                let t2 = step(a, a, 1); // 2
                let t4 = step(t2, t2, 2); // 4
                let t5 = step(t4, a, 1); // 5
                let t10 = step(t5, t5, 5); // 10
                let t11 = step(t10, a, 1); // 11
                step(t11, t11, 11) // 22
            }
            29 => {
                let t2 = step(a, a, 1); // 2
                let t3 = step(t2, a, 1); // 3
                let t6 = step(t3, t3, 3); // 6
                let t7 = step(t6, a, 1); // 7
                let t14 = step(t7, t7, 7); // 14
                step(t14, t14, 14) // 28
            }
            37 => {
                let t2 = step(a, a, 1); // 2
                let t4 = step(t2, t2, 2); // 4
                let t8 = step(t4, t4, 4); // 8
                let t9 = step(t8, a, 1); // 9
                let t18 = step(t9, t9, 9); // 18
                step(t18, t18, 18) // 36
            }
            43 => {
                let t2 = step(a, a, 1); // 2
                let t4 = step(t2, t2, 2); // 4
                let t5 = step(t4, a, 1); // 5
                let t10 = step(t5, t5, 5); // 10
                let t20 = step(t10, t10, 10); // 20
                let t21 = step(t20, a, 1); // 21
                step(t21, t21, 21) // 42
            }
            _ => unreachable!(),
        };
        let inv = self.sqr(res_half);
        sqrs += 1;
        (inv, muls, sqrs)
    }

    #[inline]
    pub fn inv(&self, a: u64) -> u64 {
        self.inv_counted(a).0
    }

    /// Exact Montgomery batch inversion over `inputs[0..w]`.
    /// Zero inputs map to 0 safely (substituted with 1 in the prefix chain).
    /// Increments `counters` with exact `3*(w-1)` batch muls + 1 `finv` (while tracking
    /// Itoh-Tsujii internal muls separately in `it_muls` if desired).
    pub fn batch_inv(
        &self,
        inputs: &[u64],
        out: &mut [u64],
        scratch: &mut [u64],
        counters: &mut FieldCounters,
    ) {
        let w = inputs.len();
        debug_assert_eq!(out.len(), w);
        debug_assert!(scratch.len() >= w);
        if w == 0 {
            return;
        }
        let mut acc = 1u64;
        for i in 0..w {
            let v = if inputs[i] == 0 { 1 } else { inputs[i] };
            scratch[i] = acc;
            if i == 0 {
                acc = v;
            } else {
                acc = self.mul(acc, v);
                counters.fmul += 1;
            }
        }
        let (mut inv_acc, _it_m, it_s) = self.inv_counted(acc);
        counters.finv += 1;
        counters.fsqr += it_s;
        for i in (0..w).rev() {
            if inputs[i] == 0 {
                out[i] = 0;
                if i > 0 {
                    // keep counter faithful to batch width (multiply by 1)
                    counters.fmul += 2;
                }
            } else if i == 0 {
                out[0] = inv_acc;
            } else {
                out[i] = self.mul(inv_acc, scratch[i]);
                inv_acc = self.mul(inv_acc, inputs[i]);
                counters.fmul += 2;
            }
        }
    }

    /// Signed-Frobenius canonicalization of `x` in polynomial basis via `n-1` squaring chain.
    /// Returns `(x_min, j_star)` where `x_min = x^{2^{j_star}}`.
    #[inline]
    pub fn canon_x(&self, x: u64) -> (u64, u32) {
        let mut best = x;
        let mut best_j = 0u32;
        let mut cur = x;
        for j in 1..self.n {
            cur = self.sqr(cur);
            if cur < best {
                best = cur;
                best_j = j;
            }
        }
        (best, best_j)
    }
}

#[inline]
fn expand_u32_to_u64(x: u32) -> u64 {
    let mut v = x as u64;
    v = (v | (v << 16)) & 0x0000_ffff_0000_ffff;
    v = (v | (v << 8)) & 0x00ff_00ff_00ff_00ff;
    v = (v | (v << 4)) & 0x0f0f_0f0f_0f0f_0f0f;
    v = (v | (v << 2)) & 0x3333_3333_3333_3333;
    (v | (v << 1)) & 0x5555_5555_5555_5555
}

// ============================================================================
// ECC2K-130 (n = 131): Polynomial Basis F_2[z] / (z^131 + z^13 + z^2 + z + 1)
// ============================================================================

/// 131-bit field element represented as `(lo: u128, hi: u8)` with `hi < 8`.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Fe131 {
    pub hi: u8,
    pub lo: u128,
}

impl Fe131 {
    pub const ZERO: Fe131 = Fe131 { hi: 0, lo: 0 };
    pub const ONE_POLY: Fe131 = Fe131 { hi: 0, lo: 1 };
    pub const ONE_ONB: Fe131 = Fe131 {
        hi: 0x07,
        lo: u128::MAX,
    };

    #[inline]
    pub const fn new(lo: u128, hi: u8) -> Self {
        Self { hi: hi & 7, lo }
    }

    #[inline]
    pub const fn is_zero(self) -> bool {
        self.lo == 0 && self.hi == 0
    }

    #[inline]
    pub const fn xor(self, other: Self) -> Self {
        Self {
            hi: self.hi ^ other.hi,
            lo: self.lo ^ other.lo,
        }
    }

    #[inline]
    pub const fn and(self, other: Self) -> Self {
        Self {
            hi: self.hi & other.hi,
            lo: self.lo & other.lo,
        }
    }

    #[inline]
    pub const fn not_131(self) -> Self {
        Self {
            hi: (!self.hi) & 7,
            lo: !self.lo,
        }
    }

    #[inline]
    pub const fn bit(self, idx: u32) -> u8 {
        if idx < 128 {
            ((self.lo >> idx) & 1) as u8
        } else {
            (self.hi >> (idx - 128)) & 1
        }
    }

    #[inline]
    pub const fn ctz(self) -> u32 {
        if self.lo != 0 {
            self.lo.trailing_zeros()
        } else if self.hi != 0 {
            128 + self.hi.trailing_zeros()
        } else {
            131
        }
    }

    /// Exact cyclic left rotation modulo 131 bits (`0 <= k < 131`).
    #[inline]
    pub const fn rotl_131(self, k: u32) -> Self {
        if k == 0 {
            return self;
        }
        let hi128 = self.hi as u128;
        if k < 3 {
            let new_lo = (self.lo << k) | (hi128 >> (3 - k));
            let new_hi = (((hi128 << k) | (self.lo >> (128 - k))) & 7) as u8;
            Self {
                hi: new_hi,
                lo: new_lo,
            }
        } else if k == 3 {
            let new_lo = (self.lo << 3) | hi128;
            let new_hi = ((self.lo >> 125) & 7) as u8;
            Self {
                hi: new_hi,
                lo: new_lo,
            }
        } else if k < 128 {
            let new_lo = (self.lo << k) | (hi128 << (k - 3)) | (self.lo >> (131 - k));
            let new_hi = ((self.lo >> (128 - k)) & 7) as u8;
            Self {
                hi: new_hi,
                lo: new_lo,
            }
        } else {
            // k in {128, 129, 130}: right rotate by r = 131 - k in {1, 2, 3}
            self.rotr_131(131 - k)
        }
    }

    /// Exact cyclic right rotation modulo 131 bits (`0 <= k < 131`).
    #[inline]
    pub const fn rotr_131(self, k: u32) -> Self {
        if k == 0 {
            return self;
        }
        let hi128 = self.hi as u128;
        if k <= 3 {
            let new_lo = (self.lo >> k) | (hi128 << (128 - k));
            let new_hi = (((hi128 >> k) | (self.lo << (3 - k))) & 7) as u8;
            Self {
                hi: new_hi,
                lo: new_lo,
            }
        } else {
            self.rotl_131(131 - k)
        }
    }
}

/// Polynomial basis F_2[z] / (z^131 + z^13 + z^2 + z + 1).
#[derive(Clone, Copy, Debug)]
pub struct Poly131;

impl Poly131 {
    /// Reduce a 261-bit polynomial stored in `[u64; 5]` modulo `z^131 + z^13 + z^2 + z + 1`.
    #[inline]
    fn reduce_words(mut w: [u64; 5]) -> Fe131 {
        // Fold bits >= 131 down by 131 -> {0, 1, 2, 13}.
        // First fold words w[2..5] above bit 131 (bit 3 of w[2]).
        // Extract high part H = P >> 131 into [u64; 3] (at most 130 bits).
        let h0 = (w[2] >> 3) | (w[3] << 61);
        let h1 = (w[3] >> 3) | (w[4] << 61);
        let h2 = w[4] >> 3;
        w[2] &= 7;
        w[3] = 0;
        w[4] = 0;

        // Add H * (1 + z + z^2 + z^13) into w[0..3] (may spill into bits 131..143 of w[2]).
        // Shift 0
        w[0] ^= h0;
        w[1] ^= h1;
        w[2] ^= h2;
        // Shift 1
        w[0] ^= h0 << 1;
        w[1] ^= (h1 << 1) | (h0 >> 63);
        w[2] ^= (h2 << 1) | (h1 >> 63);
        // Shift 2
        w[0] ^= h0 << 2;
        w[1] ^= (h1 << 2) | (h0 >> 62);
        w[2] ^= (h2 << 2) | (h1 >> 62);
        // Shift 13
        w[0] ^= h0 << 13;
        w[1] ^= (h1 << 13) | (h0 >> 51);
        w[2] ^= (h2 << 13) | (h1 >> 51);

        // Final fold of overflow bits in w[2] >> 3 (at most 14 bits).
        let ov = w[2] >> 3;
        w[2] &= 7;
        w[0] ^= ov ^ (ov << 1) ^ (ov << 2) ^ (ov << 13);

        let lo = (w[0] as u128) | ((w[1] as u128) << 64);
        Fe131::new(lo, w[2] as u8)
    }

    /// Exact 4-bit comb polynomial multiplication in F_2[z] / (z^131 + z^13 + z^2 + z + 1).
    pub fn mul(a: Fe131, b: Fe131) -> Fe131 {
        let a0 = a.lo as u64;
        let a1 = (a.lo >> 64) as u64;
        let a2 = a.hi as u64;

        // Precompute 16 multiples of `a` (each 3 words, max 134 bits -> fits in [u64; 3]).
        let mut t = [[0u64; 3]; 16];
        t[1] = [a0, a1, a2];
        t[2] = [a0 << 1, (a1 << 1) | (a0 >> 63), (a2 << 1) | (a1 >> 63)];
        t[4] = [a0 << 2, (a1 << 2) | (a0 >> 62), (a2 << 2) | (a1 >> 62)];
        t[8] = [a0 << 3, (a1 << 3) | (a0 >> 61), (a2 << 3) | (a1 >> 61)];
        for i in 1..16usize {
            if i.count_ones() > 1 {
                let lsb = i.isolate_lowest_one();
                let rest = i ^ lsb;
                t[i] = [
                    t[rest][0] ^ t[lsb][0],
                    t[rest][1] ^ t[lsb][1],
                    t[rest][2] ^ t[lsb][2],
                ];
            }
        }

        let b_words = [b.lo as u64, (b.lo >> 64) as u64, b.hi as u64];
        let mut acc = [0u64; 5];

        for (wi, &bw_init) in b_words.iter().enumerate() {
            let mut bw = bw_init;
            let mut bit_off = 0u32;
            while bw != 0 {
                let nib = (bw & 0xf) as usize;
                if nib != 0 {
                    let v = t[nib];
                    if bit_off == 0 {
                        acc[wi] ^= v[0];
                        acc[wi + 1] ^= v[1];
                        acc[wi + 2] ^= v[2];
                    } else {
                        let r = 64 - bit_off;
                        acc[wi] ^= v[0] << bit_off;
                        acc[wi + 1] ^= (v[0] >> r) ^ (v[1] << bit_off);
                        acc[wi + 2] ^= (v[1] >> r) ^ (v[2] << bit_off);
                        if wi + 3 < 5 {
                            acc[wi + 3] ^= v[2] >> r;
                        }
                    }
                }
                bw >>= 4;
                bit_off += 4;
            }
        }

        Self::reduce_words(acc)
    }

    #[inline]
    pub fn sqr(a: Fe131) -> Fe131 {
        let a0 = a.lo as u64;
        let a1 = (a.lo >> 64) as u64;
        let a2 = a.hi as u32;
        let w = [
            expand_u32_to_u64(a0 as u32),
            expand_u32_to_u64((a0 >> 32) as u32),
            expand_u32_to_u64(a1 as u32),
            expand_u32_to_u64((a1 >> 32) as u32),
            expand_u32_to_u64(a2),
        ];
        Self::reduce_words(w)
    }

    #[inline]
    pub fn sqr_k(mut a: Fe131, k: u32) -> Fe131 {
        for _ in 0..k {
            a = Self::sqr(a);
        }
        a
    }

    /// Exact Itoh-Tsujii inversion in GF(2^131): 130 = 128 + 2 -> 8 field multiplications!
    pub fn inv_counted(a: Fe131) -> (Fe131, u64, u64) {
        if a.is_zero() {
            return (Fe131::ZERO, 0, 0);
        }
        let mut muls = 0u64;
        let mut sqrs = 0u64;
        let mut step = |x: Fe131, y: Fe131, k: u32| -> Fe131 {
            let s = Self::sqr_k(x, k);
            sqrs += k as u64;
            muls += 1;
            Self::mul(s, y)
        };
        let t2 = step(a, a, 1); // 2
        let t4 = step(t2, t2, 2); // 4
        let t8 = step(t4, t4, 4); // 8
        let t16 = step(t8, t8, 8); // 16
        let t32 = step(t16, t16, 16); // 32
        let t64 = step(t32, t32, 32); // 64
        let t128 = step(t64, t64, 64); // 128
        let t130 = step(t128, t2, 2); // 130
        let inv = Self::sqr(t130);
        sqrs += 1;
        (inv, muls, sqrs)
    }

    #[inline]
    pub fn inv(a: Fe131) -> Fe131 {
        Self::inv_counted(a).0
    }

    /// Signed-Frobenius canonicalization in polynomial basis: 130 polynomial squarings.
    /// Returns `(x_min, j_star)` where `x_min = x^{2^{j_star}}`.
    #[inline]
    pub fn canon_x(x: Fe131) -> (Fe131, u32) {
        let mut best = x;
        let mut best_j = 0u32;
        let mut cur = x;
        for j in 1..131u32 {
            cur = Self::sqr(cur);
            if cur < best {
                best = cur;
                best_j = j;
            }
        }
        (best, best_j)
    }
}

// ============================================================================
// ECC2K-130 (n = 131): Type-2 Optimal Normal Basis (ONB-II, p = 263)
// ============================================================================

#[derive(Clone, Debug)]
pub struct Onb131 {
    /// For d in 1..=65, `beta_i * beta_{i+d} = beta_{i+u[d]} + beta_{i+v[d]}`.
    pub u: [u32; 66],
    pub v: [u32; 66],
}

impl Default for Onb131 {
    fn default() -> Self {
        Self::new()
    }
}

impl Onb131 {
    pub fn new() -> Self {
        const P: usize = 263;
        let mut pow2_to_idx = [0u32; P];
        let mut cur = 1usize;
        for i in 0..131u32 {
            pow2_to_idx[cur] = i;
            pow2_to_idx[P - cur] = i;
            cur = (cur * 2) % P;
        }
        let mut u = [0u32; 66];
        let mut v = [0u32; 66];
        let mut p2 = 1usize;
        for d in 1..=65usize {
            p2 = (p2 * 2) % P;
            let e1 = (1 + p2) % P;
            let e2 = (1 + P - p2) % P;
            assert!(e1 != 0 && e2 != 0);
            u[d] = pow2_to_idx[e1];
            v[d] = pow2_to_idx[e2];
        }
        Self { u, v }
    }

    /// Exact squaring in ONB-II: 1-bit cyclic left rotation!
    #[inline]
    pub fn sqr(&self, a: Fe131) -> Fe131 {
        a.rotl_131(1)
    }

    #[inline]
    pub fn sqr_k(&self, a: Fe131, k: u32) -> Fe131 {
        a.rotl_131(k % 131)
    }

    /// Exact 65-step shift-XOR ONB-II multiplication.
    #[inline]
    pub fn mul(&self, a: Fe131, b: Fe131) -> Fe131 {
        let mut c = a.and(b).rotl_131(1);
        for d in 1..=65u32 {
            let t = a.and(b.rotr_131(d)).xor(a.rotr_131(d).and(b));
            c = c
                .xor(t.rotl_131(self.u[d as usize]))
                .xor(t.rotl_131(self.v[d as usize]));
        }
        c
    }

    /// Exact Itoh-Tsujii inversion in ONB-II: 8 multiplications + 8 bit-rotations!
    pub fn inv_counted(&self, a: Fe131) -> (Fe131, u64, u64) {
        if a.is_zero() {
            return (Fe131::ZERO, 0, 0);
        }
        let t2 = self.mul(a.rotl_131(1), a); // 2
        let t4 = self.mul(t2.rotl_131(2), t2); // 4
        let t8 = self.mul(t4.rotl_131(4), t4); // 8
        let t16 = self.mul(t8.rotl_131(8), t8); // 16
        let t32 = self.mul(t16.rotl_131(16), t16); // 32
        let t64 = self.mul(t32.rotl_131(32), t32); // 64
        let t128 = self.mul(t64.rotl_131(64), t64); // 128
        let t130 = self.mul(t128.rotl_131(2), t2); // 130
        (t130.rotl_131(1), 8, 130)
    }

    #[inline]
    pub fn inv(&self, a: Fe131) -> Fe131 {
        self.inv_counted(a).0
    }

    /// Montgomery batch inversion in ONB-II.
    pub fn batch_inv(
        &self,
        inputs: &[Fe131],
        out: &mut [Fe131],
        scratch: &mut [Fe131],
        counters: &mut FieldCounters,
    ) {
        let w = inputs.len();
        debug_assert_eq!(out.len(), w);
        debug_assert!(scratch.len() >= w);
        if w == 0 {
            return;
        }
        let mut acc = Fe131::ONE_ONB;
        for i in 0..w {
            let v = if inputs[i].is_zero() {
                Fe131::ONE_ONB
            } else {
                inputs[i]
            };
            scratch[i] = acc;
            if i == 0 {
                acc = v;
            } else {
                acc = self.mul(acc, v);
                counters.fmul += 1;
            }
        }
        let (mut inv_acc, _it_m, it_s) = self.inv_counted(acc);
        counters.finv += 1;
        counters.fsqr += it_s;
        for i in (0..w).rev() {
            if inputs[i].is_zero() {
                out[i] = Fe131::ZERO;
                if i > 0 {
                    counters.fmul += 2;
                }
            } else if i == 0 {
                out[0] = inv_acc;
            } else {
                out[i] = self.mul(inv_acc, scratch[i]);
                inv_acc = self.mul(inv_acc, inputs[i]);
                counters.fmul += 2;
            }
        }
    }

    /// Exhaustive reference minimal cyclic rotation (used to certify `canon_x`).
    pub fn canon_x_exhaustive(&self, x: Fe131) -> (Fe131, u32) {
        let mut best = x;
        let mut best_j = 0u32;
        for j in 1..131u32 {
            let r = x.rotl_131(j);
            if r < best {
                best = r;
                best_j = j;
            }
        }
        (best, best_j)
    }

    /// Fast exact zero-run minimal cyclic rotation in ONB-II (`canon_onb131`).
    /// Provably 100% identical to `canon_x_exhaustive` for all 131-bit words.
    #[inline]
    pub fn canon_x(&self, x: Fe131) -> (Fe131, u32) {
        if x.is_zero() || x == Fe131::ONE_ONB {
            return (x, 0);
        }
        let z1 = x.not_131();
        // `starts` has bit p set iff bit p of x is 0 and bit (p+1)%131 of x is 1
        // (start of a maximal run of leading zeros when bit p is rotated to MSB=130).
        let starts = z1.and(x.rotr_131(1));
        let z2 = z1.and(z1.rotl_131(1));
        let s2 = starts.and(z2);
        let cand = if !s2.is_zero() {
            let z4 = z2.and(z2.rotl_131(2));
            let s4 = s2.and(z4);
            if !s4.is_zero() {
                let z8 = z4.and(z4.rotl_131(4));
                let s8 = s4.and(z8);
                if !s8.is_zero() {
                    s8
                } else {
                    s4
                }
            } else {
                s2
            }
        } else {
            starts
        };

        let mut best = Fe131::ONE_ONB;
        let mut best_j = 0u32;
        let mut first = true;

        let mut lo = cand.lo;
        while lo != 0 {
            let p = lo.trailing_zeros();
            lo &= lo - 1;
            let j = 130 - p;
            let r = x.rotl_131(j);
            if first || r < best {
                best = r;
                best_j = j;
                first = false;
            }
        }
        let mut hi = cand.hi;
        while hi != 0 {
            let bp = hi.trailing_zeros();
            hi &= hi - 1;
            let p = 128 + bp;
            let j = 130 - p;
            let r = x.rotl_131(j);
            if first || r < best {
                best = r;
                best_j = j;
                first = false;
            }
        }
        (best, best_j)
    }
}

/// Explicit F_2-linear ring isomorphism `Phi: Poly131 <-> Onb131` derived from
/// `gamma = zeta + zeta^{-1}` in F_2[z] / (z^131 + z^13 + z^2 + z + 1).
#[derive(Clone, Debug)]
pub struct BasisIso131 {
    /// Column i (`0..131`) is `beta_i = gamma^{2^i}` in Poly131 coordinates.
    pub onb_to_poly_cols: [Fe131; 131],
    /// Column i (`0..131`) is `z^i` in Onb131 coordinates (exact GF(2) inverse matrix).
    pub poly_to_onb_cols: [Fe131; 131],
}

impl BasisIso131 {
    pub fn from_gamma_poly(gamma_poly: Fe131) -> Self {
        let mut cols = [Fe131::ZERO; 131];
        cols[0] = gamma_poly;
        for i in 1..131 {
            cols[i] = Poly131::sqr(cols[i - 1]);
        }
        // Verify sum(beta_i) == 1 in Poly131
        let mut sum = Fe131::ZERO;
        for c in &cols {
            sum = sum.xor(*c);
        }
        assert_eq!(sum, Fe131::ONE_POLY, "ONB-II basis trace sum != 1");

        // Invert the 131x131 GF(2) matrix M where M * v_onb = v_poly.
        // Build rows of [M | I] and run Gauss-Jordan elimination.
        let mut lhs = [Fe131::ZERO; 131];
        let mut rhs = [Fe131::ZERO; 131];
        for r in 0..131u32 {
            let mut row_lo = 0u128;
            let mut row_hi = 0u8;
            for (c, col) in cols.iter().enumerate() {
                if col.bit(r) != 0 {
                    if c < 128 {
                        row_lo |= 1u128 << c;
                    } else {
                        row_hi |= 1u8 << (c - 128);
                    }
                }
            }
            lhs[r as usize] = Fe131::new(row_lo, row_hi);
            if r < 128 {
                rhs[r as usize] = Fe131::new(1u128 << r, 0);
            } else {
                rhs[r as usize] = Fe131::new(0, 1u8 << (r - 128));
            }
        }

        for col in 0..131u32 {
            let mut piv = None;
            for (r, row) in lhs.iter().enumerate().skip(col as usize) {
                if row.bit(col) != 0 {
                    piv = Some(r);
                    break;
                }
            }
            let p = piv.expect("ONB-II basis matrix must be invertible");
            lhs.swap(col as usize, p);
            rhs.swap(col as usize, p);
            let piv_l = lhs[col as usize];
            let piv_r = rhs[col as usize];
            for r in 0..131 {
                if r != col as usize && lhs[r].bit(col) != 0 {
                    lhs[r] = lhs[r].xor(piv_l);
                    rhs[r] = rhs[r].xor(piv_r);
                }
            }
        }

        // Now rhs[row] is row `row` of M^{-1}. Transpose into columns for fast bit-XOR evaluation.
        let mut inv_cols = [Fe131::ZERO; 131];
        for (c, inv_col) in inv_cols.iter_mut().enumerate() {
            let mut clo = 0u128;
            let mut chi = 0u8;
            for (r, rhs_row) in rhs.iter().enumerate() {
                if rhs_row.bit(c as u32) != 0 {
                    if r < 128 {
                        clo |= 1u128 << r;
                    } else {
                        chi |= 1u8 << (r - 128);
                    }
                }
            }
            *inv_col = Fe131::new(clo, chi);
        }

        Self {
            onb_to_poly_cols: cols,
            poly_to_onb_cols: inv_cols,
        }
    }

    pub fn onb_to_poly(&self, x: Fe131) -> Fe131 {
        let mut res = Fe131::ZERO;
        let mut lo = x.lo;
        while lo != 0 {
            let i = lo.trailing_zeros() as usize;
            lo &= lo - 1;
            res = res.xor(self.onb_to_poly_cols[i]);
        }
        let mut hi = x.hi;
        while hi != 0 {
            let i = 128 + hi.trailing_zeros() as usize;
            hi &= hi - 1;
            res = res.xor(self.onb_to_poly_cols[i]);
        }
        res
    }

    pub fn poly_to_onb(&self, x: Fe131) -> Fe131 {
        let mut res = Fe131::ZERO;
        let mut lo = x.lo;
        while lo != 0 {
            let i = lo.trailing_zeros() as usize;
            lo &= lo - 1;
            res = res.xor(self.poly_to_onb_cols[i]);
        }
        let mut hi = x.hi;
        while hi != 0 {
            let i = 128 + hi.trailing_zeros() as usize;
            hi &= hi - 1;
            res = res.xor(self.poly_to_onb_cols[i]);
        }
        res
    }
}
