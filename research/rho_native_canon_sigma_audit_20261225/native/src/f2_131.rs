//! Exact zero-dependency `F_{2^{131}}` polynomial & normal-basis arithmetic (`[u64; 3]`)
//! and `ECC2K-130` (`y^2 + xy = x^3 + 1`) affine group operations.

pub const N131: usize = 131;
pub const TOP_MASK: u64 = 0x7; // bits 128..130

/// Element of `F_{2^{131}} = F_2[t] / (t^{131} + t^8 + t^3 + t^2 + 1)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub struct Fe131(pub [u64; 3]);

/// Exact 64x64 carryless polynomial multiplication over `F_2` using a 4-bit windowed comb.
/// Returns `(lo, hi)` of the 128-bit product.
/// Counted u64 ops: 26 (table build) + 15*4 (loop) = 86 u64 ops.
#[inline]
pub fn clmul64(a: u64, b: u64) -> (u64, u64) {
    let mut t_lo = [0u64; 16];
    let mut t_hi = [0u64; 16];
    t_lo[1] = a;
    t_lo[2] = a << 1;
    t_hi[2] = a >> 63;
    t_lo[4] = a << 2;
    t_hi[4] = a >> 62;
    t_lo[8] = a << 3;
    t_hi[8] = a >> 61;

    t_lo[3] = t_lo[2] ^ t_lo[1];
    t_hi[3] = t_hi[2];
    t_lo[5] = t_lo[4] ^ t_lo[1];
    t_hi[5] = t_hi[4];
    t_lo[6] = t_lo[4] ^ t_lo[2];
    t_hi[6] = t_hi[4] ^ t_hi[2];
    t_lo[7] = t_lo[6] ^ t_lo[1];
    t_hi[7] = t_hi[6];

    for i in 1..8usize {
        t_lo[8 + i] = t_lo[8] ^ t_lo[i];
        t_hi[8 + i] = t_hi[8] ^ t_hi[i];
    }

    let i0 = (b & 0xf) as usize;
    let mut lo = t_lo[i0];
    let mut hi = t_hi[i0];

    let mut shift = 4u32;
    while shift < 64 {
        let idx = ((b >> shift) & 0xf) as usize;
        let rl = t_lo[idx];
        let rh = t_hi[idx];
        lo ^= rl << shift;
        hi ^= (rl >> (64 - shift)) ^ (rh << shift);
        shift += 4;
    }
    (lo, hi)
}

/// Precomputed 8-bit bit-spreading table for squaring over `F_2`.
const fn make_spread_table() -> [u16; 256] {
    let mut t = [0u16; 256];
    let mut i = 0usize;
    while i < 256 {
        let mut v = 0u16;
        let mut b = 0usize;
        while b < 8 {
            if ((i >> b) & 1) != 0 {
                v |= 1u16 << (2 * b);
            }
            b += 1;
        }
        t[i] = v;
        i += 1;
    }
    t
}

static SPREAD8: [u16; 256] = make_spread_table();

#[inline]
fn spread64(x: u64) -> (u64, u64) {
    let lo = (SPREAD8[(x & 0xff) as usize] as u64)
        | ((SPREAD8[((x >> 8) & 0xff) as usize] as u64) << 16)
        | ((SPREAD8[((x >> 16) & 0xff) as usize] as u64) << 32)
        | ((SPREAD8[((x >> 24) & 0xff) as usize] as u64) << 48);
    let hi = (SPREAD8[((x >> 32) & 0xff) as usize] as u64)
        | ((SPREAD8[((x >> 40) & 0xff) as usize] as u64) << 16)
        | ((SPREAD8[((x >> 48) & 0xff) as usize] as u64) << 32)
        | ((SPREAD8[((x >> 56) & 0xff) as usize] as u64) << 48);
    (lo, hi)
}

/// Reduce a 261-bit polynomial `w[0..5]` modulo `t^131 + t^8 + t^3 + t^2 + 1`.
#[inline]
fn reduce261(mut w: [u64; 5]) -> Fe131 {
    // Pass 1: fold w[4] (bits 256..260 -> shift down by 131 -> bits 125..129, plus +8,+3,+2)
    let t4 = w[4];
    if t4 != 0 {
        // Bit k in t4 corresponds to degree 256 + k.
        // 256 - 131 = 125 -> bit 61 of limb 1; +2 -> 127 (bit 63 of limb 1); +3 -> 128 (bit 0 of limb 2); +8 -> 133 (bit 5 of limb 2)
        w[1] ^= (t4 << 61) ^ (t4 << 63);
        w[2] ^= (t4 >> 3) ^ (t4 >> 1) ^ t4 ^ (t4 << 5);
        w[4] = 0;
    }
    // Pass 2: fold w[3] (bits 192..255 -> 192 - 131 = 61 -> limb 0/1/2)
    let t3 = w[3];
    // Shift left by 61 into [0..3]:
    // 61: limb 0 << 61, limb 1 >> 3
    // 63 (+2): limb 0 << 63, limb 1 >> 1
    // 64 (+3): limb 1 << 0
    // 69 (+8): limb 1 << 5, limb 2 >> 59
    w[0] ^= (t3 << 61) ^ (t3 << 63);
    w[1] ^= (t3 >> 3) ^ (t3 >> 1) ^ t3 ^ (t3 << 5);
    w[2] ^= t3 >> 59;

    // Pass 3: fold bits >= 131 in w[2] (i.e. t2 = w[2] >> 3, degree 131..191 -> 0..60)
    let t2 = w[2] >> 3;
    w[0] ^= t2 ^ (t2 << 2) ^ (t2 << 3) ^ (t2 << 8);
    w[1] ^= (t2 >> 62) ^ (t2 >> 61) ^ (t2 >> 56);
    w[2] &= TOP_MASK;
    Fe131([w[0], w[1], w[2]])
}

impl Fe131 {
    pub const ZERO: Fe131 = Fe131([0, 0, 0]);
    pub const ONE: Fe131 = Fe131([1, 0, 0]);

    /// Exact counted `u64` bitwise/arithmetic operations for primitives.
    pub const U64_OPS_ADD: u64 = 3;
    pub const U64_OPS_MUL: u64 = 3 * 86 + 34 + 30; // 322 u64 ops
    pub const U64_OPS_SQR: u64 = 38 + 30; // 68 u64 ops
    pub const U64_OPS_INV: u64 = 8 * Self::U64_OPS_MUL + 130 * Self::U64_OPS_SQR; // 11,416 u64 ops
    pub const U64_OPS_NIBBLE_MAP: u64 = 33 * 4; // 132 u64 ops (33 nibble lookups + 99 XORs)
    pub const U64_OPS_ROTL131: u64 = 10;
    pub const U64_OPS_AUTOCORR_3LAG: u64 = 3 * (Self::U64_OPS_ROTL131 + 6) + 4; // 52 u64 ops
    /// Optimized normal-basis `canon2` (p2n(x) + 131 rotations/lex-min + n2p(x) + p2n(y) + n2p(y) + neg canon).
    pub const U64_OPS_CANON2_ORBIT: u64 = 4 * Self::U64_OPS_NIBBLE_MAP + 131 * 14 + 12; // 2,374 u64 ops

    #[inline]
    pub fn is_zero(self) -> bool {
        (self.0[0] | self.0[1] | self.0[2]) == 0
    }

    #[inline]
    pub fn add(self, rhs: Self) -> Self {
        Fe131([
            self.0[0] ^ rhs.0[0],
            self.0[1] ^ rhs.0[1],
            self.0[2] ^ rhs.0[2],
        ])
    }

    #[inline]
    pub fn get_bit(self, i: usize) -> u64 {
        (self.0[i >> 6] >> (i & 63)) & 1
    }

    #[inline]
    pub fn set_bit(&mut self, i: usize) {
        self.0[i >> 6] |= 1u64 << (i & 63);
    }

    #[inline]
    pub fn popcnt(self) -> u32 {
        self.0[0].count_ones() + self.0[1].count_ones() + self.0[2].count_ones()
    }

    /// Karatsuba `F_{2^{131}}` multiplication (3 `clmul64` + 3-bit top-limb cross terms + pentanomial reduction).
    #[inline]
    pub fn mul(self, rhs: Self) -> Self {
        let (a0, a1, a2) = (self.0[0], self.0[1], self.0[2]);
        let (b0, b1, b2) = (rhs.0[0], rhs.0[1], rhs.0[2]);

        let (p00_l, p00_h) = clmul64(a0, b0);
        let (p11_l, p11_h) = clmul64(a1, b1);
        let (pm_l, pm_h) = clmul64(a0 ^ a1, b0 ^ b1);
        let p01_l = pm_l ^ p00_l ^ p11_l;
        let p01_h = pm_h ^ p00_h ^ p11_h;

        let mut w = [
            p00_l,
            p00_h ^ p01_l,
            p11_l ^ p01_h,
            p11_h,
            0u64,
        ];

        // Top 3-bit cross terms: a2 * (b0 + b1*2^64) * 2^128 + b2 * (a0 + a1*2^64) * 2^128 + a2*b2 * 2^256
        if a2 != 0 {
            let m0 = (a2 & 1).wrapping_neg();
            let m1 = ((a2 >> 1) & 1).wrapping_neg();
            let m2 = ((a2 >> 2) & 1).wrapping_neg();
            w[2] ^= (b0 & m0) ^ ((b0 << 1) & m1) ^ ((b0 << 2) & m2);
            w[3] ^= ((b0 >> 63) & m1) ^ ((b0 >> 62) & m2);
            w[3] ^= (b1 & m0) ^ ((b1 << 1) & m1) ^ ((b1 << 2) & m2);
            w[4] ^= ((b1 >> 63) & m1) ^ ((b1 >> 62) & m2);
        }
        if b2 != 0 {
            let m0 = (b2 & 1).wrapping_neg();
            let m1 = ((b2 >> 1) & 1).wrapping_neg();
            let m2 = ((b2 >> 2) & 1).wrapping_neg();
            w[2] ^= (a0 & m0) ^ ((a0 << 1) & m1) ^ ((a0 << 2) & m2);
            w[3] ^= ((a0 >> 63) & m1) ^ ((a0 >> 62) & m2);
            w[3] ^= (a1 & m0) ^ ((a1 << 1) & m1) ^ ((a1 << 2) & m2);
            w[4] ^= ((a1 >> 63) & m1) ^ ((a1 >> 62) & m2);
        }
        if (a2 & b2) != 0 || (a2 != 0 && b2 != 0) {
            let mut p22 = 0u64;
            if (b2 & 1) != 0 {
                p22 ^= a2;
            }
            if (b2 & 2) != 0 {
                p22 ^= a2 << 1;
            }
            if (b2 & 4) != 0 {
                p22 ^= a2 << 2;
            }
            w[4] ^= p22;
        }
        reduce261(w)
    }

    #[inline]
    pub fn sqr(self) -> Self {
        let (s0, s1) = spread64(self.0[0]);
        let (s2, s3) = spread64(self.0[1]);
        let s4 = SPREAD8[(self.0[2] & 0x7) as usize] as u64;
        reduce261([s0, s1, s2, s3, s4])
    }

    #[inline]
    pub fn sqr_n(mut self, k: usize) -> Self {
        for _ in 0..k {
            self = self.sqr();
        }
        self
    }

    /// Itoh–Tsujii inversion: `a^{-1} = a^{2^{131} - 2}` along chain `1,2,4,8,16,32,64,65,130` (8 muls + 130 sqrs).
    pub fn inv(self) -> Self {
        if self.is_zero() {
            return Self::ZERO;
        }
        let a1 = self; // 2^1 - 1
        let a2 = a1.sqr().mul(a1); // 2^2 - 1
        let a4 = a2.sqr_n(2).mul(a2); // 2^4 - 1
        let a8 = a4.sqr_n(4).mul(a4); // 2^8 - 1
        let a16 = a8.sqr_n(8).mul(a8); // 2^16 - 1
        let a32 = a16.sqr_n(16).mul(a16); // 2^32 - 1
        let a64 = a32.sqr_n(32).mul(a32); // 2^64 - 1
        let a65 = a64.sqr().mul(a1); // 2^65 - 1
        let a130 = a65.sqr_n(65).mul(a65); // 2^130 - 1
        a130.sqr()
    }

    /// Cyclic left rotation of a 131-bit normal-basis vector by `k in 0..131`.
    #[inline]
    pub fn rotl131(self, k: usize) -> Self {
        let k = k % N131;
        if k == 0 {
            return self;
        }
        let w0 = self.0[0];
        let w1 = self.0[1];
        let w2 = self.0[2] & TOP_MASK;
        if k < 64 {
            let rk = 64 - k;
            // Bits 131-k .. 130 wrap to 0 .. k-1.
            // Wait: top 3 bits are in w2[0..3] (positions 128..130),
            // and bits 131-k .. 127 are in w1 (when k > 3).
            let wrap = if k <= 3 {
                w2 >> (3 - k)
            } else {
                // w2 occupies top 3 bits of wrap (shifted left by k - 3),
                // w1's top (k - 3) bits occupy low (k - 3) bits of wrap.
                (w2 << (k - 3)) | (w1 >> (64 - (k - 3)))
            };
            let n0 = (w0 << k) | (wrap & ((1u64 << k) - 1));
            let n1 = (w1 << k) | (w0 >> rk);
            let n2 = ((w2 << k) | (w1 >> rk)) & TOP_MASK;
            Fe131([n0, n1, n2])
        } else if k < 128 {
            // Shift by 64 first, then by (k - 64).
            let r = k - 64;
            // After shift by 64:
            // bit 0..63 came from 67..130 -> w1[3..63] (61 bits) + w2[0..2] (3 bits)
            let s0 = (w1 >> 3) | (w2 << 61);
            // bit 64..127 came from 0..63 -> w0
            let s1 = w0;
            // bit 128..130 came from 64..66 -> w1 & 7
            let s2 = w1 & TOP_MASK;
            Fe131([s0, s1, s2]).rotl131(r)
        } else {
            // k in 128..130: shift right by (131 - k) in 1..=3
            let r = N131 - k; // 1, 2, or 3
            let n0 = (w0 >> r) | (w1 << (64 - r));
            let n1 = (w1 >> r) | (w2 << (64 - r));
            let n2 = ((w2 >> r) | (w0 << (3 - r))) & TOP_MASK;
            Fe131([n0, n1, n2])
        }
    }

    /// Fast 1-bit cyclic left rotation of a 131-bit normal-basis vector.
    #[inline]
    pub fn rotl131_1(self) -> Self {
        let top_bit = (self.0[2] >> 2) & 1;
        let n0 = (self.0[0] << 1) | top_bit;
        let n1 = (self.0[1] << 1) | (self.0[0] >> 63);
        let n2 = ((self.0[2] << 1) | (self.0[1] >> 63)) & TOP_MASK;
        Fe131([n0, n1, n2])
    }

    #[inline]
    pub fn lex_lt(self, other: Self) -> bool {
        if self.0[2] != other.0[2] {
            return self.0[2] < other.0[2];
        }
        if self.0[1] != other.0[1] {
            return self.0[1] < other.0[1];
        }
        self.0[0] < other.0[0]
    }
}

/// 4-bit nibble lookup table implementing an arbitrary `F_2`-linear map on `F_{2^{131}}` (12.6 KiB, fits in L1).
#[derive(Clone)]
pub struct NibbleMap131 {
    pub tables: [[Fe131; 16]; 33],
}

impl NibbleMap131 {
    /// Build from 131 column images `cols[i] = M(e_i)`.
    pub fn from_columns(cols: &[Fe131; N131]) -> Self {
        let mut tables = [[Fe131::ZERO; 16]; 33];
        for (nib, tab) in tables.iter_mut().enumerate() {
            let base = nib * 4;
            for (mask, slot) in tab.iter_mut().enumerate().skip(1) {
                let mut acc = Fe131::ZERO;
                for b in 0..4usize {
                    if ((mask >> b) & 1) != 0 && base + b < N131 {
                        acc = acc.add(cols[base + b]);
                    }
                }
                *slot = acc;
            }
        }
        Self { tables }
    }

    #[inline]
    pub fn apply(&self, x: Fe131) -> Fe131 {
        let mut w0 = 0u64;
        let mut w1 = 0u64;
        let mut w2 = 0u64;
        let mut v = x.0[0];
        for i in 0..16 {
            let e = self.tables[i][(v & 0xf) as usize].0;
            w0 ^= e[0];
            w1 ^= e[1];
            w2 ^= e[2];
            v >>= 4;
        }
        let mut v = x.0[1];
        for i in 16..32 {
            let e = self.tables[i][(v & 0xf) as usize].0;
            w0 ^= e[0];
            w1 ^= e[1];
            w2 ^= e[2];
            v >>= 4;
        }
        let e = self.tables[32][(x.0[2] & 0x7) as usize].0;
        w0 ^= e[0];
        w1 ^= e[1];
        w2 ^= e[2];
        Fe131([w0, w1, w2])
    }
}

/// Precomputed basis-conversion tables and Frobenius-power maps for `F_{2^{131}}`.
pub struct BasisCtx131 {
    pub p2n: NibbleMap131,
    pub n2p: NibbleMap131,
    /// Rows of `p2n`: `p2n_rows[r]` has bit `c` set iff `(p2n(e_c))_r == 1`,
    /// enabling O(1) single-bit extraction of `y_nb[p]` without transforming all 131 bits of `y`.
    pub p2n_rows: [Fe131; N131],
    /// Precomputed Frobenius maps `tau^j` in polynomial basis for `j = 0..=32`.
    pub frob_poly: Vec<NibbleMap131>,
    /// Modular inverses mod 131 (`inv_mod131[w] * w == 1 mod 131` for `w in 1..131`).
    pub inv_mod131: [u16; N131],
}

impl BasisCtx131 {
    pub fn new(gen_hex: u64) -> Self {
        let alpha = Fe131([gen_hex, 0, 0]);
        let mut n2p_cols = [Fe131::ZERO; N131];
        let mut cur = alpha;
        for col in &mut n2p_cols {
            *col = cur;
            cur = cur.sqr();
        }
        // Invert 131x131 binary matrix `A` where `A[r][c] = n2p_cols[c].bit(r)`.
        let mut aug_l = [Fe131::ZERO; N131];
        let mut aug_r = [Fe131::ZERO; N131];
        for r in 0..N131 {
            aug_r[r].set_bit(r);
            for (c, col) in n2p_cols.iter().enumerate() {
                if col.get_bit(r) != 0 {
                    aug_l[r].set_bit(c);
                }
            }
        }
        for col in 0..N131 {
            let mut piv = col;
            while piv < N131 && aug_l[piv].get_bit(col) == 0 {
                piv += 1;
            }
            assert!(piv < N131, "normal basis generator is singular");
            aug_l.swap(col, piv);
            aug_r.swap(col, piv);
            let row_l = aug_l[col];
            let row_r = aug_r[col];
            for r in 0..N131 {
                if r != col && aug_l[r].get_bit(col) != 0 {
                    aug_l[r] = aug_l[r].add(row_l);
                    aug_r[r] = aug_r[r].add(row_r);
                }
            }
        }
        // Now aug_r[r] is row r of p2n! Build p2n_cols from aug_r.
        let p2n_rows = aug_r;
        let mut p2n_cols = [Fe131::ZERO; N131];
        for (r, row) in p2n_rows.iter().enumerate() {
            for (c, col) in p2n_cols.iter_mut().enumerate() {
                if row.get_bit(c) != 0 {
                    col.set_bit(r);
                }
            }
        }

        let p2n = NibbleMap131::from_columns(&p2n_cols);
        let n2p = NibbleMap131::from_columns(&n2p_cols);

        // Precompute Frobenius maps tau^j (j = 0..=32) in polynomial basis.
        let mut frob_poly = Vec::with_capacity(33);
        let mut cols = [Fe131::ZERO; N131];
        for (i, col) in cols.iter_mut().enumerate() {
            col.set_bit(i);
        }
        for _j in 0..=32 {
            frob_poly.push(NibbleMap131::from_columns(&cols));
            for col in &mut cols {
                *col = col.sqr();
            }
        }

        let mut inv_mod131 = [0u16; N131];
        for (w, slot) in inv_mod131.iter_mut().enumerate().skip(1) {
            for x in 1..N131 {
                if (w * x) % N131 == 1 {
                    *slot = x as u16;
                    break;
                }
            }
        }

        Self {
            p2n,
            n2p,
            p2n_rows,
            frob_poly,
            inv_mod131,
        }
    }

    /// Extract single bit `idx` of `p2n(y)` using only 3 ANDs + 3 popcnts.
    #[inline]
    pub fn p2n_single_bit(&self, y: Fe131, idx: usize) -> u8 {
        let r = self.p2n_rows[idx];
        let p = (r.0[0] & y.0[0]).count_ones()
            + (r.0[1] & y.0[1]).count_ones()
            + (r.0[2] & y.0[2]).count_ones();
        (p & 1) as u8
    }

    /// Optimized normal-basis `canon2` canonicalizer over the full 262-element `< -1, tau >` orbit.
    /// Returns `(canon_point_poly, rot_shift, neg_flipped)`.
    #[inline]
    pub fn canon2_orbit(&self, p: Pt131) -> (Pt131, usize, bool) {
        let x_nb = self.p2n.apply(p.x);
        let mut best_x = x_nb;
        let mut best_j = 0usize;
        let mut cur = x_nb;
        for j in 1..N131 {
            cur = cur.rotl131_1();
            if cur.lex_lt(best_x) {
                best_x = cur;
                best_j = j;
            }
        }
        let cx = self.n2p.apply(best_x);
        let y_nb = self.p2n.apply(p.y).rotl131(best_j);
        let cy = self.n2p.apply(y_nb);
        let cy_neg = cy.add(cx);
        if cy_neg.lex_lt(cy) {
            (Pt131 { x: cx, y: cy_neg }, best_j, true)
        } else {
            (Pt131 { x: cx, y: cy }, best_j, false)
        }
    }

    /// Polynomial-basis 131-squaring orbit canonicalizer (reference comparison).
    pub fn canon_poly131_orbit(&self, p: Pt131) -> (Pt131, usize, bool) {
        let mut best_x = p.x;
        let mut best_y = p.y;
        let mut best_j = 0usize;
        let mut cx = p.x;
        let mut cy = p.y;
        for j in 1..N131 {
            cx = cx.sqr();
            cy = cy.sqr();
            if cx.lex_lt(best_x) {
                best_x = cx;
                best_y = cy;
                best_j = j;
            }
        }
        let neg_y = best_y.add(best_x);
        if neg_y.lex_lt(best_y) {
            (Pt131 { x: best_x, y: neg_y }, best_j, true)
        } else {
            (Pt131 { x: best_x, y: best_y }, best_j, false)
        }
    }
}

/// Circular autocorrelation vector `(HW, A_1, A_2, A_3)` of a normal-basis `Fe131`.
#[inline]
pub fn autocorr_key_131(x_nb: Fe131) -> (u32, u32, u32, u32) {
    let hw = x_nb.popcnt();
    let r1 = x_nb.rotl131_1();
    let r2 = r1.rotl131_1();
    let r3 = r2.rotl131_1();
    let a1 = (x_nb.0[0] & r1.0[0]).count_ones()
        + (x_nb.0[1] & r1.0[1]).count_ones()
        + (x_nb.0[2] & r1.0[2]).count_ones();
    let a2 = (x_nb.0[0] & r2.0[0]).count_ones()
        + (x_nb.0[1] & r2.0[1]).count_ones()
        + (x_nb.0[2] & r2.0[2]).count_ones();
    let a3 = (x_nb.0[0] & r3.0[0]).count_ones()
        + (x_nb.0[1] & r3.0[1]).count_ones()
        + (x_nb.0[2] & r3.0[2]).count_ones();
    (hw, a1, a2, a3)
}

/// Mix `(hw, a1, a2, a3)` into a well-distributed 64-bit rotation-invariant digest.
#[inline]
pub fn mix_rot_inv_key(hw: u32, a1: u32, a2: u32, a3: u32) -> u64 {
    let mut z = (hw as u64)
        | ((a1 as u64) << 16)
        | ((a2 as u64) << 32)
        | ((a3 as u64) << 48);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// Compute `v3` Frobenius phase `k(x) = (sum_i i * x_i) * HW(x)^{-1} mod 131` and pivot `p(x)`.
#[inline]
pub fn v3_phase_and_pivot_131(x_nb: Fe131, inv_mod131: &[u16; N131]) -> (usize, usize, u32) {
    let hw = x_nb.popcnt();
    if hw == 0 || hw as usize >= N131 {
        return (0, 0, hw);
    }
    let mut weighted = 0u32;
    let mut w0 = x_nb.0[0];
    while w0 != 0 {
        let tz = w0.trailing_zeros();
        weighted += tz;
        w0 &= w0 - 1;
    }
    let mut w1 = x_nb.0[1];
    while w1 != 0 {
        let tz = w1.trailing_zeros();
        weighted += 64 + tz;
        w1 &= w1 - 1;
    }
    let mut w2 = x_nb.0[2] & TOP_MASK;
    while w2 != 0 {
        let tz = w2.trailing_zeros();
        weighted += 128 + tz;
        w2 &= w2 - 1;
    }
    let k = ((weighted % N131 as u32) * inv_mod131[hw as usize] as u32) as usize % N131;
    // Pivot p = argmax_{i: x_i=1} ((i + 131 - k) % 131)
    // Equivalently, rotate x_nb right by k (i.e. rotl131(131 - k)) and take highest set bit, then add k mod 131!
    let shifted = x_nb.rotl131(N131 - k);
    let msb = if shifted.0[2] != 0 {
        128 + (63 - shifted.0[2].leading_zeros() as usize)
    } else if shifted.0[1] != 0 {
        64 + (63 - shifted.0[1].leading_zeros() as usize)
    } else {
        63 - shifted.0[0].leading_zeros() as usize
    };
    let pivot = (msb + k) % N131;
    (k, pivot, hw)
}

/// Affine point on `ECC2K-130`: `y^2 + xy = x^3 + 1` over `F_{2^{131}}`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Pt131 {
    pub x: Fe131,
    pub y: Fe131,
}

impl Pt131 {
    #[inline]
    pub fn on_curve(self) -> bool {
        let lhs = self.y.sqr().add(self.x.mul(self.y));
        let rhs = self.x.sqr().mul(self.x).add(Fe131::ONE);
        lhs == rhs
    }

    #[inline]
    pub fn neg(self) -> Self {
        Pt131 {
            x: self.x,
            y: self.x.add(self.y),
        }
    }

    #[inline]
    pub fn frob(self) -> Self {
        Pt131 {
            x: self.x.sqr(),
            y: self.y.sqr(),
        }
    }

    /// Reference single-point affine addition on `y^2 + xy = x^3 + 1` (distinct x1 != x2).
    pub fn add_distinct(self, rhs: Self) -> Self {
        let dx = self.x.add(rhs.x);
        let inv = dx.inv();
        let lam = self.y.add(rhs.y).mul(inv);
        let x3 = lam.sqr().add(lam).add(dx);
        let y3 = lam.mul(self.x.add(x3)).add(x3).add(self.y);
        Pt131 { x: x3, y: y3 }
    }

    /// Reference single-point doubling on `y^2 + xy = x^3 + 1` (`x != 0`).
    pub fn double(self) -> Self {
        let lam = self.x.add(self.y.mul(self.x.inv()));
        let x3 = lam.sqr().add(lam);
        let y3 = self.x.sqr().add(lam.add(Fe131::ONE).mul(x3));
        Pt131 { x: x3, y: y3 }
    }

    /// Find a valid point on `ECC2K-130` in the prime-order subgroup (multiplied by cofactor 4).
    pub fn from_seed_x(x_seed: Fe131) -> Option<Self> {
        if x_seed.is_zero() {
            return None;
        }
        let x2 = x_seed.sqr();
        let rhs = x2.mul(x_seed).add(Fe131::ONE);
        let c = rhs.mul(x2.inv());
        // Half-trace H(c) = sum_{i=0}^{65} c^{2^{2i}} solves z^2 + z = c when Tr(c) == 0.
        let mut z = Fe131::ZERO;
        let mut cur = c;
        for _ in 0..66 {
            z = z.add(cur);
            cur = cur.sqr().sqr();
        }
        if z.sqr().add(z) != c {
            return None;
        }
        let p = Pt131 {
            x: x_seed,
            y: z.mul(x_seed),
        };
        // Multiply by cofactor 4 to land in the exact 130-bit prime subgroup.
        let p4 = p.double().double();
        if p4.on_curve() && !p4.x.is_zero() {
            Some(p4)
        } else {
            None
        }
    }
}

/// Montgomery simultaneous inversion across `W = 64` lanes in `F_{2^{131}}`.
#[inline]
pub fn batch_inv_131<const W: usize>(vals: &mut [Fe131; W], prefix: &mut [Fe131; W]) {
    let mut acc = Fe131::ONE;
    for i in 0..W {
        prefix[i] = acc;
        let v = if vals[i].is_zero() { Fe131::ONE } else { vals[i] };
        acc = acc.mul(v);
    }
    let mut inv_acc = acc.inv();
    for i in (0..W).rev() {
        let orig = vals[i];
        let v = if orig.is_zero() { Fe131::ONE } else { orig };
        vals[i] = if orig.is_zero() {
            Fe131::ZERO
        } else {
            inv_acc.mul(prefix[i])
        };
        inv_acc = inv_acc.mul(v);
    }
}
