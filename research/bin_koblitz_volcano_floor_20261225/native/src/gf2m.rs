//! Safe zero-dependency characteristic-2 finite fields:
//! - `Gf64Ctx` for `m in {29, 37, 41, 51}` (`u64` representation)
//! - `Gf320Ctx` for `m in {131, 163, 233, 283}` (`[u64; 5]` representation)

/// Context for binary fields `F_{2^m}` with `m <= 63`.
#[derive(Clone, Copy, Debug)]
pub struct Gf64Ctx {
    pub m: u32,
    pub mask: u64,
    /// Low terms of irreducible polynomial `f(z) = z^m + poly_low`.
    pub poly_low: u64,
    /// Precomputed bitmask for `Tr_{F_{2^m}/F_2}(x) = popcount(x & tr_mask) & 1`.
    pub tr_mask: u64,
}

impl Gf64Ctx {
    pub fn new(m: u32, poly_low: u64) -> Self {
        assert!(m <= 63 && m % 2 == 1);
        let mask = (1u64 << m) - 1;
        let mut ctx = Self {
            m,
            mask,
            poly_low,
            tr_mask: 0,
        };
        let mut tr_mask = 0u64;
        for i in 0..m {
            let mut cur = 1u64 << i;
            let mut acc = 0u64;
            for _ in 0..m {
                acc ^= cur;
                cur = ctx.sqr(cur);
            }
            if (acc & 1) != 0 {
                tr_mask |= 1u64 << i;
            }
        }
        ctx.tr_mask = tr_mask;
        ctx
    }

    pub fn k29() -> Self {
        Self::new(29, (1 << 2) | 1)
    }
    pub fn k37() -> Self {
        Self::new(37, (1 << 6) | (1 << 4) | (1 << 1) | 1)
    }
    pub fn k41() -> Self {
        Self::new(41, (1 << 3) | 1)
    }
    pub fn k51() -> Self {
        Self::new(51, (1 << 6) | (1 << 3) | (1 << 1) | 1)
    }

    /// Reduce `u128` product `p` (degree <= 2m - 2) modulo `z^m + poly_low`.
    #[inline]
    pub fn reduce(&self, p: u128) -> u64 {
        let m = self.m;
        let lo = (p as u64) & self.mask;
        let hi = (p >> m) as u64;
        // Fast loop-free reduction for the 4 fixed Koblitz moduli (m in {29, 37, 41, 51}).
        match m {
            29 => {
                // z^29 + z^2 + 1: hi < 2^28 => (hi << 2) < 2^30
                let prod = (hi << 2) ^ hi;
                let hi2 = prod >> 29;
                lo ^ (prod & self.mask) ^ (hi2 << 2) ^ hi2
            }
            37 => {
                // z^37 + z^6 + z^4 + z + 1: hi < 2^36 => (hi << 6) < 2^42
                let prod = (hi << 6) ^ (hi << 4) ^ (hi << 1) ^ hi;
                let hi2 = prod >> 37;
                lo ^ (prod & self.mask) ^ (hi2 << 6) ^ (hi2 << 4) ^ (hi2 << 1) ^ hi2
            }
            41 => {
                // z^41 + z^3 + 1: hi < 2^40 => (hi << 3) < 2^43
                let prod = (hi << 3) ^ hi;
                let hi2 = prod >> 41;
                lo ^ (prod & self.mask) ^ (hi2 << 3) ^ hi2
            }
            51 => {
                // z^51 + z^6 + z^3 + z + 1: hi < 2^50 => (hi << 6) < 2^56
                let prod = (hi << 6) ^ (hi << 3) ^ (hi << 1) ^ hi;
                let hi2 = prod >> 51;
                lo ^ (prod & self.mask) ^ (hi2 << 6) ^ (hi2 << 3) ^ (hi2 << 1) ^ hi2
            }
            _ => {
                let mut res = lo;
                let prod = clmul64_small(hi, self.poly_low);
                res ^= (prod as u64) & self.mask;
                let hi2 = (prod >> m) as u64;
                if hi2 != 0 {
                    res ^= (clmul64_small(hi2, self.poly_low) as u64) & self.mask;
                }
                res
            }
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let p = clmul64_64(a, b);
        self.reduce(p)
    }

    #[inline]
    pub fn sqr(&self, a: u64) -> u64 {
        let p = spread64(a);
        self.reduce(p)
    }

    #[inline]
    pub fn trace(&self, a: u64) -> u64 {
        ((a & self.tr_mask).count_ones() & 1) as u64
    }

    /// Half-trace `H(u) = sum_{i=0}^{(m-1)/2} u^{2^{2i}}`, satisfying `H(u)^2 + H(u) = u + Tr(u)`.
    #[inline]
    pub fn half_trace(&self, u: u64) -> u64 {
        let mut acc = u;
        let mut cur = u;
        for _ in 0..(self.m - 1) / 2 {
            cur = self.sqr(self.sqr(cur));
            acc ^= cur;
        }
        acc
    }

    pub fn inv(&self, a: u64) -> u64 {
        assert_ne!(a, 0);
        // Itoh-Tsujii via binary addition chain for m - 1
        let e = self.m - 1;
        let top = 31 - e.leading_zeros();
        let mut res = a;
        let mut cur_len = 1u32;
        for bit in (0..top).rev() {
            let mut t = res;
            for _ in 0..cur_len {
                t = self.sqr(t);
            }
            res = self.mul(res, t);
            cur_len *= 2;
            if ((e >> bit) & 1) != 0 {
                res = self.mul(self.sqr(res), a);
                cur_len += 1;
            }
        }
        self.sqr(res)
    }

    /// Batch Montgomery inversion (stack-buffered for `n <= 64`, zero heap allocation!).
    #[inline]
    pub fn batch_inv(&self, vals: &mut [u64]) {
        let n = vals.len();
        if n == 0 {
            return;
        }
        if n <= 64 {
            let mut pre = [1u64; 64];
            let mut acc = 1u64;
            for i in 0..n {
                pre[i] = acc;
                let v = vals[i];
                if v != 0 {
                    acc = self.mul(acc, v);
                }
            }
            let mut inv_acc = self.inv(acc);
            for i in (0..n).rev() {
                let v = vals[i];
                if v != 0 {
                    vals[i] = self.mul(inv_acc, pre[i]);
                    inv_acc = self.mul(inv_acc, v);
                }
            }
            return;
        }
        let mut pre = vec![1u64; n];
        let mut acc = 1u64;
        for i in 0..n {
            pre[i] = acc;
            if vals[i] != 0 {
                acc = self.mul(acc, vals[i]);
            }
        }
        let mut inv_acc = self.inv(acc);
        for i in (0..n).rev() {
            if vals[i] != 0 {
                let v = vals[i];
                vals[i] = self.mul(inv_acc, pre[i]);
                inv_acc = self.mul(inv_acc, v);
            }
        }
    }
}

/// Carry-less product of `a` (up to 64 bits) and `poly_low` (<= 8 bits).
#[inline]
fn clmul64_small(a: u64, mut b: u64) -> u128 {
    let mut acc = 0u128;
    let mut shift = 0u32;
    let a128 = a as u128;
    while b != 0 {
        let tz = b.trailing_zeros();
        shift += tz;
        acc ^= a128 << shift;
        b >>= tz + 1;
        shift += 1;
    }
    acc
}

/// Safe branchless 4-bit window carry-less multiplication of two `u64` values -> `u128`.
#[inline]
pub fn clmul64_64(a: u64, b: u64) -> u128 {
    let a1 = a as u128;
    let a2 = a1 << 1;
    let a4 = a1 << 2;
    let a8 = a1 << 3;
    let tbl: [u128; 16] = [
        0,
        a1,
        a2,
        a2 ^ a1,
        a4,
        a4 ^ a1,
        a4 ^ a2,
        a4 ^ a2 ^ a1,
        a8,
        a8 ^ a1,
        a8 ^ a2,
        a8 ^ a2 ^ a1,
        a8 ^ a4,
        a8 ^ a4 ^ a1,
        a8 ^ a4 ^ a2,
        a8 ^ a4 ^ a2 ^ a1,
    ];
    let mut acc = tbl[(b & 0xF) as usize]
        ^ (tbl[((b >> 4) & 0xF) as usize] << 4)
        ^ (tbl[((b >> 8) & 0xF) as usize] << 8)
        ^ (tbl[((b >> 12) & 0xF) as usize] << 12)
        ^ (tbl[((b >> 16) & 0xF) as usize] << 16)
        ^ (tbl[((b >> 20) & 0xF) as usize] << 20)
        ^ (tbl[((b >> 24) & 0xF) as usize] << 24)
        ^ (tbl[((b >> 28) & 0xF) as usize] << 28);
    let hi = b >> 32;
    if hi != 0 {
        acc ^= (tbl[(hi & 0xF) as usize] << 32)
            ^ (tbl[((hi >> 4) & 0xF) as usize] << 36)
            ^ (tbl[((hi >> 8) & 0xF) as usize] << 40)
            ^ (tbl[((hi >> 12) & 0xF) as usize] << 44)
            ^ (tbl[((hi >> 16) & 0xF) as usize] << 48)
            ^ (tbl[((hi >> 20) & 0xF) as usize] << 52)
            ^ (tbl[((hi >> 24) & 0xF) as usize] << 56)
            ^ (tbl[((hi >> 28) & 0xF) as usize] << 60);
    }
    acc
}

/// Bit-interleaving squaring of a `u64` into `u128`.
#[inline]
pub fn spread64(a: u64) -> u128 {
    #[inline]
    fn spread32(x: u32) -> u64 {
        let mut v = x as u64;
        v = (v | (v << 16)) & 0x0000_FFFF_0000_FFFF;
        v = (v | (v << 8)) & 0x00FF_00FF_00FF_00FF;
        v = (v | (v << 4)) & 0x0F0F_0F0F_0F0F_0F0F;
        v = (v | (v << 2)) & 0x3333_3333_3333_3333;
        v = (v | (v << 1)) & 0x5555_5555_5555_5555;
        v
    }
    let lo = spread32(a as u32) as u128;
    let hi = spread32((a >> 32) as u32) as u128;
    lo | (hi << 64)
}

/* ==================== Multi-Word Binary Field GF(2^m) (m <= 320) ==================== */

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Default)]
pub struct F320 {
    pub w: [u64; 5],
}

impl F320 {
    pub const ZERO: Self = Self { w: [0; 5] };
    pub const ONE: Self = Self { w: [1, 0, 0, 0, 0] };

    #[inline]
    pub fn is_zero(&self) -> bool {
        (self.w[0] | self.w[1] | self.w[2] | self.w[3] | self.w[4]) == 0
    }

    #[inline]
    pub fn add(&self, rhs: &Self) -> Self {
        Self {
            w: [
                self.w[0] ^ rhs.w[0],
                self.w[1] ^ rhs.w[1],
                self.w[2] ^ rhs.w[2],
                self.w[3] ^ rhs.w[3],
                self.w[4] ^ rhs.w[4],
            ],
        }
    }

    pub fn to_hex(&self) -> String {
        let mut s = String::new();
        let mut started = false;
        for i in (0..5).rev() {
            if started {
                s.push_str(&format!("{:016x}", self.w[i]));
            } else if self.w[i] != 0 || i == 0 {
                s.push_str(&format!("{:x}", self.w[i]));
                started = true;
            }
        }
        s
    }

    pub fn from_hex(s: &str) -> Self {
        let s = s.trim().trim_start_matches("0x").trim_start_matches("0X");
        let mut w = [0u64; 5];
        let bytes = s.as_bytes();
        let n = bytes.len();
        for (idx, &b) in bytes.iter().enumerate() {
            let d = match b {
                b'0'..=b'9' => (b - b'0') as u64,
                b'a'..=b'f' => (b - b'a' + 10) as u64,
                b'A'..=b'F' => (b - b'A' + 10) as u64,
                _ => panic!("invalid hex char"),
            };
            let nib_pos = n - 1 - idx;
            let bit_pos = nib_pos * 4;
            let wi = bit_pos / 64;
            let bi = bit_pos % 64;
            w[wi] |= d << bi;
        }
        Self { w }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Gf320Ctx {
    pub m: usize,
    pub nwords: usize,
    pub top_mask: u64,
    /// Middle taps of `f(z) = z^m + sum_{t in taps} z^t + 1` (not including 0 or m).
    pub taps: [usize; 3],
    pub ntaps: usize,
    pub tr_mask: F320,
}

impl Gf320Ctx {
    pub fn new(m: usize, taps: &[usize]) -> Self {
        assert!(m <= 320 && m % 2 == 1 && taps.len() <= 3);
        let nwords = m.div_ceil(64);
        let rem = m % 64;
        let top_mask = if rem == 0 { u64::MAX } else { (1u64 << rem) - 1 };
        let mut t_arr = [0usize; 3];
        for (i, &t) in taps.iter().enumerate() {
            t_arr[i] = t;
        }
        let mut ctx = Self {
            m,
            nwords,
            top_mask,
            taps: t_arr,
            ntaps: taps.len(),
            tr_mask: F320::ZERO,
        };
        let mut tr = F320::ZERO;
        for bit in 0..m {
            let mut cur = F320::ZERO;
            cur.w[bit / 64] = 1u64 << (bit % 64);
            let mut acc = F320::ZERO;
            for _ in 0..m {
                acc = acc.add(&cur);
                cur = ctx.sqr(cur);
            }
            if (acc.w[0] & 1) != 0 {
                tr.w[bit / 64] |= 1u64 << (bit % 64);
            }
        }
        ctx.tr_mask = tr;
        ctx
    }

    pub fn ecc2k130() -> Self {
        Self::new(131, &[13, 2, 1])
    }
    pub fn k163() -> Self {
        Self::new(163, &[7, 6, 3])
    }
    pub fn k233() -> Self {
        Self::new(233, &[74])
    }
    pub fn k283() -> Self {
        Self::new(283, &[12, 7, 5])
    }

    /// Reduce a `2*nwords` product array `t` modulo `f(z) = z^m + sum z^{tap} + 1`.
    #[inline]
    pub fn reduce(&self, t: &mut [u64; 10]) -> F320 {
        let m = self.m;
        let max_bit = 2 * m - 2;
        // Word-level reduction from top down: XOR shifted high part for each tap + 0
        for bit in (m..=max_bit).rev() {
            if ((t[bit / 64] >> (bit % 64)) & 1) != 0 {
                let d = bit - m;
                t[d / 64] ^= 1u64 << (d % 64);
                for k in 0..self.ntaps {
                    let p = d + self.taps[k];
                    t[p / 64] ^= 1u64 << (p % 64);
                }
            }
        }
        let mut out = F320::ZERO;
        out.w[..self.nwords].copy_from_slice(&t[..self.nwords]);
        out.w[self.nwords - 1] &= self.top_mask;
        out
    }

    /// Fast word-level reduction for small-tap fields (m=131, 163, 233, 283).
    #[inline]
    pub fn reduce_fast(&self, t: &[u64; 10]) -> F320 {
        let nw = self.nwords;
        let rem = self.m % 64;
        let inv_rem = 64 - rem;
        let mut r = [0u64; 5];
        r[..nw].copy_from_slice(&t[..nw]);
        r[nw - 1] &= self.top_mask;

        // Extract high part h = t >> m (at most nw words)
        let mut h = [0u64; 5];
        for i in 0..nw {
            let lo = t[nw - 1 + i] >> rem;
            let hi = if nw + i < 10 {
                t[nw + i] << inv_rem
            } else {
                0
            };
            h[i] = lo | hi;
        }

        // Helper: XOR (h << sh) into r (only up to nw+1 words; overflow handled in pass 2)
        let mut extra = 0u64;
        // tap = 0
        for i in 0..nw {
            r[i] ^= h[i];
        }
        for k in 0..self.ntaps {
            let sh = self.taps[k];
            let ws = sh / 64;
            let bs = sh % 64;
            for (i, &v) in h.iter().enumerate().take(nw) {
                if v == 0 {
                    continue;
                }
                let idx = i + ws;
                if bs == 0 {
                    if idx < nw {
                        r[idx] ^= v;
                    } else if idx == nw {
                        extra ^= v;
                    }
                } else {
                    let lo = v << bs;
                    let hi = v >> (64 - bs);
                    if idx < nw {
                        r[idx] ^= lo;
                    } else if idx == nw {
                        extra ^= lo;
                    }
                    if idx + 1 < nw {
                        r[idx + 1] ^= hi;
                    } else if idx + 1 == nw {
                        extra ^= hi;
                    }
                }
            }
        }
        // Pass 2: bits >= m in (r[nw-1], extra)
        let h2_0 = (r[nw - 1] >> rem) | (extra << inv_rem);
        let h2_1 = extra >> rem;
        r[nw - 1] &= self.top_mask;
        if (h2_0 | h2_1) != 0 {
            let h2 = [h2_0, h2_1];
            r[0] ^= h2[0];
            if nw > 1 {
                r[1] ^= h2[1];
            }
            for k in 0..self.ntaps {
                let sh = self.taps[k];
                let ws = sh / 64;
                let bs = sh % 64;
                for (i, &v) in h2.iter().enumerate() {
                    if v == 0 {
                        continue;
                    }
                    let idx = i + ws;
                    if bs == 0 {
                        r[idx] ^= v;
                    } else {
                        r[idx] ^= v << bs;
                        if idx + 1 < nw {
                            r[idx + 1] ^= v >> (64 - bs);
                        }
                    }
                }
            }
        }
        F320 { w: r }
    }

    #[inline]
    pub fn mul(&self, a: F320, b: F320) -> F320 {
        let mut t = [0u64; 10];
        let nw = self.nwords;
        for i in 0..nw {
            let ai = a.w[i];
            if ai == 0 {
                continue;
            }
            for j in 0..nw {
                let bj = b.w[j];
                if bj == 0 {
                    continue;
                }
                let p = clmul64_64(ai, bj);
                t[i + j] ^= p as u64;
                t[i + j + 1] ^= (p >> 64) as u64;
            }
        }
        self.reduce_fast(&t)
    }

    #[inline]
    pub fn sqr(&self, a: F320) -> F320 {
        let mut t = [0u64; 10];
        let nw = self.nwords;
        for i in 0..nw {
            let p = spread64(a.w[i]);
            t[2 * i] = p as u64;
            t[2 * i + 1] = (p >> 64) as u64;
        }
        self.reduce_fast(&t)
    }

    #[inline]
    pub fn trace(&self, a: F320) -> u64 {
        let mut ones = 0u32;
        for i in 0..self.nwords {
            ones += (a.w[i] & self.tr_mask.w[i]).count_ones();
        }
        (ones & 1) as u64
    }

    pub fn half_trace(&self, u: F320) -> F320 {
        let mut acc = u;
        let mut cur = u;
        for _ in 0..(self.m - 1) / 2 {
            cur = self.sqr(self.sqr(cur));
            acc = acc.add(&cur);
        }
        acc
    }

    pub fn inv(&self, a: F320) -> F320 {
        assert!(!a.is_zero());
        let e = self.m - 1;
        let top = usize::BITS - 1 - e.leading_zeros();
        let mut res = a;
        let mut cur_len = 1usize;
        for bit in (0..top).rev() {
            let mut t = res;
            for _ in 0..cur_len {
                t = self.sqr(t);
            }
            res = self.mul(res, t);
            cur_len *= 2;
            if ((e >> bit) & 1) != 0 {
                res = self.mul(self.sqr(res), a);
                cur_len += 1;
            }
        }
        self.sqr(res)
    }
}
