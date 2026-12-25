//! Exact zero-dependency `u128` carry-less arithmetic for `F_{2^113} = F_2[z] / (z^113 + z^9 + 1)`
//! (used by SEC 2 ordinary binary curve `sect113r1`).

#![forbid(unsafe_code)]

pub const MASK113: u128 = (1u128 << 113) - 1;

#[derive(Clone, Copy, PartialEq, Eq, Debug, Default, Hash)]
pub struct F113(pub u128);

/// Precomputed linear tables for `F_{2^113}` squaring, square-root deinterleaving, and 6-bit half-trace.
pub struct F113Tables {
    /// 8-bit bit-interleave table for squaring: spreads `b0..b7` to even bit positions `0,2,..,14`.
    pub sqr_lut: [u16; 256],
    /// 8-bit deinterleave tables for square root: extracts even/odd bits into 4-bit nibbles.
    pub deint_even: [u8; 256],
    pub deint_odd: [u8; 256],
    /// 6-bit sliced half-trace table (`19 * 64 * 16 B = 19.5 KiB`, fits inside L1d cache).
    pub ht_6bit: [[u128; 64]; 19],
}

impl F113Tables {
    pub fn new() -> Self {
        let mut sqr_lut = [0u16; 256];
        let mut deint_even = [0u8; 256];
        let mut deint_odd = [0u8; 256];
        for v in 0..256usize {
            let mut s = 0u16;
            for b in 0..8usize {
                if (v >> b) & 1 != 0 {
                    s |= 1u16 << (2 * b);
                }
            }
            sqr_lut[v] = s;

            let mut ev = 0u8;
            let mut od = 0u8;
            for b in 0..4usize {
                if (v >> (2 * b)) & 1 != 0 {
                    ev |= 1u8 << b;
                }
                if (v >> (2 * b + 1)) & 1 != 0 {
                    od |= 1u8 << b;
                }
            }
            deint_even[v] = ev;
            deint_odd[v] = od;
        }

        let mut tmp = Self {
            sqr_lut,
            deint_even,
            deint_odd,
            ht_6bit: [[0u128; 64]; 19],
        };

        // Precompute H(z^i) = sum_{j=0}^{56} (z^i)^(2^(2j)) for each basis bit i = 0..112.
        let mut ht_basis = [0u128; 113];
        for (i, slot) in ht_basis.iter_mut().enumerate() {
            let mut cur = F113(1u128 << i);
            let mut acc = cur.0;
            for _ in 0..56 {
                cur = tmp.sqr(cur);
                cur = tmp.sqr(cur);
                acc ^= cur.0;
            }
            *slot = acc;
        }

        // Populate 6-bit sliced lookup table (19 chunks covering bits 0..113).
        for chunk in 0..19usize {
            let base = chunk * 6;
            for mask in 1..64usize {
                let lsb = mask.trailing_zeros() as usize;
                let prev = mask ^ (1usize << lsb);
                let bit = base + lsb;
                let val = if bit < 113 { ht_basis[bit] } else { 0u128 };
                tmp.ht_6bit[chunk][mask] = tmp.ht_6bit[chunk][prev] ^ val;
            }
        }

        tmp
    }

    #[inline(always)]
    pub fn reduce(hi: u128, lo: u128) -> F113 {
        // Degree of (hi << 128) | lo is <= 224, so top = bits [113..224] fits in 112 bits.
        // Using z^113 = z^9 + 1:
        let top = (hi << 15) | (lo >> 113);
        let top_sh9 = top << 9;
        let spill = top >> 104; // bits of (top << 9) at positions >= 113 (at most 8 bits)
        let res = (lo & MASK113) ^ top ^ (top_sh9 & MASK113) ^ spill ^ (spill << 9);
        F113(res & MASK113)
    }

    /// Exact carry-less `F_{2^113}` multiplication using a 4-bit window comb (0 unsafe code).
    #[inline(always)]
    pub fn mul(&self, a: F113, b: F113) -> F113 {
        let av = a.0;
        let bv = b.0;
        let a1 = av << 1;
        let a2 = av << 2;
        let a3 = av << 3;
        let mut t = [0u128; 16];
        t[1] = av;
        t[2] = a1;
        t[3] = a1 ^ av;
        t[4] = a2;
        t[5] = a2 ^ av;
        t[6] = a2 ^ a1;
        t[7] = a2 ^ t[3];
        t[8] = a3;
        t[9] = a3 ^ av;
        t[10] = a3 ^ a1;
        t[11] = a3 ^ t[3];
        t[12] = a3 ^ a2;
        t[13] = a3 ^ t[5];
        t[14] = a3 ^ t[6];
        t[15] = a3 ^ t[7];

        let mut lo = t[(bv & 0xF) as usize];
        let mut hi = 0u128;

        // 28 remaining 4-bit nibbles (shifts 4, 8, ..., 112).
        let mut k = 1usize;
        while k < 29 {
            let sh = k * 4;
            let p = t[((bv >> sh) & 0xF) as usize];
            lo ^= p << sh;
            hi ^= p >> (128 - sh);
            k += 1;
        }
        Self::reduce(hi, lo)
    }

    /// Exact `F_{2^113}` squaring via 8-bit bit-interleave LUT + 6-op trinomial reduction.
    #[inline(always)]
    pub fn sqr(&self, a: F113) -> F113 {
        let v = a.0;
        let mut lo = 0u128;
        let mut hi = 0u128;
        let mut i = 0usize;
        while i < 8 {
            let byte = ((v >> (i * 8)) & 0xFF) as usize;
            lo |= (self.sqr_lut[byte] as u128) << (i * 16);
            i += 1;
        }
        let mut j = 0usize;
        while j < 7 {
            let byte = ((v >> ((j + 8) * 8)) & 0xFF) as usize;
            hi |= (self.sqr_lut[byte] as u128) << (j * 16);
            j += 1;
        }
        Self::reduce(hi, lo)
    }

    #[inline(always)]
    pub fn sqr_k(&self, mut a: F113, k: usize) -> F113 {
        let mut i = 0usize;
        while i < k {
            a = self.sqr(a);
            i += 1;
        }
        a
    }

    /// Exact Itoh-Tsujii inversion in `F_{2^113}`: only 8 multiplications + 112 squarings.
    #[inline]
    pub fn inv(&self, a: F113) -> F113 {
        debug_assert!(a.0 != 0, "F113::inv called on zero");
        let a1 = a;
        let a2 = self.mul(self.sqr(a1), a1);
        let a3 = self.mul(self.sqr(a2), a1);
        let a6 = self.mul(self.sqr_k(a3, 3), a3);
        let a7 = self.mul(self.sqr(a6), a1);
        let a14 = self.mul(self.sqr_k(a7, 7), a7);
        let a28 = self.mul(self.sqr_k(a14, 14), a14);
        let a56 = self.mul(self.sqr_k(a28, 28), a28);
        let a112 = self.mul(self.sqr_k(a56, 56), a56);
        self.sqr(a112)
    }

    /// Exact `F_2`-linear trace `Tr(u)` on `F_2[z] / (z^113 + z^9 + 1)`:
    /// since `Tr(z^0) = 1` and `Tr(z^i) = 0` for all `1 <= i <= 112`, `Tr(u) == u & 1`.
    #[inline(always)]
    pub fn trace(&self, a: F113) -> u8 {
        (a.0 & 1) as u8
    }

    /// Exact `F_2`-linear half-trace `H(u) = sum_{i=0}^{56} u^(2^(2i))` via 6-bit L1-resident table.
    #[inline(always)]
    pub fn half_trace(&self, a: F113) -> F113 {
        let v = a.0;
        let mut acc = 0u128;
        let mut c = 0usize;
        while c < 19 {
            let idx = ((v >> (c * 6)) & 0x3F) as usize;
            acc ^= self.ht_6bit[c][idx];
            c += 1;
        }
        F113(acc)
    }

    /// Exact `F_2`-linear square root on `F_2[z] / (z^113 + z^9 + 1)`:
    /// `sqrt(z) = z^57 + z^5`, so `sqrt(t) = t_even ^ (t_odd << 57) ^ (t_odd << 5)` with ZERO reduction!
    #[inline(always)]
    pub fn sqrt(&self, a: F113) -> F113 {
        let v = a.0;
        let mut even = 0u128;
        let mut odd = 0u128;
        let mut i = 0usize;
        while i < 15 {
            let byte = ((v >> (i * 8)) & 0xFF) as usize;
            even |= (self.deint_even[byte] as u128) << (i * 4);
            odd |= (self.deint_odd[byte] as u128) << (i * 4);
            i += 1;
        }
        F113(even ^ (odd << 57) ^ (odd << 5))
    }

    /// Montgomery simultaneous batch inversion of `inputs[0..len]` into `outputs[0..len]`.
    #[inline]
    pub fn batch_inv(&self, inputs: &[F113], outputs: &mut [F113], scratch: &mut [F113]) {
        let n = inputs.len();
        if n == 0 {
            return;
        }
        if n == 1 {
            outputs[0] = self.inv(inputs[0]);
            return;
        }
        scratch[0] = inputs[0];
        let mut i = 1usize;
        while i < n {
            scratch[i] = self.mul(scratch[i - 1], inputs[i]);
            i += 1;
        }
        let mut inv_acc = self.inv(scratch[n - 1]);
        let mut j = n - 1;
        while j > 0 {
            outputs[j] = self.mul(inv_acc, scratch[j - 1]);
            inv_acc = self.mul(inv_acc, inputs[j]);
            j -= 1;
        }
        outputs[0] = inv_acc;
    }
}

impl Default for F113Tables {
    fn default() -> Self {
        Self::new()
    }
}

impl F113 {
    pub const ZERO: F113 = F113(0);
    pub const ONE: F113 = F113(1);

    #[inline(always)]
    pub fn add(self, rhs: F113) -> F113 {
        F113(self.0 ^ rhs.0)
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        self.0 == 0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn schoolbook_mul(mut a: u128, mut b: u128) -> F113 {
        const POLY_LOW: u128 = (1u128 << 9) | 1;
        let mut res = 0u128;
        for _ in 0..113 {
            if (b & 1) != 0 {
                res ^= a;
            }
            let carry = (a >> 112) & 1;
            a = (a << 1) & MASK113;
            if carry != 0 {
                a ^= POLY_LOW;
            }
            b >>= 1;
        }
        F113(res)
    }

    #[test]
    fn f113_arithmetic_exact() {
        let tab = F113Tables::new();
        let mut s = 0x9e37_79b9_7f4a_7c15u128;
        for _ in 0..500 {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let a = F113(s & MASK113);
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let b = F113(s & MASK113);

            assert_eq!(tab.mul(a, b), schoolbook_mul(a.0, b.0));
            assert_eq!(tab.sqr(a), tab.mul(a, a));

            if !a.is_zero() {
                let ia = tab.inv(a);
                assert_eq!(tab.mul(a, ia), F113::ONE);
            }

            let sq = tab.sqrt(a);
            assert_eq!(tab.sqr(sq), a);

            // Verify H(u)^2 + H(u) == u + Tr(u)
            let h = tab.half_trace(a);
            let lhs = tab.sqr(h).add(h);
            let tr = F113(tab.trace(a) as u128);
            assert_eq!(lhs, a.add(tr));
        }

        // Verify trace(z^i) == 1 iff i == 0
        for i in 0..113usize {
            let mut cur = F113(1u128 << i);
            let mut acc = cur.0;
            for _ in 0..112 {
                cur = tab.sqr(cur);
                acc ^= cur.0;
            }
            let expected = if i == 0 { 1u8 } else { 0u8 };
            assert_eq!(acc, expected as u128);
            assert_eq!(tab.trace(F113(1u128 << i)), expected);
        }
    }
}
