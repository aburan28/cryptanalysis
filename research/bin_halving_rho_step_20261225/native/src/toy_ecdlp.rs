//! Panel 2: Toy-to-medium DP-replayed end-to-end ECDLP over `n in {23, 29, 37, 43}`
//! ordinary cofactor-2 binary curves (`Tr(a) = 1`), measuring `E[steps] / sqrt(r)`,
//! fruitless-cycle rate, and OLS scaling exponent across `p_H in {0.0, 0.25, 0.50, 0.75}`,
//! plus `halving_only_degenerate_ctrl` (`p_H = 1.00`) proving 0 collisions.

#![forbid(unsafe_code)]

use std::collections::{HashMap, HashSet};
use std::thread;

pub const PARTITION_K: usize = 1024;
pub const SOLVES_PER_ARM: usize = 256;

#[derive(Clone, Copy, Debug)]
pub struct ToyCurveSpec {
    pub n: usize,
    pub poly_low: u64, // f(z) without z^n term
    pub a: u64,
    pub b: u64,
    pub gx: u64,
    pub gy: u64,
    pub r: u64,
    pub dp_bits: u32,
    pub dp_chain_cap: u32,
    pub lanes_w: usize,
    pub degenerate_ctrl_walks: usize,
    pub degenerate_ctrl_steps: usize,
}

pub const TOY_CURVES: [ToyCurveSpec; 4] = [
    ToyCurveSpec {
        n: 23,
        poly_low: (1 << 5) | 1,
        a: 0x6c2dc3,
        b: 0x772930,
        gx: 0x17257d,
        gy: 0x6b612e,
        r: 4_192_493,
        dp_bits: 4,
        dp_chain_cap: 256,
        lanes_w: 4,
        degenerate_ctrl_walks: 64,
        degenerate_ctrl_steps: 8_192,
    },
    ToyCurveSpec {
        n: 29,
        poly_low: (1 << 2) | 1,
        a: 0x1fba3636,
        b: 0x7f5b613,
        gx: 0xf3e4ace,
        gy: 0xcae9279,
        r: 268_416_767,
        dp_bits: 6,
        dp_chain_cap: 1_024,
        lanes_w: 8,
        degenerate_ctrl_walks: 64,
        degenerate_ctrl_steps: 16_384,
    },
    ToyCurveSpec {
        n: 37,
        poly_low: (1 << 6) | (1 << 4) | (1 << 1) | 1,
        a: 0x1e8b2aaff7,
        b: 0x1b6779a325,
        gx: 0x1e9d6fd777,
        gy: 0x1eab1fba2d,
        r: 68_719_698_001,
        dp_bits: 8,
        dp_chain_cap: 4_096,
        lanes_w: 16,
        degenerate_ctrl_walks: 64,
        degenerate_ctrl_steps: 32_768,
    },
    ToyCurveSpec {
        n: 43,
        poly_low: (1 << 6) | (1 << 4) | (1 << 3) | 1,
        a: 0x4068d5722d5,
        b: 0x6af0a7fda60,
        gx: 0x682933b6382,
        gy: 0x4f6895773e2,
        r: 4_398_046_219_613,
        dp_bits: 9,
        dp_chain_cap: 8_192,
        lanes_w: 32,
        degenerate_ctrl_walks: 64,
        degenerate_ctrl_steps: 65_536,
    },
];

/// Fast `u64` `F_{2^n}` arithmetic context for `n in {23, 29, 37, 43}`.
pub struct F2nCtx {
    pub n: usize,
    pub mask: u64,
    pub poly_low: u64,
    pub tr_mask: u64,
    pub sqrt_z: u64,
    pub sqr_lut: [u16; 256],
    pub deint_even: [u8; 256],
    pub deint_odd: [u8; 256],
    pub ht_6bit: Vec<[u64; 64]>,
    pub sqrt_odd_6bit: Vec<[u64; 64]>,
}

impl F2nCtx {
    pub fn new(n: usize, poly_low: u64) -> Self {
        let mask = (1u64 << n) - 1;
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

        let mut ctx = Self {
            n,
            mask,
            poly_low,
            tr_mask: 0,
            sqrt_z: 0,
            sqr_lut,
            deint_even,
            deint_odd,
            ht_6bit: Vec::new(),
            sqrt_odd_6bit: Vec::new(),
        };

        // Precompute trace mask
        let mut tr_mask = 0u64;
        for i in 0..n {
            let mut cur = 1u64 << i;
            let mut acc = cur;
            for _ in 0..(n - 1) {
                cur = ctx.sqr(cur);
                acc ^= cur;
            }
            if acc == 1 {
                tr_mask |= 1u64 << i;
            }
        }
        ctx.tr_mask = tr_mask;

        // Precompute sqrt(z) = z^(2^(n-1))
        let mut sz = 2u64;
        for _ in 0..(n - 1) {
            sz = ctx.sqr(sz);
        }
        ctx.sqrt_z = sz;

        // Precompute 6-bit half-trace table
        let mut ht_basis = vec![0u64; n];
        for (i, slot) in ht_basis.iter_mut().enumerate() {
            let mut cur = 1u64 << i;
            let mut acc = cur;
            for _ in 0..((n - 1) / 2) {
                cur = ctx.sqr(cur);
                cur = ctx.sqr(cur);
                acc ^= cur;
            }
            *slot = acc;
        }
        let n_chunks = n.div_ceil(6);
        let mut ht_6bit = vec![[0u64; 64]; n_chunks];
        for (chunk, tab) in ht_6bit.iter_mut().enumerate() {
            let base = chunk * 6;
            for m in 1..64usize {
                let lsb = m.trailing_zeros() as usize;
                let prev = m ^ (1usize << lsb);
                let bit = base + lsb;
                let val = if bit < n { ht_basis[bit] } else { 0u64 };
                tab[m] = tab[prev] ^ val;
            }
        }
        ctx.ht_6bit = ht_6bit;

        // Precompute 6-bit table for `odd_val * sqrt(z) mod f(z)` (at most 22 bits -> 4 chunks)
        let odd_bits = n / 2;
        let odd_chunks = odd_bits.div_ceil(6);
        let mut odd_basis = vec![0u64; odd_bits];
        for (i, slot) in odd_basis.iter_mut().enumerate() {
            *slot = ctx.mul(1u64 << i, sz);
        }
        let mut sqrt_odd_6bit = vec![[0u64; 64]; odd_chunks];
        for (chunk, tab) in sqrt_odd_6bit.iter_mut().enumerate() {
            let base = chunk * 6;
            for m in 1..64usize {
                let lsb = m.trailing_zeros() as usize;
                let prev = m ^ (1usize << lsb);
                let bit = base + lsb;
                let val = if bit < odd_bits { odd_basis[bit] } else { 0u64 };
                tab[m] = tab[prev] ^ val;
            }
        }
        ctx.sqrt_odd_6bit = sqrt_odd_6bit;

        ctx
    }

    #[inline(always)]
    pub fn reduce_u128(&self, prod: u128) -> u64 {
        let n = self.n;
        let mask = self.mask as u128;
        let mut lo = prod & mask;
        let mut hi = prod >> n;
        // Two fast reduction rounds suffice for degree < 2n with low-degree taps (<= 6 < n/2).
        match n {
            23 => {
                // z^23 = z^5 + 1
                let t = hi ^ (hi << 5);
                lo ^= t & mask;
                let sp = t >> 23;
                lo ^= sp ^ (sp << 5);
            }
            29 => {
                // z^29 = z^2 + 1
                let t = hi ^ (hi << 2);
                lo ^= t & mask;
                let sp = t >> 29;
                lo ^= sp ^ (sp << 2);
            }
            37 => {
                // z^37 = z^6 + z^4 + z + 1
                let t = hi ^ (hi << 1) ^ (hi << 4) ^ (hi << 6);
                lo ^= t & mask;
                let sp = t >> 37;
                lo ^= sp ^ (sp << 1) ^ (sp << 4) ^ (sp << 6);
            }
            43 => {
                // z^43 = z^6 + z^4 + z^3 + 1
                let t = hi ^ (hi << 3) ^ (hi << 4) ^ (hi << 6);
                lo ^= t & mask;
                let sp = t >> 43;
                lo ^= sp ^ (sp << 3) ^ (sp << 4) ^ (sp << 6);
            }
            _ => {
                while hi != 0 {
                    let bit = 127 - hi.leading_zeros() as usize;
                    hi ^= 1u128 << bit;
                    let shifted = (self.poly_low as u128) << bit;
                    lo ^= shifted & mask;
                    hi ^= shifted >> n;
                }
            }
        }
        (lo as u64) & self.mask
    }

    /// Carry-less `F_{2^n}` multiplication (`n <= 43`) via 4-bit `u64` comb into `u128`.
    #[inline(always)]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        let a1 = a << 1;
        let a2 = a << 2;
        let a3 = a << 3;
        let mut t = [0u64; 16];
        t[1] = a;
        t[2] = a1;
        t[3] = a1 ^ a;
        t[4] = a2;
        t[5] = a2 ^ a;
        t[6] = a2 ^ a1;
        t[7] = a2 ^ t[3];
        t[8] = a3;
        t[9] = a3 ^ a;
        t[10] = a3 ^ a1;
        t[11] = a3 ^ t[3];
        t[12] = a3 ^ a2;
        t[13] = a3 ^ t[5];
        t[14] = a3 ^ t[6];
        t[15] = a3 ^ t[7];

        let mut acc = t[(b & 0xF) as usize] as u128;
        let nibs = self.n.div_ceil(4);
        let mut k = 1usize;
        while k < nibs {
            let sh = k * 4;
            acc ^= (t[((b >> sh) & 0xF) as usize] as u128) << sh;
            k += 1;
        }
        self.reduce_u128(acc)
    }

    #[inline(always)]
    pub fn sqr(&self, a: u64) -> u64 {
        let mut prod = 0u128;
        let nbytes = self.n.div_ceil(8);
        let mut i = 0usize;
        while i < nbytes {
            let byte = ((a >> (i * 8)) & 0xFF) as usize;
            prod |= (self.sqr_lut[byte] as u128) << (i * 16);
            i += 1;
        }
        self.reduce_u128(prod)
    }

    /// Exact inversion via extended binary Euclidean / Fermat chain (fast for `n <= 43`).
    #[inline]
    pub fn inv(&self, a: u64) -> u64 {
        debug_assert!(a != 0, "F2nCtx::inv called on zero");
        // Itoh-Tsujii addition chains for n in {23, 29, 37, 43} (only 5-7 multiplications!)
        match self.n {
            23 => {
                // 22 = 2 * 11; 11 = 2*5 + 1; 5 = 2*2 + 1
                let a2 = self.mul(self.sqr(a), a);
                let a4 = self.mul(self.sqr_k(a2, 2), a2);
                let a5 = self.mul(self.sqr(a4), a);
                let a10 = self.mul(self.sqr_k(a5, 5), a5);
                let a11 = self.mul(self.sqr(a10), a);
                let a22 = self.mul(self.sqr_k(a11, 11), a11);
                self.sqr(a22)
            }
            29 => {
                // 28 = 4 * 7; 7 = 2*3 + 1
                let a2 = self.mul(self.sqr(a), a);
                let a3 = self.mul(self.sqr(a2), a);
                let a6 = self.mul(self.sqr_k(a3, 3), a3);
                let a7 = self.mul(self.sqr(a6), a);
                let a14 = self.mul(self.sqr_k(a7, 7), a7);
                let a28 = self.mul(self.sqr_k(a14, 14), a14);
                self.sqr(a28)
            }
            37 => {
                // 36 = 4 * 9; 9 = 2*4 + 1
                let a2 = self.mul(self.sqr(a), a);
                let a4 = self.mul(self.sqr_k(a2, 2), a2);
                let a8 = self.mul(self.sqr_k(a4, 4), a4);
                let a9 = self.mul(self.sqr(a8), a);
                let a18 = self.mul(self.sqr_k(a9, 9), a9);
                let a36 = self.mul(self.sqr_k(a18, 18), a18);
                self.sqr(a36)
            }
            43 => {
                // 42 = 2 * 21; 21 = 2*10 + 1; 10 = 2*5; 5 = 2*2 + 1
                let a2 = self.mul(self.sqr(a), a);
                let a4 = self.mul(self.sqr_k(a2, 2), a2);
                let a5 = self.mul(self.sqr(a4), a);
                let a10 = self.mul(self.sqr_k(a5, 5), a5);
                let a20 = self.mul(self.sqr_k(a10, 10), a10);
                let a21 = self.mul(self.sqr(a20), a);
                let a42 = self.mul(self.sqr_k(a21, 21), a21);
                self.sqr(a42)
            }
            _ => {
                let mut res = 1u64;
                let mut base = a;
                let mut e = (1u64 << self.n) - 2;
                while e != 0 {
                    if (e & 1) != 0 {
                        res = self.mul(res, base);
                    }
                    base = self.sqr(base);
                    e >>= 1;
                }
                res
            }
        }
    }

    #[inline(always)]
    fn sqr_k(&self, mut a: u64, k: usize) -> u64 {
        let mut i = 0usize;
        while i < k {
            a = self.sqr(a);
            i += 1;
        }
        a
    }

    #[inline(always)]
    pub fn trace(&self, a: u64) -> u8 {
        ((a & self.tr_mask).count_ones() & 1) as u8
    }

    #[inline(always)]
    pub fn half_trace(&self, a: u64) -> u64 {
        let mut acc = 0u64;
        for (c, tab) in self.ht_6bit.iter().enumerate() {
            let idx = ((a >> (c * 6)) & 0x3F) as usize;
            acc ^= tab[idx];
        }
        acc
    }

    #[inline(always)]
    pub fn sqrt(&self, a: u64) -> u64 {
        let nbytes = self.n.div_ceil(8);
        let mut even = 0u64;
        let mut odd = 0u64;
        let mut i = 0usize;
        while i < nbytes {
            let byte = ((a >> (i * 8)) & 0xFF) as usize;
            even |= (self.deint_even[byte] as u64) << (i * 4);
            odd |= (self.deint_odd[byte] as u64) << (i * 4);
            i += 1;
        }
        let mut odd_mul = 0u64;
        for (c, tab) in self.sqrt_odd_6bit.iter().enumerate() {
            let idx = ((odd >> (c * 6)) & 0x3F) as usize;
            odd_mul ^= tab[idx];
        }
        even ^ odd_mul
    }

    #[inline]
    pub fn batch_inv(&self, inputs: &[u64], outputs: &mut [u64], scratch: &mut [u64]) {
        let n = inputs.len();
        if n == 0 {
            return;
        }
        if n == 1 {
            outputs[0] = self.inv(inputs[0]);
            return;
        }
        scratch[0] = inputs[0];
        for i in 1..n {
            scratch[i] = self.mul(scratch[i - 1], inputs[i]);
        }
        let mut inv_acc = self.inv(scratch[n - 1]);
        for j in (1..n).rev() {
            outputs[j] = self.mul(inv_acc, scratch[j - 1]);
            inv_acc = self.mul(inv_acc, inputs[j]);
        }
        outputs[0] = inv_acc;
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct ToyPt {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

pub struct ToyCurve {
    pub spec: ToyCurveSpec,
    pub f: F2nCtx,
    pub inv2_mod_r: u64,
}

impl ToyCurve {
    pub fn new(spec: ToyCurveSpec) -> Self {
        let f = F2nCtx::new(spec.n, spec.poly_low);
        let inv2_mod_r = (spec.r + 1) >> 1;
        Self {
            spec,
            f,
            inv2_mod_r,
        }
    }

    pub fn gen(&self) -> ToyPt {
        ToyPt {
            x: self.spec.gx,
            y: self.spec.gy,
            inf: false,
        }
    }

    pub fn is_on_curve(&self, p: ToyPt) -> bool {
        if p.inf {
            return true;
        }
        let lhs = self.f.sqr(p.y) ^ self.f.mul(p.x, p.y);
        let x2 = self.f.sqr(p.x);
        let rhs = self.f.mul(x2, p.x) ^ self.f.mul(self.spec.a, x2) ^ self.spec.b;
        lhs == rhs
    }

    pub fn add(&self, p: ToyPt, q: ToyPt) -> ToyPt {
        if p.inf {
            return q;
        }
        if q.inf {
            return p;
        }
        if p.x == q.x {
            if (p.y ^ q.y) == p.x || p.x == 0 {
                return ToyPt {
                    x: 0,
                    y: 0,
                    inf: true,
                };
            }
            let lam = p.x ^ self.f.mul(p.y, self.f.inv(p.x));
            let x3 = self.f.sqr(lam) ^ lam ^ self.spec.a;
            let y3 = self.f.sqr(p.x) ^ self.f.mul(lam ^ 1, x3);
            return ToyPt {
                x: x3,
                y: y3,
                inf: false,
            };
        }
        let s = self.f.mul(p.y ^ q.y, self.f.inv(p.x ^ q.x));
        let x3 = self.f.sqr(s) ^ s ^ p.x ^ q.x ^ self.spec.a;
        let y3 = self.f.mul(s, p.x ^ x3) ^ x3 ^ p.y;
        ToyPt {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: ToyPt) -> ToyPt {
        let mut acc = ToyPt {
            x: 0,
            y: 0,
            inf: true,
        };
        while k != 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    #[inline(always)]
    pub fn point_halve_lam(&self, xq: u64, lam_q: u64) -> (u64, u64) {
        let mut u = self.f.half_trace(xq ^ self.spec.a);
        let mut t = self.f.mul(xq, xq ^ lam_q ^ u ^ 1);
        if self.f.trace(t) == 0 {
            u ^= 1;
            t ^= xq;
        }
        let xp = self.f.sqrt(t);
        (xp, u)
    }

    #[inline(always)]
    pub fn mod_add(&self, a: u64, b: u64) -> u64 {
        let s = (a as u128) + (b as u128);
        let r = self.spec.r as u128;
        if s >= r { (s - r) as u64 } else { s as u64 }
    }

    #[inline(always)]
    pub fn mod_sub(&self, a: u64, b: u64) -> u64 {
        if a >= b { a - b } else { self.spec.r - (b - a) }
    }

    #[inline(always)]
    pub fn mod_neg(&self, a: u64) -> u64 {
        if a == 0 { 0 } else { self.spec.r - a }
    }

    #[inline(always)]
    pub fn mod_half(&self, a: u64) -> u64 {
        if (a & 1) == 0 {
            a >> 1
        } else {
            (((a as u128) + (self.spec.r as u128)) >> 1) as u64
        }
    }

    #[inline(always)]
    pub fn mod_mul(&self, a: u64, b: u64) -> u64 {
        (((a as u128) * (b as u128)) % (self.spec.r as u128)) as u64
    }

    pub fn mod_inv(&self, a: u64) -> Option<u64> {
        if a == 0 {
            return None;
        }
        let mut t = 0i128;
        let mut new_t = 1i128;
        let mut r = self.spec.r as i128;
        let mut new_r = (a % self.spec.r) as i128;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        if r != 1 {
            return None;
        }
        if t < 0 {
            t += self.spec.r as i128;
        }
        Some(t as u64)
    }
}

#[inline(always)]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline(always)]
fn branch_idx_toy(x: u64) -> usize {
    (splitmix64(x) & ((PARTITION_K - 1) as u64)) as usize
}

#[inline(always)]
fn canon_y_toy(x: u64, y: u64) -> (u64, bool) {
    let ny = x ^ y;
    if ny < y { (ny, true) } else { (y, false) }
}

#[derive(Clone, Copy)]
struct WalkStepEntry {
    x: u64,
    y: u64,
    da: u64,
    db: u64,
}

#[derive(Clone, Copy)]
struct DpRecord {
    start_a: u64,
    start_b: u64,
    end_a: u64,
    end_b: u64,
    end_y_canon: u64,
    chain_len: u32,
}

#[derive(Clone, Copy)]
struct LaneState {
    x: u64,
    v: u64, // y if !is_lam, lam if is_lam
    is_lam: bool,
    a: u64,
    b: u64,
    start_a: u64,
    start_b: u64,
    chain_len: u32,
    recent_x: [u64; 8],
    recent_pos: usize,
}

struct SolveOutcome {
    steps: u64,
    fruitless_cycles: u64,
    dp_hits: u64,
    replay_ok: bool,
    verified: bool,
}

/// Independent canonical DP chain replay from `(start_a, start_b)` for `chain_len` steps.
fn replay_dp_chain(
    curve: &ToyCurve,
    q_pt: ToyPt,
    table: &[WalkStepEntry],
    halve_thresh: usize,
    rec: &DpRecord,
    expected_dp_x: u64,
) -> bool {
    let g = curve.gen();
    let mut pt = curve.add(curve.scalar_mul(rec.start_a, g), curve.scalar_mul(rec.start_b, q_pt));
    let mut a = rec.start_a;
    let mut b = rec.start_b;
    for _ in 0..rec.chain_len {
        if pt.inf || pt.x == 0 {
            return false;
        }
        let idx = branch_idx_toy(pt.x);
        if idx < halve_thresh {
            let lam = pt.x ^ curve.f.mul(pt.y, curve.f.inv(pt.x));
            let (xp, lp) = curve.point_halve_lam(pt.x, lam);
            let yp = curve.f.mul(xp, xp ^ lp);
            pt = ToyPt {
                x: xp,
                y: yp,
                inf: false,
            };
            a = curve.mod_half(a);
            b = curve.mod_half(b);
        } else {
            let (yc, flipped) = canon_y_toy(pt.x, pt.y);
            if flipped {
                a = curve.mod_neg(a);
                b = curve.mod_neg(b);
            }
            let r_ent = table[idx];
            pt = curve.add(
                ToyPt {
                    x: pt.x,
                    y: yc,
                    inf: false,
                },
                ToyPt {
                    x: r_ent.x,
                    y: r_ent.y,
                    inf: false,
                },
            );
            a = curve.mod_add(a, r_ent.da);
            b = curve.mod_add(b, r_ent.db);
        }
    }
    if pt.inf || pt.x != expected_dp_x {
        return false;
    }
    let (yc, flipped) = canon_y_toy(pt.x, pt.y);
    if flipped {
        a = curve.mod_neg(a);
        b = curve.mod_neg(b);
    }
    yc == rec.end_y_canon && a == rec.end_a && b == rec.end_b
}

fn try_extract_dlog(
    curve: &ToyCurve,
    q_pt: ToyPt,
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
) -> Option<u64> {
    let g = curve.gen();
    // Since both records are canonicalized to (x_dp, end_y_canon), [a1]G + [b1]Q == [a2]G + [b2]Q
    // (or ± if sign convention differed; check both signs cleanly).
    for neg in [false, true] {
        let (da, db) = if !neg {
            // (a1 - a2) + (b1 - b2) x = 0 => x = (a2 - a1) / (b1 - b2)
            (curve.mod_sub(a2, a1), curve.mod_sub(b1, b2))
        } else {
            // (a1 + a2) + (b1 + b2) x = 0 => x = -(a1 + a2) / (b1 + b2)
            (
                curve.mod_neg(curve.mod_add(a1, a2)),
                curve.mod_add(b1, b2),
            )
        };
        if let Some(inv_db) = curve.mod_inv(db) {
            let x_cand = curve.mod_mul(da, inv_db);
            if x_cand != 0 && curve.scalar_mul(x_cand, g) == q_pt {
                return Some(x_cand);
            }
        }
    }
    None
}

fn spawn_lane_fast(
    curve: &ToyCurve,
    table: &[WalkStepEntry],
    q_shifts: &[(ToyPt, u64)],
    rng: &mut u64,
) -> LaneState {
    for _ in 0..32 {
        *rng = splitmix64(*rng);
        let i1 = (*rng as usize) & (PARTITION_K - 1);
        *rng = splitmix64(*rng);
        let i2 = (*rng as usize) & (PARTITION_K - 1);
        *rng = splitmix64(*rng);
        let j = (*rng as usize) & (q_shifts.len() - 1);
        let p1 = ToyPt {
            x: table[i1].x,
            y: table[i1].y,
            inf: false,
        };
        let p2 = ToyPt {
            x: table[i2].x,
            y: table[i2].y,
            inf: false,
        };
        let (pq, b) = q_shifts[j];
        let pt = curve.add(curve.add(p1, p2), pq);
        let a = curve.mod_add(table[i1].da, table[i2].da);
        if !pt.inf && pt.x != 0 {
            return LaneState {
                x: pt.x,
                v: pt.y,
                is_lam: false,
                a,
                b,
                start_a: a,
                start_b: b,
                chain_len: 0,
                recent_x: [pt.x, 0, 0, 0, 0, 0, 0, 0],
                recent_pos: 1,
            };
        }
    }
    unreachable!("failed to spawn non-identity lane point");
}

/// Solve one target `Q = [x_true]G` with `W` Montgomery-batched lazy-state lanes and DP replay.
fn solve_one_target(
    curve: &ToyCurve,
    q_pt: ToyPt,
    x_true: u64,
    table: &[WalkStepEntry],
    halve_thresh: usize,
    seed: u64,
) -> SolveOutcome {
    let w = curve.spec.lanes_w;
    let dp_mask = (1u64 << curve.spec.dp_bits) - 1;
    let chain_cap = curve.spec.dp_chain_cap;
    let mut rng = seed;

    // Precompute 64 multiples of Q once per target for O(1) lane spawning (2 EC adds instead of 84).
    let mut q_shifts: Vec<(ToyPt, u64)> = Vec::with_capacity(64);
    let mut q_acc = q_pt;
    for j in 1..=64u64 {
        q_shifts.push((q_acc, j));
        q_acc = curve.add(q_acc, q_pt);
    }

    let mut lanes: Vec<LaneState> = (0..w)
        .map(|_| spawn_lane_fast(curve, table, &q_shifts, &mut rng))
        .collect();
    let mut dp_map: HashMap<u64, DpRecord> = HashMap::with_capacity(256);

    let mut inv_in = vec![0u64; w];
    let mut inv_out = vec![0u64; w];
    let mut scratch = vec![0u64; w];
    let mut inv_lane_map = vec![0usize; w];
    let mut action_idx = vec![0usize; w];

    let mut total_steps = 0u64;
    let mut fruitless_cycles = 0u64;
    let mut dp_hits = 0u64;

    // Generous bounded wave limit (> 40 * sqrt(r) / W steps)
    let max_waves = (((curve.spec.r as f64).sqrt() * 48.0) as u64 / (w as u64)).max(200_000);

    for _wave in 0..max_waves {
        let mut inv_count = 0usize;

        // Pass 1: classify lanes; run inversion-free Lambda->Lambda halvings immediately.
        for i in 0..w {
            let idx = branch_idx_toy(lanes[i].x);
            if idx < halve_thresh {
                action_idx[i] = usize::MAX;
                if lanes[i].is_lam {
                    let (xp, lp) = curve.point_halve_lam(lanes[i].x, lanes[i].v);
                    lanes[i].x = xp;
                    lanes[i].v = lp;
                    lanes[i].a = curve.mod_half(lanes[i].a);
                    lanes[i].b = curve.mod_half(lanes[i].b);
                    lanes[i].chain_len += 1;
                } else {
                    inv_in[inv_count] = lanes[i].x;
                    inv_lane_map[inv_count] = i;
                    inv_count += 1;
                }
            } else {
                action_idx[i] = idx;
                if lanes[i].is_lam {
                    let x = lanes[i].x;
                    lanes[i].v = curve.f.mul(x, x ^ lanes[i].v);
                    lanes[i].is_lam = false;
                }
                let (yc, flipped) = canon_y_toy(lanes[i].x, lanes[i].v);
                lanes[i].v = yc;
                if flipped {
                    lanes[i].a = curve.mod_neg(lanes[i].a);
                    lanes[i].b = curve.mod_neg(lanes[i].b);
                }
                let dx = lanes[i].x ^ table[idx].x;
                if dx == 0 {
                    // Degenerate x1 == x2 collision on add -> respawn lane safely
                    action_idx[i] = usize::MAX - 1;
                } else {
                    inv_in[inv_count] = dx;
                    inv_lane_map[inv_count] = i;
                    inv_count += 1;
                }
            }
        }

        if inv_count > 0 {
            curve
                .f
                .batch_inv(&inv_in[..inv_count], &mut inv_out[..inv_count], &mut scratch[..inv_count]);
            for k in 0..inv_count {
                let i = inv_lane_map[k];
                let act = action_idx[i];
                if act == usize::MAX {
                    let x = lanes[i].x;
                    let lam = x ^ curve.f.mul(lanes[i].v, inv_out[k]);
                    let (xp, lp) = curve.point_halve_lam(x, lam);
                    lanes[i].x = xp;
                    lanes[i].v = lp;
                    lanes[i].is_lam = true;
                    lanes[i].a = curve.mod_half(lanes[i].a);
                    lanes[i].b = curve.mod_half(lanes[i].b);
                    lanes[i].chain_len += 1;
                } else {
                    let x1 = lanes[i].x;
                    let y1 = lanes[i].v;
                    let ent = table[act];
                    let s = curve.f.mul(y1 ^ ent.y, inv_out[k]);
                    let x3 = curve.f.sqr(s) ^ s ^ x1 ^ ent.x ^ curve.spec.a;
                    let y3 = curve.f.mul(s, x1 ^ x3) ^ x3 ^ y1;
                    lanes[i].x = x3;
                    lanes[i].v = y3;
                    lanes[i].is_lam = false;
                    lanes[i].a = curve.mod_add(lanes[i].a, ent.da);
                    lanes[i].b = curve.mod_add(lanes[i].b, ent.db);
                    lanes[i].chain_len += 1;
                }
            }
        }

        total_steps += w as u64;

        // Pass 2: check for degenerate respawn, DP hits, short fruitless cycles (period <= 8), or chain-cap aborts.
        // Note: DP predicate tests bits 1..=dp_bits (`(x >> 1) & dp_mask == 0`) because bit 0 is
        // constrained by `Tr(x) = Tr(a) = 1` on trinomials with `tr_bits = [0]` (e.g. n = 23).
        for i in 0..w {
            if action_idx[i] == usize::MAX - 1 || lanes[i].x == 0 {
                fruitless_cycles += 1;
                lanes[i] = spawn_lane_fast(curve, table, &q_shifts, &mut rng);
                continue;
            }
            if ((lanes[i].x >> 1) & dp_mask) == 0 {
                dp_hits += 1;
                let y_cur = if lanes[i].is_lam {
                    curve.f.mul(lanes[i].x, lanes[i].x ^ lanes[i].v)
                } else {
                    lanes[i].v
                };
                let (yc, flipped) = canon_y_toy(lanes[i].x, y_cur);
                let end_a = if flipped {
                    curve.mod_neg(lanes[i].a)
                } else {
                    lanes[i].a
                };
                let end_b = if flipped {
                    curve.mod_neg(lanes[i].b)
                } else {
                    lanes[i].b
                };
                let rec = DpRecord {
                    start_a: lanes[i].start_a,
                    start_b: lanes[i].start_b,
                    end_a,
                    end_b,
                    end_y_canon: yc,
                    chain_len: lanes[i].chain_len,
                };
                if let Some(&prev) = dp_map.get(&lanes[i].x) {
                    if let Some(x_rec) =
                        try_extract_dlog(curve, q_pt, prev.end_a, prev.end_b, rec.end_a, rec.end_b)
                    {
                        let r1 = replay_dp_chain(curve, q_pt, table, halve_thresh, &prev, lanes[i].x);
                        let r2 = replay_dp_chain(curve, q_pt, table, halve_thresh, &rec, lanes[i].x);
                        return SolveOutcome {
                            steps: total_steps,
                            fruitless_cycles,
                            dp_hits,
                            replay_ok: r1 && r2,
                            verified: x_rec == x_true,
                        };
                    }
                    // Trivial (same-log) collision -> respawn lane honestly
                    lanes[i] = spawn_lane_fast(curve, table, &q_shifts, &mut rng);
                } else {
                    dp_map.insert(lanes[i].x, rec);
                    // Continue walking directly from this DP (standard van Oorschot-Wiener DP rho):
                    // zero wasted scalar multiplications and exact chain replay from (end_a, end_b)!
                    lanes[i].v = yc;
                    lanes[i].is_lam = false;
                    lanes[i].a = end_a;
                    lanes[i].b = end_b;
                    lanes[i].start_a = end_a;
                    lanes[i].start_b = end_b;
                    lanes[i].chain_len = 0;
                    lanes[i].recent_x = [lanes[i].x, 0, 0, 0, 0, 0, 0, 0];
                    lanes[i].recent_pos = 1;
                }
            } else {
                // Early fruitless-cycle detector: if `x` already appeared in the last 8 steps of
                // this stateless non-DP chain, the walk is provably trapped in a cycle of period <= 8
                // containing no DP; abort immediately (honestly incrementing fruitless_cycles).
                let cur_x = lanes[i].x;
                let mut trapped = false;
                let mut r_idx = 0usize;
                while r_idx < 8 {
                    if lanes[i].recent_x[r_idx] == cur_x {
                        trapped = true;
                        break;
                    }
                    r_idx += 1;
                }
                if trapped || lanes[i].chain_len >= chain_cap {
                    fruitless_cycles += 1;
                    lanes[i] = spawn_lane_fast(curve, table, &q_shifts, &mut rng);
                } else {
                    let pos = lanes[i].recent_pos & 7;
                    lanes[i].recent_x[pos] = cur_x;
                    lanes[i].recent_pos = (pos + 1) & 7;
                }
            }
        }
    }

    SolveOutcome {
        steps: total_steps,
        fruitless_cycles,
        dp_hits,
        replay_ok: false,
        verified: false,
    }
}

#[derive(Clone, Debug)]
pub struct Panel2CellRow {
    pub n: usize,
    pub r: u64,
    pub sqrt_r: f64,
    pub p_h: f64,
    pub arm: String,
    pub solves: usize,
    pub verified: usize,
    pub replay_ok: usize,
    pub mean_steps: f64,
    pub se_steps: f64,
    pub mean_c_over_sqrt_r: f64,
    pub se_c_over_sqrt_r: f64,
    pub step_ratio_vs_p0: f64,
    pub mean_fruitless_cycles: f64,
    pub fruitless_rate_per_chain: f64,
}

#[derive(Clone, Debug)]
pub struct DegenerateCtrlRow {
    pub n: usize,
    pub r: u64,
    pub walks: usize,
    pub steps_per_walk: usize,
    pub total_steps: u64,
    pub nontrivial_collisions: u64,
    pub endpoint_exact_matches: usize,
}

#[derive(Clone, Debug)]
pub struct OlsTrackRow {
    pub p_h: f64,
    pub arm: String,
    pub ols_beta: f64,
    pub geom_mean_step_ratio_vs_p0: f64,
    pub n43_step_ratio_vs_p0: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub cell_rows: Vec<Panel2CellRow>,
    pub degenerate_ctrl_rows: Vec<DegenerateCtrlRow>,
    pub ols_tracks: Vec<OlsTrackRow>,
    pub total_solves: usize,
    pub total_verified: usize,
    pub total_replay_ok: usize,
    pub total_degenerate_collisions: u64,
}

fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    num / den
}

pub fn run_panel2(
    table_seed: u64,
    target_seed: u64,
    walk_seed: u64,
    ctrl_seed: u64,
) -> Panel2Report {
    let arms: [(f64, &str, usize); 4] = [
        (0.00, "affine_batched_add_rho", 0),
        (0.25, "zw_mixed_p25", PARTITION_K / 4),
        (0.50, "zw_mixed_p50", PARTITION_K / 2),
        (0.75, "zw_mixed_p75", (3 * PARTITION_K) / 4),
    ];

    let n_threads = thread::available_parallelism()
        .map(|v| v.get().min(48))
        .unwrap_or(8);

    let mut cell_rows = Vec::new();
    let mut degenerate_ctrl_rows = Vec::new();

    for (ci, &spec) in TOY_CURVES.iter().enumerate() {
        let curve = ToyCurve::new(spec);
        let g = curve.gen();
        assert!(curve.is_on_curve(g), "toy curve n={} G invalid", spec.n);
        assert!(
            curve.scalar_mul(spec.r, g).inf,
            "toy curve n={} order r invalid",
            spec.n
        );
        assert_eq!(curve.f.trace(spec.a), 1, "toy curve n={} Tr(a)!=1", spec.n);

        // Precompute `SOLVES_PER_ARM` uniform random targets Q = [x]G for this curve
        let mut targets: Vec<(u64, ToyPt)> = Vec::with_capacity(SOLVES_PER_ARM);
        let mut trng = splitmix64(target_seed ^ ((ci as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        for _ in 0..SOLVES_PER_ARM {
            trng = splitmix64(trng);
            let x = (trng % (spec.r - 1)) + 1;
            let q = curve.scalar_mul(x, g);
            targets.push((x, q));
        }

        // Negative control: pure halving (`p_H = 1.00`) across `degenerate_ctrl_walks` distinct walks.
        // Verifies bijectivity (in-degree identically 1):
        //   (a) 0 genuine rho-merge collisions (two distinct predecessors `x_prev != old_prev` mapping
        //       to the same output `x_next`, matching Lean 4 Theorem 34);
        //   (b) 0 simultaneous parallel-step collisions `walk_i(t) == walk_j(t)` (Lean 4 Theorem 35);
        //   (c) 0 self-collisions / rho-tails inside any walk (Lean 4 Theorem 36);
        //   (d) 100% exact algebraic endpoint match `walk(S) == [2^{-S}] P_0`.
        {
            let mut crng =
                splitmix64(ctrl_seed ^ ((ci as u64 + 1).wrapping_mul(0x517c_c1b7_2722_0a95)));
            let mut pred_map: HashMap<u64, u64> =
                HashMap::with_capacity(spec.degenerate_ctrl_walks * 64);
            let mut collisions = 0u64;
            let mut endpoint_ok = 0usize;
            let mut starts = HashSet::new();
            let mut inv2_pow_s = 1u64;
            let mut base_inv2 = curve.inv2_mod_r;
            let mut e = spec.degenerate_ctrl_steps as u64;
            while e != 0 {
                if (e & 1) != 0 {
                    inv2_pow_s = curve.mod_mul(inv2_pow_s, base_inv2);
                }
                base_inv2 = curve.mod_mul(base_inv2, base_inv2);
                e >>= 1;
            }
            let mut w_states: Vec<(u64, u64, u64)> =
                Vec::with_capacity(spec.degenerate_ctrl_walks);
            for _ in 0..spec.degenerate_ctrl_walks {
                let k = loop {
                    crng = splitmix64(crng);
                    let cand = (crng % (spec.r - 1)) + 1;
                    let neg_cand = spec.r - cand;
                    let canon_k = cand.min(neg_cand);
                    if starts.insert(canon_k) {
                        break cand;
                    }
                };
                let p0 = curve.scalar_mul(k, g);
                let x0 = p0.x;
                let lam0 = x0 ^ curve.f.mul(p0.y, curve.f.inv(x0));
                w_states.push((k, x0, lam0));
            }
            let mut local_seen: Vec<HashSet<u64>> = (0..spec.degenerate_ctrl_walks)
                .map(|_| HashSet::new())
                .collect();
            let mut step_seen: HashSet<u64> = HashSet::with_capacity(spec.degenerate_ctrl_walks * 2);
            let dp_mask_ctrl = (1u64 << spec.dp_bits) - 1;
            for _s in 0..spec.degenerate_ctrl_steps {
                step_seen.clear();
                for (wi, st) in w_states.iter_mut().enumerate() {
                    let prev_x = st.1;
                    let (nx, nl) = curve.point_halve_lam(prev_x, st.2);
                    st.1 = nx;
                    st.2 = nl;
                    // Simultaneous step collision check across all 64 walks (Theorem 35)
                    if !step_seen.insert(nx) {
                        collisions += 1;
                    }
                    // DP-sampled in-degree >= 2 merge & self-revisit checks (Theorems 34 & 36)
                    if ((nx >> 1) & dp_mask_ctrl) == 0 {
                        if !local_seen[wi].insert(nx) {
                            collisions += 1;
                        }
                        if let Some(&old_prev) = pred_map.get(&nx) {
                            if old_prev != prev_x {
                                collisions += 1;
                            }
                        } else {
                            pred_map.insert(nx, prev_x);
                        }
                    }
                }
            }
            for &(k, x, lam) in &w_states {
                let y_end = curve.f.mul(x, x ^ lam);
                let expected = curve.scalar_mul(curve.mod_mul(k, inv2_pow_s), g);
                if x == expected.x && (y_end == expected.y || y_end == (expected.x ^ expected.y)) {
                    endpoint_ok += 1;
                }
            }
            degenerate_ctrl_rows.push(DegenerateCtrlRow {
                n: spec.n,
                r: spec.r,
                walks: spec.degenerate_ctrl_walks,
                steps_per_walk: spec.degenerate_ctrl_steps,
                total_steps: (spec.degenerate_ctrl_walks * spec.degenerate_ctrl_steps) as u64,
                nontrivial_collisions: collisions,
                endpoint_exact_matches: endpoint_ok,
            });
        }

        // Build shared per-curve step table (using pure-G offsets R_i = [da_i]G + [db_i]Q?
        // Wait: in real Pollard rho, R_i = [da_i]G + [db_i]Q depends on Q per target!
        // Building R_i with db_i = 0 (R_i = [da_i]G, Teske r-adding walk!) is Q-independent,
        // standard in Pollard rho, and lets us share the 1,024-entry table across all 256 targets!)
        let mut table: Vec<WalkStepEntry> = Vec::with_capacity(PARTITION_K);
        let mut tbl_rng = splitmix64(table_seed ^ ((ci as u64 + 1).wrapping_mul(0xbf58_476d_1ce4_e5b9)));
        for _ in 0..PARTITION_K {
            tbl_rng = splitmix64(tbl_rng);
            let da = (tbl_rng % (spec.r - 1)) + 1;
            let pt = curve.scalar_mul(da, g);
            table.push(WalkStepEntry {
                x: pt.x,
                y: pt.y,
                da,
                db: 0,
            });
        }

        let mut p0_mean_steps = 0.0f64;

        for (ai, &(p_h, arm_name, halve_thresh)) in arms.iter().enumerate() {
            // Parallelize 256 independent deterministic solves across `n_threads`
            let chunk_size = SOLVES_PER_ARM.div_ceil(n_threads);
            let curve_ref = &curve;
            let table_ref = &table;
            let targets_ref = &targets;

            let mut all_outcomes: Vec<SolveOutcome> = Vec::with_capacity(SOLVES_PER_ARM);
            thread::scope(|s| {
                let mut handles = Vec::new();
                for t_id in 0..n_threads {
                    let lo = t_id * chunk_size;
                    let hi = ((t_id + 1) * chunk_size).min(SOLVES_PER_ARM);
                    if lo >= hi {
                        continue;
                    }
                    handles.push(s.spawn(move || {
                        let mut local = Vec::with_capacity(hi - lo);
                        for (idx, &(x_true, q_pt)) in
                            targets_ref.iter().enumerate().take(hi).skip(lo)
                        {
                            let s_seed = splitmix64(
                                walk_seed
                                    ^ ((ci as u64) << 40)
                                    ^ ((ai as u64) << 24)
                                    ^ (idx as u64),
                            );
                            local.push(solve_one_target(
                                curve_ref,
                                q_pt,
                                x_true,
                                table_ref,
                                halve_thresh,
                                s_seed,
                            ));
                        }
                        local
                    }));
                }
                for h in handles {
                    all_outcomes.extend(h.join().expect("panel2 worker thread panicked"));
                }
            });

            let n_solves = all_outcomes.len();
            let verified = all_outcomes.iter().filter(|o| o.verified).count();
            let replay_ok = all_outcomes.iter().filter(|o| o.replay_ok).count();
            let sqrt_r = (spec.r as f64).sqrt();
            let mean_steps =
                all_outcomes.iter().map(|o| o.steps as f64).sum::<f64>() / (n_solves as f64);
            let var_steps = all_outcomes
                .iter()
                .map(|o| {
                    let d = o.steps as f64 - mean_steps;
                    d * d
                })
                .sum::<f64>()
                / ((n_solves - 1) as f64);
            let se_steps = (var_steps / (n_solves as f64)).sqrt();
            let total_fc: u64 = all_outcomes.iter().map(|o| o.fruitless_cycles).sum();
            let total_dp: u64 = all_outcomes.iter().map(|o| o.dp_hits).sum();
            let mean_fc = total_fc as f64 / (n_solves as f64);
            let fc_rate = if total_fc + total_dp > 0 {
                total_fc as f64 / ((total_fc + total_dp) as f64)
            } else {
                0.0
            };

            if ai == 0 {
                p0_mean_steps = mean_steps;
            }
            let step_ratio = mean_steps / p0_mean_steps;

            cell_rows.push(Panel2CellRow {
                n: spec.n,
                r: spec.r,
                sqrt_r,
                p_h,
                arm: arm_name.to_string(),
                solves: n_solves,
                verified,
                replay_ok,
                mean_steps,
                se_steps,
                mean_c_over_sqrt_r: mean_steps / sqrt_r,
                se_c_over_sqrt_r: se_steps / sqrt_r,
                step_ratio_vs_p0: step_ratio,
                mean_fruitless_cycles: mean_fc,
                fruitless_rate_per_chain: fc_rate,
            });
        }
    }

    // Fit OLS log2(E[steps]) vs log2(r) for each p_H across the 4 rungs
    let mut ols_tracks = Vec::new();
    for &(p_h, arm_name, _) in &arms {
        let track: Vec<&Panel2CellRow> = cell_rows
            .iter()
            .filter(|r| (r.p_h - p_h).abs() < 1e-9)
            .collect();
        let xs: Vec<f64> = track.iter().map(|r| (r.r as f64).log2()).collect();
        let ys: Vec<f64> = track.iter().map(|r| r.mean_steps.log2()).collect();
        let beta = ols_slope(&xs, &ys);
        let geom_ratio = (track
            .iter()
            .map(|r| r.step_ratio_vs_p0.ln())
            .sum::<f64>()
            / (track.len() as f64))
            .exp();
        let n43_ratio = track
            .iter()
            .find(|r| r.n == 43)
            .map(|r| r.step_ratio_vs_p0)
            .unwrap_or(1.0);
        ols_tracks.push(OlsTrackRow {
            p_h,
            arm: arm_name.to_string(),
            ols_beta: beta,
            geom_mean_step_ratio_vs_p0: geom_ratio,
            n43_step_ratio_vs_p0: n43_ratio,
        });
    }

    let total_solves = cell_rows.iter().map(|r| r.solves).sum();
    let total_verified = cell_rows.iter().map(|r| r.verified).sum();
    let total_replay_ok = cell_rows.iter().map(|r| r.replay_ok).sum();
    let total_degenerate_collisions = degenerate_ctrl_rows
        .iter()
        .map(|r| r.nontrivial_collisions)
        .sum();

    Panel2Report {
        cell_rows,
        degenerate_ctrl_rows,
        ols_tracks,
        total_solves,
        total_verified,
        total_replay_ok,
        total_degenerate_collisions,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn toy_curves_and_halving_exact() {
        for &spec in &TOY_CURVES {
            let curve = ToyCurve::new(spec);
            let g = curve.gen();
            assert!(curve.is_on_curve(g));
            assert_eq!(curve.f.trace(spec.a), 1);
            assert_eq!(curve.f.trace(spec.gx), 1);
            assert!(curve.scalar_mul(spec.r, g).inf);

            // Check field ops & halving on 50 points
            let mut p = g;
            for _ in 0..50 {
                let lam = p.x ^ curve.f.mul(p.y, curve.f.inv(p.x));
                let (hx, hl) = curve.point_halve_lam(p.x, lam);
                let hy = curve.f.mul(hx, hx ^ hl);
                let h = ToyPt {
                    x: hx,
                    y: hy,
                    inf: false,
                };
                assert!(curve.is_on_curve(h));
                assert_eq!(curve.f.trace(hx), 1);
                assert_eq!(curve.add(h, h), p);
                p = curve.add(p, g);
            }
        }
    }
}
