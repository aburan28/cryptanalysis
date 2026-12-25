#![forbid(unsafe_code)]

//! Zero-dependency 256-bit `secp256k1` (`y^2 = x^3 + 7`, `j = 0`) `F_p` arithmetic
//! and GLV-6 best-of-`k` per-step cost microbenchmark kernel (`k in {1, 2, 3}`).
//!
//! Zero secret keys; zero real target solves. Strictly public random curve points
//! generated from the standard `secp256k1` generator `G` using deterministic public seeds.

use std::hint::black_box;

/// Little-endian 256-bit element of `F_p` for `p = 2^256 - 2^32 - 977`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Fe(pub [u64; 4]);

/// `p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F`
pub const P: [u64; 4] = [
    0xFFFF_FFFE_FFFF_FC2F,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
];

/// `2^256 mod p = 2^32 + 977 = 0x1000003D1`
const REDUCE_C: u128 = 0x1_0000_03D1;

/// Primitive cube root of unity `omega` in `F_p` (`omega^2 + omega + 1 = 0 mod p`).
pub const OMEGA: Fe = Fe([
    0xC139_6C28_7195_01EE,
    0x9CF0_4975_12F5_8995,
    0x6E64_479E_AC34_34E9,
    0x7AE9_6A2B_657C_0710,
]);

/// `omega^2 mod p`.
pub const OMEGA2: Fe = Fe([
    0x3EC6_93D6_8E6A_FA40,
    0x630F_B68A_ED0A_766A,
    0x919B_B861_53CB_CB16,
    0x8516_95D4_9A83_F8EF,
]);

/// Standard `secp256k1` generator `G = (G_X, G_Y)`.
pub const G_X: Fe = Fe([
    0x59F2_815B_16F8_1798,
    0x029B_FCDB_2DCE_28D9,
    0x55A0_6295_CE87_0B07,
    0x79BE_667E_F9DC_BBAC,
]);

pub const G_Y: Fe = Fe([
    0x9C47_D08F_FB10_D4B8,
    0xFD17_B448_A685_5419,
    0x5DA4_FBFC_0E11_08A8,
    0x483A_DA77_26A3_C465,
]);

pub const ZERO: Fe = Fe([0, 0, 0, 0]);
pub const ONE: Fe = Fe([1, 0, 0, 0]);
pub const SEVEN: Fe = Fe([7, 0, 0, 0]);

#[inline]
fn cmp_u256(a: &[u64; 4], b: &[u64; 4]) -> std::cmp::Ordering {
    for i in (0..4).rev() {
        match a[i].cmp(&b[i]) {
            std::cmp::Ordering::Equal => continue,
            ord => return ord,
        }
    }
    std::cmp::Ordering::Equal
}

#[inline]
fn sub_raw(a: [u64; 4], b: [u64; 4]) -> ([u64; 4], bool) {
    let mut out = [0u64; 4];
    let mut borrow = 0u64;
    for i in 0..4 {
        let (d1, b1) = a[i].overflowing_sub(b[i]);
        let (d2, b2) = d1.overflowing_sub(borrow);
        out[i] = d2;
        borrow = (b1 as u64) + (b2 as u64);
    }
    (out, borrow != 0)
}

#[inline]
fn add_raw(a: [u64; 4], b: [u64; 4]) -> ([u64; 4], bool) {
    let mut out = [0u64; 4];
    let mut carry = 0u64;
    for i in 0..4 {
        let (s1, c1) = a[i].overflowing_add(b[i]);
        let (s2, c2) = s1.overflowing_add(carry);
        out[i] = s2;
        carry = (c1 as u64) + (c2 as u64);
    }
    (out, carry != 0)
}

#[inline]
fn reduce_once(a: [u64; 4]) -> Fe {
    if cmp_u256(&a, &P) != std::cmp::Ordering::Less {
        let (r, _) = sub_raw(a, P);
        Fe(r)
    } else {
        Fe(a)
    }
}

/// Fast reduction of a 512-bit product modulo `p = 2^256 - (2^32 + 977)`.
#[inline]
fn reduce_512(t: [u64; 8]) -> Fe {
    let mut acc = [0u128; 5];
    for i in 0..4 {
        acc[i] = t[i] as u128;
    }
    // Fold upper 256 bits `t[4..8] * REDUCE_C` into `acc[0..5]`.
    let mut carry = 0u128;
    for i in 0..4 {
        let v = acc[i] + (t[i + 4] as u128) * REDUCE_C + carry;
        acc[i] = v & 0xFFFF_FFFF_FFFF_FFFF;
        carry = v >> 64;
    }
    acc[4] = carry;

    // Fold `acc[4]` (at most ~34 bits) back into `acc[0..4]`.
    while acc[4] != 0 {
        let hi = acc[4];
        acc[4] = 0;
        let mut c = hi * REDUCE_C;
        for limb in acc.iter_mut().take(4) {
            let v = *limb + (c & 0xFFFF_FFFF_FFFF_FFFF);
            *limb = v & 0xFFFF_FFFF_FFFF_FFFF;
            c = (c >> 64) + (v >> 64);
        }
        acc[4] = c;
    }

    reduce_once([acc[0] as u64, acc[1] as u64, acc[2] as u64, acc[3] as u64])
}

#[allow(clippy::should_implement_trait)]
impl Fe {
    #[inline]
    pub fn is_zero(self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    #[inline]
    pub fn add(self, rhs: Fe) -> Fe {
        let (s, carry) = add_raw(self.0, rhs.0);
        if carry || cmp_u256(&s, &P) != std::cmp::Ordering::Less {
            let (r, _) = sub_raw(s, P);
            Fe(r)
        } else {
            Fe(s)
        }
    }

    #[inline]
    pub fn sub(self, rhs: Fe) -> Fe {
        let (d, borrow) = sub_raw(self.0, rhs.0);
        if borrow {
            let (r, _) = add_raw(d, P);
            Fe(r)
        } else {
            Fe(d)
        }
    }

    #[inline]
    pub fn neg(self) -> Fe {
        if self.is_zero() {
            ZERO
        } else {
            let (r, _) = sub_raw(P, self.0);
            Fe(r)
        }
    }

    #[inline]
    pub fn mul(self, rhs: Fe) -> Fe {
        let mut t = [0u64; 8];
        for i in 0..4 {
            let mut carry = 0u128;
            let ai = self.0[i] as u128;
            for j in 0..4 {
                let v = (t[i + j] as u128) + ai * (rhs.0[j] as u128) + carry;
                t[i + j] = v as u64;
                carry = v >> 64;
            }
            t[i + 4] = carry as u64;
        }
        reduce_512(t)
    }

    #[inline]
    pub fn sqr(self) -> Fe {
        // Exact symmetric squaring (10 limb products instead of 16, overflow-free).
        let a = [
            self.0[0] as u128,
            self.0[1] as u128,
            self.0[2] as u128,
            self.0[3] as u128,
        ];
        let mut t = [0u64; 8];
        // Cross terms i < j
        for i in 0..4 {
            let mut carry = 0u128;
            for j in (i + 1)..4 {
                let v = (t[i + j] as u128) + a[i] * a[j] + carry;
                t[i + j] = v as u64;
                carry = v >> 64;
            }
            let mut k = i + 4;
            while carry != 0 {
                let v = (t[k] as u128) + carry;
                t[k] = v as u64;
                carry = v >> 64;
                k += 1;
            }
        }
        // Double cross terms
        let mut shift_c = 0u64;
        for limb in t.iter_mut() {
            let next_c = *limb >> 63;
            *limb = (*limb << 1) | shift_c;
            shift_c = next_c;
        }
        // Add diagonal terms a[i]^2
        let mut c = 0u128;
        for i in 0..4 {
            let d = a[i] * a[i];
            let lo = d & 0xFFFF_FFFF_FFFF_FFFF;
            let hi = d >> 64;
            let v0 = (t[2 * i] as u128) + lo + c;
            t[2 * i] = v0 as u64;
            let v1 = (t[2 * i + 1] as u128) + hi + (v0 >> 64);
            t[2 * i + 1] = v1 as u64;
            c = v1 >> 64;
        }
        reduce_512(t)
    }

    #[inline]
    fn sqr_n(self, n: usize) -> Fe {
        let mut acc = self;
        for _ in 0..n {
            acc = acc.sqr();
        }
        acc
    }

    /// Multiplicative inverse modulo `p = 2^256 - 2^32 - 977` via the standard
    /// `secp256k1` Fermat addition chain for `p - 2` (255 squarings, 15 multiplications).
    pub fn inv(self) -> Fe {
        debug_assert!(!self.is_zero(), "inversion of zero");
        let x2 = self.sqr().mul(self);
        let x3 = x2.sqr().mul(self);
        let x6 = x3.sqr_n(3).mul(x3);
        let x9 = x6.sqr_n(3).mul(x3);
        let x11 = x9.sqr_n(2).mul(x2);
        let x22 = x11.sqr_n(11).mul(x11);
        let x44 = x22.sqr_n(22).mul(x22);
        let x88 = x44.sqr_n(44).mul(x44);
        let x176 = x88.sqr_n(88).mul(x88);
        let x220 = x176.sqr_n(44).mul(x44);
        let x223 = x220.sqr_n(3).mul(x3);
        // p - 2 = (2^223 - 1) * 2^33 + 0x1_FFFF_FC2D
        let mut t = x223.sqr_n(23).mul(x22);
        t = t.sqr_n(5).mul(self);
        t = t.sqr_n(3).mul(x2);
        t = t.sqr_n(2).mul(self);
        t
    }

    #[inline]
    pub fn le_ord(self, rhs: Fe) -> bool {
        cmp_u256(&self.0, &rhs.0) != std::cmp::Ordering::Greater
    }

    #[inline]
    pub fn mix_x(self) -> u64 {
        // Fast deterministic canonical-orbit scoring function (matches mix_x spirit in PR #3364).
        let mut z = self.0[0]
            .wrapping_add(self.0[1].rotate_left(17))
            .wrapping_add(self.0[2].rotate_left(31))
            .wrapping_add(self.0[3].rotate_left(47));
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

/// Affine point on `secp256k1` (`y^2 = x^3 + 7`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point {
    pub x: Fe,
    pub y: Fe,
    pub inf: bool,
}

#[allow(clippy::should_implement_trait)]
impl Point {
    pub const INF: Point = Point {
        x: ZERO,
        y: ZERO,
        inf: true,
    };

    pub const G: Point = Point {
        x: G_X,
        y: G_Y,
        inf: false,
    };

    pub fn is_on_curve(self) -> bool {
        if self.inf {
            return true;
        }
        let lhs = self.y.sqr();
        let rhs = self.x.sqr().mul(self.x).add(SEVEN);
        lhs == rhs
    }

    pub fn double(self) -> Point {
        if self.inf || self.y.is_zero() {
            return Point::INF;
        }
        let x2 = self.x.sqr();
        let three_x2 = x2.add(x2).add(x2);
        let two_y = self.y.add(self.y);
        let lam = three_x2.mul(two_y.inv());
        let x3 = lam.sqr().sub(self.x).sub(self.x);
        let y3 = lam.mul(self.x.sub(x3)).sub(self.y);
        Point {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    pub fn add(self, rhs: Point) -> Point {
        if self.inf {
            return rhs;
        }
        if rhs.inf {
            return self;
        }
        if self.x == rhs.x {
            if self.y == rhs.y {
                return self.double();
            } else {
                return Point::INF;
            }
        }
        let lam = rhs.y.sub(self.y).mul(rhs.x.sub(self.x).inv());
        let x3 = lam.sqr().sub(self.x).sub(rhs.x);
        let y3 = lam.mul(self.x.sub(x3)).sub(self.y);
        Point {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    /// Public scalar multiplication `[k] * self` (used ONLY to generate public test points).
    pub fn scalar_mul_u64(self, mut k: u64) -> Point {
        let mut acc = Point::INF;
        let mut base = self;
        while k > 0 {
            if (k & 1) == 1 {
                acc = acc.add(base);
            }
            base = base.double();
            k >>= 1;
        }
        acc
    }
}

/// Exact field-operation counters.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counters {
    pub steps: u64,
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

/// Standard 2-mul GLV-6 x-orbit canonicalization (`x1 = omega*x`, `x2 = omega^2*x`).
#[inline]
pub fn canon_x_glv6_2mul(x: Fe, c: &mut Counters) -> (Fe, u8) {
    let x1 = x.mul(OMEGA);
    let x2 = x.mul(OMEGA2);
    c.muls += 2;
    if x.le_ord(x1) && x.le_ord(x2) {
        (x, 0)
    } else if x1.le_ord(x2) {
        (x1, 1)
    } else {
        (x2, 2)
    }
}

/// Exact 1-mul GLV-6 x-orbit canonicalization using `omega^2*x = -(x + omega*x) mod p`.
#[inline]
pub fn canon_x_glv6_1mul(x: Fe, c: &mut Counters) -> (Fe, u8) {
    let x1 = x.mul(OMEGA);
    let x2 = x.add(x1).neg();
    c.muls += 1;
    if x.le_ord(x1) && x.le_ord(x2) {
        (x, 0)
    } else if x1.le_ord(x2) {
        (x1, 1)
    } else {
        (x2, 2)
    }
}

/// Montgomery batch inversion of `vals[0..count]` into `out[0..count]`.
/// Uses `pref` as scratch buffer (length >= `count`).
/// Cost: `3 * (count - 1)` multiplications + `1` inversion.
#[inline]
pub fn batch_inv_slice(vals: &[Fe], pref: &mut [Fe], out: &mut [Fe], count: usize, c: &mut Counters) {
    if count == 0 {
        return;
    }
    pref[0] = vals[0];
    for i in 1..count {
        pref[i] = pref[i - 1].mul(vals[i]);
        c.muls += 1;
    }
    let mut acc = pref[count - 1].inv();
    c.invs += 1;
    for i in (1..count).rev() {
        out[i] = acc.mul(pref[i - 1]);
        acc = acc.mul(vals[i]);
        c.muls += 2;
    }
    out[0] = acc;
}

/// Precomputed public step table entry with pre-negated `y`.
#[derive(Clone, Copy, Debug)]
pub struct StepEntry {
    pub x: Fe,
    pub y: Fe,
    pub neg_y: Fe,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Arm {
    Glv6Only,
    Glv6BestOf2Full,
    Glv6BestOf2Fused1Mul,
    Glv6BestOfkFused1MulK3,
}

impl Arm {
    pub fn as_str(self) -> &'static str {
        match self {
            Arm::Glv6Only => "glv6_only",
            Arm::Glv6BestOf2Full => "glv6_bestof2_full",
            Arm::Glv6BestOf2Fused1Mul => "glv6_bestof2_fused_1mul",
            Arm::Glv6BestOfkFused1MulK3 => "glv6_bestofk_fused_1mul_k3",
        }
    }

    pub fn k(self) -> usize {
        match self {
            Arm::Glv6Only => 1,
            Arm::Glv6BestOf2Full | Arm::Glv6BestOf2Fused1Mul => 2,
            Arm::Glv6BestOfkFused1MulK3 => 3,
        }
    }

    pub fn all() -> [Arm; 4] {
        [
            Arm::Glv6Only,
            Arm::Glv6BestOf2Full,
            Arm::Glv6BestOf2Fused1Mul,
            Arm::Glv6BestOfkFused1MulK3,
        ]
    }
}

/// Public deterministic SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(u64);

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

pub fn make_step_table(seed: u64, size: usize) -> Vec<StepEntry> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(size);
    for _ in 0..size {
        let k = (rng.next_u64() & 0x00FF_FFFF_FFFF_FFFF) | 3;
        let pt = Point::G.scalar_mul_u64(k);
        debug_assert!(!pt.inf);
        out.push(StepEntry {
            x: pt.x,
            y: pt.y,
            neg_y: pt.y.neg(),
        });
    }
    out
}

pub fn make_walkers(seed: u64, w: usize) -> Vec<Point> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(w);
    for _ in 0..w {
        let k = (rng.next_u64() & 0x00FF_FFFF_FFFF_FFFF) | 5;
        let pt = Point::G.scalar_mul_u64(k);
        debug_assert!(!pt.inf);
        out.push(pt);
    }
    out
}

#[inline]
fn finalize_winner(wx: Fe, wy: Fe, lam: Fe, x_raw: Fe, cx: Fe, c: &mut Counters) -> (Fe, Fe) {
    let y_raw = lam.mul(wx.sub(x_raw)).sub(wy);
    c.muls += 1;
    let ny = y_raw.neg();
    let cy = if y_raw.le_ord(ny) { y_raw } else { ny };
    (cx, cy)
}

/// Workspace for running a batch of `W` walker steps without per-batch allocation.
pub struct BatchScratch {
    pub dx_vals: Vec<Fe>,
    pub pref: Vec<Fe>,
    pub dx_invs: Vec<Fe>,
    pub chosen: Vec<usize>,
}

impl BatchScratch {
    pub fn new(w: usize) -> Self {
        let cap = 2 * w;
        Self {
            dx_vals: vec![ONE; cap],
            pref: vec![ONE; cap],
            dx_invs: vec![ONE; cap],
            chosen: vec![0; w],
        }
    }
}

/// Executes one full batch of `W` walker steps for `arm`, updating `walkers` in place.
/// Exact sequence mirrors PR #3364 (`glv6_only`, `glv6_bestof2_full`,
/// `glv6_bestof2_fused_1mul`, `glv6_bestofk_fused_1mul_k3`).
pub fn run_batch(
    arm: Arm,
    walkers: &mut [Point],
    table: &[StepEntry],
    scratch: &mut BatchScratch,
    c: &mut Counters,
) {
    let w = walkers.len();
    let mask = table.len() - 1;
    let is_k3 = arm == Arm::Glv6BestOfkFused1MulK3;

    let mut inv_count = 0usize;
    for (i, pt) in walkers.iter().enumerate() {
        let s_idx = (pt.x.0[0] ^ pt.y.0[0]) as usize & mask;
        scratch.chosen[i] = s_idx;
        let dx0 = table[s_idx].x.sub(pt.x);
        scratch.dx_vals[inv_count] = if dx0.is_zero() { ONE } else { dx0 };
        inv_count += 1;
        if is_k3 {
            let s1_idx = (s_idx + 1) & mask;
            let dx1 = table[s1_idx].x.sub(pt.x);
            scratch.dx_vals[inv_count] = if dx1.is_zero() { ONE } else { dx1 };
            inv_count += 1;
        }
    }

    batch_inv_slice(
        &scratch.dx_vals,
        &mut scratch.pref,
        &mut scratch.dx_invs,
        inv_count,
        c,
    );

    for (i, pt) in walkers.iter_mut().enumerate() {
        let s_idx = scratch.chosen[i];
        let s = table[s_idx];
        let wx = pt.x;
        let wy = pt.y;
        c.steps += 1;

        let (nx, ny) = match arm {
            Arm::Glv6Only => {
                let inv_dx = scratch.dx_invs[i];
                let dy = s.y.sub(wy);
                let lam = dy.mul(inv_dx);
                c.muls += 1;
                let x3 = lam.sqr().sub(wx).sub(s.x);
                c.sqrs += 1;
                let (cx, _xi) = canon_x_glv6_1mul(x3, c);
                finalize_winner(wx, wy, lam, x3, cx, c)
            }
            Arm::Glv6BestOf2Full => {
                let inv_dx = scratch.dx_invs[i];
                let dy_p = s.y.sub(wy);
                let dy_m = s.y.neg().sub(wy);
                let lam_p = dy_p.mul(inv_dx);
                let lam_m = dy_m.mul(inv_dx);
                c.muls += 2;
                let x_p = lam_p.sqr().sub(wx).sub(s.x);
                let x_m = lam_m.sqr().sub(wx).sub(s.x);
                c.sqrs += 2;
                let (cx_p, _xi_p) = canon_x_glv6_2mul(x_p, c);
                let (cx_m, _xi_m) = canon_x_glv6_2mul(x_m, c);
                if cx_p.mix_x() <= cx_m.mix_x() {
                    finalize_winner(wx, wy, lam_p, x_p, cx_p, c)
                } else {
                    finalize_winner(wx, wy, lam_m, x_m, cx_m, c)
                }
            }
            Arm::Glv6BestOf2Fused1Mul => {
                let inv_dx = scratch.dx_invs[i];
                let dy_p = s.y.sub(wy);
                let dy_m = s.neg_y.sub(wy);
                let lam_p = dy_p.mul(inv_dx);
                let lam_m = dy_m.mul(inv_dx);
                c.muls += 2;
                let x_p = lam_p.sqr().sub(wx).sub(s.x);
                let x_m = lam_m.sqr().sub(wx).sub(s.x);
                c.sqrs += 2;
                let (cx_p, _xi_p) = canon_x_glv6_1mul(x_p, c);
                let (cx_m, _xi_m) = canon_x_glv6_1mul(x_m, c);
                if cx_p.mix_x() <= cx_m.mix_x() {
                    finalize_winner(wx, wy, lam_p, x_p, cx_p, c)
                } else {
                    finalize_winner(wx, wy, lam_m, x_m, cx_m, c)
                }
            }
            Arm::Glv6BestOfkFused1MulK3 => {
                let s1 = table[(s_idx + 1) & mask];
                let inv_dx0 = scratch.dx_invs[2 * i];
                let inv_dx1 = scratch.dx_invs[2 * i + 1];

                let dy0_p = s.y.sub(wy);
                let dy0_m = s.neg_y.sub(wy);
                let dy1_p = s1.y.sub(wy);
                let lam0_p = dy0_p.mul(inv_dx0);
                let lam0_m = dy0_m.mul(inv_dx0);
                let lam1_p = dy1_p.mul(inv_dx1);
                c.muls += 3;

                let x0_p = lam0_p.sqr().sub(wx).sub(s.x);
                let x0_m = lam0_m.sqr().sub(wx).sub(s.x);
                let x1_p = lam1_p.sqr().sub(wx).sub(s1.x);
                c.sqrs += 3;

                let (cx0_p, _xi0_p) = canon_x_glv6_1mul(x0_p, c);
                let (cx0_m, _xi0_m) = canon_x_glv6_1mul(x0_m, c);
                let (cx1_p, _xi1_p) = canon_x_glv6_1mul(x1_p, c);

                let sc0 = cx0_p.mix_x();
                let sc1 = cx0_m.mix_x();
                let sc2 = cx1_p.mix_x();
                if sc0 <= sc1 && sc0 <= sc2 {
                    finalize_winner(wx, wy, lam0_p, x0_p, cx0_p, c)
                } else if sc1 <= sc2 {
                    finalize_winner(wx, wy, lam0_m, x0_m, cx0_m, c)
                } else {
                    finalize_winner(wx, wy, lam1_p, x1_p, cx1_p, c)
                }
            }
        };

        pt.x = nx;
        pt.y = ny;
    }

    black_box(walkers[w - 1].x.0[0]);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn p_and_omega_identities() {
        assert_ne!(OMEGA, ONE);
        assert_eq!(OMEGA.sqr(), OMEGA2);
        assert_eq!(OMEGA.sqr().mul(OMEGA), ONE);
        assert_eq!(OMEGA2.add(OMEGA).add(ONE), ZERO);
        // Prime wrap check: P + 1 == 1 mod p (via P == 0 in raw)
        assert_eq!(reduce_once(P), ZERO);
    }

    #[test]
    fn generator_and_public_points_on_curve() {
        assert!(Point::G.is_on_curve());
        let p2 = Point::G.double();
        assert!(p2.is_on_curve());
        let p3 = p2.add(Point::G);
        assert!(p3.is_on_curve());
        let p17 = Point::G.scalar_mul_u64(17);
        assert!(p17.is_on_curve());
    }

    #[test]
    fn field_mul_sqr_inv_and_canon_1mul_exactness() {
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        let mut c1 = Counters::default();
        let mut c2 = Counters::default();
        for _ in 0..64 {
            let a = Fe([rng.next_u64(), rng.next_u64(), rng.next_u64(), rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF]);
            let b = Fe([rng.next_u64(), rng.next_u64(), rng.next_u64(), rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF]);
            assert_eq!(a.mul(a), a.sqr());
            assert_eq!(a.add(b).sub(b), a);
            if !a.is_zero() {
                assert_eq!(a.mul(a.inv()), ONE);
            }
            assert_eq!(canon_x_glv6_1mul(a, &mut c1), canon_x_glv6_2mul(a, &mut c2));
        }
        assert_eq!(c1.muls, 64);
        assert_eq!(c2.muls, 128);
    }

    #[test]
    fn batch_inv_matches_individual() {
        let mut rng = SplitMix64::new(0xCAFE_BABE_0001_0002);
        for &w in &[16usize, 64usize] {
            let mut vals = Vec::with_capacity(w);
            for _ in 0..w {
                let x = Fe([
                    rng.next_u64() | 1,
                    rng.next_u64(),
                    rng.next_u64(),
                    rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
                ]);
                vals.push(x);
            }
            let mut pref = vec![ONE; w];
            let mut out = vec![ONE; w];
            let mut c = Counters::default();
            batch_inv_slice(&vals, &mut pref, &mut out, w, &mut c);
            assert_eq!(c.invs, 1);
            assert_eq!(c.muls, (3 * (w - 1)) as u64);
            for i in 0..w {
                assert_eq!(out[i], vals[i].inv());
                assert_eq!(vals[i].mul(out[i]), ONE);
            }
        }
    }

    #[test]
    fn exact_op_counts_match_formula() {
        let table = make_step_table(0x2026_1222_0001_0001, 32);
        for &w in &[16usize, 64usize] {
            for arm in Arm::all() {
                let mut walkers = make_walkers(0x2026_1222_0001_0001 ^ (w as u64), w);
                let mut scratch = BatchScratch::new(w);
                let mut c = Counters::default();
                run_batch(arm, &mut walkers, &table, &mut scratch, &mut c);
                assert_eq!(c.steps, w as u64);
                assert_eq!(c.invs, 1);
                let expected_muls = match arm {
                    Arm::Glv6Only => 3 * w + 3 * (w - 1),
                    Arm::Glv6BestOf2Full => 7 * w + 3 * (w - 1),
                    Arm::Glv6BestOf2Fused1Mul => 5 * w + 3 * (w - 1),
                    Arm::Glv6BestOfkFused1MulK3 => 7 * w + 3 * (2 * w - 1),
                };
                let expected_sqrs = match arm {
                    Arm::Glv6Only => w,
                    Arm::Glv6BestOf2Full | Arm::Glv6BestOf2Fused1Mul => 2 * w,
                    Arm::Glv6BestOfkFused1MulK3 => 3 * w,
                };
                assert_eq!(c.muls, expected_muls as u64, "muls mismatch for {:?} W={}", arm, w);
                assert_eq!(c.sqrs, expected_sqrs as u64, "sqrs mismatch for {:?} W={}", arm, w);
            }
        }
    }
}
