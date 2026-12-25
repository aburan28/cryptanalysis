#![forbid(unsafe_code)]

//! Core zero-dependency 256-bit `secp256k1` `F_p` arithmetic, Cheon-Hong-Kim (CHK)
//! interval-carry tag-tracing kernels (`E(F_p)` vs `F_p^*` control), and precomputed
//! `l`-step macro-table batched Montgomery Pollard rho kernels (`W in {8..1024}`).
//!
//! Strictly public synthetic benchmark points derived from deterministic `SplitMix64`
//! seeds in `SEEDS.json`. Zero secret or third-party keys.

pub mod ec64;

use std::cmp::Ordering;
use std::hint::black_box;

/// Public deterministic SplitMix64 PRNG.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64(pub u64);

impl SplitMix64 {
    #[inline]
    pub fn new(seed: u64) -> Self {
        Self(seed)
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        self.next_u64() % bound
    }
}

/// Little-endian 256-bit element of `F_p` for `p = 2^256 - 2^32 - 977`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub struct Fe256(pub [u64; 4]);

/// `p = 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F`
pub const P256: [u64; 4] = [
    0xFFFF_FFFE_FFFF_FC2F,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
];

/// `p - 1`
pub const P256_MINUS_1: [u64; 4] = [
    0xFFFF_FFFE_FFFF_FC2E,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
];

/// `(p + 1) / 4` for `secp256k1` (`p = 3 mod 4`), used for square-root witness generation.
pub const P256_PLUS_1_DIV_4: [u64; 4] = [
    0xFFFF_FFFF_BFFF_FF0C,
    0xFFFF_FFFF_FFFF_FFFF,
    0xFFFF_FFFF_FFFF_FFFF,
    0x3FFF_FFFF_FFFF_FFFF,
];

/// `2^256 mod p = 2^32 + 977 = 0x1_0000_03D1`
const REDUCE_C: u128 = 0x1_0000_03D1;

pub const ZERO256: Fe256 = Fe256([0, 0, 0, 0]);
pub const ONE256: Fe256 = Fe256([1, 0, 0, 0]);
pub const SEVEN256: Fe256 = Fe256([7, 0, 0, 0]);

/// Standard `secp256k1` generator `G`.
pub const G256_X: Fe256 = Fe256([
    0x59F2_815B_16F8_1798,
    0x029B_FCDB_2DCE_28D9,
    0x55A0_6295_CE87_0B07,
    0x79BE_667E_F9DC_BBAC,
]);

pub const G256_Y: Fe256 = Fe256([
    0x9C47_D08F_FB10_D4B8,
    0xFD17_B448_A685_5419,
    0x5DA4_FBFC_0E11_08A8,
    0x483A_DA77_26A3_C465,
]);

#[inline]
pub fn cmp_u256(a: &[u64; 4], b: &[u64; 4]) -> Ordering {
    for i in (0..4).rev() {
        match a[i].cmp(&b[i]) {
            Ordering::Equal => continue,
            ord => return ord,
        }
    }
    Ordering::Equal
}

#[inline]
pub fn sub_raw256(a: [u64; 4], b: [u64; 4]) -> ([u64; 4], bool) {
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
pub fn add_raw256(a: [u64; 4], b: [u64; 4]) -> ([u64; 4], bool) {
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
fn reduce_once256(a: [u64; 4]) -> Fe256 {
    if cmp_u256(&a, &P256) != Ordering::Less {
        let (r, _) = sub_raw256(a, P256);
        Fe256(r)
    } else {
        Fe256(a)
    }
}

#[inline]
fn reduce_512(t: [u64; 8]) -> Fe256 {
    let mut acc = [0u128; 5];
    for i in 0..4 {
        acc[i] = t[i] as u128;
    }
    let mut carry = 0u128;
    for i in 0..4 {
        let v = acc[i] + (t[i + 4] as u128) * REDUCE_C + carry;
        acc[i] = v & 0xFFFF_FFFF_FFFF_FFFF;
        carry = v >> 64;
    }
    acc[4] = carry;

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

    reduce_once256([
        acc[0] as u64,
        acc[1] as u64,
        acc[2] as u64,
        acc[3] as u64,
    ])
}

/// Exact integer multiplication and Euclidean division `(q, r)` of `x * m` by `P256`,
/// where `0 <= x < P256` and `1 <= m <= 0xFFFF_FFFF`.
/// Satisfies `x * m == q * P256 + r` with `0 <= r < P256` in exact `Z`.
#[inline]
pub fn mul_small_div_mod_p256(x: [u64; 4], m: u64) -> (u64, Fe256) {
    let mut lo = [0u64; 4];
    let mut carry = 0u128;
    for i in 0..4 {
        let v = (x[i] as u128) * (m as u128) + carry;
        lo[i] = v as u64;
        carry = v >> 64;
    }
    let hi = carry as u64; // < m
    // x * m = hi * 2^256 + lo = hi * P256 + (lo + hi * REDUCE_C)
    let mut q = hi;
    let hi_c = (hi as u128) * REDUCE_C;
    let c_limbs = [hi_c as u64, (hi_c >> 64) as u64, 0, 0];
    let (mut rem, mut ovf) = add_raw256(lo, c_limbs);
    while ovf || cmp_u256(&rem, &P256) != Ordering::Less {
        let (next_rem, borrow) = sub_raw256(rem, P256);
        rem = next_rem;
        if ovf && borrow {
            ovf = false;
        }
        q += 1;
    }
    (q, Fe256(rem))
}

#[allow(clippy::should_implement_trait)]
impl Fe256 {
    #[inline]
    pub fn from_u64(v: u64) -> Self {
        Self([v, 0, 0, 0])
    }

    #[inline]
    pub fn is_zero(self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    #[inline]
    pub fn add(self, rhs: Fe256) -> Fe256 {
        let (s, carry) = add_raw256(self.0, rhs.0);
        if carry || cmp_u256(&s, &P256) != Ordering::Less {
            let (r, _) = sub_raw256(s, P256);
            Fe256(r)
        } else {
            Fe256(s)
        }
    }

    #[inline]
    pub fn sub(self, rhs: Fe256) -> Fe256 {
        let (d, borrow) = sub_raw256(self.0, rhs.0);
        if borrow {
            let (r, _) = add_raw256(d, P256);
            Fe256(r)
        } else {
            Fe256(d)
        }
    }

    #[inline]
    pub fn neg(self) -> Fe256 {
        if self.is_zero() {
            ZERO256
        } else {
            let (r, _) = sub_raw256(P256, self.0);
            Fe256(r)
        }
    }

    #[inline]
    pub fn mul(self, rhs: Fe256) -> Fe256 {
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
    pub fn sqr(self) -> Fe256 {
        let a = [
            self.0[0] as u128,
            self.0[1] as u128,
            self.0[2] as u128,
            self.0[3] as u128,
        ];
        let mut t = [0u64; 8];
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
        let mut shift_c = 0u64;
        for limb in t.iter_mut() {
            let next_c = *limb >> 63;
            *limb = (*limb << 1) | shift_c;
            shift_c = next_c;
        }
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
    fn sqr_n(self, n: usize) -> Fe256 {
        let mut acc = self;
        for _ in 0..n {
            acc = acc.sqr();
        }
        acc
    }

    /// Standard `secp256k1` Fermat addition-chain inverse (`p - 2`: 255 sqrs + 15 muls).
    pub fn inv(self) -> Fe256 {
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
        let mut t = x223.sqr_n(23).mul(x22);
        t = t.sqr_n(5).mul(self);
        t = t.sqr_n(3).mul(x2);
        t = t.sqr_n(2).mul(self);
        t
    }

    pub fn pow_limbs(self, exp: [u64; 4]) -> Fe256 {
        let mut acc = ONE256;
        let mut base = self;
        for limb in exp {
            let mut w = limb;
            for _ in 0..64 {
                if (w & 1) == 1 {
                    acc = acc.mul(base);
                }
                base = base.sqr();
                w >>= 1;
            }
        }
        acc
    }

    /// Square root in `F_p` (`p = 3 mod 4`) if `self` is a quadratic residue.
    pub fn sqrt_opt(self) -> Option<Fe256> {
        if self.is_zero() {
            return Some(ZERO256);
        }
        let y = self.pow_limbs(P256_PLUS_1_DIV_4);
        if y.sqr() == self {
            Some(y)
        } else {
            None
        }
    }

    /// 4-bit MSB partition tag in `{0..15}`.
    #[inline]
    pub fn tag4_msb(self) -> usize {
        ((self.0[3] >> 60) & 0xF) as usize
    }

    /// `b`-bit MSB prefix (`1 <= b <= 16`).
    #[inline]
    pub fn prefix_msb(self, b: usize) -> usize {
        ((self.0[3] >> (64 - b)) & ((1u64 << b) - 1)) as usize
    }

    /// Top-10-bit zero Distinguished-Point check (`2^-10` density) for Panel 1 256-bit EC walks.
    #[inline]
    pub fn is_dp_10(self) -> bool {
        (self.0[3] >> 54) == 0
    }

    /// Top-8-bit zero Distinguished-Point check (`2^-8` density) for Panel 2 256-bit `F_p^*` control.
    #[inline]
    pub fn is_dp_8(self) -> bool {
        (self.0[3] >> 56) == 0
    }
}

/// Affine point on `secp256k1` (`y^2 = x^3 + 7`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point256 {
    pub x: Fe256,
    pub y: Fe256,
    pub inf: bool,
}

#[allow(clippy::should_implement_trait)]
impl Point256 {
    pub const INF: Point256 = Point256 {
        x: ZERO256,
        y: ZERO256,
        inf: true,
    };

    pub const G: Point256 = Point256 {
        x: G256_X,
        y: G256_Y,
        inf: false,
    };

    pub fn is_on_curve(self) -> bool {
        if self.inf {
            return true;
        }
        self.y.sqr() == self.x.sqr().mul(self.x).add(SEVEN256)
    }

    pub fn double(self) -> Point256 {
        if self.inf || self.y.is_zero() {
            return Point256::INF;
        }
        let x2 = self.x.sqr();
        let three_x2 = x2.add(x2).add(x2);
        let two_y = self.y.add(self.y);
        let lam = three_x2.mul(two_y.inv());
        let x3 = lam.sqr().sub(self.x).sub(self.x);
        let y3 = lam.mul(self.x.sub(x3)).sub(self.y);
        Point256 {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    pub fn add(self, rhs: Point256) -> Point256 {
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
                return Point256::INF;
            }
        }
        let lam = rhs.y.sub(self.y).mul(rhs.x.sub(self.x).inv());
        let x3 = lam.sqr().sub(self.x).sub(rhs.x);
        let y3 = lam.mul(self.x.sub(x3)).sub(self.y);
        Point256 {
            x: x3,
            y: y3,
            inf: false,
        }
    }

    pub fn scalar_mul_u64(self, mut k: u64) -> Point256 {
        let mut acc = Point256::INF;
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

/// Exact field and walk operation counters for 256-bit Panel 1.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Counters256 {
    pub ec_adds: u64,
    pub useful_steps: u64,
    pub nominal_steps: u64,
    pub tag_hits: u64,
    pub tag_misses: u64,
    pub dp_hits: u64,
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
}

/// Montgomery batch inversion of `vals[0..count]` into `out[0..count]`.
/// Cost: `3 * (count - 1)` multiplications + `1` inversion.
#[inline]
pub fn batch_inv_256(
    vals: &[Fe256],
    pref: &mut [Fe256],
    out: &mut [Fe256],
    count: usize,
    c: &mut Counters256,
) {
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

/// Precomputed affine step entry with scalar increment metadata `(da, db)`.
#[derive(Clone, Copy, Debug)]
pub struct StepEntry256 {
    pub x: Fe256,
    pub y: Fe256,
    pub da: u64,
    pub db: u64,
}

/// CHK `b = 12` (`4096`-entry) lookup entry for `chk_msb_tag_trace` on `E(F_p)`.
#[derive(Clone, Copy, Debug)]
pub struct ChkEcEntry {
    pub hit: bool,
    pub j1: u8,
    pub j2: u8,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcArm256 {
    PlainBatchedAffine,
    PlainBatchedAffineAa,
    ChkMsbTagTrace,
    MacroR2TableWalk,
    MacroR3TableWalk,
}

impl EcArm256 {
    pub fn as_str(self) -> &'static str {
        match self {
            EcArm256::PlainBatchedAffine => "plain_batched_affine",
            EcArm256::PlainBatchedAffineAa => "plain_batched_affine_aa",
            EcArm256::ChkMsbTagTrace => "chk_msb_tag_trace",
            EcArm256::MacroR2TableWalk => "macro_r2_table_walk",
            EcArm256::MacroR3TableWalk => "macro_r3_table_walk",
        }
    }

    pub fn all() -> [EcArm256; 5] {
        [
            EcArm256::PlainBatchedAffine,
            EcArm256::PlainBatchedAffineAa,
            EcArm256::ChkMsbTagTrace,
            EcArm256::MacroR2TableWalk,
            EcArm256::MacroR3TableWalk,
        ]
    }
}

/// All precomputed step tables for a 256-bit stream (`r=16`, `r^2=256`, `r^3=4096`, and `4096`-entry CHK table).
pub struct EcTables256 {
    pub s1: Vec<StepEntry256>,   // 16 entries (1 KiB)
    pub t2: Vec<StepEntry256>,   // 256 entries (12 KiB)
    pub t3: Vec<StepEntry256>,   // 4096 entries (192 KiB)
    pub chk12: Vec<ChkEcEntry>,  // 4096 entries
    pub unambiguous_buckets_12bit_x: usize,
    pub unambiguous_buckets_12bit_xy: usize,
    pub witness_disagreements_12bit_xy: usize,
}

pub fn build_ec_tables_256(seed: u64) -> EcTables256 {
    let mut rng = SplitMix64::new(seed);
    let q_pub = Point256::G.scalar_mul_u64((rng.next_u64() & 0x000F_FFFF_FFFF_FFFF) | 9);

    let mut s1_pts = Vec::with_capacity(16);
    let mut s1 = Vec::with_capacity(16);
    for _ in 0..16 {
        let da = (rng.next_u64() & 0x0000_FFFF_FFFF_FFFF) | 3;
        let db = (rng.next_u64() & 0x0000_FFFF_FFFF_FFFF) | 5;
        let pt = Point256::G.scalar_mul_u64(da).add(q_pub.scalar_mul_u64(db));
        debug_assert!(!pt.inf);
        s1_pts.push(pt);
        s1.push(StepEntry256 {
            x: pt.x,
            y: pt.y,
            da,
            db,
        });
    }

    let mut t2_pts = Vec::with_capacity(256);
    let mut t2 = Vec::with_capacity(256);
    for j1 in 0..16 {
        for j2 in 0..16 {
            let pt = s1_pts[j1].add(s1_pts[j2]);
            debug_assert!(!pt.inf);
            t2_pts.push(pt);
            t2.push(StepEntry256 {
                x: pt.x,
                y: pt.y,
                da: s1[j1].da.wrapping_add(s1[j2].da),
                db: s1[j1].db.wrapping_add(s1[j2].db),
            });
        }
    }

    // Build 4096-entry 3-step table `T_{j1, j2, j3} = T_{j1, j2} + S_{j3}` using batched inversion!
    let mut dx_vals = vec![ONE256; 4096];
    let mut pref = vec![ONE256; 4096];
    let mut dx_invs = vec![ONE256; 4096];
    let mut pairs = Vec::with_capacity(4096);
    for (idx2, &p_a) in t2_pts.iter().enumerate() {
        for (j3, &p_b) in s1_pts.iter().enumerate() {
            let k = idx2 * 16 + j3;
            let dx = p_b.x.sub(p_a.x);
            dx_vals[k] = if dx.is_zero() { ONE256 } else { dx };
            pairs.push((idx2, j3));
        }
    }
    let mut dummy_c = Counters256::default();
    batch_inv_256(&dx_vals, &mut pref, &mut dx_invs, 4096, &mut dummy_c);
    let mut t3 = Vec::with_capacity(4096);
    for (k, &(idx2, j3)) in pairs.iter().enumerate() {
        let p_a = t2_pts[idx2];
        let p_b = s1_pts[j3];
        let pt = if p_a.x == p_b.x {
            p_a.add(p_b)
        } else {
            let lam = p_b.y.sub(p_a.y).mul(dx_invs[k]);
            let x3 = lam.sqr().sub(p_a.x).sub(p_b.x);
            let y3 = lam.mul(p_a.x.sub(x3)).sub(p_a.y);
            Point256 {
                x: x3,
                y: y3,
                inf: false,
            }
        };
        t3.push(StepEntry256 {
            x: pt.x,
            y: pt.y,
            da: t2[idx2].da.wrapping_add(s1[j3].da),
            db: t2[idx2].db.wrapping_add(s1[j3].db),
        });
    }

    // Build 4096-entry CHK `b = 12` interval predictor AND verify constructive witness pairs
    // in every `(11-bit x MSB + 1-bit y MSB)` bucket on 256-bit `secp256k1`!
    let mut chk12 = Vec::with_capacity(4096);
    let mut unamb_x = 0usize;
    for u in 0..4096usize {
        let j1 = ((u >> 8) & 0xF) as u8;
        let x_lo = [0u64, 0, 0, (u as u64) << 52];
        let x_hi_raw = [
            u64::MAX,
            u64::MAX,
            u64::MAX,
            ((u as u64) << 52) | ((1u64 << 52) - 1),
        ];
        let x_hi = if cmp_u256(&x_hi_raw, &P256_MINUS_1) == Ordering::Greater {
            P256_MINUS_1
        } else {
            x_hi_raw
        };
        // Sound modular-inverse interval gate: on E(F_p), `(x_S - x_P)^{-1} mod p` and `±y_P`
        // can only have a bounded non-wrapping tag interval if `x_lo == x_hi` AND `y_P == 0`.
        let hit = x_lo == x_hi;
        if hit {
            unamb_x += 1;
        }
        chk12.push(ChkEcEntry { hit, j1, j2: 0 });
    }

    // Constructive 256-bit witness certificate across all 4096 `(11-bit x MSB, 1-bit y MSB)` buckets:
    // find two genuine `secp256k1` points `P_1, P_2` in bucket `u` such that
    // `tag4_msb(x(P_1 + S_{j1})) != tag4_msb(x(P_2 + S_{j1}))`!
    let mut witness_disagreements = 0usize;
    for u_xy in 0..4096usize {
        let x_top11 = (u_xy >> 1) as u64;
        let y_msb_want = (u_xy & 1) as u64;
        let j1 = ((x_top11 >> 7) & 0xF) as usize;
        let s_pt = s1_pts[j1];
        let mut first_tag: Option<usize> = None;
        let mut differed = false;
        let mut offset = 1u64;
        while offset < 256 {
            let x_cand = Fe256([offset, 0, 0, x_top11 << 53]);
            let rhs = x_cand.sqr().mul(x_cand).add(SEVEN256);
            if let Some(mut y_cand) = rhs.sqrt_opt() {
                if ((y_cand.0[3] >> 63) & 1) != y_msb_want {
                    y_cand = y_cand.neg();
                }
                if ((y_cand.0[3] >> 63) & 1) == y_msb_want {
                    let pt = Point256 {
                        x: x_cand,
                        y: y_cand,
                        inf: false,
                    };
                    let nxt = pt.add(s_pt);
                    if !nxt.inf {
                        let t = nxt.x.tag4_msb();
                        match first_tag {
                            None => first_tag = Some(t),
                            Some(t0) if t0 != t => {
                                differed = true;
                                break;
                            }
                            _ => {}
                        }
                    }
                }
            }
            offset += 1;
        }
        if differed {
            witness_disagreements += 1;
        }
    }

    EcTables256 {
        s1,
        t2,
        t3,
        chk12,
        unambiguous_buckets_12bit_x: unamb_x,
        unambiguous_buckets_12bit_xy: 4096 - witness_disagreements,
        witness_disagreements_12bit_xy: witness_disagreements,
    }
}

/// Walker state for 256-bit Panel 1 batched timing sweep.
#[derive(Clone, Copy, Debug)]
pub struct Walker256 {
    pub x: Fe256,
    pub y: Fe256,
    pub a: u64,
    pub b: u64,
}

pub fn make_walkers_256(seed: u64, w: usize) -> Vec<Walker256> {
    let mut rng = SplitMix64::new(seed);
    let mut out = Vec::with_capacity(w);
    for _ in 0..w {
        let a = (rng.next_u64() & 0x00FF_FFFF_FFFF_FFFF) | 7;
        let pt = Point256::G.scalar_mul_u64(a);
        debug_assert!(!pt.inf);
        out.push(Walker256 {
            x: pt.x,
            y: pt.y,
            a,
            b: 0,
        });
    }
    out
}

pub struct BatchScratch256 {
    pub dx_vals: Vec<Fe256>,
    pub pref: Vec<Fe256>,
    pub dx_invs: Vec<Fe256>,
    pub chosen_step: Vec<StepEntry256>,
    pub is_two_step: Vec<u8>,
}

impl BatchScratch256 {
    pub fn new(w: usize) -> Self {
        let dummy = StepEntry256 {
            x: ONE256,
            y: ONE256,
            da: 0,
            db: 0,
        };
        Self {
            dx_vals: vec![ONE256; w],
            pref: vec![ONE256; w],
            dx_invs: vec![ONE256; w],
            chosen_step: vec![dummy; w],
            is_two_step: vec![0u8; w],
        }
    }
}

/// Executes one Montgomery-batched round of `W` walker additions on 256-bit `secp256k1`.
pub fn run_ec_batch_256(
    arm: EcArm256,
    walkers: &mut [Walker256],
    tables: &EcTables256,
    scratch: &mut BatchScratch256,
    c: &mut Counters256,
) {
    let w = walkers.len();
    for (i, wk) in walkers.iter().enumerate() {
        let step = match arm {
            EcArm256::PlainBatchedAffine | EcArm256::PlainBatchedAffineAa => {
                let idx = wk.x.tag4_msb();
                tables.s1[idx]
            }
            EcArm256::ChkMsbTagTrace => {
                let u = wk.x.prefix_msb(12);
                let ce = tables.chk12[u];
                if ce.hit {
                    scratch.is_two_step[i] = 1;
                    let idx2 = ((ce.j1 as usize) << 4) | (ce.j2 as usize);
                    tables.t2[idx2]
                } else {
                    scratch.is_two_step[i] = 0;
                    tables.s1[ce.j1 as usize]
                }
            }
            EcArm256::MacroR2TableWalk => {
                let idx2 = wk.x.prefix_msb(8);
                tables.t2[idx2]
            }
            EcArm256::MacroR3TableWalk => {
                let idx3 = wk.x.prefix_msb(12);
                tables.t3[idx3]
            }
        };
        scratch.chosen_step[i] = step;
        let dx = step.x.sub(wk.x);
        scratch.dx_vals[i] = if dx.is_zero() { ONE256 } else { dx };
    }

    batch_inv_256(
        &scratch.dx_vals,
        &mut scratch.pref,
        &mut scratch.dx_invs,
        w,
        c,
    );

    for (i, wk) in walkers.iter_mut().enumerate() {
        let s = scratch.chosen_step[i];
        let inv_dx = scratch.dx_invs[i];
        let dy = s.y.sub(wk.y);
        let lam = dy.mul(inv_dx);
        let x3 = lam.sqr().sub(wk.x).sub(s.x);
        let y3 = lam.mul(wk.x.sub(x3)).sub(wk.y);
        c.muls += 2;
        c.sqrs += 1;
        c.ec_adds += 1;

        wk.x = x3;
        wk.y = y3;
        wk.a = wk.a.wrapping_add(s.da);
        wk.b = wk.b.wrapping_add(s.db);
        if x3.is_dp_10() {
            c.dp_hits += 1;
        }

        match arm {
            EcArm256::PlainBatchedAffine | EcArm256::PlainBatchedAffineAa => {
                c.useful_steps += 1;
                c.nominal_steps += 1;
            }
            EcArm256::ChkMsbTagTrace => {
                if scratch.is_two_step[i] != 0 {
                    c.tag_hits += 1;
                    c.useful_steps += 2;
                    c.nominal_steps += 2;
                } else {
                    c.tag_misses += 1;
                    c.useful_steps += 1;
                    c.nominal_steps += 1;
                }
            }
            EcArm256::MacroR2TableWalk => {
                c.useful_steps += 1;
                c.nominal_steps += 2;
            }
            EcArm256::MacroR3TableWalk => {
                c.useful_steps += 1;
                c.nominal_steps += 3;
            }
        }
    }

    black_box(walkers[w - 1].x.0[0] ^ walkers[w - 1].a);
}

// ============================================================================
// Panel 2a: Planted 256-Bit `F_p^*` Multiplicative CHK Tag-Tracing Control
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct ChkFpEntry256 {
    pub hit: bool,
    pub j1: u8,
    pub j2: u8,
}

pub struct FpStarChkTable256 {
    pub b_bits: usize,
    pub m1_u64: [u64; 16],
    pub m1_fe: [Fe256; 16],
    pub m2_fe: [[Fe256; 16]; 16],
    pub entries: Vec<ChkFpEntry256>,
    pub hit_buckets: usize,
    pub skip_rate_table: f64,
}

/// Builds a 100% sound CHK `b`-bit MSB interval-carry table for 256-bit `F_p^*`
/// (`p = secp256k1` prime) with small multipliers `M_j = 3 + 2*j in {3, 5, ..., 33}`.
pub fn build_fp_star_chk_256(b_bits: usize) -> FpStarChkTable256 {
    assert!((4..=16).contains(&b_bits));
    let mut m1_u64 = [0u64; 16];
    let mut m1_fe = [ZERO256; 16];
    for j in 0..16 {
        let m = 3 + 2 * (j as u64);
        m1_u64[j] = m;
        m1_fe[j] = Fe256::from_u64(m);
    }
    let mut m2_fe = [[ZERO256; 16]; 16];
    for j1 in 0..16 {
        for j2 in 0..16 {
            m2_fe[j1][j2] = m1_fe[j1].mul(m1_fe[j2]);
        }
    }

    let n_buckets = 1usize << b_bits;
    let shift = 64 - b_bits;
    let low_mask = if shift == 64 {
        u64::MAX
    } else {
        (1u64 << shift) - 1
    };
    let mut entries = Vec::with_capacity(n_buckets);
    let mut hit_buckets = 0usize;

    for u in 0..n_buckets {
        let j1 = (u >> (b_bits - 4)) & 0xF;
        let x_lo = [0u64, 0, 0, (u as u64) << shift];
        if cmp_u256(&x_lo, &P256) != Ordering::Less {
            entries.push(ChkFpEntry256 {
                hit: false,
                j1: j1 as u8,
                j2: 0,
            });
            continue;
        }
        let x_hi_raw = [
            u64::MAX,
            u64::MAX,
            u64::MAX,
            ((u as u64) << shift) | low_mask,
        ];
        let x_hi = if cmp_u256(&x_hi_raw, &P256_MINUS_1) == Ordering::Greater {
            P256_MINUS_1
        } else {
            x_hi_raw
        };

        let m = m1_u64[j1];
        let (q_lo, r_lo) = mul_small_div_mod_p256(x_lo, m);
        let (q_hi, r_hi) = mul_small_div_mod_p256(x_hi, m);

        // Unambiguous certificate:
        // 1. `q_lo == q_hi`: zero `mod p` wraparound across `[x_lo, x_hi]`, so `[r_lo, r_hi]`
        //    is a single contiguous sub-interval of `[0, p)`.
        // 2. `!r_lo.is_dp_8()`: since `r_lo <= r <= r_hi` and DP is `(r.0[3] >> 56) == 0`,
        //    `r_lo.0[3] >> 56 != 0` guarantees NO point in `[r_lo, r_hi]` is a DP!
        // 3. `r_lo.tag4_msb() == r_hi.tag4_msb()`: every `r in [r_lo, r_hi]` shares next tag `j2`.
        let hit = (q_lo == q_hi) && (!r_lo.is_dp_8()) && (r_lo.tag4_msb() == r_hi.tag4_msb());
        let j2 = if hit { r_lo.tag4_msb() as u8 } else { 0 };
        if hit {
            hit_buckets += 1;
        }
        entries.push(ChkFpEntry256 {
            hit,
            j1: j1 as u8,
            j2,
        });
    }

    FpStarChkTable256 {
        b_bits,
        m1_u64,
        m1_fe,
        m2_fe,
        entries,
        hit_buckets,
        skip_rate_table: (hit_buckets as f64) / (n_buckets as f64),
    }
}

/// Runs plain 1-step 256-bit `F_p^*` walk for exactly `target_steps` steps.
/// Returns `(final_x, muls, dp_count, dp_xor_digest)`.
pub fn run_fp_star_plain_256(
    start_x: Fe256,
    tbl: &FpStarChkTable256,
    target_steps: usize,
) -> (Fe256, u64, u64, u64) {
    let mut x = start_x;
    let mut muls = 0u64;
    let mut dp_count = 0u64;
    let mut dp_digest = 0u64;
    for step_idx in 1..=target_steps {
        let j = x.tag4_msb();
        x = x.mul(tbl.m1_fe[j]);
        muls += 1;
        if x.is_dp_8() {
            dp_count += 1;
            dp_digest ^= x.0[0].wrapping_add(step_idx as u64);
        }
    }
    (x, muls, dp_count, dp_digest)
}

/// Runs CHK 2-step tag-tracing 256-bit `F_p^*` walk for exactly `target_steps` true steps.
/// Returns `(final_x, muls, tag_hits, tag_misses, dp_count, dp_xor_digest)`.
pub fn run_fp_star_chk_256(
    start_x: Fe256,
    tbl: &FpStarChkTable256,
    target_steps: usize,
) -> (Fe256, u64, u64, u64, u64, u64) {
    let mut x = start_x;
    let mut step_idx = 0usize;
    let mut muls = 0u64;
    let mut hits = 0u64;
    let mut misses = 0u64;
    let mut dp_count = 0u64;
    let mut dp_digest = 0u64;
    let b = tbl.b_bits;

    while step_idx < target_steps {
        let u = x.prefix_msb(b);
        let ce = tbl.entries[u];
        if ce.hit && (step_idx + 2 <= target_steps) {
            x = x.mul(tbl.m2_fe[ce.j1 as usize][ce.j2 as usize]);
            muls += 1;
            hits += 1;
            step_idx += 2;
        } else {
            x = x.mul(tbl.m1_fe[ce.j1 as usize]);
            muls += 1;
            misses += 1;
            step_idx += 1;
        }
        if x.is_dp_8() {
            dp_count += 1;
            dp_digest ^= x.0[0].wrapping_add(step_idx as u64);
        }
    }
    (x, muls, hits, misses, dp_count, dp_digest)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fe256_mul_sqr_inv_sqrt_and_div_mod_exactness() {
        let mut rng = SplitMix64::new(0x2026_1222_1111_2222);
        for _ in 0..64 {
            let a = Fe256([
                rng.next_u64() | 1,
                rng.next_u64(),
                rng.next_u64(),
                rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
            ]);
            let b = Fe256([
                rng.next_u64() | 3,
                rng.next_u64(),
                rng.next_u64(),
                rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
            ]);
            assert_eq!(a.mul(a), a.sqr());
            assert_eq!(a.add(b).sub(b), a);
            assert_eq!(a.mul(a.inv()), ONE256);

            let sq = a.sqr();
            let root = sq.sqrt_opt().expect("square must have sqrt");
            assert!(root == a || root == a.neg());

            for &m in &[3u64, 17u64, 33u64, 127u64] {
                let (q, r) = mul_small_div_mod_p256(a.0, m);
                assert!(q < m);
                assert_eq!(r, a.mul(Fe256::from_u64(m)));
            }
        }
        // Check wrap boundary near P256 - 1
        let (q_hi, r_hi) = mul_small_div_mod_p256(P256_MINUS_1, 33);
        assert_eq!(q_hi, 32);
        assert_eq!(
            r_hi,
            Fe256(P256_MINUS_1).mul(Fe256::from_u64(33))
        );
    }

    #[test]
    fn fp_star_256_chk_high_skip_rate_and_exact_trajectory_parity() {
        let tbl = build_fp_star_chk_256(12);
        assert!(
            tbl.skip_rate_table > 0.90,
            "expected > 90% skip rate at b=12, got {}",
            tbl.skip_rate_table
        );
        let mut rng = SplitMix64::new(0x2026_1222_4348_4B41);
        let start = Fe256([
            rng.next_u64() | 5,
            rng.next_u64(),
            rng.next_u64(),
            rng.next_u64() & 0x7FFF_FFFF_FFFF_FFFF,
        ]);
        let (x_plain, muls_plain, dp_plain, dig_plain) = run_fp_star_plain_256(start, &tbl, 32_768);
        let (x_chk, muls_chk, hits, _misses, dp_chk, dig_chk) =
            run_fp_star_chk_256(start, &tbl, 32_768);
        assert_eq!(x_plain, x_chk, "CHK final state diverged from plain 1-step walk");
        assert_eq!(dp_plain, dp_chk, "CHK missed or altered a DP");
        assert_eq!(dig_plain, dig_chk, "CHK DP step indices diverged");
        let emp_skip = (hits as f64) / ((hits + (muls_chk - hits)) as f64);
        assert!(emp_skip > 0.85);
        assert!(muls_chk < 20_000 && muls_plain == 32_768);
    }

    #[test]
    fn ec256_chk_witnesses_100_percent_bucket_ambiguity_and_exact_op_counts() {
        let tables = build_ec_tables_256(0x2026_1222_4348_4B41);
        assert_eq!(tables.unambiguous_buckets_12bit_x, 0);
        assert_eq!(tables.witness_disagreements_12bit_xy, 4096);
        assert_eq!(tables.unambiguous_buckets_12bit_xy, 0);

        for &w in &[8usize, 32usize] {
            for arm in EcArm256::all() {
                let mut walkers = make_walkers_256(0x1234_5678 ^ (w as u64), w);
                let mut scratch = BatchScratch256::new(w);
                let mut c = Counters256::default();
                run_ec_batch_256(arm, &mut walkers, &tables, &mut scratch, &mut c);
                assert_eq!(c.ec_adds, w as u64);
                assert_eq!(c.invs, 1);
                assert_eq!(c.muls, (5 * w - 3) as u64);
                assert_eq!(c.sqrs, w as u64);
                assert_eq!(c.tag_hits, 0);
                assert_eq!(c.useful_steps, w as u64);
            }
        }
    }
}
