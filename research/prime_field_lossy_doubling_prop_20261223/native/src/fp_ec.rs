//! Exact prime-field arithmetic, ordinary prime-order Weierstrass curve operations,
//! Montgomery batch inversion, `ops30` operation accounting, deterministic SplitMix64 PRNG,
//! and the 6 lossy 4-bit coordinate projections for LOSSY-DOUBLING-PROPAGATION-24B-20261223.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub mul: u64,
    pub sqr: u64,
    pub inv: u64,
}

impl OpCounter {
    #[inline]
    pub const fn ops30(self) -> u64 {
        self.mul + self.sqr + 30 * self.inv
    }

    #[inline]
    pub const fn ops10(self) -> u64 {
        self.mul + self.sqr + 10 * self.inv
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Unbiased uniform integer in `0..bound` (`bound > 0`) via Lemire/rejection sampling.
    #[inline]
    pub fn next_bounded(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            let m = (r as u128) * (bound as u128);
            if (m as u64) >= threshold {
                return (m >> 64) as u64;
            }
        }
    }

    /// Unbiased uniform integer in `lo..=hi` (`lo <= hi`).
    #[inline]
    pub fn next_range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        lo + self.next_bounded(hi - lo + 1)
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let len = slice.len();
        for i in (1..len).rev() {
            let j = self.next_bounded((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Draw `count` distinct integers uniformly without replacement from `1..=max_val` (`count <= max_val`).
/// Uses partial Fisher-Yates on a dense vector when `max_val <= 262_144`, and sparse hash-swap otherwise.
pub fn sample_distinct_1_to(max_val: u64, count: usize, rng: &mut SplitMix64) -> Vec<u64> {
    assert!((count as u64) <= max_val);
    if max_val <= 262_144 {
        let mut pool: Vec<u64> = (1..=max_val).collect();
        for i in 0..count {
            let j = i + (rng.next_bounded((pool.len() - i) as u64) as usize);
            pool.swap(i, j);
        }
        pool.truncate(count);
        pool
    } else {
        // Sparse Fisher-Yates via open-addressed power-of-2 displacement table
        let cap = (count * 4).next_power_of_two();
        let mask = cap - 1;
        let mut keys = vec![u64::MAX; cap];
        let mut vals = vec![0u64; cap];

        let get_or_id = |idx: u64, keys: &[u64], vals: &[u64]| -> u64 {
            let mut pos = ((idx.wrapping_mul(0x9E37_79B9_7F4A_7C15)) as usize) & mask;
            loop {
                let k = keys[pos];
                if k == idx {
                    return vals[pos];
                }
                if k == u64::MAX {
                    return idx + 1;
                }
                pos = (pos + 1) & mask;
            }
        };
        let set_map = |idx: u64, val: u64, keys: &mut [u64], vals: &mut [u64]| {
            let mut pos = ((idx.wrapping_mul(0x9E37_79B9_7F4A_7C15)) as usize) & mask;
            loop {
                let k = keys[pos];
                if k == idx || k == u64::MAX {
                    keys[pos] = idx;
                    vals[pos] = val;
                    return;
                }
                pos = (pos + 1) & mask;
            }
        };

        let mut out = Vec::with_capacity(count);
        for i in 0..(count as u64) {
            let j = i + rng.next_bounded(max_val - i);
            let vi = get_or_id(i, &keys, &vals);
            let vj = get_or_id(j, &keys, &vals);
            set_map(j, vi, &mut keys, &mut vals);
            out.push(vj);
        }
        out
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveSpec {
    pub id: &'static str,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub j: u64,
    pub gx: u64,
    pub gy: u64,
    pub rho_dp_bits: u32,
}

pub const CURVES: [CurveSpec; 5] = [
    CurveSpec {
        id: "c16",
        bits: 16,
        p: 65_519,
        a: 65_516,
        b: 134,
        n: 65_551,
        j: 43_095,
        gx: 2,
        gy: 62_715,
        rho_dp_bits: 4,
    },
    CurveSpec {
        id: "c18",
        bits: 18,
        p: 262_139,
        a: 262_136,
        b: 27,
        n: 262_583,
        j: 165_590,
        gx: 1,
        gy: 5,
        rho_dp_bits: 5,
    },
    CurveSpec {
        id: "c20",
        bits: 20,
        p: 1_048_571,
        a: 1_048_568,
        b: 197,
        n: 1_049_479,
        j: 627_359,
        gx: 1,
        gy: 680_886,
        rho_dp_bits: 5,
    },
    CurveSpec {
        id: "c22",
        bits: 22,
        p: 4_194_287,
        a: 4_194_284,
        b: 22,
        n: 4_194_823,
        j: 838_843,
        gx: 2,
        gy: 3_268_611,
        rho_dp_bits: 6,
    },
    CurveSpec {
        id: "c24",
        bits: 24,
        p: 16_777_199,
        a: 16_777_196,
        b: 31,
        n: 16_782_299,
        j: 3_786_696,
        gx: 2,
        gy: 5_412_647,
        rho_dp_bits: 6,
    },
];

pub const PROJECTION_NAMES: [&str; 6] = [
    "x_msb4",
    "x_lsb4",
    "x_plus_y_msb4",
    "xy_msb4",
    "dbl_slope_msb4",
    "legendre_tuple",
];

#[inline]
pub fn fp_add(x: u64, y: u64, p: u64) -> u64 {
    let s = x + y;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(x: u64, y: u64, p: u64) -> u64 {
    if x >= y {
        x - y
    } else {
        p - (y - x)
    }
}

#[inline]
pub fn fp_neg(x: u64, p: u64) -> u64 {
    if x == 0 {
        0
    } else {
        p - x
    }
}

#[inline]
pub fn fp_mul(x: u64, y: u64, p: u64) -> u64 {
    (x * y) % p
}

#[inline]
pub fn fp_sqr(x: u64, p: u64) -> u64 {
    (x * x) % p
}

#[inline]
pub fn fp_mul_c(x: u64, y: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.mul += 1;
    (x * y) % p
}

#[inline]
pub fn fp_sqr_c(x: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.sqr += 1;
    (x * x) % p
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = (acc * base) % p;
        }
        base = (base * base) % p;
        exp >>= 1;
    }
    acc
}

/// Exact modular inverse `x^{-1} mod p` (`x % p != 0`) via extended Euclidean algorithm.
#[inline]
pub fn fp_inv(x: u64, p: u64) -> u64 {
    let mut t: i64 = 0;
    let mut new_t: i64 = 1;
    let mut r: i64 = p as i64;
    let mut new_r: i64 = (x % p) as i64;
    debug_assert!(new_r != 0);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 {
        (t + (p as i64)) as u64
    } else {
        t as u64
    }
}

#[inline]
pub fn fp_inv_c(x: u64, p: u64, ops: &mut OpCounter) -> u64 {
    ops.inv += 1;
    fp_inv(x, p)
}

/// Montgomery batch inversion over `F_p`. Zero entries map to `0`.
/// Charges `3 * (m - 1)` multiplications and `1` inversion for `m >= 1` non-zero entries.
pub fn batch_invert_counted(vals: &[u64], out: &mut [u64], p: u64, ops: &mut OpCounter) {
    assert_eq!(vals.len(), out.len());
    let mut acc = 1u64;
    let mut non_zero = 0usize;
    for (i, &v) in vals.iter().enumerate() {
        out[i] = acc;
        let vm = v % p;
        if vm != 0 {
            if non_zero > 0 {
                ops.mul += 1;
                acc = (acc * vm) % p;
            } else {
                acc = vm;
            }
            non_zero += 1;
        }
    }
    if non_zero == 0 {
        for slot in out.iter_mut() {
            *slot = 0;
        }
        return;
    }
    let mut inv_acc = fp_inv_c(acc, p, ops);
    let mut seen_rev = 0usize;
    for i in (0..vals.len()).rev() {
        let vm = vals[i] % p;
        if vm == 0 {
            out[i] = 0;
        } else {
            seen_rev += 1;
            if seen_rev == non_zero {
                out[i] = inv_acc;
            } else {
                let prefix = out[i];
                out[i] = fp_mul_c(inv_acc, prefix, p, ops);
                inv_acc = fp_mul_c(inv_acc, vm, p, ops);
            }
        }
    }
}

/// Fast binary Jacobi/Legendre bit: returns `1` iff `(v / p) == +1`, else `0` (`0` or `QNR`).
#[inline]
pub fn legendre_bit(mut a: u64, mut n: u64) -> u8 {
    a %= n;
    if a == 0 {
        return 0;
    }
    let mut neg = false;
    while a != 0 {
        let tz = a.trailing_zeros();
        if (tz & 1) != 0 {
            let r = n & 7;
            if r == 3 || r == 5 {
                neg = !neg;
            }
        }
        a >>= tz;
        if a == 1 {
            return u8::from(!neg);
        }
        if (a & 3) == 3 && (n & 3) == 3 {
            neg = !neg;
        }
        let tmp = a;
        a = n % tmp;
        n = tmp;
    }
    0
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct AffinePoint {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl AffinePoint {
    pub const INFINITY: Self = Self {
        x: 0,
        y: 0,
        inf: true,
    };

    #[inline]
    pub const fn new(x: u64, y: u64) -> Self {
        Self { x, y, inf: false }
    }
}

#[inline]
pub fn ec_neg(pt: AffinePoint, p: u64) -> AffinePoint {
    if pt.inf {
        pt
    } else {
        AffinePoint::new(pt.x, fp_neg(pt.y, p))
    }
}

pub fn ec_on_curve(pt: AffinePoint, curve: &CurveSpec) -> bool {
    if pt.inf {
        return true;
    }
    let p = curve.p;
    let lhs = fp_sqr(pt.y, p);
    let x2 = fp_sqr(pt.x, p);
    let x3 = fp_mul(x2, pt.x, p);
    let ax = fp_mul(curve.a, pt.x, p);
    let rhs = fp_add(fp_add(x3, ax, p), curve.b, p);
    lhs == rhs
}

pub fn ec_double(pt: AffinePoint, a: u64, p: u64) -> AffinePoint {
    if pt.inf || pt.y == 0 {
        return AffinePoint::INFINITY;
    }
    let num = fp_add(fp_mul(3, fp_sqr(pt.x, p), p), a, p);
    let den = fp_inv(fp_add(pt.y, pt.y, p), p);
    let lam = fp_mul(num, den, p);
    let x3 = fp_sub(fp_sqr(lam, p), fp_add(pt.x, pt.x, p), p);
    let y3 = fp_sub(fp_mul(lam, fp_sub(pt.x, x3, p), p), pt.y, p);
    AffinePoint::new(x3, y3)
}

pub fn ec_double_c(pt: AffinePoint, a: u64, p: u64, ops: &mut OpCounter) -> AffinePoint {
    if pt.inf || pt.y == 0 {
        return AffinePoint::INFINITY;
    }
    let x2 = fp_sqr_c(pt.x, p, ops);
    let three_x2 = fp_add(fp_add(x2, x2, p), x2, p);
    let num = fp_add(three_x2, a, p);
    let den = fp_inv_c(fp_add(pt.y, pt.y, p), p, ops);
    let lam = fp_mul_c(num, den, p, ops);
    let lam2 = fp_sqr_c(lam, p, ops);
    let x3 = fp_sub(lam2, fp_add(pt.x, pt.x, p), p);
    let y3 = fp_sub(fp_mul_c(lam, fp_sub(pt.x, x3, p), p, ops), pt.y, p);
    AffinePoint::new(x3, y3)
}

pub fn ec_add(p1: AffinePoint, p2: AffinePoint, a: u64, p: u64) -> AffinePoint {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    if p1.x == p2.x {
        if fp_add(p1.y, p2.y, p) == 0 {
            return AffinePoint::INFINITY;
        }
        return ec_double(p1, a, p);
    }
    let num = fp_sub(p2.y, p1.y, p);
    let den = fp_inv(fp_sub(p2.x, p1.x, p), p);
    let lam = fp_mul(num, den, p);
    let x3 = fp_sub(fp_sub(fp_sqr(lam, p), p1.x, p), p2.x, p);
    let y3 = fp_sub(fp_mul(lam, fp_sub(p1.x, x3, p), p), p1.y, p);
    AffinePoint::new(x3, y3)
}

pub fn ec_add_c(p1: AffinePoint, p2: AffinePoint, a: u64, p: u64, ops: &mut OpCounter) -> AffinePoint {
    if p1.inf {
        return p2;
    }
    if p2.inf {
        return p1;
    }
    if p1.x == p2.x {
        if fp_add(p1.y, p2.y, p) == 0 {
            return AffinePoint::INFINITY;
        }
        return ec_double_c(p1, a, p, ops);
    }
    let num = fp_sub(p2.y, p1.y, p);
    let den = fp_inv_c(fp_sub(p2.x, p1.x, p), p, ops);
    let lam = fp_mul_c(num, den, p, ops);
    let x3 = fp_sub(fp_sub(fp_sqr_c(lam, p, ops), p1.x, p), p2.x, p);
    let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
    AffinePoint::new(x3, y3)
}

/// Montgomery-batched pairwise EC additions `lhs[i] + rhs[i]`, handling identity/doubling degeneracies cleanly.
pub fn ec_add_batch_counted(
    lhs: &[AffinePoint],
    rhs: &[AffinePoint],
    out: &mut [AffinePoint],
    a: u64,
    p: u64,
    ops: &mut OpCounter,
) {
    let m = lhs.len();
    assert_eq!(m, rhs.len());
    assert_eq!(m, out.len());
    let mut dens = [0u64; 64];
    let mut invs = [0u64; 64];
    assert!(m <= 64);

    for i in 0..m {
        let p1 = lhs[i];
        let p2 = rhs[i];
        if p1.inf || p2.inf {
            dens[i] = 0;
        } else if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                dens[i] = 0;
            } else {
                dens[i] = fp_add(p1.y, p1.y, p);
            }
        } else {
            dens[i] = fp_sub(p2.x, p1.x, p);
        }
    }
    batch_invert_counted(&dens[..m], &mut invs[..m], p, ops);

    for i in 0..m {
        let p1 = lhs[i];
        let p2 = rhs[i];
        if p1.inf {
            out[i] = p2;
        } else if p2.inf {
            out[i] = p1;
        } else if p1.x == p2.x {
            if fp_add(p1.y, p2.y, p) == 0 {
                out[i] = AffinePoint::INFINITY;
            } else {
                let x2 = fp_sqr_c(p1.x, p, ops);
                let three_x2 = fp_add(fp_add(x2, x2, p), x2, p);
                let num = fp_add(three_x2, a, p);
                let lam = fp_mul_c(num, invs[i], p, ops);
                let lam2 = fp_sqr_c(lam, p, ops);
                let x3 = fp_sub(lam2, fp_add(p1.x, p1.x, p), p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
                out[i] = AffinePoint::new(x3, y3);
            }
        } else {
            let num = fp_sub(p2.y, p1.y, p);
            let lam = fp_mul_c(num, invs[i], p, ops);
            let lam2 = fp_sqr_c(lam, p, ops);
            let x3 = fp_sub(fp_sub(lam2, p1.x, p), p2.x, p);
            let y3 = fp_sub(fp_mul_c(lam, fp_sub(p1.x, x3, p), p, ops), p1.y, p);
            out[i] = AffinePoint::new(x3, y3);
        }
    }
}

pub fn ec_scalar_mul(mut k: u64, mut base: AffinePoint, a: u64, p: u64) -> AffinePoint {
    let mut acc = AffinePoint::INFINITY;
    while k > 0 {
        if (k & 1) != 0 {
            acc = ec_add(acc, base, a, p);
        }
        base = ec_double(base, a, p);
        k >>= 1;
    }
    acc
}

pub fn ec_scalar_mul_c(
    mut k: u64,
    mut base: AffinePoint,
    a: u64,
    p: u64,
    ops: &mut OpCounter,
) -> AffinePoint {
    let mut acc = AffinePoint::INFINITY;
    while k > 0 {
        if (k & 1) != 0 {
            acc = ec_add_c(acc, base, a, p, ops);
        }
        base = ec_double_c(base, a, p, ops);
        k >>= 1;
    }
    acc
}

/// Precomputed `3 x 256` byte-window table for `< 2^24` scalar multiplications `[k]G` in at most 2 additions.
pub struct ByteWindowTable {
    pub win: [[AffinePoint; 256]; 3],
    pub a: u64,
    pub p: u64,
}

impl ByteWindowTable {
    pub fn new(curve: &CurveSpec) -> Self {
        let g = AffinePoint::new(curve.gx, curve.gy);
        let mut win = [[AffinePoint::INFINITY; 256]; 3];
        let mut base = g;
        for slot in &mut win {
            let mut cur = AffinePoint::INFINITY;
            for entry in slot.iter_mut() {
                *entry = cur;
                cur = ec_add(cur, base, curve.a, curve.p);
            }
            for _ in 0..8 {
                base = ec_double(base, curve.a, curve.p);
            }
        }
        Self {
            win,
            a: curve.a,
            p: curve.p,
        }
    }

    #[inline]
    pub fn mul(&self, k: u64) -> AffinePoint {
        debug_assert!(k < (1 << 24));
        let b0 = (k & 0xFF) as usize;
        let b1 = ((k >> 8) & 0xFF) as usize;
        let b2 = ((k >> 16) & 0xFF) as usize;
        let p01 = ec_add(self.win[0][b0], self.win[1][b1], self.a, self.p);
        ec_add(p01, self.win[2][b2], self.a, self.p)
    }
}

/// Fast batch non-counted inversion for Panel 1 point/projection table construction.
pub fn batch_invert_fast(vals: &[u64], out: &mut [u64], p: u64) {
    assert_eq!(vals.len(), out.len());
    let mut acc = 1u64;
    let mut non_zero = 0usize;
    for (i, &v) in vals.iter().enumerate() {
        out[i] = acc;
        let vm = v % p;
        if vm != 0 {
            acc = if non_zero > 0 { (acc * vm) % p } else { vm };
            non_zero += 1;
        }
    }
    if non_zero == 0 {
        for slot in out.iter_mut() {
            *slot = 0;
        }
        return;
    }
    let mut inv_acc = fp_inv(acc, p);
    let mut seen_rev = 0usize;
    for i in (0..vals.len()).rev() {
        let vm = vals[i] % p;
        if vm == 0 {
            out[i] = 0;
        } else {
            seen_rev += 1;
            if seen_rev == non_zero {
                out[i] = inv_acc;
            } else {
                out[i] = (inv_acc * out[i]) % p;
                inv_acc = (inv_acc * vm) % p;
            }
        }
    }
}

/// Batched uncounted point doubling `out[i] = [2] pts[i]` AND returns `inv_2y[i] = (2 y_i)^{-1} mod p`
/// so `dbl_slope_msb4(pts[i])` is obtained simultaneously with zero extra inversions!
pub fn ec_double_batch_with_inv2y(
    pts: &[AffinePoint],
    out_dbl: &mut [AffinePoint],
    out_inv2y: &mut [u64],
    a: u64,
    p: u64,
) {
    let m = pts.len();
    assert_eq!(m, out_dbl.len());
    assert_eq!(m, out_inv2y.len());
    let mut two_ys = vec![0u64; m];
    for i in 0..m {
        if !pts[i].inf && pts[i].y != 0 {
            two_ys[i] = fp_add(pts[i].y, pts[i].y, p);
        }
    }
    batch_invert_fast(&two_ys, out_inv2y, p);
    for i in 0..m {
        let pt = pts[i];
        if pt.inf || pt.y == 0 {
            out_dbl[i] = AffinePoint::INFINITY;
        } else {
            let x2 = (pt.x * pt.x) % p;
            let num = (3 * x2 + a) % p;
            let lam = (num * out_inv2y[i]) % p;
            let x3 = fp_sub((lam * lam) % p, fp_add(pt.x, pt.x, p), p);
            let y3 = fp_sub((lam * fp_sub(pt.x, x3, p)) % p, pt.y, p);
            out_dbl[i] = AffinePoint::new(x3, y3);
        }
    }
}

/// Evaluate all 6 lossy 4-bit projections (`0..15`) on a non-identity curve point `pt` given `inv2y = (2y)^{-1} mod p`:
/// `[x_msb4, x_lsb4, x_plus_y_msb4, xy_msb4, dbl_slope_msb4, legendre_tuple]`.
#[inline]
pub fn eval_projections_with_inv2y(pt: AffinePoint, inv2y: u64, a: u64, p: u64) -> [u8; 6] {
    if pt.inf {
        return [0; 6];
    }
    let x = pt.x;
    let y = pt.y;
    let xpy = fp_add(x, y, p);
    let xy = (x * y) % p;
    let num = (3 * ((x * x) % p) + a) % p;
    let two_y = fp_add(y, y, p);
    let lam = (num * inv2y) % p;
    let leg = (legendre_bit(x, p) << 3)
        | (legendre_bit(y, p) << 2)
        | (legendre_bit(num, p) << 1)
        | legendre_bit(two_y, p);
    [
        ((16 * x) / p) as u8,
        (x & 15) as u8,
        ((16 * xpy) / p) as u8,
        ((16 * xy) / p) as u8,
        ((16 * lam) / p) as u8,
        leg,
    ]
}

#[inline]
pub fn eval_projections(pt: AffinePoint, a: u64, p: u64) -> [u8; 6] {
    if pt.inf || pt.y == 0 {
        return [0; 6];
    }
    let inv2y = fp_inv(fp_add(pt.y, pt.y, p), p);
    eval_projections_with_inv2y(pt, inv2y, a, p)
}

#[inline]
pub fn eval_x_msb4(pt: AffinePoint, p: u64) -> u8 {
    if pt.inf {
        0
    } else {
        ((16 * pt.x) / p) as u8
    }
}
