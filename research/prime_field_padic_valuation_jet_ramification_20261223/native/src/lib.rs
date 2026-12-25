#![forbid(unsafe_code)]

//! Zero-dependency `#![forbid(unsafe_code)]` algebraic, p-adic / Witt-jet / division-fiber,
//! and cold prime-field ECDLP solver library for `PADIC-VALUATION-JET-RAMIFICATION-20261223`:
//! - Panel 1 (`ECDLP-IDEA-436`): Scalar-blind Hensel prime-to-`p` torsion lift `S_hat in E(Z/p^r Z)[N]`,
//!   coordinate-valuation profile `inv_{j,r}(x) = min(r, v_p(x(Q_hat) - x([j] P_hat)))`, `D2` higher-digit
//!   statistics, strict-GGM / single-`F_p`-abscissa simulability gate, and anomalous `#E(F_p) = p` controls.
//! - Panel 2 (`ECDLP-IDEA-004`): Order-`h` (`h in {1, 2, 3, 4}`) Witt / infinitesimal deformation-jet
//!   cocycle audit over `Z / p^{h+1} Z`, comparing unquotiented raw formal-defect jets against
//!   cocycle-quotiented lift-invariant additive jets, calibrated against anomalous and synthetic
//!   `N`-torsion dual-number jet groups.
//! - Panel 3 (`ECDLP-IDEA-160`): Functorial `[p]`-division centered Newton polygons over `Z / p^3 Z`,
//!   `[p]` and `[ell]`-division (`ell in {2, 3, 5, 7}`) distinct-degree `F_p` factorizations vs planted
//!   Lubin-Tate `p`-primary character controls, and cold `12b..20b` ECDLP benchmark comparing
//!   `padic_torsion_valuation_search`, `bsgs_plain`, and `W = 16` Montgomery-batched `cyclefree_pollard_rho`.

/// Deterministic SplitMix64 stream matching frozen `SEEDS.json`.
#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    #[must_use]
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn range_u64(&mut self, lo: u64, hi_exclusive: u64) -> u64 {
        assert!(lo < hi_exclusive, "invalid range");
        let span = hi_exclusive - lo;
        let zone = u64::MAX - (u64::MAX % span);
        for _ in 0..256 {
            let r = self.next_u64();
            if r < zone {
                return lo + (r % span);
            }
        }
        lo + (self.next_u64() % span)
    }
}

/// Counted arithmetic & table cost model (`ops30`).
#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub zmod_limb_ops: u64,
    pub table_ops: u64,
}

impl OpCounter {
    #[must_use]
    pub const fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + 30 * self.fp_inv + self.zmod_limb_ops + self.table_ops
    }
}

// ============================================================================
// Exact Modular Arithmetic (`u64` Prime Field `F_p` and `u128` Ring `Z / p^r Z`)
// ============================================================================

#[must_use]
pub const fn add_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    (s % (m as u128)) as u64
}

#[must_use]
pub const fn sub_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[must_use]
pub const fn mul_mod_u64(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[must_use]
pub fn pow_mod_u64(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = mul_mod_u64(acc, base, m);
        }
        base = mul_mod_u64(base, base, m);
        exp >>= 1;
    }
    acc
}

#[must_use]
pub fn inv_mod_u64(a: u64, p: u64) -> Option<u64> {
    inv_mod_u128(a as u128, p as u128).map(|v| v as u64)
}

/// Exact `(a + b) mod m` for `a, b < m < 2^127`.
#[must_use]
pub const fn add_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

/// Exact `(a - b) mod m` for `a, b < m < 2^127`.
#[must_use]
pub const fn sub_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[must_use]
pub const fn neg_mod_u128(a: u128, m: u128) -> u128 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

/// Exact `(a * b) mod m` for arbitrary `a, b < m < 2^127` with zero 256-bit overflow.
/// Fast-paths `m <= u64::MAX` to a single `u128` multiplication + remainder.
#[must_use]
pub fn mul_mod_u128(a: u128, b: u128, m: u128) -> u128 {
    debug_assert!(m > 0 && m < (1u128 << 127));
    let ar = if a >= m { a % m } else { a };
    let br = if b >= m { b % m } else { b };
    if m <= (u64::MAX as u128) {
        return (ar * br) % m;
    }
    let a0 = ar as u64 as u128;
    let a1 = ar >> 64;
    let b0 = br as u64 as u128;
    let b1 = br >> 64;

    let p00 = a0 * b0;
    let p01 = a0 * b1;
    let p10 = a1 * b0;
    let p11 = a1 * b1;

    let mid = (p00 >> 64) + (p01 as u64 as u128) + (p10 as u64 as u128);
    let lo = (p00 as u64 as u128) | (mid << 64);
    let hi = p11 + (p01 >> 64) + (p10 >> 64) + (mid >> 64);

    let mut rem = hi % m;
    for bit in (0..128).rev() {
        rem = (rem << 1) | ((lo >> bit) & 1);
        if rem >= m {
            rem -= m;
        }
    }
    rem
}

/// Extended Euclidean modular inverse `a^{-1} mod m` (`m >= 2`) with explicit 256-step bound.
#[must_use]
pub fn inv_mod_u128(a: u128, m: u128) -> Option<u128> {
    if m <= 1 {
        return Some(0);
    }
    let a0 = a % m;
    if a0 == 0 {
        return None;
    }
    let mut r0: u128 = m;
    let mut r1: u128 = a0;
    let mut t0_pos = true;
    let mut t0: u128 = 0;
    let mut t1_pos = true;
    let mut t1: u128 = 1;

    for _ in 0..256 {
        if r1 == 0 {
            break;
        }
        let q = r0 / r1;
        let r2 = r0 % r1;
        r0 = r1;
        r1 = r2;

        // Signed step `t2 = t0 - q * t1` reduced modulo `m`.
        let qt1 = mul_mod_u128(q % m, t1 % m, m);
        let t0_mod = if t0_pos {
            t0 % m
        } else {
            neg_mod_u128(t0 % m, m)
        };
        let qt1_mod = if t1_pos {
            qt1
        } else {
            neg_mod_u128(qt1, m)
        };
        let t2_mod = sub_mod_u128(t0_mod, qt1_mod, m);
        t0_pos = t1_pos;
        t0 = t1;
        t1_pos = true;
        t1 = t2_mod;
    }
    if r0 != 1 {
        return None;
    }
    let res = if t0_pos {
        t0 % m
    } else {
        neg_mod_u128(t0 % m, m)
    };
    Some(res)
}

#[must_use]
pub fn pow_u128_exact(p: u64, r: u32) -> u128 {
    let mut acc = 1u128;
    for _ in 0..r {
        acc = acc.checked_mul(p as u128).expect("p^r fits in u128");
    }
    acc
}

/// Truncated `p`-adic valuation `min(r, v_p(val))` for `val in Z / p^r Z`.
#[must_use]
pub fn trunc_vp_u128(mut val: u128, p: u64, r: u32) -> u32 {
    if r == 0 {
        return 0;
    }
    let pr = pow_u128_exact(p, r);
    val %= pr;
    if val == 0 {
        return r;
    }
    let pu = p as u128;
    let mut v = 0u32;
    for _ in 0..r {
        if val.is_multiple_of(pu) {
            val /= pu;
            v += 1;
        } else {
            break;
        }
    }
    v
}

/// Deterministic Miller-Rabin primality test for `u64`.
#[must_use]
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 7] = [2, 3, 5, 7, 11, 13, 17];
    for &q in &SMALL {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (d & 1) == 0 {
            d >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    for &a in &SMALL {
        if a >= n {
            continue;
        }
        let mut x = pow_mod_u64(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod_u64(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks modular square root in `F_p` (`p` odd prime), bounded iterations.
#[must_use]
pub fn sqrt_mod_p(n: u64, p: u64) -> Option<u64> {
    let a = n % p;
    if a == 0 {
        return Some(0);
    }
    if pow_mod_u64(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(pow_mod_u64(a, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (q & 1) == 0 {
            q >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    let mut z = 2u64;
    for cand in 2..p {
        if pow_mod_u64(cand, (p - 1) / 2, p) == p - 1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = pow_mod_u64(z, q, p);
    let mut t = pow_mod_u64(a, q, p);
    let mut r = pow_mod_u64(a, q.div_ceil(2), p);
    for _ in 0..64 {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tt = mul_mod_u64(t, t, p);
        for step in 1..m {
            if tt == 1 {
                i = step;
                break;
            }
            tt = mul_mod_u64(tt, tt, p);
            i = step + 1;
        }
        if i >= m {
            return None;
        }
        let b = pow_mod_u64(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod_u64(b, b, p);
        t = mul_mod_u64(t, c, p);
        r = mul_mod_u64(r, b, p);
    }
    None
}

// ============================================================================
// Short Weierstrass Elliptic Curve over `F_p` (Counted Affine + Batched Rho)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FpPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

impl FpCurve {
    #[must_use]
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Infinity => true,
            FpPoint::Affine { x, y } => {
                let lhs = mul_mod_u64(y, y, self.p);
                let x2 = mul_mod_u64(x, x, self.p);
                let x3 = mul_mod_u64(x2, x, self.p);
                let ax = mul_mod_u64(self.a, x, self.p);
                let rhs = add_mod_u64(add_mod_u64(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[must_use]
    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Infinity => FpPoint::Infinity,
            FpPoint::Affine { x, y } => FpPoint::Affine {
                x,
                y: if y == 0 { 0 } else { self.p - y },
            },
        }
    }

    #[must_use]
    pub fn add(&self, p1: FpPoint, p2: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let (x1, y1) = match p1 {
            FpPoint::Infinity => return p2,
            FpPoint::Affine { x, y } => (x, y),
        };
        let (x2, y2) = match p2 {
            FpPoint::Infinity => return p1,
            FpPoint::Affine { x, y } => (x, y),
        };
        let p = self.p;
        let lam = if x1 == x2 {
            if add_mod_u64(y1, y2, p) == 0 {
                return FpPoint::Infinity;
            }
            ops.fp_sqr += 1;
            ops.fp_mul += 1;
            ops.fp_inv += 1;
            let x1_sq = mul_mod_u64(x1, x1, p);
            let num = add_mod_u64(
                add_mod_u64(x1_sq, add_mod_u64(x1_sq, x1_sq, p), p),
                self.a,
                p,
            );
            let den = inv_mod_u64(add_mod_u64(y1, y1, p), p).expect("2*y1 invertible");
            mul_mod_u64(num, den, p)
        } else {
            ops.fp_mul += 1;
            ops.fp_inv += 1;
            let num = sub_mod_u64(y2, y1, p);
            let den = inv_mod_u64(sub_mod_u64(x2, x1, p), p).expect("x2-x1 invertible");
            mul_mod_u64(num, den, p)
        };
        ops.fp_sqr += 1;
        ops.fp_mul += 1;
        let x3 = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
        let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, x3, p), p), y1, p);
        FpPoint::Affine { x: x3, y: y3 }
    }

    #[must_use]
    pub fn smul(&self, mut k: u64, pt: FpPoint, ops: &mut OpCounter) -> FpPoint {
        let mut acc = FpPoint::Infinity;
        let mut base = pt;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }
}

#[must_use]
fn isqrt_u64(n: u64) -> u64 {
    (n as f64).sqrt().floor() as u64
}

/// Certify if `(p, a, b)` (`p >= 11`, `j not in {0, 1728}`) has ordinary prime group order `N != p`,
/// returning `(FpCurve, generator P)`.
#[must_use]
pub fn certify_ordinary_prime_order_curve(
    p: u64,
    a: u64,
    b: u64,
) -> Option<(FpCurve, FpPoint)> {
    if a == 0 || b == 0 {
        return None; // exclude j = 1728 (a=0) and j = 0 (b=0)
    }
    let a3 = mul_mod_u64(mul_mod_u64(a, a, p), a, p);
    let b2 = mul_mod_u64(b, b, p);
    let disc = add_mod_u64(mul_mod_u64(4, a3, p), mul_mod_u64(27 % p, b2, p), p);
    if disc == 0 {
        return None;
    }

    let mut dummy = OpCounter::default();
    let mut gen_opt = None;
    for x in 1..p.min(128) {
        let x2 = mul_mod_u64(x, x, p);
        let rhs = add_mod_u64(add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p), b, p);
        if rhs == 0 {
            return None; // 2-torsion point => even curve order!
        }
        if let Some(y) = sqrt_mod_p(rhs, p) {
            gen_opt = Some(FpPoint::Affine {
                x,
                y: y.min(p - y),
            });
            break;
        }
    }
    let gen = gen_opt?;
    let probe_curve = FpCurve {
        p,
        a,
        b,
        order: 0,
    };

    if p < 2048 {
        let mut count = 1u64;
        for x in 0..p {
            let x2 = mul_mod_u64(x, x, p);
            let rhs =
                add_mod_u64(add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p), b, p);
            if rhs == 0 {
                return None;
            }
            if pow_mod_u64(rhs, (p - 1) / 2, p) == 1 {
                count += 2;
            }
        }
        if count != p && is_prime_u64(count) && probe_curve.smul(count, gen, &mut dummy) == FpPoint::Infinity
        {
            return Some((
                FpCurve {
                    p,
                    a,
                    b,
                    order: count,
                },
                gen,
            ));
        }
        return None;
    }

    // For p >= 2048: Hasse interval [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)].
    // Since p >= 2048 > 37, 2*(p + 1 - 2*sqrt(p)) > p + 1 + 2*sqrt(p), so if [N] gen == O
    // for a prime N in the Hasse interval (with gen != O), #E(F_p) == N uniquely!
    let bound = 2 * (isqrt_u64(p) + 1);
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = isqrt_u64(width) + 1;

    // Baby steps: j * gen for j in 0..m
    let mut babies = Vec::with_capacity(m as usize);
    let mut cur = FpPoint::Infinity;
    for j in 0..m {
        babies.push((cur, j));
        cur = probe_curve.add(cur, gen, &mut dummy);
    }
    let step = cur; // [m] gen
    let mut giant = probe_curve.smul(lo, gen, &mut dummy);

    let max_i = (width / m) + 2;
    let mut candidate_n = None;
    for i in 0..max_i {
        let target = probe_curve.neg(giant);
        for &(bpt, j) in &babies {
            if bpt == target {
                let ord_cand = lo + i * m + j;
                if ord_cand >= lo && ord_cand <= hi {
                    candidate_n = Some(ord_cand);
                    break;
                }
            }
        }
        if candidate_n.is_some() {
            break;
        }
        giant = probe_curve.add(giant, step, &mut dummy);
    }

    let n = candidate_n?;
    if n != p && is_prime_u64(n) && probe_curve.smul(n, gen, &mut dummy) == FpPoint::Infinity {
        Some((
            FpCurve {
                p,
                a,
                b,
                order: n,
            },
            gen,
        ))
    } else {
        None
    }
}

/// Deterministically sample `count` ordinary prime-order curves at bit size `bits`.
#[must_use]
pub fn sample_ordinary_curves(
    bits: u32,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<(FpCurve, FpPoint)> {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut out = Vec::with_capacity(count);
    for _trial in 0..50_000 {
        if out.len() >= count {
            break;
        }
        let mut p = rng.range_u64(lo.max(11), hi) | 1;
        for _ in 0..512 {
            if p <= hi && is_prime_u64(p) {
                break;
            }
            p += 2;
            if p > hi {
                p = (lo.max(11)) | 1;
            }
        }
        if !is_prime_u64(p) {
            continue;
        }
        let a = rng.range_u64(1, p);
        let b = rng.range_u64(1, p);
        if let Some((curve, gen)) = certify_ordinary_prime_order_curve(p, a, b) {
            let dup = out
                .iter()
                .any(|(c, _): &(FpCurve, FpPoint)| c.p == curve.p && c.a == curve.a && c.b == curve.b);
            if !dup {
                out.push((curve, gen));
            }
        }
    }
    assert_eq!(out.len(), count, "failed to sample {count} ordinary curves at {bits}b");
    out
}

/// Deterministic `24`-curve anomalous (`#E(F_p) = p`) calibration suite across `10b..20b`
/// using class-number-1 CM discriminants `D in {8, 11, 19, 43, 67, 163}` (`j not in {0, 1728}`).
#[must_use]
pub fn build_anomalous_control_curves() -> Vec<(u32, FpCurve, FpPoint)> {
    const CM_TABLE: [(u64, i128); 6] = [
        (8, 8000),
        (11, -32_768),
        (19, -884_736),
        (43, -884_736_000),
        (67, -147_197_952_000),
        (163, -262_537_412_640_768_000),
    ];
    let mut out = Vec::with_capacity(24);
    let mut dummy = OpCounter::default();
    for &bits in &[10u32, 12, 14, 16, 18, 20] {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        let mut found_rung = 0usize;
        for &(d, j_int) in &CM_TABLE {
            if found_rung >= 4 {
                break;
            }
            let mut v = 1u64;
            for _ in 0..4096 {
                let p_opt = if d == 8 {
                    let cand = 1u64.saturating_add(2u64.saturating_mul(v.saturating_mul(v)));
                    if cand > hi {
                        break;
                    }
                    Some(cand)
                } else {
                    let num = 1u128 + (d as u128) * (v as u128) * (v as u128);
                    if num > 4 * (hi as u128) {
                        break;
                    }
                    if (v & 1) == 1 && num.is_multiple_of(4) {
                        Some((num / 4) as u64)
                    } else {
                        None
                    }
                };
                v += if d == 8 { 1 } else { 2 };
                let Some(p) = p_opt else { continue };
                if p < lo || p > hi || !is_prime_u64(p) {
                    continue;
                }
                if out.iter().any(|(_, c, _): &(u32, FpCurve, FpPoint)| c.p == p) {
                    continue;
                }
                let jm = j_int.rem_euclid(p as i128) as u64;
                let denom = sub_mod_u64(1728 % p, jm, p);
                let Some(denom_inv) = inv_mod_u64(denom, p) else {
                    continue;
                };
                let k = mul_mod_u64(jm, denom_inv, p);
                let mut nonres = 2u64;
                for g in 2..p {
                    if pow_mod_u64(g, (p - 1) / 2, p) == p - 1 {
                        nonres = g;
                        break;
                    }
                }
                for &tw in &[1u64, nonres] {
                    let tw2 = mul_mod_u64(tw, tw, p);
                    let tw3 = mul_mod_u64(tw2, tw, p);
                    let a = mul_mod_u64(mul_mod_u64(3 % p, k, p), tw2, p);
                    let b = mul_mod_u64(mul_mod_u64(2 % p, k, p), tw3, p);
                    if a == 0 || b == 0 {
                        continue;
                    }
                    let cand_curve = FpCurve { p, a, b, order: p };
                    let mut pt_opt = None;
                    for x in 1..p.min(128) {
                        let x2 = mul_mod_u64(x, x, p);
                        let rhs = add_mod_u64(
                            add_mod_u64(mul_mod_u64(x2, x, p), mul_mod_u64(a, x, p), p),
                            b,
                            p,
                        );
                        if rhs != 0 {
                            if let Some(y) = sqrt_mod_p(rhs, p) {
                                pt_opt = Some(FpPoint::Affine { x, y });
                                break;
                            }
                        }
                    }
                    if let Some(pt) = pt_opt {
                        if cand_curve.smul(p, pt, &mut dummy) == FpPoint::Infinity {
                            out.push((bits, cand_curve, pt));
                            found_rung += 1;
                            break;
                        }
                    }
                }
                if found_rung >= 4 {
                    break;
                }
            }
        }
        // Deterministic direct point-count completion at small bit rungs (e.g. 4th distinct 10b prime).
        if found_rung < 4 && hi < 2048 {
            let mut p = lo | 1;
            while p <= hi && found_rung < 4 {
                if is_prime_u64(p)
                    && !out.iter().any(|(_, c, _): &(u32, FpCurve, FpPoint)| c.p == p)
                {
                    let a = 1u64;
                    for b in 1..p {
                        let b2 = mul_mod_u64(b, b, p);
                        if add_mod_u64(4 % p, mul_mod_u64(27 % p, b2, p), p) == 0 {
                            continue;
                        }
                        let mut cnt = 1u64;
                        let mut has_2tors = false;
                        let mut first_pt = None;
                        for x in 0..p {
                            let x2 = mul_mod_u64(x, x, p);
                            let rhs = add_mod_u64(
                                add_mod_u64(mul_mod_u64(x2, x, p), x, p),
                                b,
                                p,
                            );
                            if rhs == 0 {
                                has_2tors = true;
                                break;
                            }
                            if pow_mod_u64(rhs, (p - 1) / 2, p) == 1 {
                                cnt += 2;
                                if first_pt.is_none() && x > 0 {
                                    if let Some(y) = sqrt_mod_p(rhs, p) {
                                        first_pt = Some(FpPoint::Affine { x, y });
                                    }
                                }
                            }
                        }
                        if !has_2tors && cnt == p {
                            if let Some(pt) = first_pt {
                                let c = FpCurve { p, a, b, order: p };
                                if c.smul(p, pt, &mut dummy) == FpPoint::Infinity {
                                    out.push((bits, c, pt));
                                    found_rung += 1;
                                    break;
                                }
                            }
                        }
                    }
                }
                p += 2;
            }
        }
        assert_eq!(found_rung, 4, "expected 4 anomalous curves at {bits}b");
    }
    out
}

// ============================================================================
// Complete Homogeneous Projective Curve Arithmetic over `Z / p^r Z`
// (Renes-Costello-Batina 2016 Algorithm 1 + Scalar-Blind Hensel Torsion Lift)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct ZModPrPoint {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

#[derive(Clone, Copy, Debug)]
pub struct ZModPrCurve {
    pub p: u64,
    pub r: u32,
    pub modulus: u128,
    pub a: u128,
    pub b: u128,
    pub b3: u128,
    pub a_sq: u128,
    pub limb_weight: u64,
}

impl ZModPrCurve {
    #[must_use]
    pub fn new(p: u64, r: u32, a_mod: u128, b_mod: u128) -> Self {
        let modulus = pow_u128_exact(p, r);
        let a = a_mod % modulus;
        let b = b_mod % modulus;
        let b3 = mul_mod_u128(3 % modulus, b, modulus);
        let a_sq = mul_mod_u128(a, a, modulus);
        Self {
            p,
            r,
            modulus,
            a,
            b,
            b3,
            a_sq,
            limb_weight: r.max(1) as u64,
        }
    }

    #[must_use]
    pub const fn infinity(&self) -> ZModPrPoint {
        ZModPrPoint { x: 0, y: 1, z: 0 }
    }

    #[must_use]
    pub const fn neg(&self, pt: ZModPrPoint) -> ZModPrPoint {
        ZModPrPoint {
            x: pt.x,
            y: neg_mod_u128(pt.y, self.modulus),
            z: pt.z,
        }
    }

    /// Check `[X : Y : Z] == [0 : 1 : 0] mod p^r` (`X == 0 mod p^r`, `Z == 0 mod p^r`, `Y` unit mod `p`).
    #[must_use]
    pub fn is_infinity(&self, pt: ZModPrPoint) -> bool {
        pt.x.is_multiple_of(self.modulus)
            && pt.z.is_multiple_of(self.modulus)
            && !pt.y.is_multiple_of(self.p as u128)
    }

    /// Projective equality `[X1 : Y1 : Z1] == [X2 : Y2 : Z2]` in `P^2(Z / p^r Z)`.
    #[must_use]
    pub fn eq_projective(&self, p1: ZModPrPoint, p2: ZModPrPoint) -> bool {
        let m = self.modulus;
        let c12 = sub_mod_u128(mul_mod_u128(p1.x, p2.y, m), mul_mod_u128(p1.y, p2.x, m), m);
        let c13 = sub_mod_u128(mul_mod_u128(p1.x, p2.z, m), mul_mod_u128(p1.z, p2.x, m), m);
        let c23 = sub_mod_u128(mul_mod_u128(p1.y, p2.z, m), mul_mod_u128(p1.z, p2.y, m), m);
        c12 == 0 && c13 == 0 && c23 == 0
    }

    /// Complete, exception-free Renes-Costello-Batina (2016) projective addition over `Z / p^r Z`.
    #[must_use]
    pub fn add(&self, p1: ZModPrPoint, p2: ZModPrPoint, ops: &mut OpCounter) -> ZModPrPoint {
        let m = self.modulus;
        ops.zmod_limb_ops += 14 * self.limb_weight;
        let x1x2 = mul_mod_u128(p1.x, p2.x, m);
        let y1y2 = mul_mod_u128(p1.y, p2.y, m);
        let z1z2 = mul_mod_u128(p1.z, p2.z, m);

        let xy = sub_mod_u128(
            mul_mod_u128(
                add_mod_u128(p1.x, p1.y, m),
                add_mod_u128(p2.x, p2.y, m),
                m,
            ),
            add_mod_u128(x1x2, y1y2, m),
            m,
        );
        let xz = sub_mod_u128(
            mul_mod_u128(
                add_mod_u128(p1.x, p1.z, m),
                add_mod_u128(p2.x, p2.z, m),
                m,
            ),
            add_mod_u128(x1x2, z1z2, m),
            m,
        );
        let yz = sub_mod_u128(
            mul_mod_u128(
                add_mod_u128(p1.y, p1.z, m),
                add_mod_u128(p2.y, p2.z, m),
                m,
            ),
            add_mod_u128(y1y2, z1z2, m),
            m,
        );

        let u = add_mod_u128(mul_mod_u128(self.a, xz, m), mul_mod_u128(self.b3, z1z2, m), m);
        let yp = add_mod_u128(y1y2, u, m);
        let ym = sub_mod_u128(y1y2, u, m);
        let v = sub_mod_u128(
            add_mod_u128(mul_mod_u128(self.a, x1x2, m), mul_mod_u128(self.b3, xz, m), m),
            mul_mod_u128(self.a_sq, z1z2, m),
            m,
        );
        let x1x2_3 = add_mod_u128(x1x2, add_mod_u128(x1x2, x1x2, m), m);
        let w = add_mod_u128(x1x2_3, mul_mod_u128(self.a, z1z2, m), m);

        let x3 = sub_mod_u128(mul_mod_u128(xy, ym, m), mul_mod_u128(yz, v, m), m);
        let y3 = add_mod_u128(mul_mod_u128(ym, yp, m), mul_mod_u128(w, v, m), m);
        let z3 = add_mod_u128(mul_mod_u128(yz, yp, m), mul_mod_u128(xy, w, m), m);

        let pu = self.p as u128;
        debug_assert!(
            !(x3.is_multiple_of(pu) && y3.is_multiple_of(pu) && z3.is_multiple_of(pu)),
            "RCB primitive point invariant violated"
        );
        ZModPrPoint {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    #[must_use]
    pub fn smul(&self, mut k: u128, pt: ZModPrPoint, ops: &mut OpCounter) -> ZModPrPoint {
        let mut acc = self.infinity();
        let mut base = pt;
        for _ in 0..128 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, base, ops);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base, ops);
            }
        }
        acc
    }

    /// Affine `x`-coordinate `X * Z^{-1} mod p^r` for points outside the formal kernel `E_1`.
    #[must_use]
    pub fn affine_x(&self, pt: ZModPrPoint, ops: &mut OpCounter) -> Option<u128> {
        ops.zmod_limb_ops += 30 * self.limb_weight;
        let z_inv = inv_mod_u128(pt.z, self.modulus)?;
        ops.zmod_limb_ops += self.limb_weight;
        Some(mul_mod_u128(pt.x, z_inv, self.modulus))
    }

    /// Hensel lift `S = (x0, y0) in E(F_p)` with prescribed `x_lift = x0 + p * delta_x mod p^r`.
    #[must_use]
    pub fn hensel_point_lift(
        &self,
        x0: u64,
        y0: u64,
        delta_x: u128,
        ops: &mut OpCounter,
    ) -> ZModPrPoint {
        let m = self.modulus;
        let pu = self.p as u128;
        let xl = add_mod_u128(x0 as u128, mul_mod_u128(pu % m, delta_x % m, m), m);
        let xl2 = mul_mod_u128(xl, xl, m);
        let xl3 = mul_mod_u128(xl2, xl, m);
        let rhs = add_mod_u128(add_mod_u128(xl3, mul_mod_u128(self.a, xl, m), m), self.b, m);

        let mut yl = (y0 as u128) % m;
        // Quadratic Hensel convergence in <= 4 Newton steps up to r = 6 <= 16.
        for _ in 0..5 {
            if self.r <= 1 {
                break;
            }
            ops.zmod_limb_ops += 33 * self.limb_weight;
            let yl2 = mul_mod_u128(yl, yl, m);
            let diff = sub_mod_u128(yl2, rhs, m);
            if diff == 0 {
                break;
            }
            let two_y = add_mod_u128(yl, yl, m);
            let inv_2y = inv_mod_u128(two_y, m).expect("2*y0 unit mod p^r");
            let step = mul_mod_u128(diff, inv_2y, m);
            yl = sub_mod_u128(yl, step, m);
        }
        ZModPrPoint {
            x: xl,
            y: yl,
            z: 1 % m,
        }
    }

    /// Unique scalar-blind Hensel prime-to-`p` torsion lift `S_hat in E(Z / p^r Z)[N]`:
    /// `S_hat = S_0 - [N^{-1} mod p^{r-1}]([N] S_0)`.
    #[must_use]
    pub fn canonical_prime_to_p_torsion_lift(
        &self,
        pt: FpPoint,
        n_order: u64,
        delta_x: u128,
        ops: &mut OpCounter,
    ) -> ZModPrPoint {
        let (x0, y0) = match pt {
            FpPoint::Infinity => return self.infinity(),
            FpPoint::Affine { x, y } => (x, y),
        };
        let s0 = self.hensel_point_lift(x0, y0, delta_x, ops);
        if self.r <= 1 {
            return s0;
        }
        let d_err = self.smul(n_order as u128, s0, ops);
        let pr_minus_1 = pow_u128_exact(self.p, self.r - 1);
        let n_inv = inv_mod_u128(n_order as u128, pr_minus_1)
            .expect("gcd(N, p) = 1 guarantees N invertible mod p^{r-1}");
        let corr = self.smul(n_inv, d_err, ops);
        self.add(s0, self.neg(corr), ops)
    }

    /// Exact formal-group additive parameter `(1/p) * (-X / Y mod p^r) in Z / p^{r-1} Z`
    /// for a formal-kernel point `T in E_1(Z / p^r Z)`.
    #[must_use]
    pub fn formal_kernel_jet(&self, pt: ZModPrPoint, ops: &mut OpCounter) -> u128 {
        if self.r <= 1 {
            return 0;
        }
        let m = self.modulus;
        let pu = self.p as u128;
        debug_assert_eq!(pt.x % pu, 0, "point X must lie in p Z / p^r Z");
        debug_assert_eq!(pt.z % pu, 0, "point Z must lie in p Z / p^r Z");
        ops.zmod_limb_ops += 31 * self.limb_weight;
        let y_inv = inv_mod_u128(pt.y, m).expect("Y is a unit mod p^r in E_1");
        let neg_x = neg_mod_u128(pt.x % m, m);
        let z_param = mul_mod_u128(neg_x, y_inv, m);
        debug_assert_eq!(z_param % pu, 0);
        z_param / pu
    }
}

/// Anomalous `#E(F_p) = p` Smart / Satoh-Araki / Semaev `1`-query discrete logarithm extractor.
#[must_use]
pub fn solve_anomalous_1query(
    curve: &FpCurve,
    p_gen: FpPoint,
    q_target: FpPoint,
) -> Option<u64> {
    let p = curve.p;
    assert_eq!(curve.order, p);
    let mut ops = OpCounter::default();
    // Try up to 8 deterministic non-canonical curve lifts `(a + u*p, b)` mod p^2 until psi_1(P) != 0.
    for u in 0..8u128 {
        let a_lift = (curve.a as u128) + u * (p as u128);
        let b_lift = curve.b as u128;
        let lifted = ZModPrCurve::new(p, 2, a_lift, b_lift);
        let (px, py) = match p_gen {
            FpPoint::Infinity => return None,
            FpPoint::Affine { x, y } => (x, y),
        };
        let (qx, qy) = match q_target {
            FpPoint::Infinity => return Some(0),
            FpPoint::Affine { x, y } => (x, y),
        };
        let p_tilde = lifted.hensel_point_lift(px, py, 0, &mut ops);
        let q_tilde = lifted.hensel_point_lift(qx, qy, 0, &mut ops);
        let p_p = lifted.smul(p as u128, p_tilde, &mut ops);
        let psi_p = (lifted.formal_kernel_jet(p_p, &mut ops) % (p as u128)) as u64;
        if psi_p == 0 {
            continue;
        }
        let p_q = lifted.smul(p as u128, q_tilde, &mut ops);
        let psi_q = (lifted.formal_kernel_jet(p_q, &mut ops) % (p as u128)) as u64;
        let psi_p_inv = inv_mod_u64(psi_p, p)?;
        return Some(mul_mod_u64(psi_q, psi_p_inv, p));
    }
    None
}

// ============================================================================
// Polynomials over `Z / p^r Z` and `F_p`, Division Polynomials, Newton Polygons & DDF
// ============================================================================

#[must_use]
fn poly_trim(mut a: Vec<u128>, m: u128) -> Vec<u128> {
    for c in &mut a {
        *c %= m;
    }
    while a.len() > 1 && a.last().copied() == Some(0) {
        a.pop();
    }
    if a.is_empty() {
        vec![0]
    } else {
        a
    }
}

#[must_use]
pub fn poly_sub_mod(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for (i, slot) in out.iter_mut().enumerate() {
        let av = a.get(i).copied().unwrap_or(0);
        let bv = b.get(i).copied().unwrap_or(0);
        *slot = sub_mod_u128(av, bv, m);
    }
    poly_trim(out, m)
}

#[must_use]
fn poly_mul_mod(a: &[u128], b: &[u128], m: u128) -> Vec<u128> {
    if a.is_empty() || b.is_empty() {
        return vec![0];
    }
    let mut out = vec![0u128; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = add_mod_u128(out[i + j], mul_mod_u128(ai, bj, m), m);
        }
    }
    poly_trim(out, m)
}

#[must_use]
pub fn poly_scale_mod(c: u128, a: &[u128], m: u128) -> Vec<u128> {
    let out: Vec<u128> = a.iter().map(|&x| mul_mod_u128(c % m, x, m)).collect();
    poly_trim(out, m)
}

/// Compute `(phi_k(X), psi_k^2(X))` over `Z / m Z` for `k >= 2` on `Y^2 = X^3 + a X + b`.
#[must_use]
pub fn division_numerator_denominator(
    k_target: usize,
    a_coeff: u128,
    b_coeff: u128,
    m: u128,
) -> (Vec<u128>, Vec<u128>) {
    assert!(k_target >= 2);
    let a = a_coeff % m;
    let b = b_coeff % m;
    let f = vec![b, a, 0, 1 % m];
    let f4 = poly_scale_mod(4 % m, &f, m);
    let f16_sq = poly_mul_mod(&f4, &f4, m);

    let max_idx = k_target + 2;
    let mut psi = vec![vec![0u128]; max_idx + 1];
    psi[1] = vec![1 % m];
    psi[2] = vec![1 % m];
    if max_idx >= 3 {
        let neg_a2 = neg_mod_u128(mul_mod_u128(a, a, m), m);
        psi[3] = poly_trim(
            vec![
                neg_a2,
                mul_mod_u128(12 % m, b, m),
                mul_mod_u128(6 % m, a, m),
                0,
                3 % m,
            ],
            m,
        );
    }
    if max_idx >= 4 {
        let a2 = mul_mod_u128(a, a, m);
        let a3 = mul_mod_u128(a2, a, m);
        let b2 = mul_mod_u128(b, b, m);
        let c0 = neg_mod_u128(
            add_mod_u128(mul_mod_u128(2 % m, a3, m), mul_mod_u128(16 % m, b2, m), m),
            m,
        );
        let c1 = neg_mod_u128(mul_mod_u128(8 % m, mul_mod_u128(a, b, m), m), m);
        let c2 = neg_mod_u128(mul_mod_u128(10 % m, a2, m), m);
        psi[4] = poly_trim(
            vec![
                c0,
                c1,
                c2,
                mul_mod_u128(40 % m, b, m),
                mul_mod_u128(10 % m, a, m),
                0,
                2 % m,
            ],
            m,
        );
    }
    for idx in 5..=max_idx {
        let k = idx / 2;
        if idx % 2 == 1 {
            let pk2 = poly_mul_mod(&psi[k], &psi[k], m);
            let pk3 = poly_mul_mod(&pk2, &psi[k], m);
            let t1 = poly_mul_mod(&psi[k + 2], &pk3, m);

            let pkp1_2 = poly_mul_mod(&psi[k + 1], &psi[k + 1], m);
            let pkp1_3 = poly_mul_mod(&pkp1_2, &psi[k + 1], m);
            let t2 = poly_mul_mod(&psi[k - 1], &pkp1_3, m);

            psi[idx] = if k.is_multiple_of(2) {
                poly_sub_mod(&poly_mul_mod(&f16_sq, &t1, m), &t2, m)
            } else {
                poly_sub_mod(&t1, &poly_mul_mod(&f16_sq, &t2, m), m)
            };
        } else {
            let pkm1_2 = poly_mul_mod(&psi[k - 1], &psi[k - 1], m);
            let t1 = poly_mul_mod(&psi[k + 2], &pkm1_2, m);
            let pkp1_2 = poly_mul_mod(&psi[k + 1], &psi[k + 1], m);
            let t2 = poly_mul_mod(&psi[k - 2], &pkp1_2, m);
            psi[idx] = poly_mul_mod(&psi[k], &poly_sub_mod(&t1, &t2, m), m);
        }
    }

    let x_poly = vec![0u128, 1 % m];
    if k_target % 2 == 1 {
        let psi_sq = poly_mul_mod(&psi[k_target], &psi[k_target], m);
        let cross = poly_mul_mod(&f4, &poly_mul_mod(&psi[k_target + 1], &psi[k_target - 1], m), m);
        let phi = poly_sub_mod(&poly_mul_mod(&x_poly, &psi_sq, m), &cross, m);
        (phi, psi_sq)
    } else {
        let psi_sq = poly_mul_mod(&f4, &poly_mul_mod(&psi[k_target], &psi[k_target], m), m);
        let cross = poly_mul_mod(&psi[k_target + 1], &psi[k_target - 1], m);
        let phi = poly_sub_mod(&poly_mul_mod(&x_poly, &psi_sq, m), &cross, m);
        (phi, psi_sq)
    }
}

/// Taylor shift `F(x_center + U) mod m` via Horner's triangle.
#[must_use]
pub fn taylor_shift_mod(poly: &[u128], x_center: u128, m: u128) -> Vec<u128> {
    let mut g = poly.to_vec();
    let n = g.len();
    if n <= 1 {
        return g;
    }
    let xc = x_center % m;
    for i in (0..(n - 1)).rev() {
        for j in i..(n - 1) {
            let prod = mul_mod_u128(xc, g[j + 1], m);
            g[j] = add_mod_u128(g[j], prod, m);
        }
    }
    g
}

/// Lower convex hull (Newton polygon vertices `(deg_idx, v_p)`) for indices `i >= 1` with `v_p < r`.
#[must_use]
pub fn centered_newton_polygon_vertices(
    shifted_poly: &[u128],
    p: u64,
    r: u32,
) -> Vec<(usize, u32)> {
    let mut hull: Vec<(usize, u32)> = Vec::new();
    for (idx, &coeff) in shifted_poly.iter().enumerate().skip(1) {
        let vp = trunc_vp_u128(coeff, p, r);
        if vp >= r {
            continue;
        }
        while hull.len() >= 2 {
            let (x1, y1) = hull[hull.len() - 2];
            let (x2, y2) = hull[hull.len() - 1];
            let lhs = (y2 as i64 - y1 as i64) * (idx as i64 - x2 as i64);
            let rhs = (vp as i64 - y2 as i64) * (x2 as i64 - x1 as i64);
            if lhs >= rhs {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push((idx, vp));
    }
    hull
}

// ---------- `F_p[X]` Distinct-Degree Factorization (DDF) ----------

#[must_use]
fn fp_poly_trim(mut a: Vec<u64>, p: u64) -> Vec<u64> {
    for c in &mut a {
        *c %= p;
    }
    while a.len() > 1 && a.last().copied() == Some(0) {
        a.pop();
    }
    if a.is_empty() {
        vec![0]
    } else {
        a
    }
}

#[must_use]
fn fp_poly_make_monic(mut a: Vec<u64>, p: u64) -> Vec<u64> {
    a = fp_poly_trim(a, p);
    let lc = *a.last().unwrap_or(&0);
    if lc <= 1 {
        return a;
    }
    let inv_lc = inv_mod_u64(lc, p).expect("lc invertible in F_p");
    for c in &mut a {
        *c = mul_mod_u64(*c, inv_lc, p);
    }
    a
}

#[must_use]
fn fp_poly_div_rem(num: &[u64], den: &[u64], p: u64) -> (Vec<u64>, Vec<u64>) {
    let mut rem = fp_poly_trim(num.to_vec(), p);
    let d = fp_poly_trim(den.to_vec(), p);
    let deg_d = d.len() - 1;
    assert!(d[deg_d] != 0, "division by zero polynomial");
    if rem.len() < d.len() || (rem.len() == 1 && rem[0] == 0) {
        return (vec![0], rem);
    }
    let inv_lc = inv_mod_u64(d[deg_d], p).expect("den lc invertible");
    let mut quot = vec![0u64; rem.len() - deg_d];
    for shift in (0..quot.len()).rev() {
        let top = rem.get(shift + deg_d).copied().unwrap_or(0);
        if top == 0 {
            continue;
        }
        let q = mul_mod_u64(top, inv_lc, p);
        quot[shift] = q;
        for j in 0..=deg_d {
            let sub = mul_mod_u64(q, d[j], p);
            rem[shift + j] = sub_mod_u64(rem[shift + j], sub, p);
        }
    }
    (fp_poly_trim(quot, p), fp_poly_trim(rem, p))
}

#[must_use]
fn fp_poly_mul_mod(a: &[u64], b: &[u64], modulus: &[u64], p: u64) -> Vec<u64> {
    let mut prod = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            prod[i + j] = add_mod_u64(prod[i + j], mul_mod_u64(ai, bj, p), p);
        }
    }
    fp_poly_div_rem(&prod, modulus, p).1
}

#[must_use]
fn fp_poly_pow_mod(mut base: Vec<u64>, mut exp: u64, modulus: &[u64], p: u64) -> Vec<u64> {
    let mut acc = vec![1u64];
    base = fp_poly_div_rem(&base, modulus, p).1;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = fp_poly_mul_mod(&acc, &base, modulus, p);
        }
        exp >>= 1;
        if exp > 0 {
            base = fp_poly_mul_mod(&base, &base, modulus, p);
        }
    }
    acc
}

#[must_use]
fn fp_poly_gcd(a: &[u64], b: &[u64], p: u64) -> Vec<u64> {
    let mut r0 = fp_poly_trim(a.to_vec(), p);
    let mut r1 = fp_poly_trim(b.to_vec(), p);
    for _ in 0..512 {
        if r1.len() == 1 && r1[0] == 0 {
            break;
        }
        let rem = fp_poly_div_rem(&r0, &r1, p).1;
        r0 = r1;
        r1 = rem;
    }
    fp_poly_make_monic(r0, p)
}

#[must_use]
fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    for _ in 0..128 {
        if b == 0 {
            break;
        }
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

#[must_use]
fn lcm_u64(a: u64, b: u64) -> u64 {
    if a == 0 || b == 0 {
        0
    } else {
        (a / gcd_u64(a, b)).saturating_mul(b)
    }
}

/// Deterministic Distinct-Degree Factorization of a monic squarefree polynomial `f in F_p[X]`,
/// returning `(sorted [(factor_deg, multiplicity)], splitting_extension_lcm_deg)`.
#[must_use]
pub fn distinct_degree_factor_profile(poly: &[u64], p: u64) -> (Vec<(usize, usize)>, u64) {
    let mut f = fp_poly_make_monic(poly.to_vec(), p);
    // Squarefree radical guard `f / gcd(f, f')`.
    if f.len() > 2 {
        let mut deriv = vec![0u64; f.len() - 1];
        for i in 1..f.len() {
            deriv[i - 1] = mul_mod_u64((i as u64) % p, f[i], p);
        }
        let deriv = fp_poly_trim(deriv, p);
        if !(deriv.len() == 1 && deriv[0] == 0) {
            let g = fp_poly_gcd(&f, &deriv, p);
            if g.len() > 1 {
                f = fp_poly_make_monic(fp_poly_div_rem(&f, &g, p).0, p);
            }
        }
    }

    let mut counts: Vec<(usize, usize)> = Vec::new();
    let mut lcm_deg = 1u64;
    let mut h = fp_poly_div_rem(&[0, 1], &f, p).1; // X mod f
    let max_deg = f.len() - 1;
    for d in 1..=max_deg {
        if f.len() <= 1 {
            break;
        }
        if 2 * d > f.len() - 1 {
            let rem_deg = f.len() - 1;
            counts.push((rem_deg, 1));
            lcm_deg = lcm_u64(lcm_deg, rem_deg as u64);
            break;
        }
        h = fp_poly_pow_mod(h, p, &f, p); // X^{p^d} mod f
        let mut diff = h.clone();
        if diff.len() < 2 {
            diff.resize(2, 0);
        }
        diff[1] = sub_mod_u64(diff[1], 1, p);
        let diff = fp_poly_trim(diff, p);
        let g = fp_poly_gcd(&f, &diff, p);
        let g_deg = g.len() - 1;
        if g_deg > 0 {
            let mult = g_deg / d;
            counts.push((d, mult));
            lcm_deg = lcm_u64(lcm_deg, d as u64);
            f = fp_poly_make_monic(fp_poly_div_rem(&f, &g, p).0, p);
            h = fp_poly_div_rem(&h, &f, p).1;
        }
    }
    (counts, lcm_deg)
}

// ============================================================================
// Three Cold End-to-End Prime-Field ECDLP Solvers (`12b..20b` Benchmark)
// ============================================================================

/// Arm 1 (`IDEA-436`): Cold scalar-blind Hensel torsion lift `P_hat, Q_hat in E(Z/p^2 Z)[N]`
/// + sequential `±` valuation-profile search `inv_{j,2}(x) = min(2, v_p(X_Q Z_j - X_j Z_Q mod p^2))`.
#[must_use]
pub fn solve_padic_torsion_valuation_search(
    curve: &FpCurve,
    p_gen: FpPoint,
    q_target: FpPoint,
) -> (Option<u64>, OpCounter) {
    let mut ops = OpCounter::default();
    if q_target == FpPoint::Infinity {
        return (Some(0), ops);
    }
    let n = curve.order;
    let lifted = ZModPrCurve::new(curve.p, 2, curve.a as u128, curve.b as u128);
    let p_hat = lifted.canonical_prime_to_p_torsion_lift(p_gen, n, 0, &mut ops);
    let q_hat = lifted.canonical_prime_to_p_torsion_lift(q_target, n, 0, &mut ops);

    let m = lifted.modulus;
    let half_n = n / 2;
    let mut cur = p_hat;
    for j in 1..=half_n {
        ops.zmod_limb_ops += 2 * lifted.limb_weight;
        let cross = sub_mod_u128(
            mul_mod_u128(q_hat.x, cur.z, m),
            mul_mod_u128(cur.x, q_hat.z, m),
            m,
        );
        let inv_val = trunc_vp_u128(cross, curve.p, 2);
        if inv_val == 2 {
            // Exact hit in <P_hat> / {±1}: disambiguate +j vs N - j via Y_Q * Z_j == Y_j * Z_Q mod p^2.
            ops.zmod_limb_ops += 2 * lifted.limb_weight;
            let y_cross = sub_mod_u128(
                mul_mod_u128(q_hat.y, cur.z, m),
                mul_mod_u128(cur.y, q_hat.z, m),
                m,
            );
            let x_rec = if y_cross == 0 { j } else { n - j };
            return (Some(x_rec), ops);
        }
        if j < half_n {
            cur = lifted.add(cur, p_hat, &mut ops);
        }
    }
    (None, ops)
}

/// Arm 2: Cold `bsgs_plain` Shanks baby-step giant-step over `E(F_p)` with open-addressed hash table.
#[must_use]
pub fn solve_bsgs_plain(
    curve: &FpCurve,
    p_gen: FpPoint,
    q_target: FpPoint,
) -> (Option<u64>, OpCounter) {
    let mut ops = OpCounter::default();
    if q_target == FpPoint::Infinity {
        return (Some(0), ops);
    }
    let n = curve.order;
    let m = isqrt_u64(n) + 1;
    let cap = ((m as usize) * 2).next_power_of_two().max(16);
    let mask = cap - 1;
    // Packed table entry: (key_x_plus_1, key_y, j_val); 0 means empty, u64::MAX means Infinity.
    let mut table = vec![(0u64, 0u64, 0u64); cap];

    let mut cur = FpPoint::Infinity;
    for j in 0..m {
        ops.table_ops += 1;
        let (kx, ky) = match cur {
            FpPoint::Infinity => (u64::MAX, 0),
            FpPoint::Affine { x, y } => (x + 1, y),
        };
        let mut slot = ((kx.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ ky) as usize) & mask;
        for _ in 0..cap {
            if table[slot].0 == 0 {
                table[slot] = (kx, ky, j);
                break;
            }
            slot = (slot + 1) & mask;
        }
        cur = curve.add(cur, p_gen, &mut ops);
    }

    let neg_m_p = curve.neg(cur); // -[m] P
    let mut gamma = q_target;
    for i in 0..=m {
        ops.table_ops += 1;
        let (kx, ky) = match gamma {
            FpPoint::Infinity => (u64::MAX, 0),
            FpPoint::Affine { x, y } => (x + 1, y),
        };
        let mut slot = ((kx.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ ky) as usize) & mask;
        for _ in 0..cap {
            let entry = table[slot];
            if entry.0 == 0 {
                break;
            }
            if entry.0 == kx && entry.1 == ky {
                let cand = (i * m + entry.2) % n;
                return (Some(cand), ops);
            }
            slot = (slot + 1) & mask;
        }
        gamma = curve.add(gamma, neg_m_p, &mut ops);
    }
    (None, ops)
}

/// Montgomery batch inversion over `F_p` skipping zero entries.
fn batch_inv_fp(vals: &[u64], invs: &mut [u64], p: u64, ops: &mut OpCounter) {
    let n = vals.len();
    let mut prefix = vec![1u64; n];
    let mut idx_map = Vec::with_capacity(n);
    for (i, &v) in vals.iter().enumerate() {
        invs[i] = 0;
        if v != 0 {
            let k = idx_map.len();
            if k == 0 {
                prefix[0] = v;
            } else {
                ops.fp_mul += 1;
                prefix[k] = mul_mod_u64(prefix[k - 1], v, p);
            }
            idx_map.push(i);
        }
    }
    let cnt = idx_map.len();
    if cnt == 0 {
        return;
    }
    ops.fp_inv += 1;
    let mut acc = inv_mod_u64(prefix[cnt - 1], p).expect("nonzero product invertible");
    for k in (0..cnt).rev() {
        let i = idx_map[k];
        if k > 0 {
            ops.fp_mul += 2;
            invs[i] = mul_mod_u64(acc, prefix[k - 1], p);
            acc = mul_mod_u64(acc, vals[i], p);
        } else {
            invs[i] = acc;
        }
    }
}

/// Montgomery-batched Shamir combinations `[us[i]] P + [vs[i]] Q` over `E(F_p)`.
#[must_use]
fn batch_shamir_combinations(
    curve: &FpCurve,
    p_gen: FpPoint,
    q_target: FpPoint,
    us: &[u64],
    vs: &[u64],
    ops: &mut OpCounter,
) -> Vec<FpPoint> {
    let len = us.len();
    assert_eq!(len, vs.len());
    let p = curve.p;
    let p_plus_q = curve.add(p_gen, q_target, ops);
    let mut max_val = 0u64;
    for (&u, &v) in us.iter().zip(vs.iter()) {
        max_val |= u | v;
    }
    if max_val == 0 {
        return vec![FpPoint::Infinity; len];
    }
    let top_bit = 63 - max_val.leading_zeros();
    let mut acc = vec![FpPoint::Infinity; len];
    let mut dens = vec![0u64; len];
    let mut invs = vec![0u64; len];

    for bit in (0..=top_bit).rev() {
        // 1. Batched doubling `acc[i] <- [2] acc[i]`
        let mut any_dbl = false;
        for i in 0..len {
            dens[i] = match acc[i] {
                FpPoint::Affine { y, .. } if y != 0 => {
                    any_dbl = true;
                    add_mod_u64(y, y, p)
                }
                _ => 0,
            };
        }
        if any_dbl {
            batch_inv_fp(&dens, &mut invs, p, ops);
            for i in 0..len {
                if let FpPoint::Affine { x, y } = acc[i] {
                    if y == 0 {
                        acc[i] = FpPoint::Infinity;
                    } else {
                        ops.fp_sqr += 2;
                        ops.fp_mul += 2;
                        let x2 = mul_mod_u64(x, x, p);
                        let num = add_mod_u64(
                            add_mod_u64(x2, add_mod_u64(x2, x2, p), p),
                            curve.a,
                            p,
                        );
                        let lam = mul_mod_u64(num, invs[i], p);
                        let nx = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x, p), x, p);
                        let ny = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x, nx, p), p), y, p);
                        acc[i] = FpPoint::Affine { x: nx, y: ny };
                    }
                }
            }
        }

        // 2. Batched addition `acc[i] <- acc[i] + addend[i]`
        let mut addends = vec![FpPoint::Infinity; len];
        let mut any_chord = false;
        for i in 0..len {
            let add_pt = match ((us[i] >> bit) & 1, (vs[i] >> bit) & 1) {
                (0, 0) => FpPoint::Infinity,
                (1, 0) => p_gen,
                (0, 1) => q_target,
                _ => p_plus_q,
            };
            addends[i] = add_pt;
            dens[i] = match (acc[i], add_pt) {
                (FpPoint::Affine { x: x1, .. }, FpPoint::Affine { x: x2, .. }) if x1 != x2 => {
                    any_chord = true;
                    sub_mod_u64(x2, x1, p)
                }
                _ => 0,
            };
        }
        if any_chord {
            batch_inv_fp(&dens, &mut invs, p, ops);
        }
        for i in 0..len {
            if addends[i] == FpPoint::Infinity {
                continue;
            }
            if acc[i] == FpPoint::Infinity {
                acc[i] = addends[i];
                continue;
            }
            if dens[i] != 0 {
                let (FpPoint::Affine { x: x1, y: y1 }, FpPoint::Affine { x: x2, y: y2 }) =
                    (acc[i], addends[i])
                else {
                    unreachable!()
                };
                ops.fp_mul += 2;
                ops.fp_sqr += 1;
                let lam = mul_mod_u64(sub_mod_u64(y2, y1, p), invs[i], p);
                let nx = sub_mod_u64(sub_mod_u64(mul_mod_u64(lam, lam, p), x1, p), x2, p);
                let ny = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(x1, nx, p), p), y1, p);
                acc[i] = FpPoint::Affine { x: nx, y: ny };
            } else {
                acc[i] = curve.add(acc[i], addends[i], ops);
            }
        }
    }
    acc
}

/// Arm 3: Cold `W = 16`, `R = 32` Montgomery-batched distinguished-point `cyclefree_pollard_rho`.
#[must_use]
pub fn solve_cyclefree_pollard_rho(
    curve: &FpCurve,
    p_gen: FpPoint,
    q_target: FpPoint,
    dp_bits: u32,
    seed: u64,
) -> (Option<u64>, OpCounter) {
    const W: usize = 16;
    const R_STEPS: usize = 32;
    let mut ops = OpCounter::default();
    if q_target == FpPoint::Infinity {
        return (Some(0), ops);
    }
    let p = curve.p;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);

    // Batched Shamir initialization for R_STEPS = 32 steps + W = 16 initial walkers at once!
    let mut step_x = [0u64; R_STEPS];
    let mut step_y = [0u64; R_STEPS];
    let mut step_u = [0u64; R_STEPS];
    let mut step_v = [0u64; R_STEPS];

    let mut wx = [0u64; W];
    let mut wy = [0u64; W];
    let mut wa = [0u64; W];
    let mut wb = [0u64; W];
    let mut inf_mask = [false; W];

    let total_init = R_STEPS + W;
    let mut init_u = Vec::with_capacity(total_init);
    let mut init_v = Vec::with_capacity(total_init);
    for _ in 0..total_init {
        init_u.push(rng.range_u64(1, n));
        init_v.push(rng.range_u64(1, n));
    }
    let init_pts = batch_shamir_combinations(curve, p_gen, q_target, &init_u, &init_v, &mut ops);

    let reseed_walker = |rng: &mut SplitMix64,
                         ops: &mut OpCounter|
     -> (u64, u64, u64, u64) {
        for _ in 0..64 {
            let a = rng.range_u64(1, n);
            let b = rng.range_u64(1, n);
            let pts = batch_shamir_combinations(curve, p_gen, q_target, &[a], &[b], ops);
            if let FpPoint::Affine { x, y } = pts[0] {
                return (x, y, a, b);
            }
        }
        let FpPoint::Affine { x, y } = p_gen else {
            unreachable!()
        };
        (x, y, 1, 0)
    };

    for idx in 0..R_STEPS {
        if let FpPoint::Affine { x, y } = init_pts[idx] {
            step_x[idx] = x;
            step_y[idx] = y;
            step_u[idx] = init_u[idx];
            step_v[idx] = init_v[idx];
        } else {
            let (x, y, u, v) = reseed_walker(&mut rng, &mut ops);
            step_x[idx] = x;
            step_y[idx] = y;
            step_u[idx] = u;
            step_v[idx] = v;
        }
    }

    for i in 0..W {
        if let FpPoint::Affine { x, y } = init_pts[R_STEPS + i] {
            wx[i] = x;
            wy[i] = y;
            wa[i] = init_u[R_STEPS + i];
            wb[i] = init_v[R_STEPS + i];
        } else {
            let (x, y, a, b) = reseed_walker(&mut rng, &mut ops);
            wx[i] = x;
            wy[i] = y;
            wa[i] = a;
            wb[i] = b;
        }
    }

    let dp_mask = if dp_bits == 0 {
        0u64
    } else {
        (1u64 << dp_bits) - 1
    };
    let table_cap: usize = 4096;
    let table_mask = table_cap - 1;
    // Open-addressed DP table: (x + 1, y, a, b)
    let mut dp_table = vec![(0u64, 0u64, 0u64, 0u64); table_cap];

    let max_batches = ((isqrt_u64(n) * 32) / (W as u64)).max(512);
    let mut dx = [0u64; W];
    let mut prefix = [1u64; W];
    let mut valid_idx = [0usize; W];

    for _batch in 0..max_batches {
        // Check distinguished points before advancing.
        for i in 0..W {
            if inf_mask[i] {
                let (x, y, a, b) = reseed_walker(&mut rng, &mut ops);
                wx[i] = x;
                wy[i] = y;
                wa[i] = a;
                wb[i] = b;
                inf_mask[i] = false;
            }
            if (wx[i] & dp_mask) == 0 {
                ops.table_ops += 1;
                let kx = wx[i] + 1;
                let ky = wy[i];
                let mut slot =
                    ((kx.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ ky) as usize) & table_mask;
                for _ in 0..table_cap {
                    let ent = dp_table[slot];
                    if ent.0 == 0 {
                        dp_table[slot] = (kx, ky, wa[i], wb[i]);
                        break;
                    }
                    if ent.0 == kx {
                        if ent.1 == ky {
                            // [wa] P + [wb] Q == [ent.2] P + [ent.3] Q => (wb - ent.3) x == ent.2 - wa (mod N)
                            let db = sub_mod_u64(wb[i], ent.3, n);
                            if db != 0 {
                                let da = sub_mod_u64(ent.2, wa[i], n);
                                let db_inv = inv_mod_u64(db, n).expect("db invertible mod N");
                                ops.fp_inv += 1;
                                ops.fp_mul += 1;
                                return (Some(mul_mod_u64(da, db_inv, n)), ops);
                            }
                            // Degenerate self-collision: reseed walker.
                            let (x, y, a, b) = reseed_walker(&mut rng, &mut ops);
                            wx[i] = x;
                            wy[i] = y;
                            wa[i] = a;
                            wb[i] = b;
                            break;
                        } else {
                            // Opposite sign wy == -ent.1: [wa] P + [wb] Q == -([ent.2] P + [ent.3] Q)
                            let db = add_mod_u64(wb[i], ent.3, n);
                            if db != 0 {
                                let da = sub_mod_u64(n - ent.2 % n, wa[i], n) % n;
                                let db_inv = inv_mod_u64(db, n).expect("db invertible mod N");
                                ops.fp_inv += 1;
                                ops.fp_mul += 1;
                                return (Some(mul_mod_u64(da, db_inv, n)), ops);
                            }
                            break;
                        }
                    }
                    slot = (slot + 1) & table_mask;
                }
            }
        }

        // Montgomery-batched affine chord step across all W = 16 walkers!
        let mut cnt = 0usize;
        let mut step_choices = [0usize; W];
        for i in 0..W {
            let s_idx = (wx[i] as usize) & (R_STEPS - 1);
            step_choices[i] = s_idx;
            let diff = sub_mod_u64(step_x[s_idx], wx[i], p);
            if diff != 0 {
                dx[cnt] = diff;
                if cnt == 0 {
                    prefix[0] = diff;
                } else {
                    ops.fp_mul += 1;
                    prefix[cnt] = mul_mod_u64(prefix[cnt - 1], diff, p);
                }
                valid_idx[cnt] = i;
                cnt += 1;
            } else {
                // Rare tangent / vertical fallback handled individually.
                let cur_pt = FpPoint::Affine { x: wx[i], y: wy[i] };
                let st_pt = FpPoint::Affine {
                    x: step_x[s_idx],
                    y: step_y[s_idx],
                };
                match curve.add(cur_pt, st_pt, &mut ops) {
                    FpPoint::Infinity => {
                        inf_mask[i] = true;
                    }
                    FpPoint::Affine { x, y } => {
                        wx[i] = x;
                        wy[i] = y;
                        wa[i] = add_mod_u64(wa[i], step_u[s_idx], n);
                        wb[i] = add_mod_u64(wb[i], step_v[s_idx], n);
                    }
                }
            }
        }

        if cnt > 0 {
            ops.fp_inv += 1;
            let mut inv_acc = inv_mod_u64(prefix[cnt - 1], p).expect("batch product non-zero");
            for k in (0..cnt).rev() {
                let i = valid_idx[k];
                let s_idx = step_choices[i];
                let inv_dx = if k > 0 {
                    ops.fp_mul += 2;
                    let v = mul_mod_u64(inv_acc, prefix[k - 1], p);
                    inv_acc = mul_mod_u64(inv_acc, dx[k], p);
                    v
                } else {
                    inv_acc
                };
                ops.fp_mul += 2;
                ops.fp_sqr += 1;
                let dy = sub_mod_u64(step_y[s_idx], wy[i], p);
                let lam = mul_mod_u64(dy, inv_dx, p);
                let x3 = sub_mod_u64(
                    sub_mod_u64(mul_mod_u64(lam, lam, p), wx[i], p),
                    step_x[s_idx],
                    p,
                );
                let y3 = sub_mod_u64(mul_mod_u64(lam, sub_mod_u64(wx[i], x3, p), p), wy[i], p);
                wx[i] = x3;
                wy[i] = y3;
                wa[i] = add_mod_u64(wa[i], step_u[s_idx], n);
                wb[i] = add_mod_u64(wb[i], step_v[s_idx], n);
            }
        }
    }
    (None, ops)
}

/// Standard `eval_point(e, g, q)` ECDLP entrypoint wrapping cold `W = 16` cycle-free Pollard rho.
#[must_use]
pub fn eval_point(e: &FpCurve, g: FpPoint, q: FpPoint) -> Option<u64> {
    solve_cyclefree_pollard_rho(e, g, q, 4, 0x0436_0004_0160_1223).0
}

// ============================================================================
// Unit & Integration Tests (`cargo test --release`)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_u128_large_modulus_mul_and_inv() {
        // p = 1048583 (20b), r = 6 -> p^6 ~ 1.33e36 > 2^120 > u64::MAX
        let p = 1_048_583u64;
        let m = pow_u128_exact(p, 6);
        assert!(m > (u64::MAX as u128));
        let a = m - 123_456_789_012_345;
        let inv_a = inv_mod_u128(a, m).expect("coprime to p");
        assert_eq!(mul_mod_u128(a, inv_a, m), 1);
    }

    #[test]
    fn test_hensel_torsion_lift_and_ultrametric_flatness_r6() {
        let p = 4099u64;
        let n = 4049u64;
        let curve_fp = FpCurve {
            p,
            a: 1,
            b: 34,
            order: n,
        };
        let gen = FpPoint::Affine { x: 1, y: 6 };
        let mut ops = OpCounter::default();
        let x_secret = 1777u64;
        let q = curve_fp.smul(x_secret, gen, &mut ops);

        let lifted = ZModPrCurve::new(p, 6, 1, 34);
        let p_hat = lifted.canonical_prime_to_p_torsion_lift(gen, n, 0, &mut ops);
        let q_hat = lifted.canonical_prime_to_p_torsion_lift(q, n, 0, &mut ops);
        let p_hat_perturbed = lifted.canonical_prime_to_p_torsion_lift(gen, n, 12345, &mut ops);
        assert!(lifted.eq_projective(p_hat, p_hat_perturbed));
        assert!(lifted.is_infinity(lifted.smul(n as u128, p_hat, &mut ops)));
        assert!(lifted.is_infinity(lifted.smul(n as u128, q_hat, &mut ops)));
        assert!(lifted.eq_projective(q_hat, lifted.smul(x_secret as u128, p_hat, &mut ops)));

        let xq = lifted.affine_x(q_hat, &mut ops).unwrap();
        for j in [1u64, 2, 500, x_secret, n - x_secret] {
            let jp = lifted.smul(j as u128, p_hat, &mut ops);
            let xj = lifted.affine_x(jp, &mut ops).unwrap();
            let diff = sub_mod_u128(xq, xj, lifted.modulus);
            let vp = trunc_vp_u128(diff, p, 6);
            if j == x_secret || j == n - x_secret {
                assert_eq!(vp, 6);
            } else {
                assert_eq!(vp, 0);
            }
        }
    }

    #[test]
    fn test_anomalous_control_and_idea004_jet_annihilation() {
        let anoms = build_anomalous_control_curves();
        assert_eq!(anoms.len(), 24);
        let mut ops = OpCounter::default();
        for &(_bits, ref c, g) in anoms.iter().take(6) {
            let x_true = (c.p / 3).max(2);
            let q = c.smul(x_true, g, &mut ops);
            let x_rec = solve_anomalous_1query(c, g, q).expect("anomalous 1-query recovers x");
            assert_eq!(x_rec, x_true);
        }

        // Ordinary prime-to-p h = 4 Witt/jet lift-invariant annihilation check
        let p = 1031u64;
        let (ord_curve, gen) =
            certify_ordinary_prime_order_curve(p, 1, 3).or_else(|| {
                let mut rng = SplitMix64::new(0x1234);
                sample_ordinary_curves(10, 1, &mut rng).into_iter().next()
            }).unwrap();
        let lifted = ZModPrCurve::new(ord_curve.p, 5, ord_curve.a as u128, ord_curve.b as u128);
        let p_hat = lifted.canonical_prime_to_p_torsion_lift(gen, ord_curve.order, 77, &mut ops);
        let np_hat = lifted.smul(ord_curve.order as u128, p_hat, &mut ops);
        assert_eq!(lifted.formal_kernel_jet(np_hat, &mut ops), 0);
    }

    #[test]
    fn test_p_division_newton_polygon_and_three_e2e_solvers() {
        // p = 11, a = 1, b = 6, N = 13
        let (c11, g11) = certify_ordinary_prime_order_curve(11, 1, 6).unwrap();
        assert_eq!(c11.order, 13);
        let lifted = ZModPrCurve::new(11, 3, 1, 6);
        let mut ops = OpCounter::default();
        let p_hat = lifted.canonical_prime_to_p_torsion_lift(g11, 13, 0, &mut ops);
        let (phi_p, psi_p_sq) = division_numerator_denominator(11, 1, 6, lifted.modulus);
        let p_inv_mod_n = inv_mod_u64(11, 13).unwrap();
        for x_sc in 1..13u64 {
            let q_hat = lifted.smul(x_sc as u128, p_hat, &mut ops);
            let xq = lifted.affine_x(q_hat, &mut ops).unwrap();
            let tq = lifted.smul(p_inv_mod_n as u128, q_hat, &mut ops);
            let xt = lifted.affine_x(tq, &mut ops).unwrap();
            let phi_fiber = poly_sub_mod(
                &phi_p,
                &poly_scale_mod(xq, &psi_p_sq, lifted.modulus),
                lifted.modulus,
            );
            let shifted = taylor_shift_mod(&phi_fiber, xt, lifted.modulus);
            assert_eq!(shifted[0], 0);
            let hull = centered_newton_polygon_vertices(&shifted, 11, 3);
            assert_eq!(hull, vec![(1, 1), (11, 0), (121, 0)]);
        }

        // All 3 cold E2E solvers on 16b sealed curve
        let c16 = FpCurve {
            p: 65521,
            a: 1,
            b: 35,
            order: 65761,
        };
        let g16 = FpPoint::Affine { x: 2, y: 36051 };
        let x_true = 42_123u64;
        let q16 = c16.smul(x_true, g16, &mut ops);
        assert_eq!(
            solve_padic_torsion_valuation_search(&c16, g16, q16).0,
            Some(x_true)
        );
        assert_eq!(solve_bsgs_plain(&c16, g16, q16).0, Some(x_true));
        assert_eq!(eval_point(&c16, g16, q16), Some(x_true));
    }
}
