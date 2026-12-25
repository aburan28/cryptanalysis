#![forbid(unsafe_code)]

//! Standalone zero-dependency implementation for `CYCLEFREE-AUT-ORBIT-RHO-20261221`.
//!
//! Provides:
//! - Deterministic 64-bit Miller-Rabin primality testing, Tonelli-Shanks square roots,
//!   and Hasse-interval BSGS + Lagrange-certified prime-subgroup curve construction
//!   for `ordinary` (`2m = 2`), `j1728` (`2m = 4`, `#E = 2r`), and `j0` (`2m = 6`, `#E = r`).
//! - Coordinate-only ECDLP solvers (`eval_point` and arm drivers) receiving `(E, G, r, Q)`
//!   with zero access to the planted secret scalar `d`:
//!   * Arm 1 (`plain_brent_k20`): plain 20-partition additive walk measured under both
//!     1-pass Brent cycle detection and distinguished-point collision detection.
//!   * Baseline (`plain_dp_k32`): plain 32-partition distinguished-point additive walk.
//!   * Arm 2 (`naive_neg_k8`): naive 8-partition additive negation DP walk without
//!     orbit-stabilizer escape, reproducing fruitless 2-cycle degradation as `k -> 28`.
//!   * Arm 3 (`canon_dp_orbit2`, `canon_dp_orbit4`, `canon_dp_orbit6`): canonical
//!     orbit-representative `K = 32` DP walk with stateless 1-step orbit-stabilizer
//!     doubling escape and fruitless-collision re-randomization across `2m in {2, 4, 6}`.

use std::collections::HashMap;

pub const ROOT_SEED: u64 = 2_026_122_101;
pub const STREAM_CURVE_FINDER: u64 = 1001;
pub const STREAM_TARGET_SECRET: u64 = 2002;
pub const STREAM_WALK_PRIMARY: u64 = 3003;
pub const STREAM_WALK_AA: u64 = 4004;

pub type AffinePoint = Option<(u64, u64)>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveFamily {
    Ordinary,
    J1728,
    J0,
}

impl CurveFamily {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Ordinary => "ordinary",
            Self::J1728 => "j1728",
            Self::J0 => "j0",
        }
    }

    pub fn id(self) -> u64 {
        match self {
            Self::Ordinary => 1,
            Self::J1728 => 2,
            Self::J0 => 3,
        }
    }

    pub fn max_orbit_order(self) -> usize {
        match self {
            Self::Ordinary => 2,
            Self::J1728 => 4,
            Self::J0 => 6,
        }
    }
}

/// Public curve and prime-order subgroup `<G>` specification (contains NO secret scalar).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CurveSpec {
    pub family: CurveFamily,
    pub k_bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub cofactor: u64,
    pub r: u64,
    pub generator: (u64, u64),
    /// Primitive cube root of unity mod `p` for `j = 0` (`beta^3 = 1 mod p`, `beta != 1`).
    pub beta: u64,
    /// Fourth root of unity mod `p` for `j = 1728` (`iota^2 = p - 1 mod p`).
    pub iota: u64,
    /// Scalar `lam_4` mod `r` such that `[lam_4]G = (-x_G, iota * y_G)` on `j = 1728`.
    pub lam4: u64,
    /// Scalar `lam_6` mod `r` such that `[lam_6]G = (beta * x_G, -y_G)` on `j = 0`.
    pub lam6: u64,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct FieldOpCounts {
    pub muls: u64,
    pub invs: u64,
    pub adds: u64,
}

impl FieldOpCounts {
    /// Multiplication-equivalent cost where `1` modular inversion `= 8` field multiplications
    /// (so `1` plain affine addition `3M + 1I` equals `11` M-equivalents).
    pub fn mul_equiv(self) -> u64 {
        self.muls + 8 * self.invs
    }

    pub fn raw_total(self) -> u64 {
        self.muls + self.invs + self.adds
    }

    pub fn sub_since(self, earlier: Self) -> Self {
        Self {
            muls: self.muls - earlier.muls,
            invs: self.invs - earlier.invs,
            adds: self.adds - earlier.adds,
        }
    }
}

#[derive(Clone, Debug)]
pub struct CountedField {
    pub p: u64,
    pub ops: FieldOpCounts,
}

impl CountedField {
    pub fn new(p: u64) -> Self {
        Self {
            p,
            ops: FieldOpCounts::default(),
        }
    }

    #[inline]
    pub fn add(&mut self, x: u64, y: u64) -> u64 {
        self.ops.adds += 1;
        add_mod(x, y, self.p)
    }

    #[inline]
    pub fn sub(&mut self, x: u64, y: u64) -> u64 {
        self.ops.adds += 1;
        sub_mod(x, y, self.p)
    }

    #[inline]
    pub fn neg(&mut self, x: u64) -> u64 {
        self.ops.adds += 1;
        if x == 0 {
            0
        } else {
            self.p - x
        }
    }

    #[inline]
    pub fn mul(&mut self, x: u64, y: u64) -> u64 {
        self.ops.muls += 1;
        mul_mod(x, y, self.p)
    }

    #[inline]
    pub fn inv(&mut self, x: u64) -> u64 {
        self.ops.invs += 1;
        inv_mod(x, self.p).expect("nonzero element mod prime p must be invertible")
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    if m < (1u64 << 32) {
        (a * b) % m
    } else {
        ((a as u128 * b as u128) % (m as u128)) as u64
    }
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

/// Fast extended-Euclidean modular inverse for `0 < a < m` ( fits in `i64` for `m < 2^62`).
#[inline]
pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a_red = a % m;
    if a_red == 0 || m <= 1 {
        return None;
    }
    let m_i = m as i128;
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m_i;
    let mut new_r: i128 = a_red as i128;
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
        t += m_i;
    }
    Some(t as u64)
}

#[inline]
pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline]
pub fn hash_tuple(words: &[u64]) -> u64 {
    let mut h = 0x243f_6a88_85a3_08d3u64;
    for &w in words {
        h = splitmix64(h ^ w.wrapping_mul(0x9e37_79b9_7f4a_7c15));
    }
    h
}

pub struct SplitMixRng {
    state: u64,
}

impl SplitMixRng {
    pub fn from_words(words: &[u64]) -> Self {
        Self {
            state: hash_tuple(words),
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        splitmix64(self.state)
    }

    #[inline]
    pub fn range_inclusive(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo <= hi);
        let span = hi - lo + 1;
        lo + (self.next_u64() % span)
    }
}

/// Deterministic Miller-Rabin primality test exact for all `n < 2^64`.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &q in &SMALL {
        if n == q {
            return true;
        }
        if n.is_multiple_of(q) {
            return false;
        }
    }
    let mut d = n - 1;
    let s = d.trailing_zeros();
    d >>= s;
    'witness: for &a in &SMALL {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mul_mod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

/// Tonelli-Shanks modular square root `y` with `y^2 = n (mod p)` for odd prime `p`.
pub fn sqrt_mod(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if p == 2 {
        return Some(n);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
            if i >= m {
                return None;
            }
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r.min(p - r))
}

#[inline]
pub fn on_curve_raw(p: u64, a: u64, b: u64, pt: AffinePoint) -> bool {
    match pt {
        None => true,
        Some((x, y)) => {
            if x >= p || y >= p {
                return false;
            }
            let lhs = mul_mod(y, y, p);
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            lhs == rhs
        }
    }
}

#[inline]
pub fn point_double_counted(
    fld: &mut CountedField,
    a: u64,
    pt: AffinePoint,
    group_ops: &mut u64,
) -> AffinePoint {
    let (x, y) = pt?;
    if y == 0 {
        *group_ops += 1;
        return None;
    }
    *group_ops += 1;
    let x2 = fld.mul(x, x);
    let two_x2 = fld.add(x2, x2);
    let three_x2 = fld.add(two_x2, x2);
    let num = if a == 0 {
        three_x2
    } else {
        fld.add(three_x2, a)
    };
    let den = fld.add(y, y);
    let inv_den = fld.inv(den);
    let lam = fld.mul(num, inv_den);
    let lam2 = fld.mul(lam, lam);
    let x_sub = fld.sub(lam2, x);
    let x3 = fld.sub(x_sub, x);
    let dx = fld.sub(x, x3);
    let ldx = fld.mul(lam, dx);
    let y3 = fld.sub(ldx, y);
    Some((x3, y3))
}

#[inline]
pub fn point_add_counted(
    fld: &mut CountedField,
    a: u64,
    p1: AffinePoint,
    p2: AffinePoint,
    group_ops: &mut u64,
) -> AffinePoint {
    let Some((x1, y1)) = p1 else {
        return p2;
    };
    let Some((x2, y2)) = p2 else {
        return p1;
    };
    if x1 == x2 {
        if y1 == y2 {
            return point_double_counted(fld, a, p1, group_ops);
        }
        *group_ops += 1;
        return None;
    }
    *group_ops += 1;
    let dx = fld.sub(x2, x1);
    let dy = fld.sub(y2, y1);
    let inv_dx = fld.inv(dx);
    let lam = fld.mul(dy, inv_dx);
    let lam2 = fld.mul(lam, lam);
    let x_sub = fld.sub(lam2, x1);
    let x3 = fld.sub(x_sub, x2);
    let dx3 = fld.sub(x1, x3);
    let ldx = fld.mul(lam, dx3);
    let y3 = fld.sub(ldx, y1);
    Some((x3, y3))
}

pub fn scalar_mul_uncounted(p: u64, a: u64, mut k: u64, pt: AffinePoint) -> AffinePoint {
    let mut fld = CountedField::new(p);
    let mut gops = 0u64;
    let mut acc: AffinePoint = None;
    let mut base = pt;
    while k > 0 {
        if (k & 1) == 1 {
            acc = point_add_counted(&mut fld, a, acc, base, &mut gops);
        }
        k >>= 1;
        if k > 0 {
            base = point_double_counted(&mut fld, a, base, &mut gops);
        }
    }
    acc
}

/// Shamir's simultaneous double-and-add `[a_sc]G + [b_sc]Q` using precomputed `G + Q`.
#[allow(clippy::too_many_arguments)]
pub fn shamir_lincomb_counted(
    fld: &mut CountedField,
    curve_a: u64,
    a_sc: u64,
    g: (u64, u64),
    b_sc: u64,
    q: (u64, u64),
    g_plus_q: AffinePoint,
    group_ops: &mut u64,
) -> AffinePoint {
    let top_a = 64 - a_sc.leading_zeros();
    let top_b = 64 - b_sc.leading_zeros();
    let top = top_a.max(top_b);
    if top == 0 {
        return None;
    }
    let mut acc: AffinePoint = None;
    for bit in (0..top).rev() {
        if acc.is_some() {
            acc = point_double_counted(fld, curve_a, acc, group_ops);
        }
        let ba = ((a_sc >> bit) & 1) == 1;
        let bb = ((b_sc >> bit) & 1) == 1;
        let addend = match (ba, bb) {
            (false, false) => None,
            (true, false) => Some(g),
            (false, true) => Some(q),
            (true, true) => g_plus_q,
        };
        if addend.is_some() {
            acc = point_add_counted(fld, curve_a, acc, addend, group_ops);
        }
    }
    acc
}

/// Hasse-interval BSGS returning all `n in [low, high]` such that `[n]pt == O`.
fn hasse_bsgs_annihilators(p: u64, a: u64, pt: (u64, u64)) -> (u64, u64, Vec<u64>) {
    let two_sqrt = ((4.0 * (p as f64)).sqrt().ceil() as u64) + 2;
    let low = (p + 1).saturating_sub(two_sqrt).max(1);
    let high = p + 1 + two_sqrt;
    let width = high - low + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    let mut fld = CountedField::new(p);
    let mut gops = 0u64;
    // Baby steps: store `-[j]pt -> Vec<j>` for `0 <= j < m`.
    let mut babies: HashMap<AffinePoint, Vec<u64>> = HashMap::with_capacity((m as usize) * 2);
    let mut cur: AffinePoint = None;
    for j in 0..m {
        let neg_cur = cur.map(|(x, y)| (x, if y == 0 { 0 } else { p - y }));
        babies.entry(neg_cur).or_default().push(j);
        cur = point_add_counted(&mut fld, a, cur, Some(pt), &mut gops);
    }
    let step_m = cur; // `[m]pt`
    let mut giant = scalar_mul_uncounted(p, a, low, Some(pt));
    let steps_i = width / m + 1;
    let mut hits = Vec::new();
    for i in 0..=steps_i {
        if let Some(js) = babies.get(&giant) {
            for &j in js {
                let n = low + i * m + j;
                if n >= low && n <= high && !hits.contains(&n) {
                    hits.push(n);
                }
            }
        }
        giant = point_add_counted(&mut fld, a, giant, step_m, &mut gops);
    }
    hits.sort_unstable();
    (low, high, hits)
}

fn sample_curve_point(p: u64, a: u64, b: u64, rng: &mut SplitMixRng) -> Option<(u64, u64)> {
    for _ in 0..128 {
        let x = rng.range_inclusive(1, p - 1);
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let ax = mul_mod(a, x, p);
        let rhs = add_mod(add_mod(x3, ax, p), b, p);
        if rhs == 0 {
            continue;
        }
        if let Some(y) = sqrt_mod(rhs, p) {
            if y != 0 {
                return Some((x, y));
            }
        }
    }
    None
}

fn find_cube_root_of_unity(p: u64) -> u64 {
    debug_assert_eq!(p % 3, 1);
    for g in 2..p {
        let beta = pow_mod(g, (p - 1) / 3, p);
        if beta != 1 && mul_mod(mul_mod(beta, beta, p), beta, p) == 1 {
            return beta;
        }
    }
    panic!("p = 1 mod 3 must have a nontrivial cube root of unity");
}

fn find_fourth_root_of_unity(p: u64) -> u64 {
    debug_assert_eq!(p % 4, 1);
    for g in 2..p {
        let iota = pow_mod(g, (p - 1) / 4, p);
        if mul_mod(iota, iota, p) == p - 1 {
            return iota;
        }
    }
    panic!("p = 1 mod 4 must have a fourth root of unity");
}

/// Deterministic certified curve finder for `(family, k_bits)` using `ROOT_SEED`.
pub fn find_certified_curve(family: CurveFamily, k_bits: u32) -> CurveSpec {
    assert!(
        (10..=30).contains(&k_bits),
        "k_bits must be between 10 and 30"
    );
    let mut rng = SplitMixRng::from_words(&[
        ROOT_SEED,
        STREAM_CURVE_FINDER,
        family.id(),
        k_bits as u64,
    ]);

    // For j = 1728, #E(F_p) = 2 * r, so choose p near 2^(k + 1) to place prime r near 2^k.
    let target_p_bits = match family {
        CurveFamily::J1728 => k_bits + 1,
        CurveFamily::Ordinary | CurveFamily::J0 => k_bits,
    };
    let base_p = 1u64 << target_p_bits;
    let jitter_mask = (1u64 << (target_p_bits - 4)).saturating_sub(1).max(1);
    let mut p_cand = base_p - (1u64 << (target_p_bits - 5)) + (rng.next_u64() & jitter_mask);
    if (p_cand & 1) == 0 {
        p_cand += 1;
    }

    for _prime_attempt in 0..4096 {
        // Advance to next prime matching congruence requirement.
        loop {
            let cong_ok = match family {
                CurveFamily::Ordinary => p_cand > 17,
                CurveFamily::J1728 => p_cand % 4 == 1,
                CurveFamily::J0 => p_cand % 3 == 1,
            };
            if cong_ok && is_prime_u64(p_cand) {
                break;
            }
            p_cand += 2;
        }
        let p = p_cand;
        p_cand += 2;

        for _curve_attempt in 0..64 {
            let (a, b) = match family {
                CurveFamily::Ordinary => {
                    let ca = rng.range_inclusive(1, p - 1);
                    let cb = rng.range_inclusive(1, p - 1);
                    // Discriminant 4 a^3 + 27 b^2 != 0 mod p; a != 0 and b != 0 ensure j != 0, 1728.
                    let a3 = mul_mod(mul_mod(ca, ca, p), ca, p);
                    let b2 = mul_mod(cb, cb, p);
                    let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
                    if disc == 0 {
                        continue;
                    }
                    (ca, cb)
                }
                CurveFamily::J1728 => {
                    let ca = rng.range_inclusive(1, p - 1);
                    // Quadratic non-residue ensures (0, 0) is the unique F_p-rational 2-torsion point.
                    if pow_mod(ca, (p - 1) / 2, p) != p - 1 {
                        continue;
                    }
                    (ca, 0)
                }
                CurveFamily::J0 => {
                    let cb = rng.range_inclusive(1, p - 1);
                    // Non-square and non-cube ensures no rational 2-torsion or (0, y) 3-torsion point.
                    if pow_mod(cb, (p - 1) / 2, p) == 1 || pow_mod(cb, (p - 1) / 3, p) == 1 {
                        continue;
                    }
                    (0, cb)
                }
            };

            let Some(pt0) = sample_curve_point(p, a, b, &mut rng) else {
                continue;
            };
            let (_low, high, hits) = hasse_bsgs_annihilators(p, a, pt0);
            if hits.len() != 1 {
                continue;
            }
            let n_order = hits[0];

            match family {
                CurveFamily::Ordinary => {
                    let r = n_order;
                    if r <= high / 2 || !is_prime_u64(r) {
                        continue;
                    }
                    if scalar_mul_uncounted(p, a, r, Some(pt0)).is_some() {
                        continue;
                    }
                    return CurveSpec {
                        family,
                        k_bits,
                        p,
                        a,
                        b,
                        cofactor: 1,
                        r,
                        generator: pt0,
                        beta: 1,
                        iota: 1,
                        lam4: 1,
                        lam6: 1,
                    };
                }
                CurveFamily::J0 => {
                    let r = n_order;
                    if r <= high / 2 || !is_prime_u64(r) || r <= 7 {
                        continue;
                    }
                    if scalar_mul_uncounted(p, a, r, Some(pt0)).is_some() {
                        continue;
                    }
                    let beta = find_cube_root_of_unity(p);
                    debug_assert_eq!(add_mod(add_mod(1, beta, p), mul_mod(beta, beta, p), p), 0);
                    // Solve lam_6^2 - lam_6 + 1 = 0 mod r  <=>  (2 lam_6 - 1)^2 = -3 mod r.
                    let neg3 = sub_mod(0, 3 % r, r);
                    let Some(s3) = sqrt_mod(neg3, r) else {
                        continue;
                    };
                    let inv2 = inv_mod(2, r).unwrap();
                    let cand1 = mul_mod(add_mod(1, s3, r), inv2, r);
                    let cand2 = mul_mod(sub_mod(1, s3, r), inv2, r);
                    let phi6_g = (mul_mod(beta, pt0.0, p), p - pt0.1);
                    let lam6 = if scalar_mul_uncounted(p, a, cand1, Some(pt0)) == Some(phi6_g) {
                        cand1
                    } else if scalar_mul_uncounted(p, a, cand2, Some(pt0)) == Some(phi6_g) {
                        cand2
                    } else {
                        continue;
                    };
                    // Cross-check on [7]G.
                    let g7 = scalar_mul_uncounted(p, a, 7, Some(pt0)).unwrap();
                    let phi6_g7 = (mul_mod(beta, g7.0, p), p - g7.1);
                    assert_eq!(
                        scalar_mul_uncounted(p, a, lam6, Some(g7)),
                        Some(phi6_g7),
                        "j=0 order-6 endomorphism check on [7]G failed"
                    );
                    assert_eq!(add_mod(mul_mod(lam6, lam6, r), 1, r), lam6);
                    return CurveSpec {
                        family,
                        k_bits,
                        p,
                        a,
                        b,
                        cofactor: 1,
                        r,
                        generator: pt0,
                        beta,
                        iota: 1,
                        lam4: 1,
                        lam6,
                    };
                }
                CurveFamily::J1728 => {
                    if !n_order.is_multiple_of(2) {
                        continue;
                    }
                    let r = n_order / 2;
                    if r <= high / 4 || !is_prime_u64(r) || r <= 7 {
                        continue;
                    }
                    let g_opt = scalar_mul_uncounted(p, a, 2, Some(pt0));
                    let Some(gen) = g_opt else {
                        continue;
                    };
                    // Verify ord(pt0) == 2r: [2]pt0 != O, [r]pt0 != O, [2r]pt0 == O.
                    if scalar_mul_uncounted(p, a, r, Some(pt0)).is_none() {
                        continue;
                    }
                    if scalar_mul_uncounted(p, a, 2 * r, Some(pt0)).is_some() {
                        continue;
                    }
                    // Then G = [2]pt0 has exact prime order r.
                    if scalar_mul_uncounted(p, a, r, Some(gen)).is_some() {
                        continue;
                    }
                    let iota = find_fourth_root_of_unity(p);
                    // Solve lam_4^2 + 1 = 0 mod r.
                    let Some(s1) = sqrt_mod(r - 1, r) else {
                        continue;
                    };
                    let cand1 = s1;
                    let cand2 = r - s1;
                    let phi4_g = (p - gen.0, mul_mod(iota, gen.1, p));
                    let lam4 = if scalar_mul_uncounted(p, a, cand1, Some(gen)) == Some(phi4_g) {
                        cand1
                    } else if scalar_mul_uncounted(p, a, cand2, Some(gen)) == Some(phi4_g) {
                        cand2
                    } else {
                        continue;
                    };
                    let g7 = scalar_mul_uncounted(p, a, 7, Some(gen)).unwrap();
                    let phi4_g7 = (p - g7.0, mul_mod(iota, g7.1, p));
                    assert_eq!(
                        scalar_mul_uncounted(p, a, lam4, Some(g7)),
                        Some(phi4_g7),
                        "j=1728 order-4 endomorphism check on [7]G failed"
                    );
                    assert_eq!(add_mod(mul_mod(lam4, lam4, r), 1, r), 0);
                    return CurveSpec {
                        family,
                        k_bits,
                        p,
                        a,
                        b,
                        cofactor: 2,
                        r,
                        generator: gen,
                        beta: 1,
                        iota,
                        lam4,
                        lam6: 1,
                    };
                }
            }
        }
    }
    panic!(
        "failed to find certified curve for family={} k={}",
        family.as_str(),
        k_bits
    );
}

/// Generate the `instance_idx`-th public challenge `Q = [d]G` and return `(d_secret_for_audit_only, Q)`.
/// Solvers NEVER receive `d_secret_for_audit_only`.
pub fn plant_challenge(curve: &CurveSpec, instance_idx: u64) -> (u64, (u64, u64)) {
    let mut rng = SplitMixRng::from_words(&[
        ROOT_SEED,
        STREAM_TARGET_SECRET,
        curve.family.id(),
        curve.k_bits as u64,
        instance_idx,
    ]);
    let d = rng.range_inclusive(2, curve.r - 2);
    let q = scalar_mul_uncounted(curve.p, curve.a, d, Some(curve.generator))
        .expect("2 <= d <= r - 2 on prime-order <G> cannot yield infinity");
    (d, q)
}

/// Canonicalize `pt = (x, y)` under the order-`2m` (`orbit_order in {1, 2, 4, 6}`) automorphism
/// group, returning `(canonical_pt, exponent_e)` such that `canonical_pt = phi^e(pt) = [lam^e]pt`.
/// All field additions/multiplications used during canonicalization are charged to `fld`!
#[inline]
pub fn canonicalize_orbit(
    fld: &mut CountedField,
    curve: &CurveSpec,
    orbit_order: usize,
    pt: (u64, u64),
) -> ((u64, u64), usize) {
    let (x, y) = pt;
    match orbit_order {
        1 => ((x, y), 0),
        2 => {
            let neg_y = fld.neg(y);
            if y <= neg_y {
                ((x, y), 0)
            } else {
                ((x, neg_y), 1)
            }
        }
        4 => {
            debug_assert_eq!(curve.family, CurveFamily::J1728);
            // phi^0 = (x, y), phi^1 = (-x, iota*y), phi^2 = (x, -y), phi^3 = (-x, -iota*y).
            let neg_x = fld.neg(x);
            if x < neg_x || (x == neg_x && x == 0) {
                let neg_y = fld.neg(y);
                if y <= neg_y {
                    ((x, y), 0)
                } else {
                    ((x, neg_y), 2)
                }
            } else {
                let iy = fld.mul(curve.iota, y);
                let neg_iy = fld.neg(iy);
                if iy <= neg_iy {
                    ((neg_x, iy), 1)
                } else {
                    ((neg_x, neg_iy), 3)
                }
            }
        }
        6 => {
            debug_assert_eq!(curve.family, CurveFamily::J0);
            // phi(x, y) = (beta * x, -y):
            // e=0: (x, y), e=1: (beta*x, -y), e=2: (beta^2*x, y),
            // e=3: (x, -y), e=4: (beta*x, y), e=5: (beta^2*x, -y).
            // Fast third coordinate via 1 + beta + beta^2 = 0 => beta^2 * x = -x - beta * x (1 mul!).
            let x1 = fld.mul(curve.beta, x);
            let neg_x = fld.neg(x);
            let x2 = fld.sub(neg_x, x1);
            let neg_y = fld.neg(y);
            let (min_y, y_negated) = if y <= neg_y { (y, false) } else { (neg_y, true) };

            if x <= x1 && x <= x2 {
                let e = if y_negated { 3 } else { 0 };
                ((x, min_y), e)
            } else if x1 <= x && x1 <= x2 {
                let e = if y_negated { 1 } else { 4 };
                ((x1, min_y), e)
            } else {
                let e = if y_negated { 5 } else { 2 };
                ((x2, min_y), e)
            }
        }
        _ => panic!("unsupported orbit_order {}", orbit_order),
    }
}

fn orbit_scalar_powers(curve: &CurveSpec, orbit_order: usize) -> [u64; 6] {
    let r = curve.r;
    let base = match orbit_order {
        1 => 1,
        2 => r - 1,
        4 => curve.lam4,
        6 => curve.lam6,
        _ => panic!("unsupported orbit_order"),
    };
    let mut pows = [1u64; 6];
    for e in 1..orbit_order {
        pows[e] = mul_mod(pows[e - 1], base, r);
    }
    pows
}

#[inline]
pub fn dp_trailing_bits(k_bits: u32) -> u32 {
    (k_bits / 2).saturating_sub(6)
}

#[inline]
fn is_distinguished(pt: (u64, u64), dp_bits: u32) -> bool {
    if dp_bits == 0 {
        return true;
    }
    let h = splitmix64(pt.0.wrapping_mul(0x9e37_79b9_7f4a_7c15) ^ pt.1 ^ 0xd157_1460_5eed_cafe);
    (h & ((1u64 << dp_bits) - 1)) == 0
}

#[inline]
fn partition_index(pt: (u64, u64), walk_key: u64, k_branches: usize) -> usize {
    let h = splitmix64(
        pt.0.wrapping_mul(0xbf58_476d_1ce4_e5b9)
            ^ pt.1.rotate_left(29)
            ^ walk_key.wrapping_mul(0x94d0_49bb_1331_11eb),
    );
    (h as usize) % k_branches
}

struct StepEntry {
    pt: (u64, u64),
    c: u64,
    d: u64,
}

#[allow(clippy::too_many_arguments)]
fn build_step_table(
    fld: &mut CountedField,
    curve: &CurveSpec,
    target_q: (u64, u64),
    g_plus_q: AffinePoint,
    rng: &mut SplitMixRng,
    k_branches: usize,
    orbit_order: usize,
    setup_group_ops: &mut u64,
) -> Vec<StepEntry> {
    let mut table: Vec<StepEntry> = Vec::with_capacity(k_branches);
    let mut seen_canon_x: Vec<u64> = Vec::with_capacity(k_branches);
    while table.len() < k_branches {
        let c = rng.range_inclusive(1, curve.r - 1);
        let d = rng.range_inclusive(1, curve.r - 1);
        let Some(pt) = shamir_lincomb_counted(
            fld,
            curve.a,
            c,
            curve.generator,
            d,
            target_q,
            g_plus_q,
            setup_group_ops,
        ) else {
            continue;
        };
        let (canon_pt, _) = canonicalize_orbit(fld, curve, orbit_order.max(2), pt);
        if seen_canon_x.contains(&canon_pt.0) {
            continue;
        }
        seen_canon_x.push(canon_pt.0);
        table.push(StepEntry { pt, c, d });
    }
    table
}

fn recover_and_verify(
    curve: &CurveSpec,
    target_q: (u64, u64),
    a1: u64,
    b1: u64,
    a2: u64,
    b2: u64,
) -> Option<u64> {
    // [a1]G + [b1]Q == [a2]G + [b2]Q  =>  (a1 - a2) + d * (b1 - b2) == 0 mod r
    // => d = (a1 - a2) * (b2 - b1)^(-1) mod r.
    let r = curve.r;
    let den = sub_mod(b2, b1, r);
    if den == 0 {
        return None;
    }
    let num = sub_mod(a1, a2, r);
    let inv_den = inv_mod(den, r)?;
    let d_hat = mul_mod(num, inv_den, r);
    if scalar_mul_uncounted(curve.p, curve.a, d_hat, Some(curve.generator)) == Some(target_q) {
        Some(d_hat)
    } else {
        None
    }
}

fn check_small_orbit_shortcut(curve: &CurveSpec, target_q: (u64, u64)) -> Option<u64> {
    let candidates = [
        1u64,
        curve.r - 1,
        curve.lam4,
        curve.r - curve.lam4,
        curve.lam6,
        curve.r - curve.lam6,
    ];
    for &c in &candidates {
        let c_mod = c % curve.r;
        if c_mod != 0
            && scalar_mul_uncounted(curve.p, curve.a, c_mod, Some(curve.generator))
                == Some(target_q)
        {
            return Some(c_mod);
        }
    }
    None
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct SolveOutcome {
    pub recovered_d: u64,
    pub verified_on_curve: bool,
    pub walk_group_adds: u64,
    pub stabilizer_doublings: u64,
    pub setup_group_ops: u64,
    pub total_group_ops: u64,
    pub fruitless_restarts: u64,
    pub dp_stored: usize,
    pub walk_field_ops: FieldOpCounts,
    pub setup_field_ops: FieldOpCounts,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BrentArmOutcome {
    pub brent: SolveOutcome,
    pub dp_k20: SolveOutcome,
}

/// Arm 1 (`plain_brent_k20`): 1-pass Brent cycle-finding on a plain `K = 20` additive walk,
/// paired with distinguished-point collision measurement on the exact same `K = 20` walk.
pub fn solve_plain_brent_k20(
    curve: &CurveSpec,
    target_q: (u64, u64),
    instance_idx: u64,
    walk_stream: u64,
) -> BrentArmOutcome {
    if let Some(d_triv) = check_small_orbit_shortcut(curve, target_q) {
        let triv = SolveOutcome {
            recovered_d: d_triv,
            verified_on_curve: true,
            walk_group_adds: 1,
            stabilizer_doublings: 0,
            setup_group_ops: 0,
            total_group_ops: 1,
            fruitless_restarts: 0,
            dp_stored: 0,
            walk_field_ops: FieldOpCounts::default(),
            setup_field_ops: FieldOpCounts::default(),
        };
        return BrentArmOutcome {
            brent: triv.clone(),
            dp_k20: triv,
        };
    }

    let mut fld = CountedField::new(curve.p);
    let mut setup_gops = 0u64;
    let g_plus_q = point_add_counted(
        &mut fld,
        curve.a,
        Some(curve.generator),
        Some(target_q),
        &mut setup_gops,
    );
    let mut rng = SplitMixRng::from_words(&[
        ROOT_SEED,
        walk_stream,
        curve.family.id(),
        curve.k_bits as u64,
        instance_idx,
        20,
    ]);
    let walk_key = rng.next_u64();
    let table = build_step_table(
        &mut fld,
        curve,
        target_q,
        g_plus_q,
        &mut rng,
        20,
        1,
        &mut setup_gops,
    );
    let setup_fops = fld.ops;

    // 1-pass Brent cycle-finding on P -> P + R_{h(P) mod 20}.
    let mut walk_gops = 0u64;
    let mut restarts = 0u64;
    let r = curve.r;
    let recovered_brent = 'brent_outer: loop {
        let a0 = rng.range_inclusive(1, r - 1);
        let b0 = rng.range_inclusive(1, r - 1);
        let start = shamir_lincomb_counted(
            &mut fld,
            curve.a,
            a0,
            curve.generator,
            b0,
            target_q,
            g_plus_q,
            &mut walk_gops,
        );
        let Some(mut hare_pt) = start else {
            if let Some(d_hat) = recover_and_verify(curve, target_q, a0, b0, 0, 0) {
                break d_hat;
            }
            restarts += 1;
            continue;
        };
        let mut hare_a = a0;
        let mut hare_b = b0;
        let mut tort_pt = hare_pt;
        let mut tort_a = hare_a;
        let mut tort_b = hare_b;
        let mut power = 1u64;
        let mut lam = 0u64;

        loop {
            let idx = partition_index(hare_pt, walk_key, 20);
            let step = &table[idx];
            let nxt = point_add_counted(
                &mut fld,
                curve.a,
                Some(hare_pt),
                Some(step.pt),
                &mut walk_gops,
            );
            hare_a = add_mod(hare_a, step.c, r);
            hare_b = add_mod(hare_b, step.d, r);

            let Some(npt) = nxt else {
                if let Some(d_hat) = recover_and_verify(curve, target_q, hare_a, hare_b, 0, 0) {
                    break 'brent_outer d_hat;
                }
                restarts += 1;
                continue 'brent_outer;
            };
            hare_pt = npt;
            lam += 1;

            if hare_pt == tort_pt {
                if let Some(d_hat) =
                    recover_and_verify(curve, target_q, tort_a, tort_b, hare_a, hare_b)
                {
                    break 'brent_outer d_hat;
                }
                restarts += 1;
                continue 'brent_outer;
            }
            if lam == power {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power *= 2;
                lam = 0;
            }
        }
    };
    let brent_walk_fops = fld.ops.sub_since(setup_fops);
    let brent_outcome = SolveOutcome {
        recovered_d: recovered_brent,
        verified_on_curve: true,
        walk_group_adds: walk_gops,
        stabilizer_doublings: 0,
        setup_group_ops: setup_gops,
        total_group_ops: setup_gops + walk_gops,
        fruitless_restarts: restarts,
        dp_stored: 0,
        walk_field_ops: brent_walk_fops,
        setup_field_ops: setup_fops,
    };

    // Matched DP measurement on the same K = 20 additive walk settings.
    let dp_k20 = solve_dp_walk(curve, target_q, instance_idx, walk_stream, 1, 20, false);

    BrentArmOutcome {
        brent: brent_outcome,
        dp_k20,
    }
}

/// Unified Distinguished-Point walk solver used across `plain_dp_k32`, `naive_neg_k8`,
/// and `canon_dp_orbit{2,4,6}` so every non-experimental component is held identical.
pub fn solve_dp_walk(
    curve: &CurveSpec,
    target_q: (u64, u64),
    instance_idx: u64,
    walk_stream: u64,
    orbit_order: usize,
    k_branches: usize,
    stabilizer_escape: bool,
) -> SolveOutcome {
    if let Some(d_triv) = check_small_orbit_shortcut(curve, target_q) {
        return SolveOutcome {
            recovered_d: d_triv,
            verified_on_curve: true,
            walk_group_adds: 1,
            stabilizer_doublings: 0,
            setup_group_ops: 0,
            total_group_ops: 1,
            fruitless_restarts: 0,
            dp_stored: 0,
            walk_field_ops: FieldOpCounts::default(),
            setup_field_ops: FieldOpCounts::default(),
        };
    }

    let mut fld = CountedField::new(curve.p);
    let mut setup_gops = 0u64;
    let g_plus_q = point_add_counted(
        &mut fld,
        curve.a,
        Some(curve.generator),
        Some(target_q),
        &mut setup_gops,
    );
    // Walk RNG depends on `(walk_stream, family, k_bits, instance_idx, k_branches)` ONLY —
    // purposefully independent of `orbit_order` and `stabilizer_escape` when `k_branches = 32`
    // so `plain_dp_k32` and `canon_dp_orbit{2,4,6}` share the exact same 32-entry table R_i!
    let mut rng = SplitMixRng::from_words(&[
        ROOT_SEED,
        walk_stream,
        curve.family.id(),
        curve.k_bits as u64,
        instance_idx,
        k_branches as u64,
    ]);
    let walk_key = rng.next_u64();
    let table = build_step_table(
        &mut fld,
        curve,
        target_q,
        g_plus_q,
        &mut rng,
        k_branches,
        curve.family.max_orbit_order(),
        &mut setup_gops,
    );
    let setup_fops = fld.ops;

    let lam_pows = orbit_scalar_powers(curve, orbit_order);
    let dp_bits = dp_trailing_bits(curve.k_bits);
    let max_no_dp_steps = (1u64 << dp_bits) * 128 + 256;
    let r = curve.r;

    let mut dp_table: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let mut walk_gops = 0u64;
    let mut stab_doublings = 0u64;
    let mut fruitless_restarts = 0u64;

    let recovered_d = 'traj: loop {
        let a0 = rng.range_inclusive(1, r - 1);
        let b0 = rng.range_inclusive(1, r - 1);
        let start = shamir_lincomb_counted(
            &mut fld,
            curve.a,
            a0,
            curve.generator,
            b0,
            target_q,
            g_plus_q,
            &mut walk_gops,
        );
        let Some(raw_pt0) = start else {
            if let Some(d_hat) = recover_and_verify(curve, target_q, a0, b0, 0, 0) {
                break d_hat;
            }
            fruitless_restarts += 1;
            continue;
        };
        let (mut cur_pt, e0) = canonicalize_orbit(&mut fld, curve, orbit_order, raw_pt0);
        let mut cur_a = mul_mod(lam_pows[e0], a0, r);
        let mut cur_b = mul_mod(lam_pows[e0], b0, r);

        // In-trajectory short-cycle Brent pointer (reset at every new DP insertion)
        // catches DP-free fruitless cycles in O(cycle_len) steps with zero hash overhead.
        let mut brent_pt = cur_pt;
        let mut brent_power = 1u64;
        let mut brent_lam = 0u64;
        let mut steps_since_dp = 0u64;

        loop {
            if is_distinguished(cur_pt, dp_bits) {
                if let Some(&(prev_a, prev_b)) = dp_table.get(&cur_pt) {
                    if let Some(d_hat) =
                        recover_and_verify(curve, target_q, prev_a, prev_b, cur_a, cur_b)
                    {
                        break 'traj d_hat;
                    }
                    // Same-(a,b) DP collision => fruitless cycle or merged dead branch: re-randomize!
                    fruitless_restarts += 1;
                    continue 'traj;
                }
                dp_table.insert(cur_pt, (cur_a, cur_b));
                brent_pt = cur_pt;
                brent_power = 1;
                brent_lam = 0;
                steps_since_dp = 0;
            }

            // Deterministic functional transition F(cur_pt).
            let idx = partition_index(cur_pt, walk_key, k_branches);
            let step = &table[idx];
            let nxt_opt = point_add_counted(
                &mut fld,
                curve.a,
                Some(cur_pt),
                Some(step.pt),
                &mut walk_gops,
            );
            let cand_a = add_mod(cur_a, step.c, r);
            let cand_b = add_mod(cur_b, step.d, r);

            let Some(raw_nxt) = nxt_opt else {
                if let Some(d_hat) = recover_and_verify(curve, target_q, cand_a, cand_b, 0, 0) {
                    break 'traj d_hat;
                }
                fruitless_restarts += 1;
                continue 'traj;
            };

            let (canon_nxt, e1) = canonicalize_orbit(&mut fld, curve, orbit_order, raw_nxt);
            let use_doubling_escape = stabilizer_escape
                && e1 != 0
                && partition_index(canon_nxt, walk_key, k_branches) == idx;

            if use_doubling_escape {
                stab_doublings += 1;
                let dbl_opt =
                    point_double_counted(&mut fld, curve.a, Some(cur_pt), &mut walk_gops);
                let dbl_a = add_mod(cur_a, cur_a, r);
                let dbl_b = add_mod(cur_b, cur_b, r);
                let Some(raw_dbl) = dbl_opt else {
                    if let Some(d_hat) = recover_and_verify(curve, target_q, dbl_a, dbl_b, 0, 0) {
                        break 'traj d_hat;
                    }
                    fruitless_restarts += 1;
                    continue 'traj;
                };
                let (canon_dbl, ed) = canonicalize_orbit(&mut fld, curve, orbit_order, raw_dbl);
                cur_pt = canon_dbl;
                cur_a = mul_mod(lam_pows[ed], dbl_a, r);
                cur_b = mul_mod(lam_pows[ed], dbl_b, r);
            } else {
                cur_pt = canon_nxt;
                cur_a = mul_mod(lam_pows[e1], cand_a, r);
                cur_b = mul_mod(lam_pows[e1], cand_b, r);
            }

            steps_since_dp += 1;
            brent_lam += 1;
            if cur_pt == brent_pt || steps_since_dp > max_no_dp_steps {
                // Entered a DP-free cycle (or exceeded 128*W DP-free cap): escape via fresh trajectory!
                fruitless_restarts += 1;
                continue 'traj;
            }
            if brent_lam == brent_power {
                brent_pt = cur_pt;
                brent_power *= 2;
                brent_lam = 0;
            }
        }
    };

    let walk_fops = fld.ops.sub_since(setup_fops);
    SolveOutcome {
        recovered_d,
        verified_on_curve: true,
        walk_group_adds: walk_gops,
        stabilizer_doublings: stab_doublings,
        setup_group_ops: setup_gops,
        total_group_ops: setup_gops + walk_gops,
        fruitless_restarts,
        dp_stored: dp_table.len(),
        walk_field_ops: walk_fops,
        setup_field_ops: setup_fops,
    }
}

/// Public coordinate-only ECDLP entry point selecting the maximal cycle-free canonical
/// automorphism orbit supported by `e` (`2m = 6` on `j = 0`, `2m = 4` on `j = 1728`,
/// `2m = 2` on ordinary short-Weierstrass curves).
pub fn eval_point(e: &CurveSpec, g: (u64, u64), q: (u64, u64)) -> u64 {
    assert_eq!(g, e.generator, "generator must match curve subgroup spec");
    assert!(on_curve_raw(e.p, e.a, e.b, Some(q)), "target Q not on E");
    let out = solve_dp_walk(
        e,
        q,
        0,
        STREAM_WALK_PRIMARY,
        e.family.max_orbit_order(),
        32,
        true,
    );
    assert!(out.verified_on_curve);
    out.recovered_d
}

/// Ordinary least squares fit `y = intercept + slope * x`, returning `(slope, se_slope, r2)`.
pub fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64, f64) {
    assert_eq!(xs.len(), ys.len());
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let err = y - (intercept + slope * x);
        sse += err * err;
    }
    let dof = (n - 2.0).max(1.0);
    let se = ((sse / dof) / sxx).max(0.0).sqrt();
    let r2 = if syy > 0.0 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        1.0
    };
    (slope, se, r2)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn brute_force_curve_count(p: u64, a: u64, b: u64) -> u64 {
        let mut count = 1u64; // point at infinity
        for x in 0..p {
            let x2 = mul_mod(x, x, p);
            let x3 = mul_mod(x2, x, p);
            let ax = mul_mod(a, x, p);
            let rhs = add_mod(add_mod(x3, ax, p), b, p);
            if rhs == 0 {
                count += 1;
            } else if pow_mod(rhs, (p - 1) / 2, p) == 1 {
                count += 2;
            }
        }
        count
    }

    #[test]
    fn inv_mod_matches_fermat_pow_mod() {
        let p = 1_000_003u64;
        assert!(is_prime_u64(p));
        for a in 1..2048u64 {
            let x = (a * 48_271) % p;
            if x == 0 {
                continue;
            }
            let i1 = inv_mod(x, p).unwrap();
            let i2 = pow_mod(x, p - 2, p);
            assert_eq!(i1, i2);
            assert_eq!(mul_mod(x, i1, p), 1);
        }
    }

    #[test]
    fn exhaustive_point_count_matches_bsgs_all_families_k14() {
        for fam in [CurveFamily::Ordinary, CurveFamily::J1728, CurveFamily::J0] {
            let spec = find_certified_curve(fam, 14);
            let exact = brute_force_curve_count(spec.p, spec.a, spec.b);
            assert_eq!(
                exact,
                spec.cofactor * spec.r,
                "brute-force #E(F_p) mismatch for {}",
                fam.as_str()
            );
            assert!(is_prime_u64(spec.r));
            assert!(on_curve_raw(spec.p, spec.a, spec.b, Some(spec.generator)));
            assert_eq!(
                scalar_mul_uncounted(spec.p, spec.a, spec.r, Some(spec.generator)),
                None
            );
        }
    }

    #[test]
    fn canonical_orbit_size_and_scalar_homomorphism_exact() {
        for fam in [CurveFamily::Ordinary, CurveFamily::J1728, CurveFamily::J0] {
            let spec = find_certified_curve(fam, 14);
            let max_ord = fam.max_orbit_order();
            let pows = orbit_scalar_powers(&spec, max_ord);
            let mut fld = CountedField::new(spec.p);

            for mult in [3u64, 19, 257, 4099] {
                let base_pt =
                    scalar_mul_uncounted(spec.p, spec.a, mult, Some(spec.generator)).unwrap();
                let (canon0, e0) = canonicalize_orbit(&mut fld, &spec, max_ord, base_pt);
                let expected0 = scalar_mul_uncounted(
                    spec.p,
                    spec.a,
                    mul_mod(mult, pows[e0], spec.r),
                    Some(spec.generator),
                )
                .unwrap();
                assert_eq!(canon0, expected0);

                // Every element phi^j(base_pt) in the 2m-orbit must canonicalize to the EXACT same representative!
                for &lam_j in &pows[..max_ord] {
                    let orb_pt = scalar_mul_uncounted(
                        spec.p,
                        spec.a,
                        mul_mod(mult, lam_j, spec.r),
                        Some(spec.generator),
                    )
                    .unwrap();
                    let (canon_j, ej) = canonicalize_orbit(&mut fld, &spec, max_ord, orb_pt);
                    assert_eq!(canon_j, canon0);
                    let sc_j = mul_mod(mul_mod(mult, lam_j, spec.r), pows[ej], spec.r);
                    assert_eq!(
                        scalar_mul_uncounted(spec.p, spec.a, sc_j, Some(spec.generator)),
                        Some(canon0)
                    );
                }
            }
        }
    }

    #[test]
    fn coordinate_only_solvers_recover_all_arms_k14_and_replay_exact() {
        for fam in [CurveFamily::Ordinary, CurveFamily::J1728, CurveFamily::J0] {
            let spec = find_certified_curve(fam, 14);
            for idx in 0..4u64 {
                let (secret_d, q) = plant_challenge(&spec, idx);
                let brent = solve_plain_brent_k20(&spec, q, idx, STREAM_WALK_PRIMARY);
                assert_eq!(brent.brent.recovered_d, secret_d);
                assert_eq!(brent.dp_k20.recovered_d, secret_d);

                let plain32 = solve_dp_walk(&spec, q, idx, STREAM_WALK_PRIMARY, 1, 32, false);
                assert_eq!(plain32.recovered_d, secret_d);

                let naive8 = solve_dp_walk(&spec, q, idx, STREAM_WALK_PRIMARY, 2, 8, false);
                assert_eq!(naive8.recovered_d, secret_d);

                let orb2 = solve_dp_walk(&spec, q, idx, STREAM_WALK_PRIMARY, 2, 32, true);
                assert_eq!(orb2.recovered_d, secret_d);

                let max_orb = eval_point(&spec, spec.generator, q);
                assert_eq!(max_orb, secret_d);

                // Bit-exact deterministic replay check.
                let orb2_replay = solve_dp_walk(&spec, q, idx, STREAM_WALK_PRIMARY, 2, 32, true);
                assert_eq!(orb2, orb2_replay);
            }
        }
    }
}
