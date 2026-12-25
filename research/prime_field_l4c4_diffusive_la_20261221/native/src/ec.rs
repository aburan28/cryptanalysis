//! Short-Weierstrass elliptic curves over `F_p`, deterministic Hasse-interval
//! BSGS prime-order curve construction, target-independent factor bases,
//! byte-comb fast scalar evaluation, and blind coordinate-only DLP fixtures.

use crate::field::{add_mod, inv_mod, is_prime_u64, mul_mod, neg_mod, sqrt_mod_prime, sub_mod};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPoint {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_r: u64,
}

impl CurveFp {
    pub fn is_nonsingular_ordinary(p: u64, a: u64, b: u64) -> bool {
        if a == 0 || b == 0 {
            // Excludes j = 1728 (b = 0) and j = 0 (a = 0).
            return false;
        }
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        disc != 0
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = mul_mod(mul_mod(self.a, self.a, p), self.a, p);
        let b2 = mul_mod(self.b, self.b, p);
        let four_a3 = mul_mod(4 % p, a3, p);
        let denom = add_mod(four_a3, mul_mod(27 % p, b2, p), p);
        let num = mul_mod(1728 % p, four_a3, p);
        mul_mod(num, inv_mod(denom, p).expect("nonsingular j_invariant"), p)
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine { x, y } => {
                x < self.p && y < self.p && mul_mod(y, y, self.p) == self.rhs(x)
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine { x, y } => EcPoint::Affine {
                x,
                y: neg_mod(y, self.p),
            },
        }
    }

    pub fn double_counted(&self, pt: EcPoint) -> (EcPoint, u64) {
        match pt {
            EcPoint::Infinity => (EcPoint::Infinity, 0),
            EcPoint::Affine { x, y } => {
                if y == 0 {
                    return (EcPoint::Infinity, 0);
                }
                let p = self.p;
                let x2 = mul_mod(x, x, p);
                let three_x2 = add_mod(add_mod(x2, x2, p), x2, p);
                let num = add_mod(three_x2, self.a, p);
                let den = add_mod(y, y, p);
                let inv_den = inv_mod(den, p).expect("nonzero 2y");
                let lam = mul_mod(num, inv_den, p);
                let lam2 = mul_mod(lam, lam, p);
                let x3 = sub_mod(sub_mod(lam2, x, p), x, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, p), p), y, p);
                (EcPoint::Affine { x: x3, y: y3 }, 5)
            }
        }
    }

    pub fn add_counted(&self, p1: EcPoint, p2: EcPoint) -> (EcPoint, u64) {
        match (p1, p2) {
            (EcPoint::Infinity, q) => (q, 0),
            (p, EcPoint::Infinity) => (p, 0),
            (EcPoint::Affine { x: x1, y: y1 }, EcPoint::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_counted(p1);
                    }
                    return (EcPoint::Infinity, 0);
                }
                let p = self.p;
                let num = sub_mod(y2, y1, p);
                let den = sub_mod(x2, x1, p);
                let inv_den = inv_mod(den, p).expect("distinct x in add_counted");
                let lam = mul_mod(num, inv_den, p);
                let lam2 = mul_mod(lam, lam, p);
                let x3 = sub_mod(sub_mod(lam2, x1, p), x2, p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                (EcPoint::Affine { x: x3, y: y3 }, 4)
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        self.add_counted(p1, p2).0
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: EcPoint) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.double_counted(base).0;
            k >>= 1;
        }
        acc
    }
}

fn ceil_sqrt_u128(n: u128) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = 1u128 << ((128 - n.leading_zeros()).div_ceil(2));
    loop {
        let nx = (x + n / x) >> 1;
        if nx >= x {
            break;
        }
        x = nx;
    }
    while x * x < n {
        x += 1;
    }
    while x > 0 && (x - 1) * (x - 1) >= n {
        x -= 1;
    }
    x as u64
}

fn floor_sqrt_u128(n: u128) -> u64 {
    let c = ceil_sqrt_u128(n);
    if (c as u128) * (c as u128) > n {
        c - 1
    } else {
        c
    }
}

/// Canonical `n`-bit prime `p_n <= 2^n - 2 * ceil(2^(n/2)) - 16`.
pub fn canonical_prime_for_bits(n_bits: u32) -> u64 {
    assert!((10..=30).contains(&n_bits));
    let two_n = 1u64 << n_bits;
    let ceil_half = ceil_sqrt_u128(1u128 << n_bits);
    let mut cand = two_n - 2 * ceil_half - 16;
    if cand.is_multiple_of(2) {
        cand -= 1;
    }
    while !is_prime_u64(cand) {
        cand -= 2;
    }
    cand
}

fn first_two_points(p: u64, a: u64, b: u64) -> (EcPoint, EcPoint) {
    let tmp = CurveFp {
        p,
        a,
        b,
        order_r: 0,
    };
    let mut found = Vec::with_capacity(2);
    for x in 0..p {
        let rhs = tmp.rhs(x);
        if rhs == 0 {
            continue;
        }
        if let Some(mut y) = sqrt_mod_prime(rhs, p) {
            if y > (p - 1) / 2 {
                y = p - y;
            }
            found.push(EcPoint::Affine { x, y });
            if found.len() == 2 {
                return (found[0], found[1]);
            }
        }
    }
    panic!("every curve over F_p (p >= 37) has >= 2 affine non-2-torsion points");
}

/// Hasse-interval BSGS testing whether `#E(F_p)` is a prime `r`.
/// For `p >= 37`, any prime `r in [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]` has no
/// proper multiple in the Hasse interval, so `P != O` and `[r]P == O` uniquely
/// certifies `#E(F_p) = r`.
fn prime_group_order_bsgs(p: u64, a: u64, b: u64) -> Option<(u64, EcPoint)> {
    let curve = CurveFp {
        p,
        a,
        b,
        order_r: 0,
    };
    let (g, p2) = first_two_points(p, a, b);
    let hasse = floor_sqrt_u128(4u128 * (p as u128));
    let m = (ceil_sqrt_u128((2 * hasse + 1) as u128) as usize).max(4);
    // Baby steps: j * G for j = 0..m
    let mut babies = Vec::with_capacity(m);
    let mut cur = EcPoint::Infinity;
    for j in 0..m {
        babies.push((cur, j as i64));
        cur = curve.add(cur, g);
    }
    let step = curve.neg(cur); // -m * G
    // Target: [p + 1 + hasse] G = [k * m + j] G => [p + 1 + hasse - k * m] G == [j] G
    let max_k = ((2 * hasse) as usize) / m + 2;
    let mut giant = curve.scalar_mul(p + 1 + hasse, g);
    for k in 0..=max_k {
        for &(baby_pt, j) in &babies {
            if giant == baby_pt {
                let offset = (k as i64) * (m as i64) + j;
                let cand_r_i = (p as i64) + 1 + (hasse as i64) - offset;
                if cand_r_i > 2 {
                    let cand_r = cand_r_i as u64;
                    if cand_r.abs_diff(p + 1) <= hasse
                        && is_prime_u64(cand_r)
                        && curve.scalar_mul(cand_r, g) == EcPoint::Infinity
                        && curve.scalar_mul(cand_r, p2) == EcPoint::Infinity
                    {
                        return Some((cand_r, g));
                    }
                }
            }
        }
        giant = curve.add(giant, step);
    }
    None
}

/// Deterministic canonical `n`-bit ordinary prime-order Weierstrass curve and generator `G`.
pub fn canonical_curve_for_bits(n_bits: u32) -> (CurveFp, EcPoint) {
    let p = canonical_prime_for_bits(n_bits);
    let a = p - 3;
    for b in 1..p {
        if !CurveFp::is_nonsingular_ordinary(p, a, b) {
            continue;
        }
        if let Some((r, g)) = prime_group_order_bsgs(p, a, b) {
            let curve = CurveFp {
                p,
                a,
                b,
                order_r: r,
            };
            let j = curve.j_invariant();
            if j != 0 && j != (1728 % p) && curve.is_on_curve(g) {
                return (curve, g);
            }
        }
    }
    panic!("no prime-order ordinary curve found for n_bits={n_bits}");
}

/// Target-independent factor base: first `fb_size` affine points with `x > x(G)`
/// normalized to canonical half-plane `1 <= y <= (p - 1)/2`.
pub fn build_factor_base(curve: &CurveFp, g: EcPoint, fb_size: usize) -> Vec<EcPoint> {
    let gx = match g {
        EcPoint::Affine { x, .. } => x,
        EcPoint::Infinity => panic!("generator cannot be infinity"),
    };
    let mut fb = Vec::with_capacity(fb_size);
    let mut x = gx + 1;
    let half_p = (curve.p - 1) / 2;
    while fb.len() < fb_size && x < curve.p {
        let rhs = curve.rhs(x);
        if rhs != 0 {
            if let Some(mut y) = sqrt_mod_prime(rhs, curve.p) {
                if y > half_p {
                    y = curve.p - y;
                }
                if y != 0 {
                    fb.push(EcPoint::Affine { x, y });
                }
            }
        }
        x += 1;
    }
    assert_eq!(fb.len(), fb_size, "factor base exhausted F_p");
    fb
}

/// Precomputed 3-byte comb `[0..255] * 256^w * P` (`w = 0, 1, 2`) for scalars `< 2^24`.
pub struct ByteComb {
    curve: CurveFp,
    windows: [[EcPoint; 256]; 3],
}

impl ByteComb {
    pub fn new(curve: CurveFp, base: EcPoint) -> Self {
        let mut windows = [[EcPoint::Infinity; 256]; 3];
        let mut win_base = base;
        for row in &mut windows {
            let mut acc = EcPoint::Infinity;
            for slot in row.iter_mut() {
                *slot = acc;
                acc = curve.add(acc, win_base);
            }
            // Advance by 256 * win_base (= acc after 256 additions)
            win_base = acc;
        }
        Self { curve, windows }
    }

    #[inline]
    pub fn mul_counted(&self, scalar: u64) -> (EcPoint, u64) {
        debug_assert!(scalar < (1 << 24));
        let b0 = (scalar & 0xff) as usize;
        let b1 = ((scalar >> 8) & 0xff) as usize;
        let b2 = ((scalar >> 16) & 0xff) as usize;
        let (p01, m01) = self.curve.add_counted(self.windows[0][b0], self.windows[1][b1]);
        let (p012, m012) = self.curve.add_counted(p01, self.windows[2][b2]);
        (p012, m01 + m012)
    }
}

/// Strictly blind coordinate-only DLP problem instance: holds no secret scalar.
#[derive(Clone, Debug)]
pub struct PublicDlpInstance {
    pub curve: CurveFp,
    pub g: EcPoint,
    pub q: EcPoint,
}
