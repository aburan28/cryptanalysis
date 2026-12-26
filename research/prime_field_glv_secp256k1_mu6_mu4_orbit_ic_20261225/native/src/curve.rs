//! Elliptic curve arithmetic over F_p for j=0 (mu_6), j=1728 (mu_4), and generic (mu_2) curves,
//! plus deterministic prime-order curve generation via Cornacchia and BSGS point counting.

use std::collections::HashMap;

use crate::field::{
    add_mod, cornacchia, inv_mod, inv_mod_counted, is_prime_u64, isqrt_u128, mul_mod,
    mul_mod_counted, neg_mod, pow_mod, sqrt_mod, sub_mod, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Family {
    J0,
    J1728,
    Generic,
}

impl Family {
    pub fn as_str(self) -> &'static str {
        match self {
            Family::J0 => "j0_mu6",
            Family::J1728 => "j1728_mu4",
            Family::Generic => "generic_mu2",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum OrbitMode {
    Raw,
    Mu2,
    Mu4,
    Mu6,
}

impl OrbitMode {
    pub fn order(self) -> u64 {
        match self {
            OrbitMode::Raw => 1,
            OrbitMode::Mu2 => 2,
            OrbitMode::Mu4 => 4,
            OrbitMode::Mu6 => 6,
        }
    }

    pub fn x_orbit_size(self) -> usize {
        match self {
            OrbitMode::Raw | OrbitMode::Mu2 => 1,
            OrbitMode::Mu4 => 2,
            OrbitMode::Mu6 => 3,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub family: Family,
    pub bit_len: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    /// Prime subgroup order N (cofactor h = 1 for j=0 and generic; h = 2 for j=1728).
    pub n: u64,
    pub cofactor: u64,
    pub g: Point,
    /// beta (beta^3 == 1 mod p, beta != 1) for J0; i (i^2 == -1 mod p) for J1728; 1 for Generic.
    pub auto_const: u64,
    /// Eigenvalue lambda mod N: phi(P) = [lambda]P for J0 (lambda^2+lambda+1=0),
    /// psi(P) = [lambda]P for J1728 (lambda^2+1=0), 1 for Generic.
    pub lambda: u64,
}

#[derive(Default, Clone, Copy, Debug)]
pub struct OpCounts {
    pub group_ops: u64,
    pub fmul: u64,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => Point::Affine(x, neg_mod(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut c = OpCounts::default();
        self.add_counted(p1, p2, &mut c)
    }

    pub fn dbl(&self, pt: Point) -> Point {
        let mut c = OpCounts::default();
        self.dbl_counted(pt, &mut c)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, cnt: &mut OpCounts) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        cnt.group_ops += 1;
                        return Point::Inf;
                    }
                    return self.dbl_counted(p1, cnt);
                }
                cnt.group_ops += 1;
                let dy = sub_mod(y2, y1, self.p);
                let dx = sub_mod(x2, x1, self.p);
                let inv_dx = match inv_mod_counted(dx, self.p, &mut cnt.fmul) {
                    Some(v) => v,
                    None => return Point::Inf,
                };
                let lam = mul_mod_counted(dy, inv_dx, self.p, &mut cnt.fmul);
                let lam2 = mul_mod_counted(lam, lam, self.p, &mut cnt.fmul);
                let x3 = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                let dx3 = sub_mod(x1, x3, self.p);
                let y3 = sub_mod(mul_mod_counted(lam, dx3, self.p, &mut cnt.fmul), y1, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn dbl_counted(&self, pt: Point, cnt: &mut OpCounts) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                cnt.group_ops += 1;
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mul_mod_counted(x, x, self.p, &mut cnt.fmul);
                let num = add_mod(mul_mod_counted(3, x2, self.p, &mut cnt.fmul), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let inv_den = match inv_mod_counted(den, self.p, &mut cnt.fmul) {
                    Some(v) => v,
                    None => return Point::Inf,
                };
                let lam = mul_mod_counted(num, inv_den, self.p, &mut cnt.fmul);
                let lam2 = mul_mod_counted(lam, lam, self.p, &mut cnt.fmul);
                let two_x = add_mod(x, x, self.p);
                let x3 = sub_mod(lam2, two_x, self.p);
                let dx3 = sub_mod(x, x3, self.p);
                let y3 = sub_mod(mul_mod_counted(lam, dx3, self.p, &mut cnt.fmul), y, self.p);
                Point::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, k: u64, pt: Point) -> Point {
        let mut c = OpCounts::default();
        self.scalar_mul_counted(k, pt, &mut c)
    }

    pub fn scalar_mul_counted(&self, mut k: u64, pt: Point, cnt: &mut OpCounts) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_counted(acc, base, cnt);
            }
            k >>= 1;
            if k > 0 {
                base = self.dbl_counted(base, cnt);
            }
        }
        acc
    }

    /// Apply primitive CM automorphism: phi(x,y) = (beta*x, y) for J0,
    /// psi(x,y) = (-x, i*y) for J1728, identity for Generic.
    pub fn apply_auto(&self, pt: Point) -> Point {
        match (self.family, pt) {
            (_, Point::Inf) => Point::Inf,
            (Family::J0, Point::Affine(x, y)) => {
                Point::Affine(mul_mod(self.auto_const, x, self.p), y)
            }
            (Family::J1728, Point::Affine(x, y)) => {
                Point::Affine(neg_mod(x, self.p), mul_mod(self.auto_const, y, self.p))
            }
            (Family::Generic, q) => q,
        }
    }

    /// Apply auto^pow (for pow in 0..x_orbit_size) and optional negation.
    /// Returns (image_point, scalar_multiplier mod N) so image = [mult]pt.
    pub fn apply_orbit_elem(&self, pt: Point, pow_auto: usize, negate: bool) -> (Point, u64) {
        let mut q = pt;
        let mut mult = 1u64;
        for _ in 0..pow_auto {
            q = self.apply_auto(q);
            mult = mul_mod(mult, self.lambda, self.n);
        }
        if negate {
            q = self.neg(q);
            mult = neg_mod(mult, self.n);
        }
        (q, mult)
    }

    /// Canonicalize pt under OrbitMode, returning (canonical_rep, mult_mod_n)
    /// such that canonical_rep = [mult_mod_n] pt.
    pub fn canonicalize(&self, pt: Point, mode: OrbitMode) -> (Point, u64) {
        let Point::Affine(x, y) = pt else {
            return (Point::Inf, 1);
        };
        match mode {
            OrbitMode::Raw => (pt, 1),
            OrbitMode::Mu2 => {
                let ny = neg_mod(y, self.p);
                if y <= ny {
                    (Point::Affine(x, y), 1)
                } else {
                    (Point::Affine(x, ny), self.n - 1)
                }
            }
            OrbitMode::Mu4 => {
                debug_assert_eq!(self.family, Family::J1728);
                let nx = neg_mod(x, self.p);
                let iy = mul_mod(self.auto_const, y, self.p);
                let ny = neg_mod(y, self.p);
                let niy = neg_mod(iy, self.p);
                let lam = self.lambda;
                let nlam = neg_mod(lam, self.n);
                let cands = [
                    (Point::Affine(x, y), 1u64),
                    (Point::Affine(x, ny), self.n - 1),
                    (Point::Affine(nx, iy), lam),
                    (Point::Affine(nx, niy), nlam),
                ];
                let mut best = cands[0];
                for &cand in &cands[1..] {
                    if cand.0 < best.0 {
                        best = cand;
                    }
                }
                best
            }
            OrbitMode::Mu6 => {
                debug_assert_eq!(self.family, Family::J0);
                let bx = mul_mod(self.auto_const, x, self.p);
                let b2x = mul_mod(self.auto_const, bx, self.p);
                let ny = neg_mod(y, self.p);
                let lam = self.lambda;
                let lam2 = mul_mod(lam, lam, self.n);
                let n1 = self.n - 1;
                let nlam = neg_mod(lam, self.n);
                let nlam2 = neg_mod(lam2, self.n);
                let cands = [
                    (Point::Affine(x, y), 1u64),
                    (Point::Affine(x, ny), n1),
                    (Point::Affine(bx, y), lam),
                    (Point::Affine(bx, ny), nlam),
                    (Point::Affine(b2x, y), lam2),
                    (Point::Affine(b2x, ny), nlam2),
                ];
                let mut best = cands[0];
                for &cand in &cands[1..] {
                    if cand.0 < best.0 {
                        best = cand;
                    }
                }
                best
            }
        }
    }

    pub fn j_invariant(&self) -> u64 {
        // j = 1728 * 4A^3 / (4A^3 + 27B^2) mod p
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let four_a3 = mul_mod(4, a3, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(four_a3, mul_mod(27, b2, self.p), self.p);
        let num = mul_mod(1728 % self.p, four_a3, self.p);
        let inv_d = inv_mod(disc, self.p).expect("nonsingular curve");
        mul_mod(num, inv_d, self.p)
    }

    pub fn sample_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let x2 = mul_mod(x, x, self.p);
            let x3 = mul_mod(x2, x, self.p);
            let rhs = add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let pt = if rng.next_u64() & 1 == 0 {
                    Point::Affine(x, y)
                } else {
                    Point::Affine(x, neg_mod(y, self.p))
                };
                if pt != Point::Inf {
                    return pt;
                }
            }
        }
    }
}

fn find_cube_root_of_unity(p: u64) -> u64 {
    assert_eq!(p % 3, 1);
    let exp = (p - 1) / 3;
    for g in 2..p {
        let beta = pow_mod(g, exp, p);
        if beta != 1 && mul_mod(mul_mod(beta, beta, p), beta, p) == 1 {
            return beta;
        }
    }
    unreachable!("cube root of unity always exists for p == 1 mod 3");
}

fn find_sqrt_neg_one(p: u64) -> u64 {
    assert_eq!(p % 4, 1);
    let exp = (p - 1) / 4;
    for g in 2..p {
        let i = pow_mod(g, exp, p);
        if mul_mod(i, i, p) == p - 1 {
            return i;
        }
    }
    unreachable!("sqrt(-1) always exists for p == 1 mod 4");
}

fn random_prime_congruent(bit_len: u32, rem: u64, modulus: u64, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bit_len - 1);
    let span = 1u64 << (bit_len - 1);
    loop {
        let mut cand = lo + rng.gen_range(span);
        let r = cand % modulus;
        let diff = if rem >= r { rem - r } else { modulus + rem - r };
        cand = cand.wrapping_add(diff);
        if cand >= lo + span {
            continue;
        }
        if cand & 1 == 0 {
            continue;
        }
        if is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a deterministic prime-order j=0 (secp256k1-family) curve y^2 = x^3 + B over F_p.
pub fn generate_j0_curve(bit_len: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_congruent(bit_len, 1, 3, rng);
        let Some((a_c, b_c)) = cornacchia(3, 4 * p) else {
            continue;
        };
        let a_i = i64::try_from(a_c).unwrap();
        let b_i = i64::try_from(b_c).unwrap();
        let traces = [
            a_i,
            -a_i,
            (a_i + 3 * b_i) / 2,
            -(a_i + 3 * b_i) / 2,
            (a_i - 3 * b_i) / 2,
            -(a_i - 3 * b_i) / 2,
        ];
        let mut prime_orders = Vec::new();
        for &t in &traces {
            let ord = (i128::from(p) + 1 - i128::from(t)) as u64;
            if ord > 3 && ord % 3 == 1 && is_prime_u64(ord) {
                prime_orders.push(ord);
            }
        }
        if prime_orders.is_empty() {
            continue;
        }
        let beta = find_cube_root_of_unity(p);
        // Try B starting at 7 (secp256k1 constant) then small constants.
        for b in [7u64, 1, 2, 3, 5, 11, 13, 17, 19, 23] {
            let b_mod = b % p;
            if b_mod == 0 {
                continue;
            }
            let tmp = Curve {
                family: Family::J0,
                bit_len,
                p,
                a: 0,
                b: b_mod,
                n: 0,
                cofactor: 1,
                g: Point::Inf,
                auto_const: beta,
                lambda: 0,
            };
            let pt = tmp.sample_point(rng);
            for &ord in &prime_orders {
                if tmp.scalar_mul(ord, pt) == Point::Inf {
                    // Confirm not a smaller order (ord is prime and pt != Inf).
                    // Find eigenvalue lambda with lambda^2 + lambda + 1 == 0 mod ord.
                    let lam_cand = find_cube_root_of_unity(ord);
                    let lam_alt = sub_mod(0, add_mod(lam_cand, 1, ord), ord);
                    let phi_pt = tmp.apply_auto(pt);
                    let lambda = if tmp.scalar_mul(lam_cand, pt) == phi_pt {
                        lam_cand
                    } else if tmp.scalar_mul(lam_alt, pt) == phi_pt {
                        lam_alt
                    } else {
                        continue;
                    };
                    return Curve {
                        family: Family::J0,
                        bit_len,
                        p,
                        a: 0,
                        b: b_mod,
                        n: ord,
                        cofactor: 1,
                        g: pt,
                        auto_const: beta,
                        lambda,
                    };
                }
            }
        }
    }
}

/// Generate a deterministic j=1728 curve y^2 = x^3 + A*x over F_p (p == 1 mod 4)
/// with minimal cofactor h = 2 (#E(F_p) = 2 * N, N prime, N == 1 mod 4).
pub fn generate_j1728_curve(bit_len: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_congruent(bit_len, 1, 4, rng);
        let Some((u_c, v_c)) = cornacchia(1, p) else {
            continue;
        };
        // p = a_odd^2 + b_even^2
        let b_even = if u_c.is_multiple_of(2) { u_c } else { v_c };
        let b_i = i64::try_from(b_even).unwrap();
        let mut prime_subgroups = Vec::new();
        for &t in &[2 * b_i, -2 * b_i] {
            let total_ord = (i128::from(p) + 1 - i128::from(t)) as u64;
            if total_ord.is_multiple_of(2) {
                let sub_n = total_ord / 2;
                if sub_n > 5 && sub_n % 4 == 1 && is_prime_u64(sub_n) {
                    prime_subgroups.push(sub_n);
                }
            }
        }
        if prime_subgroups.is_empty() {
            continue;
        }
        let i_root = find_sqrt_neg_one(p);
        for a in 1u64..40 {
            let a_mod = a % p;
            // Require A non-square so E[2](F_p) = Z/2Z -> #E == 2 mod 4.
            if crate::field::legendre(a_mod, p) != -1 {
                continue;
            }
            let tmp = Curve {
                family: Family::J1728,
                bit_len,
                p,
                a: a_mod,
                b: 0,
                n: 0,
                cofactor: 2,
                g: Point::Inf,
                auto_const: i_root,
                lambda: 0,
            };
            let raw_pt = tmp.sample_point(rng);
            let g = tmp.dbl(raw_pt);
            if g == Point::Inf {
                continue;
            }
            for &sub_n in &prime_subgroups {
                if tmp.scalar_mul(sub_n, g) == Point::Inf {
                    let lam_cand = find_sqrt_neg_one(sub_n);
                    let lam_alt = sub_n - lam_cand;
                    let psi_g = tmp.apply_auto(g);
                    let lambda = if tmp.scalar_mul(lam_cand, g) == psi_g {
                        lam_cand
                    } else if tmp.scalar_mul(lam_alt, g) == psi_g {
                        lam_alt
                    } else {
                        continue;
                    };
                    return Curve {
                        family: Family::J1728,
                        bit_len,
                        p,
                        a: a_mod,
                        b: 0,
                        n: sub_n,
                        cofactor: 2,
                        g,
                        auto_const: i_root,
                        lambda,
                    };
                }
            }
        }
    }
}

/// Fast BSGS point order in Hasse interval for generic curves up to 24b.
fn find_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let two_sqrt_p = (2 * isqrt_u128(u128::from(p)) + 2) as u64;
    let lo = (p + 1).saturating_sub(two_sqrt_p);
    let hi = p + 1 + two_sqrt_p;
    let span = hi - lo + 1;
    let m = (isqrt_u128(u128::from(span)) as u64) + 1;

    // Baby steps: [j]pt for j = 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = cur; // +[m]pt
    let mut giant = curve.scalar_mul(lo, pt);
    let mut cand_orders = Vec::new();
    for i in 0..=m {
        if let Some(&j) = baby.get(&giant) {
            if let Some(ord) = (lo + i * m).checked_sub(j) {
                if ord >= lo && ord <= hi {
                    cand_orders.push(ord);
                }
            }
        }
        giant = curve.add(giant, step);
    }
    // Check if unique prime candidate kills pt and another random point.
    cand_orders
        .into_iter()
        .find(|&ord| is_prime_u64(ord) && curve.scalar_mul(ord, pt) == Point::Inf)
}

/// Generate a deterministic generic prime-order curve y^2 = x^3 + A*x + B with j not in {0, 1728}.
pub fn generate_generic_curve(bit_len: u32, rng: &mut SplitMix64) -> Curve {
    loop {
        let p = random_prime_congruent(bit_len, 1, 2, rng);
        if p < 17 {
            continue;
        }
        for _ in 0..32 {
            let a = rng.gen_nonzero(p);
            let b = rng.gen_nonzero(p);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                family: Family::Generic,
                bit_len,
                p,
                a,
                b,
                n: 0,
                cofactor: 1,
                g: Point::Inf,
                auto_const: 1,
                lambda: 1,
            };
            let j_inv = tmp.j_invariant();
            if j_inv == 0 || j_inv == 1728 % p {
                continue;
            }
            let g = tmp.sample_point(rng);
            if let Some(ord) = find_prime_order_bsgs(&tmp, g) {
                // Double-check on a second random point to ensure #E(F_p) = ord (not a twist/factor).
                let q2 = tmp.sample_point(rng);
                if tmp.scalar_mul(ord, q2) == Point::Inf {
                    return Curve {
                        family: Family::Generic,
                        bit_len,
                        p,
                        a,
                        b,
                        n: ord,
                        cofactor: 1,
                        g,
                        auto_const: 1,
                        lambda: 1,
                    };
                }
            }
        }
    }
}
