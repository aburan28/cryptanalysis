#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::fs;
use std::process::Command;
use std::time::Instant;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Zero-Dep SEEDS.json Reader
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub study_id: String,
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub panel1_smooth_twist_bit_schedule: Vec<u32>,
    pub panel2b_matched_bit_schedule: Vec<u32>,
    pub smoothness_bound_b: u64,
    pub shared_x_triples_per_curve: usize,
    pub frobenius_pairs_per_curve: usize,
    pub division_poly_ells: Vec<u64>,
    pub s3_mixed_probes_per_curve: usize,
    pub fp2_grid_dim_p: usize,
    pub fp2_grid_dim_r: usize,
    pub fp2_random_mixed_points_per_curve: usize,
    pub fp2_genuine_relations_per_curve: usize,
    pub fp2_twist_relations_per_curve: usize,
    pub msolve_systems_per_curve: usize,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
}

fn extract_json_u64(text: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {key}"))?;
    let after = rest[colon + 1..].trim_start();
    let end = after
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(after.len());
    after[..end]
        .parse::<u64>()
        .map_err(|e| format!("bad u64 for {key}: {e}"))
}

fn extract_json_string(text: &str, key: &str) -> Result<String, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("missing colon for {key}"))?;
    let after = rest[colon + 1..].trim_start();
    if !after.starts_with('"') {
        return Err(format!("expected string for {key}"));
    }
    let inner = &after[1..];
    let end = inner
        .find('"')
        .ok_or_else(|| format!("unterminated string for {key}"))?;
    Ok(inner[..end].to_string())
}

fn extract_json_u64_array(text: &str, key: &str) -> Result<Vec<u64>, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("missing key {key}"))?;
    let rest = &text[pos + needle.len()..];
    let lb = rest
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let rb = rest[lb..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let body = &rest[lb + 1..lb + rb];
    let mut out = Vec::new();
    for tok in body.split(',') {
        let s = tok.trim();
        if !s.is_empty() {
            out.push(
                s.parse::<u64>()
                    .map_err(|e| format!("bad array elem in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedsConfig {
    pub fn from_file(path: &str) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("read {path}: {e}"))?;
        let study_id = extract_json_string(&text, "study_id")?;
        let master_seed = extract_json_u64(&text, "master_seed")?;
        let stream_keys = [
            "panel1_smooth_twist_curve_gen",
            "panel1_shared_x_triples",
            "panel1_frobenius_pairs",
            "panel2a_oracle_scalars",
            "panel2b_s3_mixed_probes",
            "panel2b_fp2_mixed_points",
            "panel2b_twist_secure_curve_gen",
            "panel2b_msolve_s3_targets",
            "panel2b_rho_targets",
            "panel2b_rho_walks",
        ];
        let mut streams = HashMap::new();
        for k in stream_keys {
            streams.insert(k.to_string(), extract_json_u64(&text, k)?);
        }
        let panel1_smooth_twist_bit_schedule =
            extract_json_u64_array(&text, "panel1_smooth_twist_bit_schedule")?
                .into_iter()
                .map(|v| v as u32)
                .collect();
        let panel2b_matched_bit_schedule =
            extract_json_u64_array(&text, "panel2b_matched_bit_schedule")?
                .into_iter()
                .map(|v| v as u32)
                .collect();
        Ok(Self {
            study_id,
            master_seed,
            streams,
            panel1_smooth_twist_bit_schedule,
            panel2b_matched_bit_schedule,
            smoothness_bound_b: extract_json_u64(&text, "smoothness_bound_b")?,
            shared_x_triples_per_curve: extract_json_u64(&text, "shared_x_triples_per_curve")?
                as usize,
            frobenius_pairs_per_curve: extract_json_u64(&text, "frobenius_pairs_per_curve")?
                as usize,
            division_poly_ells: extract_json_u64_array(&text, "division_poly_ells")?,
            s3_mixed_probes_per_curve: extract_json_u64(&text, "s3_mixed_probes_per_curve")?
                as usize,
            fp2_grid_dim_p: extract_json_u64(&text, "fp2_grid_dim_p")? as usize,
            fp2_grid_dim_r: extract_json_u64(&text, "fp2_grid_dim_r")? as usize,
            fp2_random_mixed_points_per_curve: extract_json_u64(
                &text,
                "fp2_random_mixed_points_per_curve",
            )? as usize,
            fp2_genuine_relations_per_curve: extract_json_u64(
                &text,
                "fp2_genuine_relations_per_curve",
            )? as usize,
            fp2_twist_relations_per_curve: extract_json_u64(
                &text,
                "fp2_twist_relations_per_curve",
            )? as usize,
            msolve_systems_per_curve: extract_json_u64(&text, "msolve_systems_per_curve")? as usize,
            rho_walk_width: extract_json_u64(&text, "rho_walk_width")? as usize,
            rho_targets_per_curve: extract_json_u64(&text, "rho_targets_per_curve")? as usize,
        })
    }

    pub fn stream(&self, name: &str) -> u64 {
        *self
            .streams
            .get(name)
            .unwrap_or_else(|| panic!("missing stream {name}"))
    }
}

// ============================================================================
// 2. Modular Arithmetic, Primality, Factoring & F_{p^2}
// ============================================================================

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % (m as u128)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

#[inline]
pub fn neg_mod(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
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
        t += m as i128;
    }
    Some(t as u64)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d >>= 1;
        s += 1;
    }
    let witnesses = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &a in &witnesses {
        if a >= n {
            continue;
        }
        let mut x = pow_mod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mul_mod(x, x, n);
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

pub fn legendre(a: u64, p: u64) -> i8 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = pow_mod(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

pub fn smallest_qnr(p: u64) -> u64 {
    for d in 2..p {
        if legendre(d, p) == -1 {
            return d;
        }
    }
    unreachable!("every odd prime has a quadratic non-residue")
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre(a, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(a, (p + 1) / 4, p);
        return Some(r.min(p - r));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q >>= 1;
        s += 1;
    }
    let z = smallest_qnr(p);
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(a, q, p);
    let mut r = pow_mod(a, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mul_mod(t, t, p);
        while t2 != 1 {
            t2 = mul_mod(t2, t2, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
    Some(r.min(p - r))
}

pub fn factor_u64(mut n: u64) -> Vec<(u64, u32)> {
    let mut factors = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            let mut e = 0u32;
            while n.is_multiple_of(d) {
                n /= d;
                e += 1;
            }
            factors.push((d, e));
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    if n > 1 {
        factors.push((n, 1));
    }
    factors
}

pub fn largest_prime_factor(n: u64) -> u64 {
    factor_u64(n).into_iter().map(|(q, _)| q).max().unwrap_or(1)
}

pub fn is_b_smooth(mut n: u64, bound: u64) -> bool {
    if n == 0 {
        return false;
    }
    let mut d = 2u64;
    while d <= bound && d * d <= n {
        while n.is_multiple_of(d) {
            n /= d;
        }
        d = if d == 2 { 3 } else { d + 2 };
    }
    n <= bound
}

/// Element a + b * sqrt(d) in F_{p^2} = F_p[u]/(u^2 - d).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Fp2 {
    pub re: u64,
    pub im: u64,
}

impl Fp2 {
    pub const ZERO: Self = Self { re: 0, im: 0 };
    pub const ONE: Self = Self { re: 1, im: 0 };

    pub fn from_fp(re: u64) -> Self {
        Self { re, im: 0 }
    }

    pub fn is_zero(self) -> bool {
        self.re == 0 && self.im == 0
    }

    pub fn is_in_fp(self) -> bool {
        self.im == 0
    }

    pub fn add(self, o: Self, p: u64) -> Self {
        Self {
            re: add_mod(self.re, o.re, p),
            im: add_mod(self.im, o.im, p),
        }
    }

    pub fn sub(self, o: Self, p: u64) -> Self {
        Self {
            re: sub_mod(self.re, o.re, p),
            im: sub_mod(self.im, o.im, p),
        }
    }

    pub fn neg(self, p: u64) -> Self {
        Self {
            re: neg_mod(self.re, p),
            im: neg_mod(self.im, p),
        }
    }

    pub fn mul(self, o: Self, p: u64, d: u64) -> Self {
        let ac = mul_mod(self.re, o.re, p);
        let bd = mul_mod(self.im, o.im, p);
        let ad = mul_mod(self.re, o.im, p);
        let bc = mul_mod(self.im, o.re, p);
        Self {
            re: add_mod(ac, mul_mod(d, bd, p), p),
            im: add_mod(ad, bc, p),
        }
    }

    pub fn sq(self, p: u64, d: u64) -> Self {
        self.mul(self, p, d)
    }

    pub fn inv(self, p: u64, d: u64) -> Option<Self> {
        let norm = sub_mod(
            mul_mod(self.re, self.re, p),
            mul_mod(d, mul_mod(self.im, self.im, p), p),
            p,
        );
        let inv_n = inv_mod(norm, p)?;
        Some(Self {
            re: mul_mod(self.re, inv_n, p),
            im: mul_mod(neg_mod(self.im, p), inv_n, p),
        })
    }

    /// p-power Frobenius on F_{p^2}: (a + b sqrt(d))^p = a - b sqrt(d).
    pub fn frob(self, p: u64) -> Self {
        Self {
            re: self.re,
            im: neg_mod(self.im, p),
        }
    }
}

// ============================================================================
// 3. Short Weierstrass Curve E(F_p), Twist E^d(F_p), and E(F_{p^2})
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub d: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

/// Unscaled twist point (x, y') on E^d: d * y'^2 = x^3 + A*x + B,
/// canonically embedded in E(F_{p^2}) as (x, y' * sqrt(d)).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum TwistPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Fp2Point {
    Inf,
    Aff(Fp2, Fp2),
}

impl Curve {
    pub fn is_nonsingular(&self) -> bool {
        let a3 = pow_mod(self.a, 3, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let disc = add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p);
        disc != 0
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        add_mod(add_mod(x3, mul_mod(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_e(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn is_on_ed(&self, pt: TwistPoint) -> bool {
        match pt {
            TwistPoint::Inf => true,
            TwistPoint::Aff(x, yp) => {
                mul_mod(self.d, mul_mod(yp, yp, self.p), self.p) == self.rhs(x)
            }
        }
    }

    pub fn is_on_fp2(&self, pt: Fp2Point) -> bool {
        match pt {
            Fp2Point::Inf => true,
            Fp2Point::Aff(x, y) => {
                let lhs = y.sq(self.p, self.d);
                let x2 = x.sq(self.p, self.d);
                let x3 = x2.mul(x, self.p, self.d);
                let ax = x.mul(Fp2::from_fp(self.a), self.p, self.d);
                let rhs = x3.add(ax, self.p).add(Fp2::from_fp(self.b), self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg_e(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn double_e(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let num = add_mod(mul_mod(3, mul_mod(x, x, self.p), self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x, self.p), x, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn add_e(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_e(p1);
                    }
                    return Point::Inf;
                }
                let lam = mul_mod(
                    sub_mod(y2, y1, self.p),
                    inv_mod(sub_mod(x2, x1, self.p), self.p).unwrap(),
                    self.p,
                );
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn mul_e(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_e(acc, pt);
            }
            pt = self.double_e(pt);
            k >>= 1;
        }
        acc
    }

    pub fn neg_ed(&self, pt: TwistPoint) -> TwistPoint {
        match pt {
            TwistPoint::Inf => TwistPoint::Inf,
            TwistPoint::Aff(x, yp) => TwistPoint::Aff(x, neg_mod(yp, self.p)),
        }
    }

    pub fn double_ed(&self, pt: TwistPoint) -> TwistPoint {
        match pt {
            TwistPoint::Inf => TwistPoint::Inf,
            TwistPoint::Aff(x, yp) => {
                if yp == 0 {
                    return TwistPoint::Inf;
                }
                let num = add_mod(mul_mod(3, mul_mod(x, x, self.p), self.p), self.a, self.p);
                let den = mul_mod(2, mul_mod(self.d, yp, self.p), self.p);
                let mu = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                let dmu2 = mul_mod(self.d, mul_mod(mu, mu, self.p), self.p);
                let x3 = sub_mod(sub_mod(dmu2, x, self.p), x, self.p);
                let yp3 = sub_mod(mul_mod(mu, sub_mod(x, x3, self.p), self.p), yp, self.p);
                TwistPoint::Aff(x3, yp3)
            }
        }
    }

    pub fn add_ed(&self, p1: TwistPoint, p2: TwistPoint) -> TwistPoint {
        match (p1, p2) {
            (TwistPoint::Inf, q) | (q, TwistPoint::Inf) => q,
            (TwistPoint::Aff(x1, y1), TwistPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_ed(p1);
                    }
                    return TwistPoint::Inf;
                }
                let mu = mul_mod(
                    sub_mod(y2, y1, self.p),
                    inv_mod(sub_mod(x2, x1, self.p), self.p).unwrap(),
                    self.p,
                );
                let dmu2 = mul_mod(self.d, mul_mod(mu, mu, self.p), self.p);
                let x3 = sub_mod(sub_mod(dmu2, x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(mu, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                TwistPoint::Aff(x3, y3)
            }
        }
    }

    pub fn mul_ed(&self, mut pt: TwistPoint, mut k: u64) -> TwistPoint {
        let mut acc = TwistPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_ed(acc, pt);
            }
            pt = self.double_ed(pt);
            k >>= 1;
        }
        acc
    }

    pub fn embed_e(&self, pt: Point) -> Fp2Point {
        match pt {
            Point::Inf => Fp2Point::Inf,
            Point::Aff(x, y) => Fp2Point::Aff(Fp2::from_fp(x), Fp2::from_fp(y)),
        }
    }

    pub fn embed_ed(&self, pt: TwistPoint) -> Fp2Point {
        match pt {
            TwistPoint::Inf => Fp2Point::Inf,
            TwistPoint::Aff(x, yp) => Fp2Point::Aff(Fp2::from_fp(x), Fp2 { re: 0, im: yp }),
        }
    }

    pub fn neg_fp2(&self, pt: Fp2Point) -> Fp2Point {
        match pt {
            Fp2Point::Inf => Fp2Point::Inf,
            Fp2Point::Aff(x, y) => Fp2Point::Aff(x, y.neg(self.p)),
        }
    }

    pub fn frob_fp2(&self, pt: Fp2Point) -> Fp2Point {
        match pt {
            Fp2Point::Inf => Fp2Point::Inf,
            Fp2Point::Aff(x, y) => Fp2Point::Aff(x.frob(self.p), y.frob(self.p)),
        }
    }

    pub fn double_fp2(&self, pt: Fp2Point) -> Fp2Point {
        match pt {
            Fp2Point::Inf => Fp2Point::Inf,
            Fp2Point::Aff(x, y) => {
                if y.is_zero() {
                    return Fp2Point::Inf;
                }
                let x2 = x.sq(self.p, self.d);
                let num = x2
                    .mul(Fp2::from_fp(3), self.p, self.d)
                    .add(Fp2::from_fp(self.a), self.p);
                let den = y.add(y, self.p);
                let lam = num.mul(den.inv(self.p, self.d).unwrap(), self.p, self.d);
                let x3 = lam.sq(self.p, self.d).sub(x, self.p).sub(x, self.p);
                let y3 = lam.mul(x.sub(x3, self.p), self.p, self.d).sub(y, self.p);
                Fp2Point::Aff(x3, y3)
            }
        }
    }

    pub fn add_fp2(&self, p1: Fp2Point, p2: Fp2Point) -> Fp2Point {
        match (p1, p2) {
            (Fp2Point::Inf, q) | (q, Fp2Point::Inf) => q,
            (Fp2Point::Aff(x1, y1), Fp2Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_fp2(p1);
                    }
                    return Fp2Point::Inf;
                }
                let lam = y2
                    .sub(y1, self.p)
                    .mul(x2.sub(x1, self.p).inv(self.p, self.d).unwrap(), self.p, self.d);
                let x3 = lam.sq(self.p, self.d).sub(x1, self.p).sub(x2, self.p);
                let y3 = lam.mul(x1.sub(x3, self.p), self.p, self.d).sub(y1, self.p);
                Fp2Point::Aff(x3, y3)
            }
        }
    }

    pub fn mul_fp2(&self, mut pt: Fp2Point, mut k: u64) -> Fp2Point {
        let mut acc = Fp2Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_fp2(acc, pt);
            }
            pt = self.double_fp2(pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point_e(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod(r, self.p) {
                let y_out = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    neg_mod(y, self.p)
                };
                return Point::Aff(x, y_out);
            }
        }
    }

    pub fn random_point_ed(&self, rng: &mut SplitMix64) -> TwistPoint {
        let inv_d = inv_mod(self.d, self.p).unwrap();
        loop {
            let x = rng.gen_range(self.p);
            let r = self.rhs(x);
            let q = mul_mod(r, inv_d, self.p);
            if let Some(yp) = sqrt_mod(q, self.p) {
                let yp_out = if rng.next_u64() & 1 == 0 {
                    yp
                } else {
                    neg_mod(yp, self.p)
                };
                return TwistPoint::Aff(x, yp_out);
            }
        }
    }

    pub fn lift_x_ed(&self, x: u64) -> Option<TwistPoint> {
        let inv_d = inv_mod(self.d, self.p)?;
        let q = mul_mod(self.rhs(x), inv_d, self.p);
        let yp = sqrt_mod(q, self.p)?;
        Some(TwistPoint::Aff(x, yp))
    }

    // ------------------------------------------------------------------------
    // Shared x-only polynomials: S_3, L_2, division polynomials psi_ell, and
    // unguarded x-only differential scalar-multiplication ladder
    // ------------------------------------------------------------------------

    /// Coefficients (c2, c1, c0) of S_3(x1, x2, u) = c2*u^2 + c1*u + c0 mod p.
    pub fn s3_quadratic_coeffs(&self, x1: u64, x2: u64) -> (u64, u64, u64) {
        let p = self.p;
        let diff = sub_mod(x1, x2, p);
        let c2 = mul_mod(diff, diff, p);
        let sum = add_mod(x1, x2, p);
        let prod = mul_mod(x1, x2, p);
        let inner = add_mod(
            mul_mod(sum, add_mod(prod, self.a, p), p),
            mul_mod(2, self.b, p),
            p,
        );
        let c1 = neg_mod(mul_mod(2, inner, p), p);
        let pm_a = sub_mod(prod, self.a, p);
        let c0 = sub_mod(
            mul_mod(pm_a, pm_a, p),
            mul_mod(mul_mod(4, self.b, p), sum, p),
            p,
        );
        (c2, c1, c0)
    }

    pub fn s3_eval(&self, x1: u64, x2: u64, x3: u64) -> u64 {
        let (c2, c1, c0) = self.s3_quadratic_coeffs(x1, x2);
        let p = self.p;
        let t2 = mul_mod(c2, mul_mod(x3, x3, p), p);
        let t1 = mul_mod(c1, x3, p);
        add_mod(add_mod(t2, t1, p), c0, p)
    }

    /// Discriminant c1^2 - 4*c2*c0 mod p (algebraically equal to 16 * f(x1) * f(x2)).
    pub fn s3_discriminant(&self, x1: u64, x2: u64) -> u64 {
        let (c2, c1, c0) = self.s3_quadratic_coeffs(x1, x2);
        let p = self.p;
        sub_mod(
            mul_mod(c1, c1, p),
            mul_mod(4, mul_mod(c2, c0, p), p),
            p,
        )
    }

    pub fn s3_has_fp_root(&self, x1: u64, x2: u64) -> bool {
        let (c2, c1, c0) = self.s3_quadratic_coeffs(x1, x2);
        if c2 == 0 {
            if c1 == 0 {
                return c0 == 0;
            }
            return true;
        }
        let disc = self.s3_discriminant(x1, x2);
        legendre(disc, self.p) != -1
    }

    /// Doubling Lattes map L_2(x) = (x^4 - 2*A*x^2 - 8*B*x + A^2) / (4*(x^3 + A*x + B)).
    pub fn lattes_l2(&self, x: u64) -> Option<u64> {
        let p = self.p;
        let den = mul_mod(4, self.rhs(x), p);
        let inv_den = inv_mod(den, p)?;
        let x2 = mul_mod(x, x, p);
        let x4 = mul_mod(x2, x2, p);
        let a2 = mul_mod(self.a, self.a, p);
        let num = add_mod(
            sub_mod(
                sub_mod(x4, mul_mod(2, mul_mod(self.a, x2, p), p), p),
                mul_mod(8, mul_mod(self.b, x, p), p),
                p,
            ),
            a2,
            p,
        );
        Some(mul_mod(num, inv_den, p))
    }

    /// Compute reduced x-only division polynomials g_0..=max_n evaluated at x.
    /// For odd n: psi_n = g_n(x). For even n: psi_n = 2*y * g_n(x).
    pub fn reduced_div_polys(&self, x: u64, max_n: usize) -> Vec<u64> {
        let p = self.p;
        let a = self.a;
        let b = self.b;
        let f = self.rhs(x);
        let f2_16 = mul_mod(16, mul_mod(f, f, p), p);
        let mut g = vec![0u64; max_n.max(5) + 1];
        g[0] = 0;
        g[1] = 1;
        g[2] = 1;

        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let x4 = mul_mod(x2, x2, p);
        let x6 = mul_mod(x4, x2, p);
        let a2 = mul_mod(a, a, p);
        let a3 = mul_mod(a2, a, p);
        let b2 = mul_mod(b, b, p);

        // g_3 = 3x^4 + 6Ax^2 + 12Bx - A^2
        g[3] = sub_mod(
            add_mod(
                add_mod(mul_mod(3, x4, p), mul_mod(6, mul_mod(a, x2, p), p), p),
                mul_mod(12, mul_mod(b, x, p), p),
                p,
            ),
            a2,
            p,
        );

        // g_4 = 2*(x^6 + 5Ax^4 + 20Bx^3 - 5A^2x^2 - 4ABx - 8B^2 - A^3)
        let mut t4 = add_mod(x6, mul_mod(5, mul_mod(a, x4, p), p), p);
        t4 = add_mod(t4, mul_mod(20, mul_mod(b, x3, p), p), p);
        t4 = sub_mod(t4, mul_mod(5, mul_mod(a2, x2, p), p), p);
        t4 = sub_mod(t4, mul_mod(4, mul_mod(mul_mod(a, b, p), x, p), p), p);
        t4 = sub_mod(t4, mul_mod(8, b2, p), p);
        t4 = sub_mod(t4, a3, p);
        g[4] = mul_mod(2, t4, p);

        for n in 5..=max_n {
            if n % 2 == 1 {
                let m = n / 2;
                let gm3 = pow_mod(g[m], 3, p);
                let gmp1_3 = pow_mod(g[m + 1], 3, p);
                if m % 2 == 1 {
                    let t1 = mul_mod(g[m + 2], gm3, p);
                    let t2 = mul_mod(f2_16, mul_mod(g[m - 1], gmp1_3, p), p);
                    g[n] = sub_mod(t1, t2, p);
                } else {
                    let t1 = mul_mod(f2_16, mul_mod(g[m + 2], gm3, p), p);
                    let t2 = mul_mod(g[m - 1], gmp1_3, p);
                    g[n] = sub_mod(t1, t2, p);
                }
            } else {
                let m = n / 2;
                let t1 = mul_mod(g[m + 2], mul_mod(g[m - 1], g[m - 1], p), p);
                let t2 = mul_mod(g[m - 2], mul_mod(g[m + 1], g[m + 1], p), p);
                g[n] = mul_mod(g[m], sub_mod(t1, t2, p), p);
            }
        }
        g
    }

    /// Evaluate x([ell]P) purely from x via reduced division polynomials psi_ell.
    pub fn div_poly_x_mul(&self, x: u64, ell: usize) -> Option<u64> {
        let p = self.p;
        let g = self.reduced_div_polys(x, ell + 1);
        let f4 = mul_mod(4, self.rhs(x), p);
        if ell % 2 == 1 {
            let gl2 = mul_mod(g[ell], g[ell], p);
            let inv_d = inv_mod(gl2, p)?;
            let num = mul_mod(f4, mul_mod(g[ell - 1], g[ell + 1], p), p);
            Some(sub_mod(x, mul_mod(num, inv_d, p), p))
        } else {
            let den = mul_mod(f4, mul_mod(g[ell], g[ell], p), p);
            let inv_d = inv_mod(den, p)?;
            let num = mul_mod(g[ell - 1], g[ell + 1], p);
            Some(sub_mod(x, mul_mod(num, inv_d, p), p))
        }
    }

    /// Projective (X : Z) doubling for short Weierstrass (no y, no d, no curve check).
    fn xdbl(&self, x1: u64, z1: u64) -> (u64, u64) {
        if z1 == 0 {
            return (1, 0);
        }
        let p = self.p;
        let x1_2 = mul_mod(x1, x1, p);
        let z1_2 = mul_mod(z1, z1, p);
        let az2 = mul_mod(self.a, z1_2, p);
        let bz2 = mul_mod(self.b, z1_2, p);
        let diff = sub_mod(x1_2, az2, p);
        let x2 = sub_mod(
            mul_mod(diff, diff, p),
            mul_mod(8, mul_mod(mul_mod(x1, z1, p), bz2, p), p),
            p,
        );
        let z2 = mul_mod(
            4,
            mul_mod(
                z1,
                add_mod(
                    mul_mod(x1, add_mod(x1_2, az2, p), p),
                    mul_mod(z1, bz2, p),
                    p,
                ),
                p,
            ),
            p,
        );
        (x2, z2)
    }

    /// Projective differential addition (X_1:Z_1) + (X_2:Z_2) with difference (x0 : 1).
    fn xdadd(&self, x1: u64, z1: u64, x2: u64, z2: u64, x0: u64) -> (u64, u64) {
        if z1 == 0 {
            return (x2, z2);
        }
        if z2 == 0 {
            return (x1, z1);
        }
        let p = self.p;
        let x1z2 = mul_mod(x1, z2, p);
        let x2z1 = mul_mod(x2, z1, p);
        let d_base = sub_mod(x1z2, x2z1, p);
        if d_base == 0 {
            return (1, 0);
        }
        let d_sq = mul_mod(d_base, d_base, p);
        let sum_xz = add_mod(x1z2, x2z1, p);
        let x1x2 = mul_mod(x1, x2, p);
        let z1z2 = mul_mod(z1, z2, p);
        let z1z2_sq = mul_mod(z1z2, z1z2, p);
        let inner = add_mod(
            mul_mod(sum_xz, add_mod(x1x2, mul_mod(self.a, z1z2, p), p), p),
            mul_mod(2, mul_mod(self.b, z1z2_sq, p), p),
            p,
        );
        let num_sum = mul_mod(2, inner, p);
        let x_plus = sub_mod(num_sum, mul_mod(x0, d_sq, p), p);
        (x_plus, d_sq)
    }

    /// Unguarded x-only scalar multiplication oracle: computes x([k]P) purely from x(P)
    /// using the exact same code path on both E(F_p) and E^d(F_p) with ZERO curve check.
    pub fn x_only_scalar_mul(&self, x0: u64, k: u64) -> Option<u64> {
        if k == 0 {
            return None;
        }
        if k == 1 {
            return Some(x0);
        }
        let bits = 64 - k.leading_zeros();
        let mut r0 = (x0, 1u64);
        let mut r1 = self.xdbl(x0, 1u64);
        for shift in (0..(bits - 1)).rev() {
            if (k >> shift) & 1 == 0 {
                r1 = self.xdadd(r0.0, r0.1, r1.0, r1.1, x0);
                r0 = self.xdbl(r0.0, r0.1);
            } else {
                r0 = self.xdadd(r0.0, r0.1, r1.0, r1.1, x0);
                r1 = self.xdbl(r1.0, r1.1);
            }
        }
        if r0.1 == 0 {
            None
        } else {
            Some(mul_mod(r0.0, inv_mod(r0.1, self.p)?, self.p))
        }
    }
}

// ============================================================================
// 4. Exact Curve Order Counting (BSGS in Hasse Interval) & Curve Selection
// ============================================================================

/// Exact brute-force order #E(F_p) for small primes (used in unit tests).
pub fn count_points_exact(curve: &Curve) -> u64 {
    let mut total = 1u64;
    for x in 0..curve.p {
        let leg = legendre(curve.rhs(x), curve.p);
        if leg == 1 {
            total += 2;
        } else if leg == 0 {
            total += 1;
        }
    }
    total
}

/// Fast exact prime-order verifier via BSGS in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)].
/// Returns Some(N) ONLY when N is provably the exact prime order #E(F_p).
pub fn find_prime_order_bsgs(curve: &Curve, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    let p = curve.p;
    let two_sqrt = ((p as f64).sqrt().ceil() as u64) * 2 + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    let g = curve.random_point_e(rng);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add_e(cur, g);
    }
    let m_g = cur; // [m]G
    let neg_m_g = curve.neg_e(m_g);

    // Search k in [lo, hi] where [k]G = Inf => [lo + i*m]G = [-j]G => [lo + i*m + j]G = Inf
    let mut giant = curve.mul_e(g, lo);
    let max_i = (span / m) + 2;
    let mut found: Option<u64> = None;
    for i in 0..=max_i {
        let neg_giant = curve.neg_e(giant);
        if let Some(&j) = table.get(&neg_giant) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                if found.is_some() && found != Some(cand) {
                    // Multiple annihilators in Hasse interval -> order is not prime (> 4*sqrt(p))
                    return None;
                }
                found = Some(cand);
            }
        }
        giant = curve.add_e(giant, m_g);
        let _ = neg_m_g;
    }
    let n = found?;
    if !is_prime_u64(n) || n <= 2 * two_sqrt {
        return None;
    }
    if curve.mul_e(g, n) != Point::Inf || g == Point::Inf {
        return None;
    }
    // Because N is prime and N > 4*sqrt(p), no other multiple of N lies in [lo, hi],
    // and G has exact prime order N dividing #E(F_p) in [lo, hi], so #E(F_p) == N identically!
    Some((n, g))
}

/// Find a cyclic generator R_d of E^d(F_p) of exact order M = 2*p + 2 - N.
pub fn find_twist_generator(
    curve: &Curve,
    m: u64,
    factors: &[(u64, u32)],
    rng: &mut SplitMix64,
) -> Option<TwistPoint> {
    for _ in 0..64 {
        let r = curve.random_point_ed(rng);
        if r == TwistPoint::Inf {
            continue;
        }
        if curve.mul_ed(r, m) != TwistPoint::Inf {
            return None;
        }
        let mut is_gen = true;
        for &(q, _) in factors {
            if curve.mul_ed(r, m / q) == TwistPoint::Inf {
                is_gen = false;
                break;
            }
        }
        if is_gen {
            return Some(r);
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct CurveRecord {
    pub bits: u32,
    pub curve: Curve,
    pub n_order: u64,
    pub m_twist_order: u64,
    pub twist_lpf: u64,
    pub twist_factors: Vec<(u64, u32)>,
    pub gen_e: Point,
    pub gen_ed: TwistPoint,
}

fn random_prime_of_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = lo - 1;
    loop {
        let cand = lo | (rng.next_u64() & mask) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a prime-order curve E(F_p) whose cyclic quadratic twist E^d(F_p) is B-smooth.
pub fn generate_smooth_twist_curve(
    bits: u32,
    smooth_bound: u64,
    rng: &mut SplitMix64,
) -> CurveRecord {
    loop {
        let p = random_prime_of_bits(bits, rng);
        let d = smallest_qnr(p);
        for _ in 0..24 {
            let a = rng.gen_range(p);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve { p, a, b, d };
            if !curve.is_nonsingular() {
                continue;
            }
            if let Some((n_order, gen_e)) = find_prime_order_bsgs(&curve, rng) {
                let m_twist = 2 * p + 2 - n_order;
                if gcd_u64(n_order, m_twist) != 1 || !is_b_smooth(m_twist, smooth_bound) {
                    continue;
                }
                let factors = factor_u64(m_twist);
                let lpf = factors.iter().map(|&(q, _)| q).max().unwrap_or(1);
                if lpf > smooth_bound {
                    continue;
                }
                if let Some(gen_ed) = find_twist_generator(&curve, m_twist, &factors, rng) {
                    return CurveRecord {
                        bits,
                        curve,
                        n_order,
                        m_twist_order: m_twist,
                        twist_lpf: lpf,
                        twist_factors: factors,
                        gen_e,
                        gen_ed,
                    };
                }
            }
        }
    }
}

/// Generate a twist-secure prime-order curve where BOTH #E(F_p) and #E^d(F_p) are prime.
pub fn generate_twist_secure_curve(bits: u32, rng: &mut SplitMix64) -> CurveRecord {
    loop {
        let p = random_prime_of_bits(bits, rng);
        let d = smallest_qnr(p);
        for _ in 0..24 {
            let a = rng.gen_range(p);
            let b = 1 + rng.gen_range(p - 1);
            let curve = Curve { p, a, b, d };
            if !curve.is_nonsingular() {
                continue;
            }
            if let Some((n_order, gen_e)) = find_prime_order_bsgs(&curve, rng) {
                let m_twist = 2 * p + 2 - n_order;
                if gcd_u64(n_order, m_twist) != 1 || !is_prime_u64(m_twist) {
                    continue;
                }
                let factors = vec![(m_twist, 1)];
                if let Some(gen_ed) = find_twist_generator(&curve, m_twist, &factors, rng) {
                    return CurveRecord {
                        bits,
                        curve,
                        n_order,
                        m_twist_order: m_twist,
                        twist_lpf: m_twist,
                        twist_factors: factors,
                        gen_e,
                        gen_ed,
                    };
                }
            }
        }
    }
}

// ============================================================================
// 5. Live Pohlig-Hellman + BSGS Solver on Smooth Cyclic E^d(F_p)
// ============================================================================

fn bsgs_ed(curve: &Curve, base: TwistPoint, target: TwistPoint, order: u64) -> Option<u64> {
    let m = ((order as f64).sqrt().ceil() as u64).max(1);
    let mut table: HashMap<TwistPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = TwistPoint::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add_ed(cur, base);
    }
    let factor = curve.neg_ed(cur); // -[m]base
    let mut gamma = target;
    for i in 0..=m {
        if let Some(&j) = table.get(&gamma) {
            let ans = i * m + j;
            if ans < order {
                return Some(ans);
            }
        }
        gamma = curve.add_ed(gamma, factor);
    }
    None
}

/// Exact CRT combination of (r_i mod m_i) for pairwise coprime m_i.
pub fn crt_combine(congruences: &[(u64, u64)]) -> (u64, u64) {
    let mut r = 0u64;
    let mut m = 1u64;
    for &(ri, mi) in congruences {
        let diff = sub_mod(ri % mi, r % mi, mi);
        let inv = inv_mod(m % mi, mi).unwrap();
        let k = mul_mod(diff, inv, mi);
        r += m * k;
        m *= mi;
    }
    (r % m, m)
}

/// Live Pohlig-Hellman + BSGS solver on cyclic twist E^d(F_p) of order M.
pub fn pohlig_hellman_ed(
    curve: &Curve,
    gen_pt: TwistPoint,
    target: TwistPoint,
    m_order: u64,
    factors: &[(u64, u32)],
) -> Option<u64> {
    let mut congruences = Vec::with_capacity(factors.len());
    for &(q, e) in factors {
        let pe = q.pow(e);
        let cofactor = m_order / pe;
        let g_pe = curve.mul_ed(gen_pt, cofactor);
        let h_pe = curve.mul_ed(target, cofactor);
        let g_q = curve.mul_ed(g_pe, pe / q);

        let mut x_acc = 0u64;
        let mut q_pow = 1u64;
        for k in 0..e {
            let neg_part = curve.neg_ed(curve.mul_ed(g_pe, x_acc));
            let diff = curve.add_ed(h_pe, neg_part);
            let exp = q.pow(e - 1 - k);
            let rhs = curve.mul_ed(diff, exp);
            let digit = bsgs_ed(curve, g_q, rhs, q)?;
            x_acc += digit * q_pow;
            q_pow *= q;
        }
        congruences.push((x_acc, pe));
    }
    let (ans, mod_prod) = crt_combine(&congruences);
    assert_eq!(mod_prod, m_order);
    if curve.mul_ed(gen_pt, ans) == target {
        Some(ans)
    } else {
        None
    }
}

// ============================================================================
// 6. msolve 0.11.0 F4 S_3 Polynomial System Benchmark
// ============================================================================

#[derive(Clone, Debug)]
pub struct MsolveStats {
    pub d_f4: u32,
    pub peak_rows: u64,
    pub peak_cols: u64,
    pub peak_cells: u64,
    pub gb_size: u64,
    pub pairs_reduced: u64,
    pub zero_reductions: u64,
    pub elapsed_s: f64,
}

fn s3_poly_expanded(curve: &Curve, u: &str, v: &str, c: u64) -> String {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let c2 = mul_mod(c, c, p);
    let neg_2c = neg_mod(mul_mod(2, c, p), p);
    let uv_coeff = neg_mod(add_mod(mul_mod(2, c2, p), mul_mod(2, a, p), p), p);
    let lin_coeff = neg_mod(add_mod(mul_mod(2, mul_mod(a, c, p), p), mul_mod(4, b, p), p), p);
    let const_coeff = sub_mod(mul_mod(a, a, p), mul_mod(4, mul_mod(b, c, p), p), p);

    let terms = [
        (1u64, format!("{u}^2*{v}^2")),
        (neg_2c, format!("{u}^2*{v}")),
        (neg_2c, format!("{u}*{v}^2")),
        (c2, format!("{u}^2")),
        (c2, format!("{v}^2")),
        (uv_coeff, format!("{u}*{v}")),
        (lin_coeff, u.to_string()),
        (lin_coeff, v.to_string()),
        (const_coeff, String::new()),
    ];
    let mut parts = Vec::new();
    for (coeff, mon) in terms {
        if coeff == 0 {
            continue;
        }
        if mon.is_empty() {
            parts.push(format!("{coeff}"));
        } else if coeff == 1 {
            parts.push(mon);
        } else {
            parts.push(format!("{coeff}*{mon}"));
        }
    }
    if parts.is_empty() {
        "0".to_string()
    } else {
        parts.join(" + ")
    }
}

pub fn run_msolve_s3_triangle(
    curve: &Curve,
    c1: u64,
    c2: u64,
    c3: u64,
    tag: &str,
) -> Result<MsolveStats, String> {
    let content = format!(
        "x1, x2, x3\n{}\n{},\n{},\n{}\n",
        curve.p,
        s3_poly_expanded(curve, "x1", "x2", c1),
        s3_poly_expanded(curve, "x2", "x3", c2),
        s3_poly_expanded(curve, "x3", "x1", c3),
    );
    let tmp_path = format!("/tmp/pstc_msolve_{}_{}.ms", std::process::id(), tag);
    fs::write(&tmp_path, content).map_err(|e| format!("write {tmp_path}: {e}"))?;

    let t0 = Instant::now();
    let out = Command::new("msolve")
        .args(["-v", "2", "-g", "2", "-f", &tmp_path, "-o", "/dev/null"])
        .output()
        .map_err(|e| format!("spawn msolve: {e}"))?;
    let elapsed_s = t0.elapsed().as_secs_f64();
    let _ = fs::remove_file(&tmp_path);

    if !out.status.success() {
        return Err(format!(
            "msolve failed ({}): {}",
            out.status,
            String::from_utf8_lossy(&out.stderr)
        ));
    }

    let stderr = String::from_utf8_lossy(&out.stderr);
    let mut d_f4 = 0u32;
    let mut peak_rows = 0u64;
    let mut peak_cols = 0u64;
    let mut gb_size = 0u64;
    let mut pairs_reduced = 0u64;
    let mut zero_reductions = 0u64;

    for line in stderr.lines() {
        let trimmed = line.trim();
        if trimmed.starts_with("max. matrix data") {
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            for i in 0..toks.len() {
                if toks[i] == "x"
                    && i > 0
                    && i + 1 < toks.len()
                    && let (Ok(r), Ok(c)) = (toks[i - 1].parse::<u64>(), toks[i + 1].parse::<u64>())
                {
                    peak_rows = r;
                    peak_cols = c;
                }
            }
        } else if trimmed.starts_with("size of basis") {
            if let Some(v) = trimmed.split_whitespace().last().and_then(|s| s.parse().ok()) {
                gb_size = v;
            }
        } else if trimmed.starts_with("#pairs reduced") {
            if let Some(v) = trimmed.split_whitespace().last().and_then(|s| s.parse().ok()) {
                pairs_reduced = v;
            }
        } else if trimmed.starts_with("#zero reductions") {
            if let Some(v) = trimmed.split_whitespace().last().and_then(|s| s.parse().ok()) {
                zero_reductions = v;
            }
        } else {
            // F4 round line: "<deg> <sel> <pairs> <R> x <C> <dens>% <new> new <zero> zero ..."
            let toks: Vec<&str> = trimmed.split_whitespace().collect();
            if toks.len() >= 8
                && toks[4] == "x"
                && toks.contains(&"new")
                && toks.contains(&"zero")
                && let Ok(deg) = toks[0].parse::<u32>()
                && deg > d_f4
            {
                d_f4 = deg;
            }
        }
    }

    if d_f4 == 0 || peak_rows == 0 || peak_cols == 0 {
        return Err(format!("failed to parse msolve stats from:\n{stderr}"));
    }

    Ok(MsolveStats {
        d_f4,
        peak_rows,
        peak_cols,
        peak_cells: peak_rows * peak_cols,
        gb_size,
        pairs_reduced,
        zero_reductions,
        elapsed_s,
    })
}

// ============================================================================
// 7. Matched W=16 Cycle-Free Pollard Rho Solver (Teske r-adding + Brent)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub group_ops: u64,
    pub restarts: u32,
    pub s_rho: f64,
    pub verified: bool,
}

pub fn pollard_rho_w16(
    curve: &Curve,
    g: Point,
    q: Point,
    n_order: u64,
    width: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    assert_eq!(width, 16);
    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    loop {
        let salt = rng.next_u64();
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_pt = [Point::Inf; 16];
        for i in 0..16 {
            let a = 1 + rng.gen_range(n_order - 1);
            let b = 1 + rng.gen_range(n_order - 1);
            step_a[i] = a;
            step_b[i] = b;
            step_pt[i] = curve.add_e(curve.mul_e(g, a), curve.mul_e(q, b));
        }

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => (salt as usize) & 15,
                Point::Aff(x, _) => ((x ^ salt).wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 60) as usize,
            };
            *ops += 1;
            (
                curve.add_e(pt, step_pt[idx]),
                add_mod(a, step_a[idx], n_order),
                add_mod(b, step_b[idx], n_order),
            )
        };

        let init_a = 1 + rng.gen_range(n_order - 1);
        let init_b = 1 + rng.gen_range(n_order - 1);
        let init_pt = curve.add_e(curve.mul_e(g, init_a), curve.mul_e(q, init_b));

        // Brent's cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = (init_pt, init_a, init_b);
        let mut hare = step(init_pt, init_a, init_b, &mut total_ops);

        while tort.0 != hare.0 {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare.0, hare.1, hare.2, &mut total_ops);
            lam += 1;
        }

        let db = sub_mod(hare.2, tort.2, n_order);
        if db != 0 {
            let da = sub_mod(tort.1, hare.1, n_order);
            if let Some(inv_db) = inv_mod(db, n_order) {
                let k_rec = mul_mod(da, inv_db, n_order);
                let verified = curve.mul_e(g, k_rec) == q;
                if verified {
                    let s_rho = (total_ops as f64) / (n_order as f64).sqrt();
                    return RhoResult {
                        recovered_k: k_rec,
                        group_ops: total_ops,
                        restarts,
                        s_rho,
                        verified,
                    };
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// 8. Shannon Mutual Information Helpers
// ============================================================================

/// Exact discrete Shannon mutual information I(X; Y) in bits for pairs (x_i, y_i)
/// over buckets [0..nx) x [0..ny).
pub fn mutual_information_bits(pairs: &[(usize, usize)], nx: usize, ny: usize) -> f64 {
    let n = pairs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let mut joint = vec![0u64; nx * ny];
    let mut px = vec![0u64; nx];
    let mut py = vec![0u64; ny];
    for &(x, y) in pairs {
        joint[x * ny + y] += 1;
        px[x] += 1;
        py[y] += 1;
    }
    let mut mi = 0.0f64;
    for x in 0..nx {
        if px[x] == 0 {
            continue;
        }
        let p_x = px[x] as f64 / n;
        for y in 0..ny {
            let c = joint[x * ny + y];
            if c == 0 {
                continue;
            }
            let p_xy = c as f64 / n;
            let p_y = py[y] as f64 / n;
            mi += p_xy * (p_xy / (p_x * p_y)).log2();
        }
    }
    if mi.abs() < 1e-12 {
        0.0
    } else {
        mi
    }
}

/// Miller-Madow bias-corrected empirical MI (clamped at 0.0).
pub fn mutual_information_mm_bits(pairs: &[(usize, usize)], nx: usize, ny: usize) -> f64 {
    let n = pairs.len() as f64;
    if n == 0.0 {
        return 0.0;
    }
    let raw = mutual_information_bits(pairs, nx, ny);
    let mut joint_nz = 0usize;
    let mut px = vec![false; nx];
    let mut py = vec![false; ny];
    let mut seen = vec![false; nx * ny];
    for &(x, y) in pairs {
        if !seen[x * ny + y] {
            seen[x * ny + y] = true;
            joint_nz += 1;
        }
        px[x] = true;
        py[y] = true;
    }
    let nx_nz = px.into_iter().filter(|&b| b).count();
    let ny_nz = py.into_iter().filter(|&b| b).count();
    let df = (joint_nz as isize) - (nx_nz as isize) - (ny_nz as isize) + 1;
    let bias = if df > 0 {
        (df as f64) / (2.0 * n * std::f64::consts::LN_2)
    } else {
        0.0
    };
    (raw - bias).max(0.0)
}

// ============================================================================
// 9. Unit Tests (< 2 s in --release)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bsgs_matches_exact_point_count() {
        let mut rng = SplitMix64::new(123456789);
        for _ in 0..5 {
            let rec = generate_smooth_twist_curve(14, 101, &mut rng);
            let exact_n = count_points_exact(&rec.curve);
            assert_eq!(rec.n_order, exact_n);
            assert_eq!(rec.m_twist_order, 2 * rec.curve.p + 2 - exact_n);
            assert!(rec.twist_lpf <= 101);
            assert_eq!(gcd_u64(rec.n_order, rec.m_twist_order), 1);
        }
    }

    #[test]
    fn test_shared_x_polys_and_x_only_ladder_both_curves() {
        let mut rng = SplitMix64::new(987654321);
        let rec = generate_smooth_twist_curve(14, 101, &mut rng);
        let c = &rec.curve;

        // Check S_3, L_2, psi_ell (ell = 2, 3, 5, 7) on E and E^d
        for _ in 0..32 {
            let p1 = c.mul_e(rec.gen_e, 1 + rng.gen_range(rec.n_order - 1));
            let p2 = c.mul_e(rec.gen_e, 1 + rng.gen_range(rec.n_order - 1));
            let p3 = c.add_e(p1, p2);
            if let (Point::Aff(x1, _), Point::Aff(x2, _), Point::Aff(x3, _)) = (p1, p2, p3) {
                if x1 != x2 {
                    assert_eq!(c.s3_eval(x1, x2, x3), 0);
                }
                if let Point::Aff(x2p, _) = c.double_e(p1) {
                    assert_eq!(c.lattes_l2(x1), Some(x2p));
                }
                for ell in [2usize, 3, 5, 7] {
                    if let Point::Aff(xl, _) = c.mul_e(p1, ell as u64) {
                        assert_eq!(c.div_poly_x_mul(x1, ell), Some(xl));
                    }
                }
            }

            let r1 = c.mul_ed(rec.gen_ed, 1 + rng.gen_range(rec.m_twist_order - 1));
            let r2 = c.mul_ed(rec.gen_ed, 1 + rng.gen_range(rec.m_twist_order - 1));
            let r3 = c.add_ed(r1, r2);
            if let (TwistPoint::Aff(x1, _), TwistPoint::Aff(x2, _), TwistPoint::Aff(x3, _)) =
                (r1, r2, r3)
            {
                if x1 != x2 {
                    assert_eq!(c.s3_eval(x1, x2, x3), 0);
                }
                if let TwistPoint::Aff(x2r, _) = c.double_ed(r1) {
                    assert_eq!(c.lattes_l2(x1), Some(x2r));
                }
                for ell in [2usize, 3, 5, 7] {
                    if let TwistPoint::Aff(xl, _) = c.mul_ed(r1, ell as u64) {
                        assert_eq!(c.div_poly_x_mul(x1, ell), Some(xl));
                    }
                }
            }
        }

        // Check unguarded x-only ladder on both E and E^d
        let Point::Aff(xg, _) = rec.gen_e else {
            panic!("gen_e inf");
        };
        let TwistPoint::Aff(xr, _) = rec.gen_ed else {
            panic!("gen_ed inf");
        };
        for _ in 0..20 {
            let k = 1 + rng.gen_range(rec.n_order - 1);
            if let Point::Aff(xk, _) = c.mul_e(rec.gen_e, k) {
                assert_eq!(c.x_only_scalar_mul(xg, k), Some(xk));
            }
            match c.mul_ed(rec.gen_ed, k) {
                TwistPoint::Inf => assert_eq!(c.x_only_scalar_mul(xr, k), None),
                TwistPoint::Aff(xk, _) => assert_eq!(c.x_only_scalar_mul(xr, k), Some(xk)),
            }
        }
    }

    #[test]
    fn test_frobenius_splitting_and_s3_discriminant_impossibility() {
        let mut rng = SplitMix64::new(555555);
        let rec = generate_smooth_twist_curve(14, 101, &mut rng);
        let c = &rec.curve;

        for _ in 0..64 {
            let p = c.mul_e(rec.gen_e, 1 + rng.gen_range(rec.n_order - 1));
            let r = c.mul_ed(rec.gen_ed, 1 + rng.gen_range(rec.m_twist_order - 1));
            let ep = c.embed_e(p);
            let er = c.embed_ed(r);
            assert_eq!(c.frob_fp2(ep), ep);
            assert_eq!(c.frob_fp2(er), c.neg_fp2(er));
            let s = c.add_fp2(ep, er);
            assert!(c.is_on_fp2(s));
            let Fp2Point::Aff(xs, _) = s else {
                panic!("mixed sum inf");
            };
            assert!(!xs.is_in_fp(), "x(P+R) must lie strictly in F_{{p^2}} \\ F_p");
            assert_eq!(c.add_fp2(c.frob_fp2(s), s), c.double_fp2(ep));
            assert_eq!(c.add_fp2(s, c.neg_fp2(c.frob_fp2(s))), c.double_fp2(er));

            let (Point::Aff(xp, _), TwistPoint::Aff(xr, _)) = (p, r) else {
                unreachable!()
            };
            let disc = c.s3_discriminant(xp, xr);
            let rhs_16 = mul_mod(16, mul_mod(c.rhs(xp), c.rhs(xr), c.p), c.p);
            assert_eq!(disc, rhs_16);
            assert_eq!(legendre(disc, c.p), -1);
            assert!(!c.s3_has_fp_root(xp, xr));
        }
    }

    #[test]
    fn test_pohlig_hellman_and_twist_fault_oracle_recovery() {
        let mut rng = SplitMix64::new(777777);
        let rec = generate_smooth_twist_curve(16, 101, &mut rng);
        let c = &rec.curve;
        let TwistPoint::Aff(x_rd, _) = rec.gen_ed else {
            panic!("gen_ed inf");
        };
        for _ in 0..10 {
            let k_secret = 1 + rng.gen_range(rec.n_order - 1);
            let q = c.mul_e(rec.gen_e, k_secret);
            let x_out = c.x_only_scalar_mul(x_rd, k_secret);
            let r_mod = match x_out {
                None => 0u64,
                Some(x) => {
                    let pt = c.lift_x_ed(x).unwrap();
                    pohlig_hellman_ed(c, rec.gen_ed, pt, rec.m_twist_order, &rec.twist_factors)
                        .unwrap()
                }
            };
            let cands = [
                r_mod,
                (rec.m_twist_order - r_mod) % rec.m_twist_order,
                r_mod + rec.m_twist_order,
                ((rec.m_twist_order - r_mod) % rec.m_twist_order) + rec.m_twist_order,
            ];
            let found = cands
                .into_iter()
                .find(|&cand| cand > 0 && cand < rec.n_order && c.mul_e(rec.gen_e, cand) == q);
            assert_eq!(found, Some(k_secret));
        }
    }

    #[test]
    fn test_pollard_rho_and_exact_mi_zero() {
        let mut rng = SplitMix64::new(24681357);
        let rec = generate_smooth_twist_curve(14, 101, &mut rng);
        let k = 1 + rng.gen_range(rec.n_order - 1);
        let q = rec.curve.mul_e(rec.gen_e, k);
        let res = pollard_rho_w16(&rec.curve, rec.gen_e, q, rec.n_order, 16, &mut rng);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k);

        let mut grid = Vec::new();
        for a in 0..16 {
            for b in 0..16 {
                grid.push((a, b));
            }
        }
        assert_eq!(mutual_information_bits(&grid, 16, 16), 0.0);
    }
}
