#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::f64::consts::PI;

// ============================================================================
// 1. Deterministic SplitMix64 PRNG & Minimal SEEDS.json Reader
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        if bound <= 1 {
            return 0;
        }
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }

    pub fn gen_f64_unit(&mut self) -> f64 {
        // Uniform in (0, 1)
        let bits = (self.next_u64() >> 11) | 1;
        (bits as f64) / ((1u64 << 53) as f64)
    }
}

#[derive(Clone, Debug)]
pub struct SeedsManifest {
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub panel1_real_bit_schedule: Vec<u32>,
    pub panel2_anomalous_bit_schedule: Vec<u32>,
    pub panel3_cold_bit_schedule: Vec<u32>,
}

impl SeedsManifest {
    pub fn stream(&self, key: &str) -> u64 {
        *self
            .streams
            .get(key)
            .unwrap_or_else(|| panic!("missing stream key '{key}' in SEEDS.json"))
    }

    pub fn parse_json(text: &str) -> Result<Self, String> {
        let master_seed = extract_u64(text, "master_seed")?;
        let streams_block = extract_braced_block(text, "streams")?;
        let mut streams = HashMap::new();
        for line in streams_block.lines() {
            let trimmed = line.trim().trim_end_matches(',');
            if let Some((k, v)) = trimmed.split_once(':') {
                let key = k.trim().trim_matches('"').to_string();
                let val: u64 = v
                    .trim()
                    .parse()
                    .map_err(|e| format!("bad stream u64 for {key}: {e}"))?;
                streams.insert(key, val);
            }
        }
        let panel1_real_bit_schedule = extract_u32_array(text, "panel1_real_bit_schedule")?;
        let panel2_anomalous_bit_schedule =
            extract_u32_array(text, "panel2_anomalous_bit_schedule")?;
        let panel3_cold_bit_schedule = extract_u32_array(text, "panel3_cold_bit_schedule")?;
        Ok(Self {
            master_seed,
            streams,
            panel1_real_bit_schedule,
            panel2_anomalous_bit_schedule,
            panel3_cold_bit_schedule,
        })
    }
}

fn extract_u64(text: &str, key: &str) -> Result<u64, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("key {key} not found"))?;
    let rest = &text[pos + needle.len()..];
    let colon = rest
        .find(':')
        .ok_or_else(|| format!("colon not found after {key}"))?;
    let val_str: String = rest[colon + 1..]
        .chars()
        .skip_while(|c| c.is_whitespace())
        .take_while(|c| c.is_ascii_digit())
        .collect();
    val_str
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
}

fn extract_braced_block(text: &str, key: &str) -> Result<String, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("key {key} not found"))?;
    let rest = &text[pos + needle.len()..];
    let open = rest
        .find('{')
        .ok_or_else(|| format!("opening brace not found for {key}"))?;
    let close = rest[open + 1..]
        .find('}')
        .ok_or_else(|| format!("closing brace not found for {key}"))?;
    Ok(rest[open + 1..open + 1 + close].to_string())
}

fn extract_u32_array(text: &str, key: &str) -> Result<Vec<u32>, String> {
    let needle = format!("\"{key}\"");
    let pos = text
        .find(&needle)
        .ok_or_else(|| format!("key {key} not found"))?;
    let rest = &text[pos + needle.len()..];
    let open = rest
        .find('[')
        .ok_or_else(|| format!("opening bracket not found for {key}"))?;
    let close = rest[open + 1..]
        .find(']')
        .ok_or_else(|| format!("closing bracket not found for {key}"))?;
    let inner = &rest[open + 1..open + 1 + close];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let s = tok.trim();
        if !s.is_empty() {
            let v: u32 = s
                .parse()
                .map_err(|e| format!("bad u32 '{s}' in {key}: {e}"))?;
            out.push(v);
        }
    }
    Ok(out)
}

// ============================================================================
// 2. Double-Double (106-bit) Arithmetic for Exact Ground-Truth E(R) Scalar Mul
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct Dd {
    pub hi: f64,
    pub lo: f64,
}

impl Dd {
    pub const ZERO: Self = Self { hi: 0.0, lo: 0.0 };
    pub const ONE: Self = Self { hi: 1.0, lo: 0.0 };

    pub fn from_f64(x: f64) -> Self {
        Self { hi: x, lo: 0.0 }
    }

    pub fn to_f64(self) -> f64 {
        self.hi + self.lo
    }

    fn two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let bb = s - a;
        let err = (a - (s - bb)) + (b - bb);
        (s, err)
    }

    fn quick_two_sum(a: f64, b: f64) -> (f64, f64) {
        let s = a + b;
        let err = b - (s - a);
        (s, err)
    }

    fn two_prod(a: f64, b: f64) -> (f64, f64) {
        let p = a * b;
        let err = a.mul_add(b, -p);
        (p, err)
    }

    pub fn dd_add(self, other: Self) -> Self {
        let (s1, s2) = Self::two_sum(self.hi, other.hi);
        let (t1, t2) = Self::two_sum(self.lo, other.lo);
        let (s1, s2) = Self::quick_two_sum(s1, s2 + t1);
        let (hi, lo) = Self::quick_two_sum(s1, s2 + t2);
        Self { hi, lo }
    }

    pub fn dd_neg(self) -> Self {
        Self {
            hi: -self.hi,
            lo: -self.lo,
        }
    }

    pub fn dd_sub(self, other: Self) -> Self {
        self.dd_add(other.dd_neg())
    }

    pub fn dd_mul(self, other: Self) -> Self {
        let (p1, p2) = Self::two_prod(self.hi, other.hi);
        let p2 = p2 + (self.hi * other.lo + self.lo * other.hi);
        let (hi, lo) = Self::quick_two_sum(p1, p2);
        Self { hi, lo }
    }

    pub fn dd_div(self, other: Self) -> Self {
        let q1 = self.hi / other.hi;
        let r = self.dd_sub(other.dd_mul(Self::from_f64(q1)));
        let q2 = r.hi / other.hi;
        let r2 = r.dd_sub(other.dd_mul(Self::from_f64(q2)));
        let q3 = r2.hi / other.hi;
        let (s1, s2) = Self::quick_two_sum(q1, q2);
        Self { hi: s1, lo: s2 }.dd_add(Self::from_f64(q3))
    }

    pub fn sqrt(self) -> Self {
        if self.hi <= 0.0 {
            return Self::ZERO;
        }
        let x0 = Self::from_f64(self.hi.sqrt());
        let half = Self::from_f64(0.5);
        let x1 = x0.dd_add(self.dd_div(x0)).dd_mul(half);
        x1.dd_add(self.dd_div(x1)).dd_mul(half)
    }

    pub fn abs(self) -> Self {
        if self.hi < 0.0 {
            self.dd_neg()
        } else {
            self
        }
    }
}

// ============================================================================
// 3. Gauss AGM, Carlson Symmetric Elliptic Integral R_F, and Real Curve E(R)
// ============================================================================

/// Gauss Arithmetic-Geometric Mean in pure f64.
/// Returns (agm(a, b), iterations).
pub fn gauss_agm(mut a: f64, mut b: f64) -> (f64, usize) {
    let mut iters = 0usize;
    while (a - b).abs() > 1.0e-14 * a.abs().max(1.0) && iters < 30 {
        let an = 0.5 * (a + b);
        let bn = (a * b).sqrt();
        a = an;
        b = bn;
        iters += 1;
    }
    (0.5 * (a + b), iters)
}

/// Carlson's symmetric elliptic integral of the first kind R_F(x, y, z) in pure f64.
/// Requires x, y, z >= 0 with at most one zero.
/// Returns (R_F(x, y, z), iterations).
pub fn carlson_rf(mut x: f64, mut y: f64, mut z: f64) -> (f64, usize) {
    let mut iters = 0usize;
    loop {
        let sx = x.sqrt();
        let sy = y.sqrt();
        let sz = z.sqrt();
        let lam = sx * sy + sy * sz + sz * sx;
        x = 0.25 * (x + lam);
        y = 0.25 * (y + lam);
        z = 0.25 * (z + lam);
        iters += 1;
        let a = (x + y + z) / 3.0;
        let dx = 1.0 - x / a;
        let dy = 1.0 - y / a;
        let dz = 1.0 - z / a;
        if dx.abs().max(dy.abs()).max(dz.abs()) < 1.0e-4 || iters >= 30 {
            let e2 = dx * dy - dz * dz;
            let e3 = dx * dy * dz;
            let poly = 1.0 - e2 / 10.0 + e3 / 14.0 + (e2 * e2) / 24.0
                - (3.0 * e2 * e3) / 44.0
                - (5.0 * e2 * e2 * e2) / 208.0
                + (3.0 * e3 * e3) / 104.0
                + (e2 * e2 * e3) / 16.0;
            return (poly / a.sqrt(), iters);
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RealCurve {
    pub e1: f64,
    pub e2: f64,
    pub e3: f64,
    pub a: f64,
    pub b: f64,
    pub omega1: f64,
    pub agm_iters: usize,
}

#[derive(Clone, Copy, Debug)]
pub enum RealPoint {
    Inf,
    Affine(f64, f64),
}

#[derive(Clone, Copy, Debug)]
pub enum DdPoint {
    Inf,
    Affine(Dd, Dd),
}

impl RealCurve {
    /// Short Weierstrass curve y^2 = (x - e1)(x - e2)(x - e3) = x^3 + a*x + b
    /// with e1 > e2 > e3 and e1 + e2 + e3 = 0.
    pub fn from_roots(e1: f64, e2: f64) -> Self {
        let e3 = -(e1 + e2);
        assert!(e1 > e2 && e2 > e3, "roots must satisfy e1 > e2 > e3");
        let a = e1 * e2 + e2 * e3 + e3 * e1;
        let b = -(e1 * e2 * e3);
        let (agm_val, agm_iters) = gauss_agm((e1 - e3).sqrt(), (e1 - e2).sqrt());
        let omega1 = PI / agm_val;
        Self {
            e1,
            e2,
            e3,
            a,
            b,
            omega1,
            agm_iters,
        }
    }

    pub fn point_at_x(&self, x: f64, positive_y: bool) -> RealPoint {
        assert!(x >= self.e1, "point must lie on identity component x >= e1");
        let y2 = (x - self.e1) * (x - self.e2) * (x - self.e3);
        let y = y2.max(0.0).sqrt();
        RealPoint::Affine(x, if positive_y { y } else { -y })
    }

    pub fn point_at_x_dd(&self, x: Dd, positive_y: bool) -> DdPoint {
        let e1 = Dd::from_f64(self.e1);
        let e2 = Dd::from_f64(self.e2);
        let e3 = Dd::from_f64(self.e3);
        let y2 = x.dd_sub(e1).dd_mul(x.dd_sub(e2)).dd_mul(x.dd_sub(e3));
        let y = y2.sqrt();
        DdPoint::Affine(x, if positive_y { y } else { y.dd_neg() })
    }

    pub fn add_f64(&self, p: RealPoint, q: RealPoint) -> RealPoint {
        match (p, q) {
            (RealPoint::Inf, r) | (r, RealPoint::Inf) => r,
            (RealPoint::Affine(x1, y1), RealPoint::Affine(x2, y2)) => {
                if (x1 - x2).abs() < 1.0e-13 * (1.0 + x1.abs() + x2.abs()) {
                    if (y1 + y2).abs() < 1.0e-12 * (1.0 + y1.abs()) {
                        return RealPoint::Inf;
                    }
                    let lam = (3.0 * x1 * x1 + self.a) / (2.0 * y1);
                    let x3 = lam * lam - 2.0 * x1;
                    let y3 = lam * (x1 - x3) - y1;
                    RealPoint::Affine(x3, y3)
                } else {
                    let lam = (y2 - y1) / (x2 - x1);
                    let x3 = lam * lam - x1 - x2;
                    let y3 = lam * (x1 - x3) - y1;
                    RealPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn add_dd(&self, p: DdPoint, q: DdPoint) -> DdPoint {
        let a_dd = Dd::from_f64(self.a);
        let two = Dd::from_f64(2.0);
        let three = Dd::from_f64(3.0);
        match (p, q) {
            (DdPoint::Inf, r) | (r, DdPoint::Inf) => r,
            (DdPoint::Affine(x1, y1), DdPoint::Affine(x2, y2)) => {
                let dx = x2.dd_sub(x1);
                if dx.abs().hi < 1.0e-26 * (1.0 + x1.abs().hi + x2.abs().hi) {
                    if y1.dd_add(y2).abs().hi < 1.0e-25 * (1.0 + y1.abs().hi) {
                        return DdPoint::Inf;
                    }
                    let lam = three
                        .dd_mul(x1)
                        .dd_mul(x1)
                        .dd_add(a_dd)
                        .dd_div(two.dd_mul(y1));
                    let x3 = lam.dd_mul(lam).dd_sub(two.dd_mul(x1));
                    let y3 = lam.dd_mul(x1.dd_sub(x3)).dd_sub(y1);
                    DdPoint::Affine(x3, y3)
                } else {
                    let lam = y2.dd_sub(y1).dd_div(dx);
                    let x3 = lam.dd_mul(lam).dd_sub(x1).dd_sub(x2);
                    let y3 = lam.dd_mul(x1.dd_sub(x3)).dd_sub(y1);
                    DdPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_dd(&self, mut k: u64, mut base: DdPoint) -> DdPoint {
        let mut acc = DdPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_dd(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_dd(base, base);
            }
        }
        acc
    }

    /// Exact elliptic logarithm z(P) in [0, omega1) via Carlson R_F in pure f64.
    pub fn elliptic_log(&self, p: RealPoint) -> (f64, usize) {
        match p {
            RealPoint::Inf => (0.0, 0),
            RealPoint::Affine(x, y) => {
                let d1 = (x - self.e1).max(0.0);
                let d2 = (x - self.e2).max(0.0);
                let d3 = (x - self.e3).max(0.0);
                let (rf, iters) = carlson_rf(d1, d2, d3);
                let signed = if y >= 0.0 { rf } else { -rf };
                let z = signed.rem_euclid(self.omega1);
                (z, iters)
            }
        }
    }

    /// Periodic distance |a - b| mod omega1 in [0, omega1 / 2].
    pub fn mod_period_dist(&self, a: f64, b: f64) -> f64 {
        let d = (a - b).rem_euclid(self.omega1);
        d.min(self.omega1 - d)
    }

    /// Reference 106-bit Carlson R_F in Dd for verifying high-wraparound k*z(G) mod omega1 without f64 amplification.
    pub fn elliptic_log_dd(&self, pt: DdPoint) -> Dd {
        match pt {
            DdPoint::Inf => Dd::ZERO,
            DdPoint::Affine(x, y) => {
                let mut rx = x.dd_sub(Dd::from_f64(self.e1));
                let mut ry = x.dd_sub(Dd::from_f64(self.e2));
                let mut rz = x.dd_sub(Dd::from_f64(self.e3));
                let q = Dd::from_f64(0.25);
                let three = Dd::from_f64(3.0);
                for _ in 0..24 {
                    let sx = rx.sqrt();
                    let sy = ry.sqrt();
                    let sz = rz.sqrt();
                    let lam = sx.dd_mul(sy).dd_add(sy.dd_mul(sz)).dd_add(sz.dd_mul(sx));
                    rx = rx.dd_add(lam).dd_mul(q);
                    ry = ry.dd_add(lam).dd_mul(q);
                    rz = rz.dd_add(lam).dd_mul(q);
                    let a = rx.dd_add(ry).dd_add(rz).dd_div(three);
                    let m = rx
                        .dd_sub(a)
                        .abs()
                        .hi
                        .max(ry.dd_sub(a).abs().hi)
                        .max(rz.dd_sub(a).abs().hi);
                    if m < 1.0e-15 * a.hi {
                        let rf = Dd::ONE.dd_div(a.sqrt());
                        return if y.hi >= 0.0 { rf } else { rf.dd_neg() };
                    }
                }
                let a = rx.dd_add(ry).dd_add(rz).dd_div(three);
                let rf = Dd::ONE.dd_div(a.sqrt());
                if y.hi >= 0.0 { rf } else { rf.dd_neg() }
            }
        }
    }

    /// Reference 106-bit real period omega1 = 2 * R_F(0, e1-e2, e1-e3) in Dd.
    pub fn omega1_dd(&self) -> Dd {
        let half = self.elliptic_log_dd(DdPoint::Affine(Dd::from_f64(self.e1), Dd::ONE));
        half.dd_add(half)
    }

    /// Forward Weierstrass uniformization z |-> (wp(z), wp'(z)/2) on E^0(R)
    /// via Gauss-Landen descending AGM in pure f64 (exact to < 1e-14).
    pub fn weierstrass_point(&self, z: f64) -> RealPoint {
        let z_mod = z.rem_euclid(self.omega1);
        if z_mod < 1.0e-15 || (self.omega1 - z_mod) < 1.0e-15 {
            return RealPoint::Inf;
        }
        let d13 = self.e1 - self.e3;
        let d12 = self.e1 - self.e2;
        let d23 = self.e2 - self.e3;
        let mut a = d13.sqrt();
        let mut b = d12.sqrt();
        let mut c = d23.sqrt();
        let mut steps = Vec::with_capacity(16);
        while c > 1.0e-15 * a && steps.len() < 20 {
            let an = 0.5 * (a + b);
            let bn = (a * b).sqrt();
            let cn = 0.5 * (a - b);
            steps.push((an, cn));
            a = an;
            b = bn;
            c = cn;
        }
        let n_steps = steps.len() as u32;
        let mut phi = ((1u64 << n_steps) as f64) * a * z_mod;
        for &(an, cn) in steps.iter().rev() {
            let arg = ((cn / an) * phi.sin()).clamp(-1.0, 1.0);
            phi = 0.5 * (phi + arg.asin());
        }
        let sn = phi.sin();
        let cn = phi.cos();
        let m = d23 / d13;
        let dn = (1.0 - m * sn * sn).max(0.0).sqrt();
        let x = self.e3 + d13 / (sn * sn);
        let y = d13.powf(1.5) * cn * dn / (sn * sn * sn);
        RealPoint::Affine(x, y)
    }
}

/// 2D Gauss-Lagrange lattice reduction + exact nearby-plane CVP to solve
/// k * alpha == beta (mod 1) for bounded integer 1 <= k <= k_max.
pub fn lattice_solve_wraparound(alpha: f64, beta: f64, k_max: u64) -> Option<u64> {
    // Scale S = 2^44 (~1.76e13): sqrt(S) = 2^22 >> 2^20 while S * eps_f64 << 1.
    let scale: i128 = 1i128 << 44;
    let s_f = scale as f64;
    let a_int = (alpha * s_f).round() as i128;
    let b_int = (beta * s_f).round() as i128;

    let mut u = (1i128, a_int);
    let mut v = (0i128, scale);

    let norm2 = |p: (i128, i128)| -> f64 { (p.0 as f64).powi(2) + (p.1 as f64).powi(2) };
    let dot = |p: (i128, i128), q: (i128, i128)| -> f64 {
        (p.0 as f64) * (q.0 as f64) + (p.1 as f64) * (q.1 as f64)
    };

    for _ in 0..128 {
        if norm2(v) < norm2(u) {
            std::mem::swap(&mut u, &mut v);
        }
        let nu = norm2(u);
        if nu == 0.0 {
            break;
        }
        let mu = (dot(u, v) / nu).round() as i128;
        if mu == 0 {
            break;
        }
        v = (v.0 - mu * u.0, v.1 - mu * u.1);
    }

    // Solve c1 * u + c2 * v ~= (0, b_int) via 2x2 Cramer's rule in f64
    let det = (u.0 as f64) * (v.1 as f64) - (u.1 as f64) * (v.0 as f64);
    if det.abs() < 1.0 {
        return None;
    }
    let c1_f = (-(v.0 as f64) * (b_int as f64)) / det;
    let c2_f = ((u.0 as f64) * (b_int as f64)) / det;
    let c1_0 = c1_f.round() as i128;
    let c2_0 = c2_f.round() as i128;

    let mut best_k: Option<u64> = None;
    let mut best_err = f64::INFINITY;
    for d1 in -2..=2 {
        for d2 in -2..=2 {
            let c1 = c1_0 + d1;
            let c2 = c2_0 + d2;
            let wx = c1 * u.0 + c2 * v.0;
            if wx <= 0 || wx as u128 > k_max as u128 {
                continue;
            }
            let k = wx as u64;
            let diff = ((k as f64) * alpha - beta).rem_euclid(1.0);
            let err = diff.min(1.0 - diff);
            if err < best_err {
                best_err = err;
                best_k = Some(k);
            }
        }
    }
    if best_err < 1.0e-7 {
        best_k
    } else {
        None
    }
}

// ============================================================================
// 4. Prime-Field Arithmetic, Elliptic Curves E(F_p), & Complete Z/p^2 Z Lift
// ============================================================================

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 + b as u128) % m as u128) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, (a % m) as i128);
    while new_r != 0 {
        let q = r / new_r;
        (t, new_t) = (new_t, t - q * new_t);
        (r, new_r) = (new_r, r - q * new_r);
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

pub fn gcd_u64(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    const SMALL: [u64; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    for &p in &SMALL {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    const BASES: [u64; 7] = [2, 325, 9375, 28178, 450775, 9780504, 1795265022];
    'outer: for &a in &BASES {
        let a_mod = a % n;
        if a_mod == 0 {
            continue;
        }
        let mut x = mod_pow(a_mod, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks square root mod odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct FpCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: FpPoint,
}

impl FpCurve {
    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p) != 0
    }

    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => mod_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                if y == 0 {
                    FpPoint::Affine(x, 0)
                } else {
                    FpPoint::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: FpPoint, p2: FpPoint) -> FpPoint {
        let p = self.p;
        match (p1, p2) {
            (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return FpPoint::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_mul(2, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_mul(2, x1, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).unwrap(), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    pub fn find_point(&self, rng: &mut SplitMix64) -> FpPoint {
        loop {
            let x = rng.gen_range(self.p);
            let rhs = self.rhs(x);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let y = if (rng.next_u64() & 1) == 0 {
                        y
                    } else {
                        self.p - y
                    };
                    return FpPoint::Affine(x, y);
                }
            }
        }
    }
}

/// Exact group order #E(F_p) via BSGS in the Hasse interval (verified fast for p <= 2^24).
pub fn curve_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> u64 {
    let dummy = FpCurve {
        p,
        a,
        b,
        order: 0,
        generator: FpPoint::Inf,
    };
    let h_bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let m_step = ((2 * h_bound) as f64).sqrt().ceil() as u64 + 1;
    let low = (p + 1).saturating_sub(h_bound);
    let high = p + 1 + h_bound;

    // Intersect candidate orders across several random points to ensure unique order
    let mut candidates: Vec<u64> = Vec::new();
    for trial in 0..8 {
        let pt = dummy.find_point(rng);
        let mut table: HashMap<FpPoint, Vec<u64>> = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = FpPoint::Inf;
        for j in 0..m_step {
            table.entry(cur).or_default().push(j);
            cur = dummy.add(cur, pt);
        }
        let giant_step = dummy.neg(cur); // -[m_step]pt
        let base_pt = dummy.scalar_mul(p + 1, pt);
        let max_i = h_bound / m_step + 2;

        let mut local_cands = Vec::new();
        let mut pos_pt = base_pt;
        let mut neg_pt = base_pt;
        for i in 0..=max_i {
            if let Some(js) = table.get(&pos_pt) {
                for &j in js {
                    let n = (p + 1) + i * m_step - j;
                    if n >= low && n <= high && dummy.scalar_mul(n, pt) == FpPoint::Inf {
                        local_cands.push(n);
                    }
                    let n2 = (p + 1) + i * m_step + j;
                    if n2 >= low && n2 <= high && dummy.scalar_mul(n2, pt) == FpPoint::Inf {
                        local_cands.push(n2);
                    }
                }
            }
            if i > 0 {
                if let Some(js) = table.get(&neg_pt) {
                    for &j in js {
                        if let Some(n) = (p + 1).checked_sub(i * m_step) {
                            let n1 = n + j;
                            if n1 >= low && n1 <= high && dummy.scalar_mul(n1, pt) == FpPoint::Inf {
                                local_cands.push(n1);
                            }
                            if let Some(n2) = n.checked_sub(j) {
                                if n2 >= low
                                    && n2 <= high
                                    && dummy.scalar_mul(n2, pt) == FpPoint::Inf
                                {
                                    local_cands.push(n2);
                                }
                            }
                        }
                    }
                }
            }
            pos_pt = dummy.add(pos_pt, dummy.neg(giant_step)); // +[m_step]pt
            neg_pt = dummy.add(neg_pt, giant_step); // -[m_step]pt
        }
        local_cands.sort_unstable();
        local_cands.dedup();
        if trial == 0 {
            candidates = local_cands;
        } else {
            candidates.retain(|c| local_cands.binary_search(c).is_ok());
        }
        if candidates.len() == 1 {
            return candidates[0];
        }
    }
    // Fallback exhaustive Legendre count for small primes if multiple divisors survived
    let mut count = 1u64;
    for x in 0..p {
        let r = dummy.rhs(x);
        if r == 0 {
            count += 1;
        } else if legendre_symbol(r, p) == 1 {
            count += 2;
        }
    }
    count
}

// ============================================================================
// 5. Complete Projective Arithmetic Over Z/p^2 Z & Smart Formal Logarithm
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ProjPointMod {
    pub x: u128,
    pub y: u128,
    pub z: u128,
}

#[derive(Clone, Copy, Debug)]
pub struct LiftedCurve {
    pub p: u64,
    pub p2: u128,
    pub a_lift: u128,
    pub b_lift: u128,
    pub b3_lift: u128,
}

impl LiftedCurve {
    pub fn new(p: u64, a_lift: u128, b_lift: u128) -> Self {
        let p2 = (p as u128) * (p as u128);
        let a_l = a_lift % p2;
        let b_l = b_lift % p2;
        let b3_l = (3 * b_l) % p2;
        Self {
            p,
            p2,
            a_lift: a_l,
            b_lift: b_l,
            b3_lift: b3_l,
        }
    }

    #[inline]
    fn add_m(&self, a: u128, b: u128) -> u128 {
        let s = a + b;
        if s >= self.p2 {
            s - self.p2
        } else {
            s
        }
    }

    #[inline]
    fn sub_m(&self, a: u128, b: u128) -> u128 {
        if a >= b {
            a - b
        } else {
            self.p2 - (b - a)
        }
    }

    #[inline]
    fn mul_m(&self, a: u128, b: u128) -> u128 {
        (a * b) % self.p2
    }

    pub fn is_on_lifted_curve(&self, pt: ProjPointMod) -> bool {
        let lhs = self.mul_m(self.mul_m(pt.y, pt.y), pt.z);
        let x2 = self.mul_m(pt.x, pt.x);
        let x3 = self.mul_m(x2, pt.x);
        let z2 = self.mul_m(pt.z, pt.z);
        let z3 = self.mul_m(z2, pt.z);
        let rhs = self.add_m(
            self.add_m(x3, self.mul_m(self.a_lift, self.mul_m(pt.x, z2))),
            self.mul_m(self.b_lift, z3),
        );
        lhs == rhs
    }

    /// Hensel lift an affine F_p point (x0, y0) with optional fiber shift u_x * p.
    pub fn hensel_lift(&self, pt: FpPoint, u_x: u64) -> ProjPointMod {
        match pt {
            FpPoint::Inf => ProjPointMod { x: 0, y: 1, z: 0 },
            FpPoint::Affine(x0, y0) => {
                let p = self.p as u128;
                let x = ((x0 as u128) + (u_x as u128 % p) * p) % self.p2;
                let y = y0 as u128;
                let x2 = self.mul_m(x, x);
                let x3 = self.mul_m(x2, x);
                let rhs = self.add_m(self.add_m(x3, self.mul_m(self.a_lift, x)), self.b_lift);
                let diff = self.sub_m(rhs, self.mul_m(y, y));
                // diff is divisible by p
                let diff_q = (diff / p) as u64;
                let inv_2y = mod_inv(mod_mul(2, y0, self.p), self.p)
                    .expect("odd-order curve point has y != 0 mod p");
                let dy = mod_mul(diff_q, inv_2y, self.p) as u128;
                let y_lift = (y + dy * p) % self.p2;
                let out = ProjPointMod {
                    x,
                    y: y_lift,
                    z: 1,
                };
                debug_assert!(self.is_on_lifted_curve(out));
                out
            }
        }
    }

    /// Construct a kernel point U in E_1(Z/p^2 Z) with formal parameter t = -X/Y == u*p (mod p^2).
    /// On E_1(Z/p^2 Z), Z == 0 (mod p^2), Y == 1, X == (-u mod p) * p satisfies Y^2 Z = X^3 + a X Z^2 + b Z^3 = 0 (mod p^2).
    pub fn kernel_point(&self, u: u64) -> ProjPointMod {
        let p = self.p as u128;
        let neg_u = if u.is_multiple_of(self.p) {
            0
        } else {
            self.p - (u % self.p)
        };
        let out = ProjPointMod {
            x: (neg_u as u128) * p,
            y: 1,
            z: 0,
        };
        debug_assert!(self.is_on_lifted_curve(out));
        out
    }

    /// Renes-Costello-Batina (ePrint 2015/1060 Algorithm 1) complete projective addition
    /// over the ring Z/p^2 Z. Zero inversions; exact for all pairs on odd-order curves.
    pub fn add_complete(&self, p1: ProjPointMod, p2: ProjPointMod) -> ProjPointMod {
        let t0 = self.mul_m(p1.x, p2.x);
        let t1 = self.mul_m(p1.y, p2.y);
        let t2 = self.mul_m(p1.z, p2.z);

        let mut t3 = self.add_m(p1.x, p1.y);
        let mut t4 = self.add_m(p2.x, p2.y);
        t3 = self.mul_m(t3, t4);

        t4 = self.add_m(t0, t1);
        t3 = self.sub_m(t3, t4);
        t4 = self.add_m(p1.x, p1.z);

        let mut t5 = self.add_m(p2.x, p2.z);
        t4 = self.mul_m(t4, t5);
        t5 = self.add_m(t0, t2);

        t4 = self.sub_m(t4, t5);
        t5 = self.add_m(p1.y, p1.z);
        let mut x3 = self.add_m(p2.y, p2.z);

        t5 = self.mul_m(t5, x3);
        x3 = self.add_m(t1, t2);
        t5 = self.sub_m(t5, x3);

        let mut z3 = self.mul_m(self.a_lift, t4);
        x3 = self.mul_m(self.b3_lift, t2);
        z3 = self.add_m(x3, z3);

        x3 = self.sub_m(t1, z3);
        z3 = self.add_m(t1, z3);
        let mut y3 = self.mul_m(x3, z3);

        let mut t1 = self.add_m(t0, t0);
        t1 = self.add_m(t1, t0);
        let mut t2 = self.mul_m(self.a_lift, t2);

        t4 = self.mul_m(self.b3_lift, t4);
        t1 = self.add_m(t1, t2);
        t2 = self.sub_m(t0, t2);

        t2 = self.mul_m(self.a_lift, t2);
        t4 = self.add_m(t4, t2);
        let t0a = self.mul_m(t1, t4);

        y3 = self.add_m(y3, t0a);
        let t0b = self.mul_m(t5, t4);
        x3 = self.mul_m(t3, x3);

        x3 = self.sub_m(x3, t0b);
        let t0c = self.mul_m(t3, t1);
        z3 = self.mul_m(t5, z3);
        z3 = self.add_m(z3, t0c);

        ProjPointMod {
            x: x3,
            y: y3,
            z: z3,
        }
    }

    pub fn scalar_mul_counted(&self, mut k: u64, mut base: ProjPointMod) -> (ProjPointMod, u64) {
        let mut acc = ProjPointMod { x: 0, y: 1, z: 0 };
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add_complete(acc, base);
                ops += 1;
            }
            k >>= 1;
            if k > 0 {
                base = self.add_complete(base, base);
                ops += 1;
            }
        }
        (acc, ops)
    }

    /// Formal elliptic logarithm psi(P) = ((-X/Y) mod p^2) / p in F_p
    /// for P in the kernel of reduction E_1(Z/p^2 Z).
    /// Returns None if P is not in E_1(Z/p^2 Z) (i.e. p nmid X or p nmid Z or p | Y).
    pub fn formal_log_e1(&self, pt: ProjPointMod) -> Option<u64> {
        let p = self.p as u128;
        if !pt.x.is_multiple_of(p) || !pt.z.is_multiple_of(p) || pt.y.is_multiple_of(p) {
            return None;
        }
        let x_div_p = (pt.x / p) as u64;
        let y_mod_p = (pt.y % p) as u64;
        let inv_y = mod_inv(y_mod_p, self.p)?;
        let ratio = mod_mul(x_div_p, inv_y, self.p);
        Some(if ratio == 0 { 0 } else { self.p - ratio })
    }

    /// Reduce a projective Z/p^2 Z point to affine F_p point.
    pub fn reduce_mod_p(&self, pt: ProjPointMod) -> FpPoint {
        let p = self.p as u128;
        let z = (pt.z % p) as u64;
        if z == 0 {
            FpPoint::Inf
        } else {
            let inv_z = mod_inv(z, self.p).unwrap();
            let x = mod_mul((pt.x % p) as u64, inv_z, self.p);
            let y = mod_mul((pt.y % p) as u64, inv_z, self.p);
            FpPoint::Affine(x, y)
        }
    }
}

/// Smart's O(log p) p-adic formal-log ECDLP solver on anomalous curve (#E = p).
/// Returns (Option<k>, total_group_ops).
pub fn smart_anomalous_solve(curve: &FpCurve, q: FpPoint) -> (Option<u64>, u64) {
    assert_eq!(curve.order, curve.p, "Smart attack requires #E(F_p) = p");
    let p = curve.p as u128;
    for bump in 0..8u128 {
        let lift = LiftedCurve::new(
            curve.p,
            (curve.a as u128) + bump * p,
            (curve.b as u128) + p,
        );
        let g_l = lift.hensel_lift(curve.generator, 0);
        let q_l = lift.hensel_lift(q, 0);
        let (pg, ops1) = lift.scalar_mul_counted(curve.p, g_l);
        let (pq, ops2) = lift.scalar_mul_counted(curve.p, q_l);
        if let (Some(lg), Some(lq)) = (lift.formal_log_e1(pg), lift.formal_log_e1(pq)) {
            if lg != 0 {
                let k = mod_mul(lq, mod_inv(lg, curve.p).unwrap(), curve.p);
                return (Some(k), ops1 + ops2);
            }
        }
    }
    (None, 0)
}

// ============================================================================
// 6. Truncated F_p Formal Elliptic Logarithm Power Series log_E^(d)(t)
// ============================================================================

fn poly_mul_trunc(a: &[u64], b: &[u64], deg: usize, p: u64) -> Vec<u64> {
    let mut out = vec![0u64; deg + 1];
    for i in 0..=deg {
        if a[i] == 0 {
            continue;
        }
        for j in 0..=(deg - i) {
            if b[j] == 0 {
                continue;
            }
            out[i + j] = mod_add(out[i + j], mod_mul(a[i], b[j], p), p);
        }
    }
    out
}

fn poly_inv_trunc(f: &[u64], deg: usize, p: u64) -> Vec<u64> {
    assert_eq!(f[0], 1, "unit series must have constant term 1");
    let mut g = vec![0u64; deg + 1];
    g[0] = 1;
    for k in 1..=deg {
        let mut sum = 0u64;
        for i in 1..=k {
            sum = mod_add(sum, mod_mul(f[i], g[k - i], p), p);
        }
        g[k] = if sum == 0 { 0 } else { p - sum };
    }
    g
}

/// Compute exact coefficients [0, c_0/1, c_1/2, ..., c_{d-1}/d] of
/// log_E^(d)(t) = int (1 - 2*A*t*w(t) - 3*B*w(t)^2)^{-1} dt mod t^{d+1}
/// where w(t) = t^3 + A*t*w(t)^2 + B*w(t)^3 in F_p[[t]].
pub fn formal_elliptic_log_series(p: u64, a: u64, b: u64, deg: usize) -> Vec<u64> {
    assert!((deg as u64) < p, "truncation degree must be < p");
    let mut w = vec![0u64; deg + 1];
    if deg >= 3 {
        w[3] = 1;
    }
    for _ in 0..6 {
        let w2 = poly_mul_trunc(&w, &w, deg, p);
        let w3 = poly_mul_trunc(&w2, &w, deg, p);
        let mut next_w = vec![0u64; deg + 1];
        if deg >= 3 {
            next_w[3] = 1;
        }
        for i in 0..deg {
            next_w[i + 1] = mod_add(next_w[i + 1], mod_mul(a, w2[i], p), p);
        }
        for i in 0..=deg {
            next_w[i] = mod_add(next_w[i], mod_mul(b, w3[i], p), p);
        }
        w = next_w;
    }
    let w2 = poly_mul_trunc(&w, &w, deg, p);
    let mut denom = vec![0u64; deg + 1];
    denom[0] = 1;
    let two_a = mod_mul(2, a, p);
    let three_b = mod_mul(3, b, p);
    for i in 0..deg {
        denom[i + 1] = mod_sub(denom[i + 1], mod_mul(two_a, w[i], p), p);
    }
    for i in 0..=deg {
        denom[i] = mod_sub(denom[i], mod_mul(three_b, w2[i], p), p);
    }
    let omega = poly_inv_trunc(&denom, deg, p);
    let mut log_coeffs = vec![0u64; deg + 1];
    for n in 1..=deg {
        let inv_n = mod_inv(n as u64, p).unwrap();
        log_coeffs[n] = mod_mul(omega[n - 1], inv_n, p);
    }
    log_coeffs
}

pub fn eval_poly_mod(coeffs: &[u64], t: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = mod_add(mod_mul(acc, t, p), c, p);
    }
    acc
}

pub fn formal_param_t(pt: FpPoint, p: u64) -> Option<u64> {
    match pt {
        FpPoint::Inf => Some(0),
        FpPoint::Affine(x, y) => {
            let inv_y = mod_inv(y, p)?;
            let r = mod_mul(x, inv_y, p);
            Some(if r == 0 { 0 } else { p - r })
        }
    }
}

// ============================================================================
// 7. Curve Generators (Anomalous CM #E=p & Cold Prime-Order #E=N != p)
// ============================================================================

/// Generate `schedule.len()` deterministic anomalous prime curves (#E(F_p) = p).
/// Uses exact class-number-1 CM discriminants D in {-7, -11, -19, -43, -67, -163}
/// with 4p = 1 + |D| v^2.
pub fn generate_anomalous_curves(schedule: &[u32], seed: u64) -> Vec<FpCurve> {
    const CM_FAMILY: [(u64, i128); 6] = [
        (7, -3375),
        (11, -32768),
        (19, -884_736),
        (43, -884_736_000),
        (67, -147_197_952_000),
        (163, -262_537_412_640_768_000),
    ];
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(schedule.len());
    let mut used_primes: Vec<u64> = Vec::new();

    for (idx, &bits) in schedule.iter().enumerate() {
        let low_p = 1u64 << (bits - 1);
        let high_p = (1u64 << bits) - 1;
        let mut found = None;
        for fam_off in 0..CM_FAMILY.len() {
            let (abs_d, j_signed) = CM_FAMILY[(idx + fam_off) % CM_FAMILY.len()];
            let v_min = (((4 * low_p as u128).saturating_sub(1)) as f64 / abs_d as f64)
                .sqrt()
                .ceil() as u64;
            let v_max = (((4 * high_p as u128).saturating_sub(1)) as f64 / abs_d as f64)
                .sqrt()
                .floor() as u64;
            let mut v = if v_min.is_multiple_of(2) { v_min + 1 } else { v_min };
            while v <= v_max {
                let num = (abs_d as u128) * (v as u128) * (v as u128) + 1;
                if num.is_multiple_of(4) {
                    let p = (num / 4) as u64;
                    if p >= low_p
                        && p <= high_p
                        && p > 100
                        && is_prime_u64(p)
                        && !used_primes.contains(&p)
                    {
                        let j_mod = j_signed.rem_euclid(p as i128) as u64;
                        let denom = mod_sub(1728 % p, j_mod, p);
                        if j_mod != 0 && denom != 0 {
                            let k = mod_mul(j_mod, mod_inv(denom, p).unwrap(), p);
                            let a0 = mod_mul(3, k, p);
                            let b0 = mod_mul(2, k, p);
                            // Find smallest QNR d for quadratic twist
                            let mut d = 2u64;
                            while legendre_symbol(d, p) != -1 {
                                d += 1;
                            }
                            let a_tw = mod_mul(a0, mod_mul(d, d, p), p);
                            let b_tw = mod_mul(b0, mod_mul(mod_mul(d, d, p), d, p), p);
                            for (a, b) in [(a0, b0), (a_tw, b_tw)] {
                                if !FpCurve::is_nonsingular(p, a, b) {
                                    continue;
                                }
                                let ord = curve_order_bsgs(p, a, b, &mut rng);
                                if ord == p {
                                    let tmp = FpCurve {
                                        p,
                                        a,
                                        b,
                                        order: p,
                                        generator: FpPoint::Inf,
                                    };
                                    let g = tmp.find_point(&mut rng);
                                    if tmp.scalar_mul(p, g) == FpPoint::Inf {
                                        found = Some(FpCurve {
                                            p,
                                            a,
                                            b,
                                            order: p,
                                            generator: g,
                                        });
                                        used_primes.push(p);
                                        break;
                                    }
                                }
                            }
                        }
                    }
                }
                if found.is_some() {
                    break;
                }
                v += 2;
            }
            if found.is_some() {
                break;
            }
        }
        curves.push(found.unwrap_or_else(|| panic!("failed to find {bits}b anomalous curve")));
    }
    curves
}

/// Generate `schedule.len()` deterministic cold ordinary prime-order E(F_p) curves
/// with #E(F_p) = N prime, N != p, gcd(N, p) = 1.
pub fn generate_cold_curves(schedule: &[u32], seed: u64) -> Vec<FpCurve> {
    let mut rng = SplitMix64::new(seed);
    let mut curves = Vec::with_capacity(schedule.len());
    let mut used_primes: Vec<u64> = Vec::new();

    for &bits in schedule {
        let low_p = 1u64 << (bits - 1);
        let span = 1u64 << (bits - 1);
        let mut found = None;
        while found.is_none() {
            let mut p = low_p | (rng.gen_range(span) | 1);
            if p <= 20 || !is_prime_u64(p) || used_primes.contains(&p) {
                continue;
            }
            // Search small deterministic (a, b) on this prime
            for _ in 0..24 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                if !FpCurve::is_nonsingular(p, a, b) {
                    continue;
                }
                let ord = curve_order_bsgs(p, a, b, &mut rng);
                if ord != p && is_prime_u64(ord) && gcd_u64(ord, p) == 1 {
                    let tmp = FpCurve {
                        p,
                        a,
                        b,
                        order: ord,
                        generator: FpPoint::Inf,
                    };
                    let g = tmp.find_point(&mut rng);
                    if tmp.scalar_mul(ord, g) == FpPoint::Inf {
                        used_primes.push(p);
                        found = Some(FpCurve {
                            p,
                            a,
                            b,
                            order: ord,
                            generator: g,
                        });
                        break;
                    }
                }
            }
            p = p.wrapping_add(2);
            let _ = p;
        }
        curves.push(found.unwrap());
    }
    curves
}

// ============================================================================
// 8. Naive R-Lift Carlson R_F Proxy for Cold E(F_p) (Panel 3A)
// ============================================================================

/// Compute real period omega1 and largest real root r_max of depressed cubic t^3 + a*t + b = 0.
pub fn real_cubic_period_and_roots(a: f64, b: f64) -> (f64, Vec<f64>) {
    // Discriminant delta = (b/2)^2 + (a/3)^3
    let q = a / 3.0;
    let r = -b / 2.0;
    let disc = r * r + q * q * q;
    if disc < 0.0 {
        // 3 distinct real roots
        let rho = (-q).sqrt();
        let cos_arg = (r / (rho * rho * rho)).clamp(-1.0, 1.0);
        let theta = cos_arg.acos();
        let mut roots = vec![
            2.0 * rho * (theta / 3.0).cos(),
            2.0 * rho * ((theta + 2.0 * PI) / 3.0).cos(),
            2.0 * rho * ((theta + 4.0 * PI) / 3.0).cos(),
        ];
        roots.sort_by(|x, y| y.partial_cmp(x).unwrap());
        let (agm_v, _) = gauss_agm((roots[0] - roots[2]).sqrt(), (roots[0] - roots[1]).sqrt());
        (PI / agm_v, roots)
    } else {
        // 1 real root r1
        let s_disc = disc.sqrt();
        let r1 = (r + s_disc).cbrt() + (r - s_disc).cbrt();
        // Complex roots alpha +/- i*beta with alpha = -r1/2, (r1 - alpha)^2 + beta^2 = 3*r1^2 + a
        let h = (3.0 * r1 * r1 + a).abs().sqrt().max(1.0e-9);
        let arg2 = (2.0 * h + 3.0 * r1).abs().sqrt().max(1.0e-9);
        let (agm_v, _) = gauss_agm(2.0 * h.sqrt(), arg2);
        (2.0 * PI / agm_v, vec![r1])
    }
}

/// Naive R-lift Carlson R_F elliptic-log proxy of an affine point (x, y) in [0, p)^2.
pub fn naive_rlift_elliptic_log(
    x: u64,
    y: u64,
    p: u64,
    omega1: f64,
    roots: &[f64],
) -> f64 {
    let xf = (x as f64) / (p as f64);
    let sign = if y <= p / 2 { 1.0 } else { -1.0 };
    let rf = if roots.len() == 3 {
        let d1 = (xf - roots[0]).abs() + 1.0e-12;
        let d2 = (xf - roots[1]).abs() + 1.0e-12;
        let d3 = (xf - roots[2]).abs() + 1.0e-12;
        carlson_rf(d1, d2, d3).0
    } else {
        // Shift above single real root r1 and evaluate symmetric R_F proxy
        let r1 = roots[0];
        let shift = (r1.abs() + 1.0) + xf;
        carlson_rf(shift - r1, shift + 0.5 * r1.abs() + 0.25, shift + r1.abs() + 0.5).0
    };
    (sign * rf).rem_euclid(omega1)
}

// ============================================================================
// 9. W = 16 Negation Pollard Rho (Brent Cycle Detection, O(1) RAM)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub restarts: u32,
    pub state_bytes: usize,
}

pub fn pollard_rho_negation_w16(curve: &FpCurve, q: FpPoint, seed: u64) -> RhoResult {
    let n = curve.order;
    let half_p = curve.p / 2;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;

    for restart in 0..64u32 {
        // Precompute W = 16 random adding walk steps M_i = [u_i]G + [v_i]Q
        let mut steps_pt = [FpPoint::Inf; 16];
        let mut steps_u = [0u64; 16];
        let mut steps_v = [0u64; 16];
        for i in 0..16 {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let p1 = curve.scalar_mul(u, curve.generator);
            let p2 = curve.scalar_mul(v, q);
            steps_pt[i] = curve.add(p1, p2);
            steps_u[i] = u;
            steps_v[i] = v;
        }

        let raw_add_canon = |pt: FpPoint, a: u64, b: u64, idx: usize| -> (FpPoint, u64, u64, bool) {
            let next_pt = curve.add(pt, steps_pt[idx]);
            let next_a = mod_add(a, steps_u[idx], n);
            let next_b = mod_add(b, steps_v[idx], n);
            match next_pt {
                FpPoint::Affine(x, y) if y > half_p => (
                    FpPoint::Affine(x, curve.p - y),
                    if next_a == 0 { 0 } else { n - next_a },
                    if next_b == 0 { 0 } else { n - next_b },
                    true,
                ),
                _ => (next_pt, next_a, next_b, false),
            }
        };

        // Purely state-dependent cycle-free negation step (eliminates fruitless 2-cycles):
        // if adding M_idx and negating lands back in bucket idx, deterministically advance idx.
        let step_fn = |pt: FpPoint, a: u64, b: u64| -> (FpPoint, u64, u64) {
            let base_idx = match pt {
                FpPoint::Inf => 0usize,
                FpPoint::Affine(x, _) => (x & 15) as usize,
            };
            for off in 0..16usize {
                let idx = (base_idx + off) & 15;
                let (npt, na, nb, negated) = raw_add_canon(pt, a, b, idx);
                let n_bucket = match npt {
                    FpPoint::Inf => 0usize,
                    FpPoint::Affine(nx, _) => (nx & 15) as usize,
                };
                if !(negated && n_bucket == idx) {
                    return (npt, na, nb);
                }
            }
            let (npt, na, nb, _) = raw_add_canon(pt, a, b, base_idx);
            (npt, na, nb)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let mut x_pt = curve.add(
            curve.scalar_mul(a0, curve.generator),
            curve.scalar_mul(b0, q),
        );
        let mut x_a = a0;
        let mut x_b = b0;
        if let FpPoint::Affine(x, y) = x_pt {
            if y > half_p {
                x_pt = FpPoint::Affine(x, curve.p - y);
                x_a = n - x_a;
                x_b = n - x_b;
            }
        }

        // Brent cycle detection
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort_pt = x_pt;
        let mut tort_a = x_a;
        let mut tort_b = x_b;
        let (mut hare_pt, mut hare_a, mut hare_b) = step_fn(x_pt, x_a, x_b);
        total_ops += 1;

        let max_steps = (24.0 * (n as f64).sqrt()).ceil() as u64 + 128;
        let mut steps_this = 0u64;
        while tort_pt != hare_pt && steps_this < max_steps {
            if power == lam {
                tort_pt = hare_pt;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let next = step_fn(hare_pt, hare_a, hare_b);
            hare_pt = next.0;
            hare_a = next.1;
            hare_b = next.2;
            lam += 1;
            steps_this += 1;
            total_ops += 1;
        }

        if tort_pt == hare_pt {
            // [tort_a]G + [tort_b]Q == +/-([hare_a]G + [hare_b]Q)
            // With negation canonicalization, both points are identical (same sign):
            let db = mod_sub(hare_b, tort_b, n);
            let da = mod_sub(tort_a, hare_a, n);
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_cand = mod_mul(da, inv_db, n);
                    if curve.scalar_mul(k_cand, curve.generator) == q {
                        // State footprint: 16 walk points + 2 state tuples (O(1) RAM)
                        let state_bytes = 16 * (16 + 16) + 2 * 32;
                        return RhoResult {
                            k_rec: k_cand,
                            verified: true,
                            group_ops: total_ops,
                            restarts: restart,
                            state_bytes,
                        };
                    }
                    // Also check negated sign in case of y == 0
                    let k_neg = mod_sub(0, k_cand, n);
                    if curve.scalar_mul(k_neg, curve.generator) == q {
                        let state_bytes = 16 * (16 + 16) + 2 * 32;
                        return RhoResult {
                            k_rec: k_neg,
                            verified: true,
                            group_ops: total_ops,
                            restarts: restart,
                            state_bytes,
                        };
                    }
                }
            }
        }
    }

    RhoResult {
        k_rec: 0,
        verified: false,
        group_ops: total_ops,
        restarts: 64,
        state_bytes: 576,
    }
}

// ============================================================================
// 10. Statistical Estimators (Pearson r, ROC AUC, Miller-Madow MI_bc, OLS)
// ============================================================================

pub fn pearson_r(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 0.0 || dy2 <= 0.0 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = labels.iter().filter(|&&b| b).count() as f64;
    let n_neg = (labels.len() as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < pairs.len() {
        let mut j = i + 1;
        while j < pairs.len() && pairs[j].0 == pairs[i].0 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        for item in &pairs[i..j] {
            if item.1 {
                rank_sum_pos += avg_rank;
            }
        }
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

fn quantile_bins(vals: &[f64], bins: usize) -> Vec<usize> {
    let n = vals.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| vals[a].total_cmp(&vals[b]));
    let mut out = vec![0usize; n];
    for (rank, &pos) in idx.iter().enumerate() {
        out[pos] = (rank * bins) / n;
    }
    out
}

/// Miller-Madow bias-corrected mutual information (in bits) on `bins x bins` quantile bins.
/// Returns (mi_raw_bits, mi_bc_bits).
pub fn mutual_info_quantile_mm(xs: &[f64], ys: &[f64], bins: usize) -> (f64, f64) {
    let n = xs.len();
    if n == 0 {
        return (0.0, 0.0);
    }
    let bx = quantile_bins(xs, bins);
    let by = quantile_bins(ys, bins);
    let mut joint = vec![0usize; bins * bins];
    let mut mx = vec![0usize; bins];
    let mut my = vec![0usize; bins];
    for i in 0..n {
        joint[bx[i] * bins + by[i]] += 1;
        mx[bx[i]] += 1;
        my[by[i]] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0;
    for i in 0..bins {
        for j in 0..bins {
            let c = joint[i * bins + j];
            if c > 0 {
                let pxy = c as f64 / nf;
                let px = mx[i] as f64 / nf;
                let py = my[j] as f64 / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df = ((bins - 1) * (bins - 1)) as f64;
    let bias = df / (2.0 * nf * 2.0f64.ln());
    let mi_bc = (mi_raw - bias).max(0.0);
    (mi_raw, mi_bc)
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len() as f64;
    if n < 2.0 {
        return 0.0;
    }
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        num += dx * (y - my);
        den += dx * dx;
    }
    if den <= 0.0 {
        0.0
    } else {
        num / den
    }
}

// ============================================================================
// 11. Unit Tests (Fast, Exhaustive Algebraic & Numerical Sanity Checks)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_agm_and_carlson_rf_exact_period() {
        let c = RealCurve::from_roots(3.0, 0.5);
        let (rf_half, rf_iters) = carlson_rf(0.0, c.e1 - c.e2, c.e1 - c.e3);
        assert!(c.agm_iters < 12);
        assert!(rf_iters < 12);
        let err = (2.0 * rf_half - c.omega1).abs();
        assert!(err < 1.0e-14, "period mismatch: {err}");
    }

    #[test]
    fn test_real_elliptic_log_homomorphism_and_o1_dlog() {
        let c = RealCurve::from_roots(2.5, -0.4);
        let p1 = c.point_at_x(4.2, true);
        let p2 = c.point_at_x(7.8, false);
        let p3 = c.add_f64(p1, p2);
        let (z1, _) = c.elliptic_log(p1);
        let (z2, _) = c.elliptic_log(p2);
        let (z3, _) = c.elliptic_log(p3);
        assert!(c.mod_period_dist(z3, z1 + z2) < 1.0e-12);

        // Forward Weierstrass wp(z) matches double-and-add scalar_mul_dd
        let g_gen_dd = c.point_at_x_dd(Dd::from_f64(c.e1 + 1.5), true);
        let g_gen_f = match g_gen_dd {
            DdPoint::Affine(gx, gy) => RealPoint::Affine(gx.to_f64(), gy.to_f64()),
            DdPoint::Inf => unreachable!(),
        };
        let (zg_gen, _) = c.elliptic_log(g_gen_f);
        let k_check = 123_456u64;
        let q_dd = c.scalar_mul_dd(k_check, g_gen_dd);
        let q_wp = c.weierstrass_point((k_check as f64) * zg_gen);
        match (q_dd, q_wp) {
            (DdPoint::Affine(x1, y1), RealPoint::Affine(x2, y2)) => {
                assert!((x1.to_f64() - x2).abs() < 1.0e-9 * (1.0 + x2.abs()));
                assert!((y1.to_f64() - y2).abs() < 1.0e-9 * (1.0 + y2.abs()));
            }
            _ => panic!("expected affine points"),
        }

        // No-wraparound O(1) dlog for 24-bit scalar k via exact Weierstrass point Q = [k]G
        let k = 12_345_678u64;
        let z_g_true = 0.25 * c.omega1 / ((1u64 << 24) as f64);
        let g_f64 = c.weierstrass_point(z_g_true);
        let q_f64 = c.weierstrass_point((k as f64) * z_g_true);
        let (zg, ig) = c.elliptic_log(g_f64);
        let (zq, iq) = c.elliptic_log(q_f64);
        assert!(ig < 12 && iq < 12);
        let k_rec = (zq / zg).round() as u64;
        assert_eq!(k_rec, k);
    }

    #[test]
    fn test_wraparound_lattice_recovery() {
        let c = RealCurve::from_roots(2.0, 0.25);
        let g_dd = c.point_at_x_dd(Dd::from_f64(c.e1 + 1.7), true);
        let k = 731_291u64; // 20-bit scalar
        let q_dd = c.scalar_mul_dd(k, g_dd);
        let (g_f, q_f) = match (g_dd, q_dd) {
            (DdPoint::Affine(gx, gy), DdPoint::Affine(qx, qy)) => (
                RealPoint::Affine(gx.to_f64(), gy.to_f64()),
                RealPoint::Affine(qx.to_f64(), qy.to_f64()),
            ),
            _ => panic!("unexpected infinity"),
        };
        let (zg, _) = c.elliptic_log(g_f);
        let (zq, _) = c.elliptic_log(q_f);
        assert!(c.mod_period_dist(zq, (k as f64) * zg) < 1.0e-9);
        let k_rec = lattice_solve_wraparound(zg / c.omega1, zq / c.omega1, 1 << 20);
        assert_eq!(k_rec, Some(k));
    }

    #[test]
    fn test_complete_rcb_lift_and_smart_anomalous() {
        let curves = generate_anomalous_curves(&[12, 14, 16], 42);
        for c in &curves {
            assert_eq!(c.order, c.p);
            let k = (c.p / 3) + 7;
            let q = c.scalar_mul(k, c.generator);
            let (rec, ops) = smart_anomalous_solve(c, q);
            assert_eq!(rec, Some(k));
            assert!(ops < 100);
        }
    }

    #[test]
    fn test_cold_lift_kernel_otp_and_formal_series() {
        let curves = generate_cold_curves(&[12, 13], 99);
        let c = &curves[0];
        assert_ne!(c.order, c.p);
        assert_eq!(gcd_u64(c.order, c.p), 1);
        let lift = LiftedCurve::new(c.p, c.a as u128, c.b as u128);
        let q = c.scalar_mul(123, c.generator);
        let q_l = lift.hensel_lift(q, 0);
        let (nq, _) = lift.scalar_mul_counted(c.order, q_l);
        let l1 = lift.formal_log_e1(nq).expect("must land in E_1");

        // Shift by kernel point U with psi(U) = 17
        let u_val = 17u64;
        let u_pt = lift.kernel_point(u_val);
        assert_eq!(lift.formal_log_e1(u_pt), Some(u_val));
        let q_shifted = lift.add_complete(q_l, u_pt);
        assert_eq!(lift.reduce_mod_p(q_shifted), q);
        let (nq_shifted, _) = lift.scalar_mul_counted(c.order, q_shifted);
        let l2 = lift.formal_log_e1(nq_shifted).expect("shifted must land in E_1");
        let expected = mod_add(l1, mod_mul(c.order % c.p, u_val, c.p), c.p);
        assert_eq!(l2, expected);

        // Formal series check: degree-15 coefficients non-trivial and odd-indexed
        let coeffs = formal_elliptic_log_series(c.p, c.a, c.b, 15);
        assert_eq!(coeffs[1], 1);
        assert_eq!(coeffs[2], 0);
        assert_eq!(coeffs[3], 0);
        assert_eq!(coeffs[4], 0);
        // c_4 / 5 = 2*A / 5 mod p
        assert_eq!(
            coeffs[5],
            mod_mul(mod_mul(2, c.a, c.p), mod_inv(5, c.p).unwrap(), c.p)
        );
    }

    #[test]
    fn test_pollard_rho_negation_w16() {
        let curves = generate_cold_curves(&[12, 14], 777);
        for c in &curves {
            let k = (c.order / 5) + 19;
            let q = c.scalar_mul(k, c.generator);
            let res = pollard_rho_negation_w16(c, q, 12345);
            assert!(res.verified);
            assert_eq!(res.k_rec, k);
        }
    }
}
