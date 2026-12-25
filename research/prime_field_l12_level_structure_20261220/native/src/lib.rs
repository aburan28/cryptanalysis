#![forbid(unsafe_code)]

use std::collections::HashSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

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

    pub fn gen_range(&mut self, upper: usize) -> usize {
        debug_assert!(upper > 0);
        let bound = upper as u64;
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return (v % bound) as usize;
            }
        }
    }
}

pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) + u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    let am = a % m;
    let bm = b % m;
    if am >= bm {
        am - bm
    } else {
        m - (bm - am)
    }
}

pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(m)) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    mod_pow(a, p - 2, p)
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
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

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d <= n / d {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

pub fn icbrt_floor(n: u64) -> usize {
    let mut lo = 0u128;
    let mut hi = 2_642_246u128;
    let target = u128::from(n);
    while lo < hi {
        let mid = (lo + hi).div_ceil(2);
        if mid * mid * mid <= target {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }
    lo as usize
}

impl Curve {
    pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1i64; // point at infinity
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(a, x, p), p), b, p);
            total += 1 + i64::from(legendre(rhs, p));
        }
        total as u64
    }

    pub fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
        let a3 = mod_mul(mod_mul(a, a, p), a, p);
        let b2 = mod_mul(b, b, p);
        let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
        disc != 0
    }

    pub fn select_ordinary_prime_order(p: u64, a: u64, count: usize) -> Vec<Curve> {
        let mut out = Vec::with_capacity(count);
        for b in 1..p {
            if !Self::is_nonsingular(p, a, b) {
                continue;
            }
            let r = Self::count_points(p, a, b);
            if r != p && is_prime_u64(r) {
                out.push(Curve { p, a, b, order: r });
                if out.len() == count {
                    break;
                }
            }
        }
        out
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => {
                if y == 0 {
                    return Point::Infinity;
                }
                let x2 = mod_mul(x, x, self.p);
                let num = mod_add(mod_mul(3, x2, self.p), self.a, self.p);
                let den = mod_mul(2, y, self.p);
                let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let xr = mod_sub(lam2, mod_mul(2, x, self.p), self.p);
                let yr = mod_sub(mod_mul(lam, mod_sub(x, xr, self.p), self.p), y, self.p);
                Point::Affine(xr, yr)
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) | (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    return self.double(p1);
                }
                let num = mod_sub(y2, y1, self.p);
                let den = mod_sub(x2, x1, self.p);
                let lam = mod_mul(num, mod_inv(den, self.p), self.p);
                let lam2 = mod_mul(lam, lam, self.p);
                let xr = mod_sub(mod_sub(lam2, x1, self.p), x2, self.p);
                let yr = mod_sub(mod_mul(lam, mod_sub(x1, xr, self.p), self.p), y1, self.p);
                Point::Affine(xr, yr)
            }
        }
    }

    pub fn mul_scalar(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.double(pt);
            k >>= 1;
        }
        acc
    }

    pub fn small_x_factor_base(&self, num_x: usize) -> Vec<Point> {
        let mut fb = Vec::with_capacity(2 * num_x);
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if rhs == 0 {
                continue;
            }
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y_lo = y.min(self.p - y);
                let y_hi = self.p - y_lo;
                fb.push(Point::Affine(x, y_lo));
                fb.push(Point::Affine(x, y_hi));
                if fb.len() == 2 * num_x {
                    break;
                }
            }
        }
        fb
    }

    pub fn build_s2_set(&self, fb: &[Point]) -> HashSet<Point> {
        let mut s2 = HashSet::with_capacity(fb.len() * (fb.len() + 1) / 2);
        for i in 0..fb.len() {
            for j in i..fb.len() {
                s2.insert(self.add(fb[i], fb[j]));
            }
        }
        s2
    }

    pub fn is_in_s3(&self, r: Point, fb: &[Point], s2: &HashSet<Point>) -> bool {
        fb.iter().any(|&p3| s2.contains(&self.add(r, self.neg(p3))))
    }

    pub fn sample_distinct_affine(&self, count: usize, rng: &mut SplitMix64) -> Vec<(u64, u64)> {
        let mut seen = HashSet::with_capacity(count * 2);
        let mut out = Vec::with_capacity(count);
        while out.len() < count {
            let x = rng.gen_range(self.p as usize) as u64;
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                let y_pick = if y == 0 || (rng.next_u64() & 1) == 0 {
                    y
                } else {
                    self.p - y
                };
                if seen.insert((x, y_pick)) {
                    out.push((x, y_pick));
                }
            }
        }
        out
    }
}

/// Exact odd division polynomials psi_3, psi_5, psi_7 evaluated mod `m`.
pub fn eval_psi_3(x: u64, a: u64, b: u64, m: u64) -> u64 {
    let xm = x % m;
    let am = a % m;
    let bm = b % m;
    let x2 = mod_mul(xm, xm, m);
    let x4 = mod_mul(x2, x2, m);
    let a2 = mod_mul(am, am, m);
    let t1 = mod_mul(3, x4, m);
    let t2 = mod_mul(mod_mul(6, am, m), x2, m);
    let t3 = mod_mul(mod_mul(12, bm, m), xm, m);
    mod_sub(mod_add(mod_add(t1, t2, m), t3, m), a2, m)
}

fn eval_f4(x: u64, a: u64, b: u64, m: u64) -> u64 {
    // f_4 = psi_4 / (2y) = 2 x^6 + 10 a x^4 + 40 b x^3 - 10 a^2 x^2 - 8 a b x - 2 a^3 - 16 b^2
    let xm = x % m;
    let am = a % m;
    let bm = b % m;
    let x2 = mod_mul(xm, xm, m);
    let x3 = mod_mul(x2, xm, m);
    let x4 = mod_mul(x2, x2, m);
    let x6 = mod_mul(x4, x2, m);
    let a2 = mod_mul(am, am, m);
    let a3 = mod_mul(a2, am, m);
    let b2 = mod_mul(bm, bm, m);

    let pos = mod_add(
        mod_add(mod_mul(2, x6, m), mod_mul(mod_mul(10, am, m), x4, m), m),
        mod_mul(mod_mul(40, bm, m), x3, m),
        m,
    );
    let neg1 = mod_add(
        mod_mul(mod_mul(10, a2, m), x2, m),
        mod_mul(mod_mul(8, mod_mul(am, bm, m), m), xm, m),
        m,
    );
    let neg2 = mod_add(mod_mul(2, a3, m), mod_mul(16, b2, m), m);
    mod_sub(pos, mod_add(neg1, neg2, m), m)
}

fn eval_w2(x: u64, a: u64, b: u64, m: u64) -> u64 {
    // w = 4 (x^3 + a x + b), w2 = w^2 = (2y)^4
    let xm = x % m;
    let am = a % m;
    let bm = b % m;
    let x2 = mod_mul(xm, xm, m);
    let x3 = mod_mul(x2, xm, m);
    let rhs = mod_add(mod_add(x3, mod_mul(am, xm, m), m), bm, m);
    let w = mod_mul(4, rhs, m);
    mod_mul(w, w, m)
}

pub fn eval_psi_5(x: u64, a: u64, b: u64, m: u64) -> u64 {
    let p3 = eval_psi_3(x, a, b, m);
    let p3_3 = mod_mul(mod_mul(p3, p3, m), p3, m);
    let f4 = eval_f4(x, a, b, m);
    let w2 = eval_w2(x, a, b, m);
    mod_sub(mod_mul(w2, f4, m), p3_3, m)
}

pub fn eval_psi_7(x: u64, a: u64, b: u64, m: u64) -> u64 {
    let p3 = eval_psi_3(x, a, b, m);
    let p3_3 = mod_mul(mod_mul(p3, p3, m), p3, m);
    let f4 = eval_f4(x, a, b, m);
    let f4_3 = mod_mul(mod_mul(f4, f4, m), f4, m);
    let w2 = eval_w2(x, a, b, m);
    let p5 = mod_sub(mod_mul(w2, f4, m), p3_3, m);
    mod_sub(mod_mul(p5, p3_3, m), mod_mul(w2, f4_3, m), m)
}

pub fn eval_psi_n(n_div: u64, x: u64, a: u64, b: u64, m: u64) -> u64 {
    match n_div {
        3 => eval_psi_3(x, a, b, m),
        5 => eval_psi_5(x, a, b, m),
        7 => eval_psi_7(x, a, b, m),
        _ => panic!("unsupported N_div: {n_div}"),
    }
}

/// Natural log of Gamma(z) via Lanczos approximation (g = 7).
pub fn ln_gamma(z: f64) -> f64 {
    const COEFFS: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let z = z - 1.0;
    let mut x = COEFFS[0];
    for (i, &c) in COEFFS.iter().enumerate().skip(1) {
        x += c / (z + i as f64);
    }
    let t = z + 7.5;
    0.5 * (2.0 * std::f64::consts::PI).ln() + (z + 0.5) * t.ln() - t + x.ln()
}

/// Regularized upper incomplete gamma Q(a, x) = Gamma(a, x) / Gamma(a).
pub fn gamma_q(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    if x < a + 1.0 {
        // Series for P(a, x)
        let mut ap = a;
        let mut term = 1.0 / a;
        let mut sum = term;
        for _ in 0..500 {
            ap += 1.0;
            term *= x / ap;
            sum += term;
            if term.abs() < sum.abs() * 1e-15 {
                break;
            }
        }
        let p = sum * (-x + a * x.ln() - ln_gamma(a)).exp();
        (1.0 - p).clamp(0.0, 1.0)
    } else {
        // Modified Lentz continued fraction for Q(a, x)
        let fpmin = 1e-300;
        let mut b = x + 1.0 - a;
        let mut c = 1.0 / fpmin;
        let mut d = 1.0 / b;
        let mut h = d;
        for i in 1..=500 {
            let an = -(i as f64) * (i as f64 - a);
            b += 2.0;
            d = an * d + b;
            if d.abs() < fpmin {
                d = fpmin;
            }
            c = b + an / c;
            if c.abs() < fpmin {
                c = fpmin;
            }
            d = 1.0 / d;
            let del = d * c;
            h *= del;
            if (del - 1.0).abs() < 1e-15 {
                break;
            }
        }
        ((-x + a * x.ln() - ln_gamma(a)).exp() * h).clamp(0.0, 1.0)
    }
}

pub fn chi2_upper_tail(chi2: f64, df: usize) -> f64 {
    if df == 0 {
        return 1.0;
    }
    gamma_q(df as f64 * 0.5, chi2 * 0.5)
}

#[derive(Clone, Debug)]
pub struct Chi2Result {
    pub chi2: f64,
    pub df: usize,
    pub active_classes: usize,
    pub p_chi2: f64,
    pub p_perm: f64,
    pub n_total: usize,
    pub n_pos: usize,
}

/// Compute Pearson chi-square for `classes` (in `0..num_bins`) vs binary `labels`.
pub fn pearson_chi2(classes: &[usize], num_bins: usize, labels: &[u8]) -> (f64, usize, usize) {
    let n = classes.len();
    debug_assert_eq!(n, labels.len());
    let mut row_tot = vec![0usize; num_bins];
    let mut row_pos = vec![0usize; num_bins];
    let mut tot_pos = 0usize;
    for (&c, &y) in classes.iter().zip(labels.iter()) {
        row_tot[c] += 1;
        if y != 0 {
            row_pos[c] += 1;
            tot_pos += 1;
        }
    }
    let tot_neg = n - tot_pos;
    if tot_pos == 0 || tot_neg == 0 {
        return (0.0, 0, 0);
    }
    let n_f = n as f64;
    let p_pos = tot_pos as f64 / n_f;
    let p_neg = tot_neg as f64 / n_f;
    let mut chi2 = 0.0f64;
    let mut active = 0usize;
    for c in 0..num_bins {
        if row_tot[c] == 0 {
            continue;
        }
        active += 1;
        let r_f = row_tot[c] as f64;
        let e1 = r_f * p_pos;
        let e0 = r_f * p_neg;
        let o1 = row_pos[c] as f64;
        let o0 = (row_tot[c] - row_pos[c]) as f64;
        chi2 += (o1 - e1) * (o1 - e1) / e1 + (o0 - e0) * (o0 - e0) / e0;
    }
    let df = active.saturating_sub(1);
    (chi2, df, active)
}

pub fn chi2_with_permutation(
    classes: &[usize],
    num_bins: usize,
    labels: &[u8],
    n_perms: usize,
    rng: &mut SplitMix64,
) -> Chi2Result {
    let (chi2, df, active_classes) = pearson_chi2(classes, num_bins, labels);
    let p_chi2 = chi2_upper_tail(chi2, df);
    let n_pos = labels.iter().filter(|&&v| v != 0).count();
    let p_perm = if n_perms == 0 || df == 0 {
        1.0
    } else {
        let mut perm_labels = labels.to_vec();
        let mut ge_count = 0usize;
        for _ in 0..n_perms {
            for i in (1..perm_labels.len()).rev() {
                let j = rng.gen_range(i + 1);
                perm_labels.swap(i, j);
            }
            let (c_perm, _, _) = pearson_chi2(classes, num_bins, &perm_labels);
            if c_perm + 1e-12 >= chi2 {
                ge_count += 1;
            }
        }
        (ge_count as f64 + 1.0) / (n_perms as f64 + 1.0)
    };
    Chi2Result {
        chi2,
        df,
        active_classes,
        p_chi2,
        p_perm,
        n_total: labels.len(),
        n_pos,
    }
}

pub fn build_feature_classes(
    curve: &Curve,
    targets: &[(u64, u64)],
    n_div: u64,
    feature: &str,
) -> (Vec<usize>, usize) {
    let n_usize = n_div as usize;
    match feature {
        "coord_mod_N" => {
            let classes = targets
                .iter()
                .map(|&(x, y)| ((x % n_div) * n_div + (y % n_div)) as usize)
                .collect();
            (classes, n_usize * n_usize)
        }
        "blift_mod_N" => {
            let a_m = curve.a % n_div;
            let classes = targets
                .iter()
                .map(|&(x, y)| {
                    let xm = x % n_div;
                    let ym = y % n_div;
                    let y2 = mod_mul(ym, ym, n_div);
                    let x3 = mod_mul(mod_mul(xm, xm, n_div), xm, n_div);
                    let ax = mod_mul(a_m, xm, n_div);
                    mod_sub(y2, mod_add(x3, ax, n_div), n_div) as usize
                })
                .collect();
            (classes, n_usize)
        }
        "psi_fp_mod_N" => {
            let classes = targets
                .iter()
                .map(|&(x, _)| (eval_psi_n(n_div, x, curve.a, curve.b, curve.p) % n_div) as usize)
                .collect();
            (classes, n_usize)
        }
        "psi_legendre" => {
            let classes = targets
                .iter()
                .map(|&(x, _)| {
                    let val = eval_psi_n(n_div, x, curve.a, curve.b, curve.p);
                    match legendre(val, curve.p) {
                        -1 => 0,
                        1 => 1,
                        _ => 2,
                    }
                })
                .collect();
            (classes, 3)
        }
        "psi_z_mod_N" => {
            let classes = targets
                .iter()
                .map(|&(x, _)| eval_psi_n(n_div, x, curve.a, curve.b, n_div) as usize)
                .collect();
            (classes, n_usize)
        }
        _ => panic!("unknown feature: {feature}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn find_curve_with_divisible_order(p: u64, div: u64) -> Curve {
        for a in 1..p {
            for b in 1..p {
                if !Curve::is_nonsingular(p, a, b) {
                    continue;
                }
                let r = Curve::count_points(p, a, b);
                if r.is_multiple_of(div) {
                    return Curve { p, a, b, order: r };
                }
            }
        }
        panic!("no curve found with {div} | #E(F_{p})");
    }

    fn verify_psi_n_characterizes_torsion(p: u64, n_div: u64) {
        let curve = find_curve_with_divisible_order(p, n_div);
        let mut torsion_count = 0usize;
        let mut checked = 0usize;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(curve.a, x, p), p), curve.b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                let pt = Point::Affine(x, y);
                assert!(curve.is_on_curve(pt));
                let is_torsion = curve.mul_scalar(pt, n_div) == Point::Infinity;
                let psi_val = eval_psi_n(n_div, x, curve.a, curve.b, p);
                assert_eq!(
                    is_torsion,
                    psi_val == 0,
                    "psi_{n_div} mismatch at x={x} on E({},{})/{p}: is_torsion={is_torsion}, psi={psi_val}",
                    curve.a,
                    curve.b
                );
                if is_torsion {
                    torsion_count += 1;
                }
                checked += 1;
            }
        }
        assert!(
            torsion_count > 0,
            "expected at least one rational {n_div}-torsion point"
        );
        assert!(checked > 10);
    }

    #[test]
    fn psi_3_characterizes_3_torsion() {
        verify_psi_n_characterizes_torsion(97, 3);
        verify_psi_n_characterizes_torsion(101, 3);
    }

    #[test]
    fn psi_5_characterizes_5_torsion() {
        verify_psi_n_characterizes_torsion(97, 5);
        verify_psi_n_characterizes_torsion(101, 5);
    }

    #[test]
    fn psi_7_characterizes_7_torsion() {
        verify_psi_n_characterizes_torsion(97, 7);
        verify_psi_n_characterizes_torsion(127, 7);
    }

    #[test]
    fn s3_oracle_matches_bruteforce() {
        let p = 97u64;
        let curves = Curve::select_ordinary_prime_order(p, 3, 1);
        let curve = curves[0];
        let fb = curve.small_x_factor_base(icbrt_floor(curve.order));
        let s2 = curve.build_s2_set(&fb);

        let mut brute_s3 = HashSet::new();
        for &p1 in &fb {
            for &p2 in &fb {
                let s12 = curve.add(p1, p2);
                for &p3 in &fb {
                    brute_s3.insert(curve.add(s12, p3));
                }
            }
        }

        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let x3 = mod_mul(x2, x, p);
            let rhs = mod_add(mod_add(x3, mod_mul(curve.a, x, p), p), curve.b, p);
            if let Some(y) = mod_sqrt(rhs, p) {
                for yy in [y, (p - y) % p] {
                    let pt = Point::Affine(x, yy);
                    assert_eq!(
                        curve.is_in_s3(pt, &fb, &s2),
                        brute_s3.contains(&pt),
                        "S_3 mismatch at {pt:?}"
                    );
                }
            }
        }
    }

    #[test]
    fn gamma_q_matches_closed_forms() {
        // df = 2 => Q(1, chi2/2) = exp(-chi2/2)
        for &x in &[0.5, 2.0, 5.991_464_5, 13.815_510_6] {
            let got = chi2_upper_tail(x, 2);
            let want = (-0.5 * x).exp();
            assert!((got - want).abs() < 1e-12, "df=2 x={x}: {got} vs {want}");
        }
        // df = 4 => Q(2, chi2/2) = (1 + chi2/2) * exp(-chi2/2)
        for &x in &[1.0, 4.0, 9.487_729, 20.0] {
            let got = chi2_upper_tail(x, 4);
            let u = 0.5 * x;
            let want = (1.0 + u) * (-u).exp();
            assert!((got - want).abs() < 1e-12, "df=4 x={x}: {got} vs {want}");
        }
    }

    #[test]
    fn positive_control_triggers_strong_significance() {
        let mut rng = SplitMix64::new(42);
        let n = 4000usize;
        let classes: Vec<usize> = (0..n).map(|i| i % 9).collect();
        let labels: Vec<u8> = classes.iter().map(|&c| u8::from((c / 3) == 0)).collect();
        let res = chi2_with_permutation(&classes, 9, &labels, 100, &mut rng);
        assert!(res.chi2 > 3999.0);
        assert!(res.p_chi2 < 1e-6);
        assert!(res.p_perm <= 0.01);
    }
}
