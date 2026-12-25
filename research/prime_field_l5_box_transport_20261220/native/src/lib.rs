#![forbid(unsafe_code)]

use std::collections::HashSet;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        let threshold = u64::MAX - (u64::MAX % upper);
        loop {
            let r = self.next_u64();
            if r < threshold {
                return r % upper;
            }
        }
    }
}

#[inline]
pub fn add_mod(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn sub_mod(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

pub fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul_mod(acc, base, p);
        }
        base = mul_mod(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn inv_mod(a: u64, p: u64) -> Option<u64> {
    if a.is_multiple_of(p) {
        return None;
    }
    Some(pow_mod(a, p - 2, p))
}

pub fn legendre(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let v = pow_mod(r, (p - 1) / 2, p);
    if v == 1 {
        1
    } else {
        -1
    }
}

pub fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    let n = a % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = pow_mod(n, (p + 1) / 4, p);
        debug_assert_eq!(mul_mod(r, r, p), n);
        return Some(r);
    }
    // Tonelli-Shanks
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
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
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
    debug_assert_eq!(mul_mod(r, r, p), n);
    Some(r)
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &small in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == small {
            return true;
        }
        if n.is_multiple_of(small) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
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

pub fn icbrt_floor(n: u64) -> u64 {
    let mut x = (n as f64).cbrt().floor() as u64;
    while (u128::from(x + 1)).pow(3) <= u128::from(n) {
        x += 1;
    }
    while (u128::from(x)).pow(3) > u128::from(n) {
        x -= 1;
    }
    x
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mul_mod(x, x, self.p);
        let x3 = mul_mod(x2, x, self.p);
        let ax = mul_mod(self.a, x, self.p);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    pub fn discriminant_term(&self) -> u64 {
        // 4*a^3 + 27*b^2 mod p
        let a2 = mul_mod(self.a, self.a, self.p);
        let a3 = mul_mod(a2, self.a, self.p);
        let t1 = mul_mod(4, a3, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let t2 = mul_mod(27, b2, self.p);
        add_mod(t1, t2, self.p)
    }

    pub fn is_nonsingular(&self) -> bool {
        self.discriminant_term() != 0
    }

    pub fn j_invariant(&self) -> Option<u64> {
        let denom = self.discriminant_term();
        let inv = inv_mod(denom, self.p)?;
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let num = mul_mod(1728 % self.p, mul_mod(4, a3, self.p), self.p);
        Some(mul_mod(num, inv, self.p))
    }

    pub fn is_ordinary_non_special(&self) -> bool {
        match self.j_invariant() {
            Some(j) => j != 0 && j != (1728 % self.p),
            None => false,
        }
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => mul_mod(y, y, self.p) == self.rhs(x),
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

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Infinity;
                    }
                    // Point doubling
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, p), p), self.a, p);
                    let den = add_mod(y1, y1, p);
                    let lam = mul_mod(num, inv_mod(den, p).expect("non-zero 2y"), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, p);
                    let den = sub_mod(x2, x1, p);
                    let lam = mul_mod(num, inv_mod(den, p).expect("distinct x"), p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), x1, p), x2, p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, p), p), y1, p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    /// Exact point count `#E(F_p) = 1 + sum_{x=0}^{p-1} (1 + legendre(x^3 + ax + b, p))`.
    pub fn count_points_exact(&self) -> u64 {
        let mut total: i64 = 1;
        for x in 0..self.p {
            let l = i64::from(legendre(self.rhs(x), self.p));
            total += 1 + l;
        }
        total as u64
    }

    /// Find a non-identity point starting from x_start.
    pub fn find_point_from(&self, x_start: u64) -> Point {
        for offset in 0..self.p {
            let x = (x_start + offset) % self.p;
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod(r, self.p) {
                let y_canon = y.min(self.p - y);
                return Point::Affine(x, y_canon);
            }
        }
        Point::Infinity
    }

    /// Sample a deterministic random non-identity point with canonical y <= p/2.
    pub fn sample_random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.gen_range(self.p);
            let r = self.rhs(x);
            if let Some(y) = sqrt_mod(r, self.p) {
                if y == 0 {
                    return Point::Affine(x, 0);
                }
                let pick_neg = (rng.next_u64() & 1) == 1;
                let y_val = if pick_neg { self.p - y } else { y };
                return Point::Affine(x, y_val);
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SelectedCurve {
    pub curve: Curve,
    pub order: u64,
    pub j_invariant: u64,
}

/// Deterministically select the first ordinary prime-order curve y^2 = x^3 + a*x + b over F_p.
pub fn select_prime_order_curve(p: u64, a: u64) -> SelectedCurve {
    for b in 1..p {
        let curve = Curve { p, a, b };
        if !curve.is_nonsingular() || !curve.is_ordinary_non_special() {
            continue;
        }
        let order = curve.count_points_exact();
        if order == p || !is_prime_u64(order) {
            continue;
        }
        // Cross-check group order via scalar multiplication on a point G
        let g = curve.find_point_from(1);
        assert!(g != Point::Infinity && curve.is_on_curve(g));
        assert_eq!(curve.mul(g, order), Point::Infinity);
        assert_ne!(curve.mul(g, order - 1), Point::Infinity);
        let j = curve.j_invariant().expect("nonsingular");
        return SelectedCurve {
            curve,
            order,
            j_invariant: j,
        };
    }
    panic!("no ordinary prime-order curve found for p={p}, a={a}");
}

/// Build the small-x factor base V = { P in E(F_p) : 0 <= x(P) < w1 } (both +-y).
pub fn build_factor_base(curve: &Curve, w1: u64) -> Vec<Point> {
    let mut v = Vec::new();
    for x in 0..w1 {
        let r = curve.rhs(x);
        if let Some(y) = sqrt_mod(r, curve.p) {
            if y == 0 {
                v.push(Point::Affine(x, 0));
            } else {
                let y_lo = y.min(curve.p - y);
                let y_hi = curve.p - y_lo;
                v.push(Point::Affine(x, y_lo));
                v.push(Point::Affine(x, y_hi));
            }
        }
    }
    v
}

/// Compute sorted unique affine x-coordinates of V + S.
pub fn translated_abscissae(curve: &Curve, v: &[Point], s: Point) -> Vec<u64> {
    let mut xs = Vec::with_capacity(v.len());
    for &pt in v {
        if let Point::Affine(x, _) = curve.add(pt, s) {
            xs.push(x);
        }
    }
    xs.sort_unstable();
    xs.dedup();
    xs
}

/// Exact minimum number of cyclic intervals of width `width` (covering `width` consecutive
/// residues `[a, a + width - 1] mod p`) needed to cover all points in `sorted_unique_xs`.
pub fn exact_cyclic_cover(sorted_unique_xs: &[u64], p: u64, width: u64) -> usize {
    let m = sorted_unique_xs.len();
    if m == 0 {
        return 0;
    }
    if width >= p || m == 1 {
        return 1;
    }
    let mut best = m;
    for start in 0..m {
        let mut count = 0usize;
        let mut covered = 0usize;
        while covered < m {
            count += 1;
            if count >= best {
                break;
            }
            let origin = sorted_unique_xs[(start + covered) % m];
            covered += 1;
            while covered < m {
                let cur = sorted_unique_xs[(start + covered) % m];
                let dist = if cur >= origin {
                    cur - origin
                } else {
                    p - (origin - cur)
                };
                if dist < width {
                    covered += 1;
                } else {
                    break;
                }
            }
        }
        if count < best {
            best = count;
        }
    }
    best
}

/// Gap-based cover: number of cyclic gaps `>= width` (at least 1 for nonempty X).
pub fn gap_cover(sorted_unique_xs: &[u64], p: u64, width: u64) -> usize {
    let m = sorted_unique_xs.len();
    if m == 0 {
        return 0;
    }
    if m == 1 || width >= p {
        return 1;
    }
    let mut gaps = 0usize;
    for i in 0..m {
        let cur = sorted_unique_xs[i];
        let nxt = sorted_unique_xs[(i + 1) % m];
        let dist = if nxt >= cur {
            nxt - cur
        } else {
            p - (cur - nxt)
        };
        if dist >= width {
            gaps += 1;
        }
    }
    gaps.max(1)
}

/// Sample `size` distinct residues uniformly without replacement from `Z/pZ`.
pub fn sample_random_subset(p: u64, size: usize, rng: &mut SplitMix64) -> Vec<u64> {
    let mut set = HashSet::with_capacity(size * 2);
    while set.len() < size {
        set.insert(rng.gen_range(p));
    }
    let mut xs: Vec<u64> = set.into_iter().collect();
    xs.sort_unstable();
    xs
}

#[derive(Clone, Debug)]
pub struct CoverMetrics {
    pub unique_x_count: usize,
    pub cov1: usize,
    pub cov2: usize,
    pub cov_gap: usize,
    pub c1: f64,
    pub c2: f64,
    pub c_gap: f64,
}

pub fn evaluate_xs(xs: &[u64], b_size: usize, p: u64, w1: u64, w2: u64) -> CoverMetrics {
    let cov1 = exact_cyclic_cover(xs, p, w1);
    let cov2 = exact_cyclic_cover(xs, p, w2);
    let cov_gap = gap_cover(xs, p, w1);
    let bf = b_size as f64;
    CoverMetrics {
        unique_x_count: xs.len(),
        cov1,
        cov2,
        cov_gap,
        c1: (cov1 as f64) / bf,
        c2: (cov2 as f64) / bf,
        c_gap: (cov_gap as f64) / bf,
    }
}

#[derive(Clone, Debug)]
pub struct ArmSummary {
    pub count: usize,
    pub min_c1: f64,
    pub median_c1: f64,
    pub mean_c1: f64,
    pub max_c1: f64,
    pub min_c2: f64,
    pub median_c2: f64,
    pub min_c_gap: f64,
    pub median_c_gap: f64,
    pub min_s: Option<(u64, u64)>,
}

pub fn summarize_arm(samples: &[(Option<Point>, CoverMetrics)]) -> ArmSummary {
    let n = samples.len();
    assert!(n > 0);
    let mut c1s: Vec<f64> = samples.iter().map(|(_, m)| m.c1).collect();
    let mut c2s: Vec<f64> = samples.iter().map(|(_, m)| m.c2).collect();
    let mut cgs: Vec<f64> = samples.iter().map(|(_, m)| m.c_gap).collect();

    let mut min_idx = 0usize;
    for i in 1..n {
        if samples[i].1.c1 < samples[min_idx].1.c1 {
            min_idx = i;
        }
    }
    let min_s = match samples[min_idx].0 {
        Some(Point::Affine(x, y)) => Some((x, y)),
        _ => None,
    };

    let mean_c1 = c1s.iter().sum::<f64>() / (n as f64);
    c1s.sort_by(|a, b| a.total_cmp(b));
    c2s.sort_by(|a, b| a.total_cmp(b));
    cgs.sort_by(|a, b| a.total_cmp(b));

    let median = |v: &[f64]| -> f64 {
        let len = v.len();
        if len % 2 == 1 {
            v[len / 2]
        } else {
            0.5 * (v[len / 2 - 1] + v[len / 2])
        }
    };

    ArmSummary {
        count: n,
        min_c1: c1s[0],
        median_c1: median(&c1s),
        mean_c1,
        max_c1: c1s[n - 1],
        min_c2: c2s[0],
        median_c2: median(&c2s),
        min_c_gap: cgs[0],
        median_c_gap: median(&cgs),
        min_s,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sqrt_and_primality() {
        for &p in &[101u64, 1009, 100003, 131071, 199999] {
            assert!(is_prime_u64(p));
            for x in 0..50 {
                let sq = mul_mod(x, x, p);
                let r = sqrt_mod(sq, p).expect("square must have root");
                assert_eq!(mul_mod(r, r, p), sq);
            }
        }
        assert!(!is_prime_u64(1));
        assert!(!is_prime_u64(100001));
        assert!(!is_prime_u64(561)); // Carmichael number
    }

    #[test]
    fn test_group_law_and_sign_flip_identity() {
        let sel = select_prime_order_curve(1009, 3);
        let c = sel.curve;
        let w1 = icbrt_floor(c.p);
        let v = build_factor_base(&c, w1);
        assert!(!v.is_empty());
        let s = c.find_point_from(100);
        let Point::Affine(xs, ys) = s else {
            panic!("expected affine S");
        };
        for &pt in &v {
            assert!(c.is_on_curve(pt));
            let Point::Affine(xp, yp) = pt else {
                continue;
            };
            if xp == xs {
                continue;
            }
            let p_plus_s = c.add(pt, s);
            let neg_p_plus_s = c.add(c.neg(pt), s);
            assert!(c.is_on_curve(p_plus_s));
            assert!(c.is_on_curve(neg_p_plus_s));
            // Verify associativity with doubling
            let lhs = c.add(c.add(pt, s), s);
            let rhs = c.add(pt, c.add(s, s));
            assert_eq!(lhs, rhs);
            // Verify exact sign-flip rational identity from BoxTransport.lean
            if let (Point::Affine(x1, _), Point::Affine(x2, _)) = (p_plus_s, neg_p_plus_s) {
                let dx = sub_mod(xp, xs, c.p);
                let dx2 = mul_mod(dx, dx, c.p);
                let lhs_id = mul_mod(add_mod(x1, x2, c.p), dx2, c.p);
                let term = add_mod(
                    mul_mod(
                        add_mod(xp, xs, c.p),
                        add_mod(mul_mod(xp, xs, c.p), c.a, c.p),
                        c.p,
                    ),
                    mul_mod(2, c.b, c.p),
                    c.p,
                );
                let rhs_id = mul_mod(2, term, c.p);
                assert_eq!(lhs_id, rhs_id);
                // Also verify abscissa formula for P + S
                let dy = sub_mod(yp, ys, c.p);
                let dy2 = mul_mod(dy, dy, c.p);
                let x1_lhs = mul_mod(x1, dx2, c.p);
                let x1_rhs = sub_mod(dy2, mul_mod(add_mod(xp, xs, c.p), dx2, c.p), c.p);
                assert_eq!(x1_lhs, x1_rhs);
            }
        }
    }

    #[test]
    fn test_cyclic_cover_wraparound_and_identity() {
        // Wrap-around case: {0, 1, 98, 99} mod 100 with width 5 -> covered by [98, 2] in 1 interval!
        let xs = vec![0, 1, 98, 99];
        assert_eq!(exact_cyclic_cover(&xs, 100, 5), 1);
        assert_eq!(gap_cover(&xs, 100, 5), 1);

        // Two separated clusters: {0, 2, 50, 52} mod 100 with width 5 -> 2 intervals
        let xs2 = vec![0, 2, 50, 52];
        assert_eq!(exact_cyclic_cover(&xs2, 100, 5), 2);
        assert_eq!(gap_cover(&xs2, 100, 5), 2);

        // Chain of gaps < width that spans > width: {0, 3, 6, 9} mod 100 with width 5
        // gap_cover sees 1 gap >= 5 (from 9 to 0 = 91), so 1 component;
        // exact_cyclic_cover needs 2 intervals ([0,4] covers {0,3}, [6,10] covers {6,9})
        let xs3 = vec![0, 3, 6, 9];
        assert_eq!(exact_cyclic_cover(&xs3, 100, 5), 2);
        assert_eq!(gap_cover(&xs3, 100, 5), 1);
    }

    #[test]
    fn test_negation_symmetry_and_identity_control() {
        let sel = select_prime_order_curve(1009, 3);
        let c = sel.curve;
        let w1 = icbrt_floor(c.p);
        let v = build_factor_base(&c, w1);
        let x_id = translated_abscissae(&c, &v, Point::Infinity);
        assert_eq!(exact_cyclic_cover(&x_id, c.p, w1), 1);
        let s = c.find_point_from(200);
        let xs_pos = translated_abscissae(&c, &v, s);
        let xs_neg = translated_abscissae(&c, &v, c.neg(s));
        assert_eq!(xs_pos, xs_neg);
    }
}
