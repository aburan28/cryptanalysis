//! Deterministic SplitMix64 PRNG, prime-order short Weierstrass elliptic curves
//! over F_p, factor-base selection, and counted batch affine point operations.

use crate::fp::{CounterField, fp_add, fp_inv, fp_mul, fp_neg, fp_sub};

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

    pub fn next_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        self.next_u64() % bound
    }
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
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: (u64, u64),
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = fp_mul(x, x, self.p);
        let x3 = fp_mul(x2, x, self.p);
        let ax = fp_mul(self.a, x, self.p);
        fp_add(fp_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine(x, y) => fp_mul(y, y, self.p) == self.rhs(x),
        }
    }

    pub fn neg_point(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, fp_neg(y, self.p)),
        }
    }

    /// Uncharged exact affine group addition (for ground-truth & curve setup).
    pub fn add_uncharged(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Tangent doubling
                    let x1_sq = fp_mul(x1, x1, self.p);
                    let num = fp_add(fp_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = fp_inv(fp_mul(2, y1, self.p), self.p);
                    let m = fp_mul(num, den, self.p);
                    let x3 = fp_sub(fp_sub(fp_mul(m, m, self.p), x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(m, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, self.p);
                    let den = fp_inv(fp_sub(x2, x1, self.p), self.p);
                    let m = fp_mul(num, den, self.p);
                    let x3 = fp_sub(fp_sub(fp_mul(m, m, self.p), x1, self.p), x2, self.p);
                    let y3 = fp_sub(fp_mul(m, fp_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul_uncharged(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_uncharged(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add_uncharged(base, base);
            }
        }
        acc
    }

    /// Counted affine group addition charging every F_p operation to `cf`.
    pub fn add_counted(&self, cf: &mut CounterField, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if cf.add(y1, y2) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = cf.mul(x1, x1);
                    let three_x1_sq = cf.mul(3 % self.p, x1_sq);
                    let num = cf.add(three_x1_sq, self.a);
                    let two_y1 = cf.add(y1, y1);
                    let den = cf.inv(two_y1);
                    let m = cf.mul(num, den);
                    let m2 = cf.mul(m, m);
                    let t = cf.sub(m2, x1);
                    let x3 = cf.sub(t, x2);
                    let dx = cf.sub(x1, x3);
                    let mdx = cf.mul(m, dx);
                    let y3 = cf.sub(mdx, y1);
                    Point::Affine(x3, y3)
                } else {
                    let num = cf.sub(y2, y1);
                    let dx = cf.sub(x2, x1);
                    let den = cf.inv(dx);
                    let m = cf.mul(num, den);
                    let m2 = cf.mul(m, m);
                    let t = cf.sub(m2, x1);
                    let x3 = cf.sub(t, x2);
                    let dx3 = cf.sub(x1, x3);
                    let mdx = cf.mul(m, dx3);
                    let y3 = cf.sub(mdx, y1);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    /// Counted simultaneous affine shifts `target + Q_j` for a slice of affine points `Q_j`,
    /// using ONE Montgomery batch inversion for all secant slopes.
    pub fn batch_shifts_counted(
        &self,
        cf: &mut CounterField,
        target: (u64, u64),
        pts: &[(u64, u64)],
    ) -> Vec<Point> {
        let (xr, yr) = target;
        let mut dxs = Vec::with_capacity(pts.len());
        for &(xj, _) in pts {
            dxs.push(cf.sub(xj, xr));
        }
        let inv_dxs = cf.batch_inv(&dxs);
        let mut out = Vec::with_capacity(pts.len());
        for (idx, &(xj, yj)) in pts.iter().enumerate() {
            if dxs[idx] != 0 {
                let dy = cf.sub(yj, yr);
                let m = cf.mul(dy, inv_dxs[idx]);
                let m2 = cf.mul(m, m);
                let t = cf.sub(m2, xr);
                let x3 = cf.sub(t, xj);
                let dx3 = cf.sub(xr, x3);
                let mdx = cf.mul(m, dx3);
                let y3 = cf.sub(mdx, yr);
                out.push(Point::Affine(x3, y3));
            } else {
                // Rare xj == xr fallback: exact counted addition (either Infinity or 2*R).
                out.push(self.add_counted(
                    cf,
                    Point::Affine(xr, yr),
                    Point::Affine(xj, yj),
                ));
            }
        }
        out
    }

    /// Counted simultaneous x-coordinate-only shifts `x(target - P_j)` and `x(target + P_j)`
    /// for `j = 0..pts.len()`, using ONE batch inversion across all distinct `x_j - x_R`.
    /// Returns `(minus_xs, plus_xs)` where `None` denotes `Point::Infinity`.
    pub fn batch_shift_abscissae_both_signs(
        &self,
        cf: &mut CounterField,
        target: (u64, u64),
        pts: &[(u64, u64)],
    ) -> (Vec<Option<u64>>, Vec<Option<u64>>) {
        let (xr, yr) = target;
        let n = pts.len();
        let mut dxs = Vec::with_capacity(n);
        for &(xj, _) in pts {
            dxs.push(cf.sub(xj, xr));
        }
        let inv_dxs = cf.batch_inv(&dxs);
        let mut minus_xs = Vec::with_capacity(n);
        let mut plus_xs = Vec::with_capacity(n);
        for (idx, &(xj, yj)) in pts.iter().enumerate() {
            if dxs[idx] != 0 {
                let inv_dx = inv_dxs[idx];
                let sum_x = cf.add(xr, xj);
                // target - P_j = (xr, yr) + (xj, -yj): slope (-yj - yr) / (xj - xr) = -(yr + yj)/dx
                let dy_minus = cf.add(yr, yj);
                let m_minus = cf.mul(dy_minus, inv_dx);
                let m2_minus = cf.mul(m_minus, m_minus);
                minus_xs.push(Some(cf.sub(m2_minus, sum_x)));

                // target + P_j = (xr, yr) + (xj, yj): slope (yj - yr) / (xj - xr)
                let dy_plus = cf.sub(yj, yr);
                let m_plus = cf.mul(dy_plus, inv_dx);
                let m2_plus = cf.mul(m_plus, m_plus);
                plus_xs.push(Some(cf.sub(m2_plus, sum_x)));
            } else {
                let neg_yj = cf.neg(yj);
                let pm = self.add_counted(cf, Point::Affine(xr, yr), Point::Affine(xj, neg_yj));
                let pp = self.add_counted(cf, Point::Affine(xr, yr), Point::Affine(xj, yj));
                minus_xs.push(match pm {
                    Point::Infinity => None,
                    Point::Affine(x, _) => Some(x),
                });
                plus_xs.push(match pp {
                    Point::Infinity => None,
                    Point::Affine(x, _) => Some(x),
                });
            }
        }
        (minus_xs, plus_xs)
    }

    /// Enumerate all rational curve abscissae (with canonical `y <= p - y`) and twist abscissae.
    pub fn classify_all_abscissae(&self) -> (Vec<(u64, u64)>, Vec<u64>) {
        let mut sqrt_table = vec![None; self.p as usize];
        for y in 0..=((self.p - 1) / 2) {
            let y2 = fp_mul(y, y, self.p);
            sqrt_table[y2 as usize] = Some(y);
        }
        let mut curve_pts = Vec::new();
        let mut twist_xs = Vec::new();
        for x in 0..self.p {
            let rhs = self.rhs(x);
            if let Some(y) = sqrt_table[rhs as usize] {
                curve_pts.push((x, y));
            } else {
                twist_xs.push(x);
            }
        }
        (curve_pts, twist_xs)
    }
}

/// Deterministic selection of two distinct ordinary non-special prime-order curves
/// over `F_p` (`A != 0`, `B != 0`, `4 A^3 + 27 B^2 != 0`, `order` prime and `!= p`).
pub fn select_prime_order_curves(p: u64, root_seed: u64, count: usize) -> Vec<Curve> {
    assert!(is_prime_u64(p) && p > 100);
    // Precompute quadratic character table over F_p in O(p) time:
    // chi[v] = number of solutions y in F_p to y^2 = v (1 if v==0, 2 if QR, 0 if QNR).
    let mut y_count = vec![0u64; p as usize];
    let mut canonical_y = vec![None; p as usize];
    y_count[0] = 1;
    canonical_y[0] = Some(0);
    for y in 1..=((p - 1) / 2) {
        let y2 = fp_mul(y, y, p) as usize;
        y_count[y2] = 2;
        canonical_y[y2] = Some(y);
    }

    let mut rng = SplitMix64::new(root_seed ^ p.wrapping_mul(0x9E37_79B9_7F4A_7C15));
    let mut out: Vec<Curve> = Vec::with_capacity(count);
    while out.len() < count {
        let a = 1 + rng.next_range(p - 1);
        let b = 1 + rng.next_range(p - 1);
        if out.iter().any(|c| c.a == a && c.b == b) {
            continue;
        }
        // Check discriminant 4*a^3 + 27*b^2 != 0 mod p.
        let a3 = fp_mul(fp_mul(a, a, p), a, p);
        let b2 = fp_mul(b, b, p);
        let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        if disc == 0 {
            continue;
        }
        // Count |E(F_p)| = 1 + sum_{x=0}^{p-1} y_count[x^3 + a*x + b].
        let mut order = 1u64;
        let mut gen = None;
        for x in 0..p {
            let x2 = fp_mul(x, x, p);
            let rhs = fp_add(fp_add(fp_mul(x2, x, p), fp_mul(a, x, p), p), b, p) as usize;
            order += y_count[rhs];
            if gen.is_none() && y_count[rhs] == 2 {
                gen = canonical_y[rhs].map(|y| (x, y));
            }
        }
        // Ordinary (`order != p`), prime order (`order > 3` and prime => zero 2-torsion).
        if order != p && order > 3 && is_prime_u64(order) {
            if let Some(generator) = gen {
                let c = Curve {
                    p,
                    a,
                    b,
                    order,
                    generator,
                };
                debug_assert_eq!(
                    c.scalar_mul_uncharged(order, Point::Affine(generator.0, generator.1)),
                    Point::Infinity
                );
                out.push(c);
            }
        }
    }
    out
}

/// Deterministically sample `b_size` distinct non-2-torsion rational points on `curve`,
/// sorted by abscissa `v_0 < v_1 < ... < v_{B-1}` with canonical `1 <= y_i <= (p-1)/2`.
pub fn select_factor_base(curve: &Curve, b_size: usize, seed: u64) -> Vec<(u64, u64)> {
    let (all_pts, _) = curve.classify_all_abscissae();
    let non_two_torsion: Vec<(u64, u64)> = all_pts.into_iter().filter(|&(_, y)| y != 0).collect();
    assert!(
        non_two_torsion.len() >= b_size,
        "curve does not have {} distinct non-2-torsion abscissae",
        b_size
    );
    let mut indices: Vec<usize> = (0..non_two_torsion.len()).collect();
    let mut rng = SplitMix64::new(seed);
    for i in 0..b_size {
        let j = i + (rng.next_range((indices.len() - i) as u64) as usize);
        indices.swap(i, j);
    }
    let mut base: Vec<(u64, u64)> = indices[..b_size]
        .iter()
        .map(|&idx| non_two_torsion[idx])
        .collect();
    base.sort_by_key(|&(x, _)| x);
    base
}

/// Deterministically sample `count` non-identity targets `R = [t]G` (`1 <= t < r`)
/// whose abscissae are distinct from one another.
pub fn select_targets(curve: &Curve, count: usize, seed: u64) -> Vec<(u64, u64)> {
    let mut rng = SplitMix64::new(seed);
    let g = Point::Affine(curve.generator.0, curve.generator.1);
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let scalar = 1 + rng.next_range(curve.order - 1);
        if let Point::Affine(x, y) = curve.scalar_mul_uncharged(scalar, g) {
            if !out.contains(&(x, y)) {
                out.push((x, y));
            }
        }
    }
    out
}
