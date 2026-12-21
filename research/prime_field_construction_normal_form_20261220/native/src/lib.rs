#![forbid(unsafe_code)]

//! Standalone zero-dependency arithmetic, PGL_2(F_p) canonical normal form,
//! factor-base constructions, and exact arity-3 decomposition yield for CONSTR-NF.

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct CostCounters {
    pub group_adds: u64,
    pub field_muls: u64,
    pub field_invs: u64,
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
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        debug_assert!(bound > 0);
        let threshold = bound.wrapping_neg() % bound;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return r % bound;
            }
        }
    }
}

#[inline]
pub fn mod_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub fn mod_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
pub fn mod_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

pub fn mod_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mod_mul(acc, base, p);
        }
        base = mod_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn mod_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "mod_inv of zero");
    mod_pow(a, p - 2, p)
}

/// Precompute modular inverses for all `1..p` in O(p) time.
pub fn build_inv_table(p: u64) -> Vec<u64> {
    let n = p as usize;
    let mut inv = vec![0u64; n];
    inv[1] = 1;
    for i in 2..n {
        let iu = i as u64;
        inv[i] = p - mod_mul(p / iu, inv[(p % iu) as usize], p);
    }
    inv
}

pub fn legendre(a: u64, p: u64) -> i32 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = mod_pow(r, (p - 1) / 2, p);
    if e == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks square root mod odd prime p. Returns canonical `y <= p - y`.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        let r = mod_pow(n, (p + 1) / 4, p);
        return Some(r.min(p - r));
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
    Some(r.min(p - r))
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

pub fn primitive_root(p: u64) -> u64 {
    let mut factors = Vec::new();
    let mut phi = p - 1;
    let mut d = 2u64;
    while d * d <= phi {
        if phi.is_multiple_of(d) {
            factors.push(d);
            while phi.is_multiple_of(d) {
                phi /= d;
            }
        }
        d += 1;
    }
    if phi > 1 {
        factors.push(phi);
    }
    'outer: for g in 2..p {
        for &f in &factors {
            if mod_pow(g, (p - 1) / f, p) == 1 {
                continue 'outer;
            }
        }
        return g;
    }
    unreachable!("prime p always has a primitive root");
}

impl Curve {
    pub fn rhs(&self, x: u64) -> u64 {
        let x2 = mod_mul(x, x, self.p);
        let x3 = mod_mul(x2, x, self.p);
        let ax = mod_mul(self.a, x, self.p);
        mod_add(mod_add(x3, ax, self.p), self.b, self.p)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                x < self.p && y < self.p && mod_mul(y, y, self.p) == self.rhs(x)
            }
        }
    }

    pub fn disc_poly(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        mod_add(mod_mul(4, a3, self.p), mod_mul(27, b2, self.p), self.p)
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4, a3, self.p), self.p);
        let den = self.disc_poly();
        mod_mul(num, mod_inv(den, self.p), self.p)
    }

    pub fn scale(&self, u: u64) -> Curve {
        let u2 = mod_mul(u, u, self.p);
        let u4 = mod_mul(u2, u2, self.p);
        let u6 = mod_mul(u4, u2, self.p);
        Curve {
            p: self.p,
            a: mod_mul(u4, self.a, self.p),
            b: mod_mul(u6, self.b, self.p),
            order: self.order,
        }
    }

    pub fn scale_point(&self, pt: Point, u: u64) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                let u2 = mod_mul(u, u, self.p);
                let u3 = mod_mul(u2, u, self.p);
                Point::Aff(mod_mul(u2, x, self.p), mod_mul(u3, y, self.p))
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    Point::Aff(x, 0)
                } else {
                    Point::Aff(x, self.p - y)
                }
            }
        }
    }

    #[inline]
    pub fn add_with_inv(
        &self,
        p1: Point,
        p2: Point,
        inv_table: &[u64],
        costs: &mut CostCounters,
    ) -> Point {
        costs.group_adds += 1;
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Doubling: lambda = (3 x1^2 + a) / (2 y1)
                    let x1_sq = mod_mul(x1, x1, self.p);
                    let num = mod_add(mod_mul(3, x1_sq, self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let inv_den = inv_table[den as usize];
                    let lam = mod_mul(num, inv_den, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    costs.field_muls += 5;
                    costs.field_invs += 1;
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv_den = inv_table[den as usize];
                    let lam = mod_mul(num, inv_den, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    costs.field_muls += 3;
                    costs.field_invs += 1;
                    Point::Aff(x3, y3)
                }
            }
        }
    }
}

pub fn count_curve_order(p: u64, a: u64, b: u64) -> u64 {
    let mut n = 1u64;
    let tmp = Curve { p, a, b, order: 0 };
    for x in 0..p {
        let r = tmp.rhs(x);
        let l = legendre(r, p);
        n += (1 + l) as u64;
    }
    n
}

/// Select smallest `b >= 1` for `y^2 = x^3 + 3x + b` over `F_p` with prime order `n != p`, `j != 0, 1728`.
pub fn select_canonical_curve(p: u64) -> Curve {
    let a = 3u64;
    for b in 1..p {
        let tmp = Curve { p, a, b, order: 0 };
        if tmp.disc_poly() == 0 {
            continue;
        }
        let j = tmp.j_invariant();
        if j == 0 || j == 1728 % p {
            continue;
        }
        let n = count_curve_order(p, a, b);
        if n != p && is_prime_u64(n) {
            return Curve { p, a, b, order: n };
        }
    }
    panic!("no ordinary prime-order curve found for p={p}");
}

/// Evaluate Dickson/Chebyshev polynomial T_d(x) mod p: T_0 = 2, T_1 = x, T_{k+1} = x T_k - T_{k-1}.
pub fn dickson_t_eval(d: usize, x: u64, p: u64) -> u64 {
    if d == 0 {
        return 2 % p;
    }
    if d == 1 {
        return x % p;
    }
    let mut t_prev = 2 % p;
    let mut t_curr = x % p;
    for _ in 1..d {
        let next = mod_sub(mod_mul(x, t_curr, p), t_prev, p);
        t_prev = t_curr;
        t_curr = next;
    }
    t_curr
}

/// Exact canonical PGL_2(F_p) normal form of a subset `S subset F_p` of size `m >= 4`.
/// Returns `(canonical_sorted_vec, aut_group_order)`.
/// In the canonical image, `p` denotes the point at infinity `inf`.
pub fn normal_form_pgl2(p: u64, set: &[u64], inv_table: &[u64]) -> (Vec<u64>, usize) {
    let m = set.len();
    assert!(m >= 4, "PGL_2 normal form requires |S| >= 4");
    let mut best: Option<Vec<u64>> = None;
    let mut aut_count = 0usize;
    let mut ratio_buf = vec![0u64; m];
    let mut img_buf = vec![0u64; m];

    for i_inf in 0..m {
        let x_inf = set[i_inf];
        for i_zero in 0..m {
            if i_zero == i_inf {
                continue;
            }
            let x_0 = set[i_zero];
            // Precompute c(x) = (x - x_0) / (x - x_inf) for all x != x_inf.
            for k in 0..m {
                if k == i_inf {
                    ratio_buf[k] = p; // sentinel for inf
                } else if k == i_zero {
                    ratio_buf[k] = 0;
                } else {
                    let num = mod_sub(set[k], x_0, p);
                    let den = mod_sub(set[k], x_inf, p);
                    ratio_buf[k] = mod_mul(num, inv_table[den as usize], p);
                }
            }
            for i_one in 0..m {
                if i_one == i_inf || i_one == i_zero {
                    continue;
                }
                let scale = inv_table[ratio_buf[i_one] as usize];
                for k in 0..m {
                    if k == i_inf {
                        img_buf[k] = p;
                    } else if k == i_zero {
                        img_buf[k] = 0;
                    } else if k == i_one {
                        img_buf[k] = 1;
                    } else {
                        img_buf[k] = mod_mul(ratio_buf[k], scale, p);
                    }
                }
                img_buf.sort_unstable();
                match &best {
                    None => {
                        best = Some(img_buf.clone());
                        aut_count = 1;
                    }
                    Some(b) => match img_buf.cmp(b) {
                        std::cmp::Ordering::Less => {
                            best = Some(img_buf.clone());
                            aut_count = 1;
                        }
                        std::cmp::Ordering::Equal => {
                            aut_count += 1;
                        }
                        std::cmp::Ordering::Greater => {}
                    },
                }
            }
        }
    }
    (best.unwrap(), aut_count)
}

/// FNV-1a 64-bit hash of a canonical normal-form vector for compact display.
pub fn nf_fingerprint(nf: &[u64]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64;
    for &v in nf {
        for byte in v.to_le_bytes() {
            h ^= byte as u64;
            h = h.wrapping_mul(0x0000_0100_0000_01b3);
        }
    }
    h
}

pub fn build_interval(m: usize) -> Vec<u64> {
    (0..m as u64).collect()
}

pub fn build_shifted_interval(p: u64, m: usize, shift: u64) -> Vec<u64> {
    (0..m as u64).map(|i| mod_add(shift, i, p)).collect()
}

pub fn build_kummer(p: u64, m: usize) -> Vec<u64> {
    assert!((p - 1).is_multiple_of(m as u64), "M must divide p - 1");
    let g = primitive_root(p);
    let w = mod_pow(g, (p - 1) / m as u64, p);
    let mut out = Vec::with_capacity(m);
    let mut cur = 1u64;
    for _ in 0..m {
        out.push(cur);
        cur = mod_mul(cur, w, p);
    }
    out.sort_unstable();
    out.dedup();
    assert_eq!(out.len(), m);
    out
}

pub fn build_kummer_coset(p: u64, kummer: &[u64], c: u64) -> Vec<u64> {
    assert!(!c.is_multiple_of(p));
    let mut out: Vec<u64> = kummer.iter().map(|&u| mod_mul(c, u, p)).collect();
    out.sort_unstable();
    out
}

pub fn build_mobius_kummer(
    p: u64,
    kummer: &[u64],
    rng: &mut SplitMix64,
    inv_table: &[u64],
) -> (Vec<u64>, [u64; 4]) {
    loop {
        let a = rng.gen_range(p);
        let b = rng.gen_range(p);
        let c = 1 + rng.gen_range(p - 1); // nonzero c for genuine fractional linear map
        let d = rng.gen_range(p);
        let det = mod_sub(mod_mul(a, d, p), mod_mul(b, c, p), p);
        if det == 0 {
            continue;
        }
        let mut ok = true;
        let mut out = Vec::with_capacity(kummer.len());
        for &u in kummer {
            let den = mod_add(mod_mul(c, u, p), d, p);
            if den == 0 {
                ok = false;
                break;
            }
            let num = mod_add(mod_mul(a, u, p), b, p);
            out.push(mod_mul(num, inv_table[den as usize], p));
        }
        if ok {
            out.sort_unstable();
            out.dedup();
            if out.len() == kummer.len() {
                return (out, [a, b, c, d]);
            }
        }
    }
}

/// Degree-M Dickson zero-locus `{ u + u^-1 : u^{2M} = -1 }`, exact cardinality M.
pub fn build_dickson(p: u64, m: usize, inv_table: &[u64]) -> Vec<u64> {
    let four_m = 4 * m as u64;
    assert!((p - 1).is_multiple_of(four_m), "4M must divide p - 1");
    let g = primitive_root(p);
    let zeta = mod_pow(g, (p - 1) / four_m, p);
    let zeta2 = mod_mul(zeta, zeta, p);
    let mut out = Vec::with_capacity(m);
    let mut u = zeta;
    for _ in 0..(2 * m) {
        let x = mod_add(u, inv_table[u as usize], p);
        out.push(x);
        u = mod_mul(u, zeta2, p);
    }
    out.sort_unstable();
    out.dedup();
    assert_eq!(out.len(), m);
    out
}

pub fn build_random_x_set(p: u64, m: usize, rng: &mut SplitMix64) -> Vec<u64> {
    let mut used = vec![false; p as usize];
    let mut out = Vec::with_capacity(m);
    while out.len() < m {
        let x = rng.gen_range(p);
        if !used[x as usize] {
            used[x as usize] = true;
            out.push(x);
        }
    }
    out.sort_unstable();
    out
}

pub fn on_curve_x_coords(curve: &Curve, xs: &[u64]) -> Vec<u64> {
    let mut out = Vec::new();
    for &x in xs {
        let rhs = curve.rhs(x);
        if rhs != 0 && legendre(rhs, curve.p) == 1 {
            out.push(x);
        }
    }
    out.sort_unstable();
    out.dedup();
    out
}

pub fn lift_negation_closed(curve: &Curve, on_curve_xs: &[u64], target_b: usize) -> Vec<Point> {
    assert!(
        on_curve_xs.len() >= target_b,
        "insufficient on-curve x-coords: {} < {}",
        on_curve_xs.len(),
        target_b
    );
    let mut pts = Vec::with_capacity(2 * target_b);
    for &x in &on_curve_xs[..target_b] {
        let y = mod_sqrt(curve.rhs(x), curve.p).expect("x must be on curve");
        assert!(y != 0);
        let p_pos = Point::Aff(x, y);
        let p_neg = Point::Aff(x, curve.p - y);
        debug_assert!(curve.is_on_curve(p_pos) && curve.is_on_curve(p_neg));
        pts.push(p_pos);
        pts.push(p_neg);
    }
    pts
}

/// One-sided split-graph factor base `{(x, y) : 1 <= y <= (p-1)/2}` of exact point count `2 * target_b`.
pub fn build_split_graph_fb(curve: &Curve, target_b: usize, x_start: u64) -> Vec<Point> {
    let needed = 2 * target_b;
    let mut pts = Vec::with_capacity(needed);
    let mut x = x_start % curve.p;
    for _ in 0..curve.p {
        let rhs = curve.rhs(x);
        if rhs != 0 {
            if let Some(y) = mod_sqrt(rhs, curve.p) {
                pts.push(Point::Aff(x, y)); // mod_sqrt returns y <= (p-1)/2
                if pts.len() == needed {
                    break;
                }
            }
        }
        x = mod_add(x, 1, curve.p);
    }
    assert_eq!(pts.len(), needed);
    pts
}

pub fn build_random_on_curve_fb(
    curve: &Curve,
    target_b: usize,
    rng: &mut SplitMix64,
) -> Vec<Point> {
    let mut used = vec![false; curve.p as usize];
    let mut xs = Vec::with_capacity(target_b);
    while xs.len() < target_b {
        let x = rng.gen_range(curve.p);
        if used[x as usize] {
            continue;
        }
        let rhs = curve.rhs(x);
        if rhs != 0 && legendre(rhs, curve.p) == 1 {
            used[x as usize] = true;
            xs.push(x);
        }
    }
    xs.sort_unstable();
    lift_negation_closed(curve, &xs, target_b)
}

#[derive(Clone, Debug)]
pub struct YieldResult {
    pub covered_count: u64,
    pub group_order: u64,
    pub yield_3: f64,
    pub yield_ppm: u64,
    pub non_cancelling_triples: u64,
    pub costs: CostCounters,
    pub integrity_violations: u64,
}

/// Exact exhaustive arity-3 decomposition yield over all unordered non-cancelling triples.
pub fn compute_arity3_yield(
    curve: &Curve,
    fb_points: &[Point],
    inv_table: &[u64],
) -> YieldResult {
    let k = fb_points.len();
    let mut integrity_violations = 0u64;
    for &pt in fb_points {
        if !curve.is_on_curve(pt) {
            integrity_violations += 1;
        }
    }

    let mut costs = CostCounters::default();
    let p_usize = curve.p as usize;
    let inf_idx = 2 * p_usize;
    let mut seen = vec![false; inf_idx + 1];
    let mut covered_count = 0u64;
    let mut non_cancelling_triples = 0u64;

    let half_p = (curve.p - 1) / 2;
    for i in 0..k {
        let pi = fb_points[i];
        let (xi, yi) = match pi {
            Point::Aff(x, y) => (x, y),
            Point::Inf => continue,
        };
        for j in i..k {
            let pj = fb_points[j];
            let (xj, yj) = match pj {
                Point::Aff(x, y) => (x, y),
                Point::Inf => continue,
            };
            if xi == xj && mod_add(yi, yj, curve.p) == 0 {
                continue; // P_i + P_j = O
            }
            let sum_ij = curve.add_with_inv(pi, pj, inv_table, &mut costs);
            for &pk in &fb_points[j..k] {
                let (xk, yk) = match pk {
                    Point::Aff(x, y) => (x, y),
                    Point::Inf => continue,
                };
                if (xi == xk && mod_add(yi, yk, curve.p) == 0)
                    || (xj == xk && mod_add(yj, yk, curve.p) == 0)
                {
                    continue; // P_i + P_k = O or P_j + P_k = O
                }
                non_cancelling_triples += 1;
                let sum_ijk = curve.add_with_inv(sum_ij, pk, inv_table, &mut costs);
                let idx = match sum_ijk {
                    Point::Inf => inf_idx,
                    Point::Aff(x, y) => {
                        let sign_bit = usize::from(y > half_p);
                        2 * (x as usize) + sign_bit
                    }
                };
                if !seen[idx] {
                    seen[idx] = true;
                    covered_count += 1;
                    if !curve.is_on_curve(sum_ijk) {
                        integrity_violations += 1;
                    }
                }
            }
        }
    }

    let yield_3 = covered_count as f64 / curve.order as f64;
    let yield_ppm = ((covered_count as u128 * 1_000_000) / curve.order as u128) as u64;
    YieldResult {
        covered_count,
        group_order: curve.order,
        yield_3,
        yield_ppm,
        non_cancelling_triples,
        costs,
        integrity_violations,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn canonical_curves_are_prime_order_and_ordinary() {
        for p in [12289u64, 65537u64] {
            let c = select_canonical_curve(p);
            assert!(is_prime_u64(c.order));
            assert_ne!(c.order, p);
            assert_ne!(c.j_invariant(), 0);
            assert_ne!(c.j_invariant(), 1728 % p);
        }
    }

    #[test]
    fn dickson_elements_are_exact_roots_of_t_m() {
        for (p, m) in [(12289u64, 48usize), (65537u64, 64usize)] {
            let inv = build_inv_table(p);
            let d = build_dickson(p, m, &inv);
            assert_eq!(d.len(), m);
            for &x in &d {
                assert_eq!(dickson_t_eval(m, x, p), 0, "T_{m}({x}) != 0 mod {p}");
            }
        }
    }

    #[test]
    fn pgl2_normal_form_collapses_kummer_coset_mobius_and_separates_dickson_interval() {
        let p = 12289u64;
        let m = 16usize;
        let inv = build_inv_table(p);
        let mut rng = SplitMix64::new(42);

        let interval = build_interval(m);
        let shifted = build_shifted_interval(p, m, 777);
        let kummer = build_kummer(p, m);
        let coset = build_kummer_coset(p, &kummer, 1234);
        let (mobius, _) = build_mobius_kummer(p, &kummer, &mut rng, &inv);
        let dickson = build_dickson(p, m, &inv);

        let (nf_int, aut_int) = normal_form_pgl2(p, &interval, &inv);
        let (nf_sh, aut_sh) = normal_form_pgl2(p, &shifted, &inv);
        let (nf_k, aut_k) = normal_form_pgl2(p, &kummer, &inv);
        let (nf_c, aut_c) = normal_form_pgl2(p, &coset, &inv);
        let (nf_m, aut_m) = normal_form_pgl2(p, &mobius, &inv);
        let (nf_d, _aut_d) = normal_form_pgl2(p, &dickson, &inv);

        assert_eq!(nf_int, nf_sh);
        assert_eq!(aut_int, aut_sh);
        assert_eq!(nf_k, nf_c);
        assert_eq!(nf_k, nf_m);
        assert_eq!(aut_k, 2 * m);
        assert_eq!(aut_c, 2 * m);
        assert_eq!(aut_m, 2 * m);
        assert_ne!(nf_int, nf_k);
        assert_ne!(nf_int, nf_d);
        assert_ne!(nf_k, nf_d);
    }

    #[test]
    fn curve_scaling_preserves_j_normal_form_and_arity3_yield() {
        let p = 12289u64;
        let inv = build_inv_table(p);
        let curve = select_canonical_curve(p);
        let u = 17u64;
        let scaled = curve.scale(u);
        assert_eq!(curve.j_invariant(), scaled.j_invariant());

        let kummer = build_kummer(p, 48);
        let u2 = mod_mul(u, u, p);
        let kummer_scaled: Vec<u64> = kummer.iter().map(|&x| mod_mul(u2, x, p)).collect();
        let (nf1, a1) = normal_form_pgl2(p, &kummer, &inv);
        let (nf2, a2) = normal_form_pgl2(p, &kummer_scaled, &inv);
        assert_eq!(nf1, nf2);
        assert_eq!(a1, a2);

        let on_x = on_curve_x_coords(&curve, &kummer);
        let fb = lift_negation_closed(&curve, &on_x, 12);
        let fb_scaled: Vec<Point> = fb.iter().map(|&pt| curve.scale_point(pt, u)).collect();
        let y1 = compute_arity3_yield(&curve, &fb, &inv);
        let y2 = compute_arity3_yield(&scaled, &fb_scaled, &inv);
        assert_eq!(y1.covered_count, y2.covered_count);
        assert_eq!(y1.non_cancelling_triples, y2.non_cancelling_triples);
        assert_eq!(y1.integrity_violations, 0);
        assert_eq!(y2.integrity_violations, 0);
    }
}
