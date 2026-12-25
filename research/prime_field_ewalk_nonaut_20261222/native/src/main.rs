#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::time::Instant;

#[derive(Clone, Copy, Debug, Default)]
struct FpOps {
    adds: u64,
    muls: u64,
    sqrs: u64,
    invs: u64,
}

impl FpOps {
    #[inline]
    fn total(self) -> u64 {
        self.adds + self.muls + self.sqrs + self.invs
    }

    #[inline]
    fn add_assign(&mut self, other: FpOps) {
        self.adds += other.adds;
        self.muls += other.muls;
        self.sqrs += other.sqrs;
        self.invs += other.invs;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Rng(u64);

impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_add(0x9E37_79B9_7F4A_7C15))
    }

    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

#[inline]
fn fp_add(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.adds += 1;
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn fp_sub(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.adds += 1;
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn fp_neg(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.adds += 1;
    if a == 0 { 0 } else { p - a }
}

#[inline]
fn fp_mul(a: u64, b: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.muls += 1;
    ((a as u128 * b as u128) % (p as u128)) as u64
}

#[inline]
fn fp_sqr(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.sqrs += 1;
    ((a as u128 * a as u128) % (p as u128)) as u64
}

fn fp_inv_raw(a: u64, p: u64) -> u64 {
    debug_assert!(a != 0);
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = p as i128;
    let mut newr: i128 = a as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    debug_assert_eq!(r, 1);
    if t < 0 { t += p as i128; }
    t as u64
}

#[inline]
fn fp_inv(a: u64, p: u64, ops: &mut FpOps) -> u64 {
    ops.invs += 1;
    fp_inv_raw(a, p)
}

fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc: u64 = 1 % m;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = ((acc as u128 * base as u128) % (m as u128)) as u64;
        }
        base = ((base as u128 * base as u128) % (m as u128)) as u64;
        exp >>= 1;
    }
    acc
}

fn legendre(a: u64, p: u64) -> i64 {
    let v = a % p;
    if v == 0 {
        return 0;
    }
    let r = mod_pow(v, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

fn factor_distinct(mut n: u64) -> Vec<u64> {
    let mut out = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += if d == 2 { 1 } else { 2 };
    }
    if n > 1 {
        out.push(n);
    }
    out
}

fn primitive_root(q: u64) -> u64 {
    let pf = factor_distinct(q - 1);
    for g in 2..q {
        if pf.iter().all(|&f| mod_pow(g, (q - 1) / f, q) != 1) {
            return g;
        }
    }
    panic!("no primitive root mod {q}");
}

fn find_cube_root_of_unity(p: u64) -> u64 {
    assert_eq!(p % 3, 1);
    let g = primitive_root(p);
    let beta = mod_pow(g, (p - 1) / 3, p);
    assert!(beta != 1);
    assert_eq!(mod_pow(beta, 3, p), 1);
    beta
}

fn subgroup_of_order(r: u64, h: u64) -> Vec<u64> {
    assert!((r - 1).is_multiple_of(h), "h={h} does not divide r-1={}", r - 1);
    let g = primitive_root(r);
    let gen = mod_pow(g, (r - 1) / h, r);
    let mut elems = Vec::with_capacity(h as usize);
    let mut cur = 1u64;
    for _ in 0..h {
        elems.push(cur);
        cur = ((cur as u128 * gen as u128) % (r as u128)) as u64;
    }
    assert_eq!(cur, 1);
    elems.sort_unstable();
    elems.dedup();
    assert_eq!(elems.len(), h as usize);
    elems
}

/// Reduced representatives of H / {±1} when -1 in H, else all of H \ {1}.
fn subgroup_x_reps(h_elems: &[u64], r: u64) -> (Vec<u64>, bool) {
    let has_neg_one = h_elems.contains(&(r - 1));
    if has_neg_one {
        let mut reps = Vec::new();
        for &e in h_elems {
            if e == 1 || e == r - 1 {
                continue;
            }
            let neg = r - e;
            if e < neg {
                reps.push(e);
            }
        }
        (reps, true)
    } else {
        let reps: Vec<u64> = h_elems.iter().copied().filter(|&e| e != 1).collect();
        (reps, false)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    subgroup_order: u64,
}

impl Curve {
    fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let p = self.p as u128;
                let lhs = (y as u128 * y as u128) % p;
                let x128 = x as u128;
                let rhs = (((x128 * x128) % p * x128) % p + self.a as u128 * x128 + self.b as u128) % p;
                lhs == rhs
            }
        }
    }

    fn add(&self, p1: Point, p2: Point, ops: &mut FpOps) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 != y2 || y1 == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let x1_sq = fp_sqr(x1, p, ops);
                    let two_x1_sq = fp_add(x1_sq, x1_sq, p, ops);
                    let three_x1_sq = fp_add(two_x1_sq, x1_sq, p, ops);
                    let num = fp_add(three_x1_sq, self.a, p, ops);
                    let den = fp_add(y1, y1, p, ops);
                    let inv_den = fp_inv(den, p, ops);
                    let lam = fp_mul(num, inv_den, p, ops);
                    let lam_sq = fp_sqr(lam, p, ops);
                    let two_x1 = fp_add(x1, x1, p, ops);
                    let x3 = fp_sub(lam_sq, two_x1, p, ops);
                    let dx = fp_sub(x1, x3, p, ops);
                    let y3 = fp_sub(fp_mul(lam, dx, p, ops), y1, p, ops);
                    Point::Aff(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p, ops);
                    let den = fp_sub(x2, x1, p, ops);
                    let inv_den = fp_inv(den, p, ops);
                    let lam = fp_mul(num, inv_den, p, ops);
                    let lam_sq = fp_sqr(lam, p, ops);
                    let x1_plus_x2 = fp_add(x1, x2, p, ops);
                    let x3 = fp_sub(lam_sq, x1_plus_x2, p, ops);
                    let dx = fp_sub(x1, x3, p, ops);
                    let y3 = fp_sub(fp_mul(lam, dx, p, ops), y1, p, ops);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    fn mul_scalar(&self, pt: Point, mut k: u64, ops: &mut FpOps) -> Point {
        let mut res = Point::Inf;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(res, cur, ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(cur, cur, ops);
            }
        }
        res
    }

    fn mul_scalar_raw(&self, pt: Point, k: u64) -> Point {
        let mut sink = FpOps::default();
        self.mul_scalar(pt, k, &mut sink)
    }

    fn find_generator(&self) -> Point {
        let cofactor = self.order / self.subgroup_order;
        for x in 0..self.p {
            let p128 = self.p as u128;
            let x128 = x as u128;
            let rhs = (((x128 * x128) % p128 * x128) % p128 + self.a as u128 * x128 + self.b as u128) % p128;
            let rhs_u64 = rhs as u64;
            if legendre(rhs_u64, self.p) == 1 {
                // Find square root (since p is small <= 65537, fast check or Tonelli-Shanks)
                if let Some(y) = mod_sqrt(rhs_u64, self.p) {
                    let cand = Point::Aff(x, y);
                    assert!(self.is_on_curve(cand));
                    let g = self.mul_scalar_raw(cand, cofactor);
                    if g != Point::Inf && self.mul_scalar_raw(g, self.subgroup_order) == Point::Inf {
                        return g;
                    }
                }
            }
        }
        panic!("no generator found for curve p={}", self.p);
    }
}

fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if legendre(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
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
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tmp = ((t as u128 * t as u128) % p as u128) as u64;
        while tmp != 1 {
            tmp = ((tmp as u128 * tmp as u128) % p as u128) as u64;
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = ((b as u128 * b as u128) % p as u128) as u64;
        t = ((t as u128 * c as u128) % p as u128) as u64;
        r = ((r as u128 * b as u128) % p as u128) as u64;
    }
}

#[derive(Clone, Copy, Debug)]
enum CanonMode<'a> {
    /// Standard cyclefree Pollard rho (no quotienting).
    None,
    /// Explicit scalar-multiplication canonicaliser over H.
    ExplicitH { reps: &'a [u64], has_neg_one: bool },
    /// j = 0 Aut(E) = mu_6: x -> beta*x, beta^2*x using 2 F_p muls.
    AutJ0 { beta: u64, beta2: u64 },
    /// j = 1728 Aut(E) = mu_4: x -> -x using 0 F_p muls (1 neg).
    AutJ1728,
}

fn canonicalise(curve: &Curve, pt: Point, mode: CanonMode<'_>, ops: &mut FpOps) -> (u64, Point) {
    match (pt, mode) {
        (Point::Inf, _) => (u64::MAX, Point::Inf),
        (Point::Aff(x, y), CanonMode::None) => (x, Point::Aff(x, y)),
        (Point::Aff(x, y), CanonMode::ExplicitH { reps, has_neg_one }) => {
            let mut best_x = x;
            let mut best_pt = if has_neg_one && y > curve.p - y {
                Point::Aff(x, fp_neg(y, curve.p, ops))
            } else {
                Point::Aff(x, y)
            };
            for &h in reps {
                let hp = curve.mul_scalar(Point::Aff(x, y), h, ops);
                if let Point::Aff(hx, hy) = hp {
                    if hx < best_x {
                        best_x = hx;
                        best_pt = if has_neg_one && hy > curve.p - hy {
                            Point::Aff(hx, fp_neg(hy, curve.p, ops))
                        } else {
                            Point::Aff(hx, hy)
                        };
                    }
                }
            }
            (best_x, best_pt)
        }
        (Point::Aff(x, y), CanonMode::AutJ0 { beta, beta2 }) => {
            let x1 = fp_mul(x, beta, curve.p, ops);
            let x2 = fp_mul(x, beta2, curve.p, ops);
            let best_x = x.min(x1).min(x2);
            let best_y = if y > curve.p - y {
                fp_neg(y, curve.p, ops)
            } else {
                y
            };
            (best_x, Point::Aff(best_x, best_y))
        }
        (Point::Aff(x, y), CanonMode::AutJ1728) => {
            let nx = fp_neg(x, curve.p, ops);
            let best_x = x.min(nx);
            let best_y = if y > curve.p - y {
                fp_neg(y, curve.p, ops)
            } else {
                y
            };
            (best_x, Point::Aff(best_x, best_y))
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct RhoTrialResult {
    steps: u64,
    total_ops: u64,
    walk_ops: u64,
    canon_ops: u64,
    collided: bool,
}

fn run_brent_rho(
    curve: &Curve,
    g: Point,
    seed: u64,
    mode: CanonMode<'_>,
) -> RhoTrialResult {
    const BRANCHES: usize = 16;
    let mut rng = Rng::new(seed);
    let mut r_pts = [Point::Inf; BRANCHES];
    for slot in &mut r_pts {
        let k = (rng.next_u64() % (curve.subgroup_order - 1)) + 1;
        *slot = curve.mul_scalar_raw(g, k);
    }
    let start_k = (rng.next_u64() % (curve.subgroup_order - 1)) + 1;
    let start_pt = curve.mul_scalar_raw(g, start_k);

    let mut walk_ops = FpOps::default();
    let mut canon_ops = FpOps::default();

    let (mut tort_key, start_canon) = canonicalise(curve, start_pt, mode, &mut canon_ops);
    let mut hare_pt = start_canon;
    let mut hare_key = tort_key;

    let mut steps = 0u64;
    let mut power = 1u64;
    let mut lam = 1u64;
    let max_steps = curve.subgroup_order * 4 + 256;

    while steps < max_steps {
        let branch = ((hare_key as usize) ^ ((hare_key >> 5) as usize)) & (BRANCHES - 1);
        let next_raw = curve.add(hare_pt, r_pts[branch], &mut walk_ops);
        let (next_key, next_canon) = canonicalise(curve, next_raw, mode, &mut canon_ops);
        hare_pt = next_canon;
        hare_key = next_key;
        steps += 1;

        if hare_key == tort_key {
            let mut total = walk_ops;
            total.add_assign(canon_ops);
            return RhoTrialResult {
                steps,
                total_ops: total.total(),
                walk_ops: walk_ops.total(),
                canon_ops: canon_ops.total(),
                collided: true,
            };
        }

        if power == lam {
            tort_key = hare_key;
            power *= 2;
            lam = 0;
        }
        lam += 1;
    }

    let mut total = walk_ops;
    total.add_assign(canon_ops);
    RhoTrialResult {
        steps,
        total_ops: total.total(),
        walk_ops: walk_ops.total(),
        canon_ops: canon_ops.total(),
        collided: false,
    }
}

/// Gaussian elimination rank over F_p for an m x n row-major matrix.
fn matrix_rank_fp(mut mat: Vec<Vec<u64>>, n: usize, p: u64) -> usize {
    let m = mat.len();
    let mut row = 0usize;
    for col in 0..n {
        let mut pivot = None;
        for (r, mr) in mat.iter().enumerate().skip(row) {
            if mr[col] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(piv) = pivot else { continue; };
        mat.swap(row, piv);
        let inv = fp_inv_raw(mat[row][col], p);
        for val in mat[row].iter_mut().skip(col) {
            *val = ((*val as u128 * inv as u128) % p as u128) as u64;
        }
        for r in 0..m {
            if r == row || mat[r][col] == 0 {
                continue;
            }
            let factor = mat[r][col];
            let piv_row = mat[row][col..n].to_vec();
            for (dst, &src) in mat[r][col..n].iter_mut().zip(piv_row.iter()) {
                let sub = ((factor as u128 * src as u128) % p as u128) as u64;
                *dst = if *dst >= sub {
                    *dst - sub
                } else {
                    *dst + p - sub
                };
            }
        }
        row += 1;
        if row == m {
            break;
        }
    }
    row
}

fn eval_poly(coeffs: &[u64], x: u64, p: u64) -> u64 {
    let p128 = p as u128;
    let mut acc = 0u128;
    let x128 = x as u128;
    for &c in coeffs.iter().rev() {
        acc = (acc * x128 + c as u128) % p128;
    }
    acc as u64
}

/// Computes E_orbit[Var(f | orbit)] / Var(f) using population variance within each orbit
/// scaled by m / (m - 1) so the uniform random null has expectation 1.0000.
fn orbit_variance_ratio(orbits: &[Vec<f64>]) -> f64 {
    let mut all = Vec::new();
    let mut within_sum = 0.0f64;
    let mut within_n = 0usize;
    for orb in orbits {
        if orb.len() < 2 {
            continue;
        }
        let m = orb.len() as f64;
        let mean: f64 = orb.iter().sum::<f64>() / m;
        let ss: f64 = orb.iter().map(|v| (v - mean) * (v - mean)).sum();
        within_sum += ss / (m - 1.0);
        within_n += 1;
        all.extend_from_slice(orb);
    }
    if within_n == 0 || all.len() < 2 {
        return 1.0;
    }
    let total_m = all.len() as f64;
    let total_mean: f64 = all.iter().sum::<f64>() / total_m;
    let total_var: f64 = all.iter().map(|v| (v - total_mean) * (v - total_mean)).sum::<f64>() / (total_m - 1.0);
    if total_var <= 1e-18 {
        return 0.0;
    }
    (within_sum / within_n as f64) / total_var
}

#[derive(Debug)]
struct PartBCell {
    degree_nullspaces: Vec<(usize, usize)>, // (d, nullspace_dim)
    monomial_min_vr: f64,
    random_poly_min_vr: f64,
    legendre_min_vr: f64,
    null_perm_vr: f64,
    min_overall_vr: f64,
}

fn build_x_orbits_h(curve: &Curve, g: Point, h_elems: &[u64], num_orbits: usize, seed: u64) -> Vec<Vec<u64>> {
    let mut rng = Rng::new(seed);
    let mut orbits = Vec::with_capacity(num_orbits);
    let (reps, has_neg) = subgroup_x_reps(h_elems, curve.subgroup_order);
    let _ = has_neg;
    let mut seen_xs = Vec::with_capacity(num_orbits);
    let mut attempts = 0usize;
    while orbits.len() < num_orbits && attempts < num_orbits * 20 {
        attempts += 1;
        let k = (rng.next_u64() % (curve.subgroup_order - 1)) + 1;
        let pt = curve.mul_scalar_raw(g, k);
        let Point::Aff(x0, _) = pt else { continue; };
        if seen_xs.contains(&x0) && num_orbits < (curve.subgroup_order as usize / 2) {
            continue;
        }
        seen_xs.push(x0);
        let mut orb = Vec::with_capacity(reps.len() + 1);
        orb.push(x0);
        for &h in &reps {
            if let Point::Aff(hx, _) = curve.mul_scalar_raw(pt, h) {
                orb.push(hx);
            }
        }
        if orb.len() >= 2 {
            orbits.push(orb);
        }
    }
    orbits
}

fn build_x_orbits_j0(curve: &Curve, g: Point, beta: u64, beta2: u64, num_orbits: usize, seed: u64) -> Vec<Vec<u64>> {
    let mut rng = Rng::new(seed);
    let p = curve.p as u128;
    let mut orbits = Vec::with_capacity(num_orbits);
    for _ in 0..num_orbits {
        let k = (rng.next_u64() % (curve.subgroup_order - 1)) + 1;
        if let Point::Aff(x0, _) = curve.mul_scalar_raw(g, k) {
            let x1 = ((x0 as u128 * beta as u128) % p) as u64;
            let x2 = ((x0 as u128 * beta2 as u128) % p) as u64;
            orbits.push(vec![x0, x1, x2]);
        }
    }
    orbits
}

fn build_x_orbits_j1728(curve: &Curve, g: Point, num_orbits: usize, seed: u64) -> Vec<Vec<u64>> {
    let mut rng = Rng::new(seed);
    let mut orbits = Vec::with_capacity(num_orbits);
    for _ in 0..num_orbits {
        let k = (rng.next_u64() % (curve.subgroup_order - 1)) + 1;
        if let Point::Aff(x0, _) = curve.mul_scalar_raw(g, k) {
            let x1 = if x0 == 0 { 0 } else { curve.p - x0 };
            orbits.push(vec![x0, x1]);
        }
    }
    orbits
}

fn analyze_part_b(orbits: &[Vec<u64>], p: u64, seed: u64) -> PartBCell {
    let degrees = [1usize, 2, 3, 4, 8];
    let mut degree_nullspaces = Vec::with_capacity(degrees.len());
    for &d in &degrees {
        let mut rows = Vec::new();
        for orb in orbits.iter().take(64) {
            let x0 = orb[0];
            for &xh in orb.iter().skip(1) {
                let mut row = Vec::with_capacity(d);
                let mut p0 = 1u64;
                let mut ph = 1u64;
                for _ in 1..=d {
                    p0 = ((p0 as u128 * x0 as u128) % p as u128) as u64;
                    ph = ((ph as u128 * xh as u128) % p as u128) as u64;
                    let diff = if ph >= p0 { ph - p0 } else { ph + p - p0 };
                    row.push(diff);
                }
                rows.push(row);
            }
        }
        let rank = matrix_rank_fp(rows, d, p);
        degree_nullspaces.push((d, d - rank));
    }

    // Monomials x^1..x^8
    let monomial_ks = [1usize, 2, 3, 4, 8];
    let mut monomial_min_vr = f64::INFINITY;
    for &k in &monomial_ks {
        let vals: Vec<Vec<f64>> = orbits
            .iter()
            .map(|orb| orb.iter().map(|&x| mod_pow(x, k as u64, p) as f64).collect())
            .collect();
        let vr = orbit_variance_ratio(&vals);
        if vr < monomial_min_vr {
            monomial_min_vr = vr;
        }
    }

    // Random non-constant polynomials of degree d
    let mut rng = Rng::new(seed ^ 0xA5A5_5A5A_1234_5678);
    let mut random_poly_min_vr = f64::INFINITY;
    for &d in &degrees {
        for _ in 0..16 {
            let mut coeffs = vec![0u64; d + 1];
            for c in &mut coeffs {
                *c = rng.next_u64() % p;
            }
            if coeffs[d] == 0 {
                coeffs[d] = 1;
            }
            let vals: Vec<Vec<f64>> = orbits
                .iter()
                .map(|orb| orb.iter().map(|&x| eval_poly(&coeffs, x, p) as f64).collect())
                .collect();
            let vr = orbit_variance_ratio(&vals);
            if vr < random_poly_min_vr {
                random_poly_min_vr = vr;
            }
        }
    }

    // Shifted Legendre bits legendre(x + c, p) and legendre(x^2 + 1, p)
    let shifts = [0u64, 1, 2, 3, 5, 7];
    let mut legendre_min_vr = f64::INFINITY;
    for &c in &shifts {
        let vals: Vec<Vec<f64>> = orbits
            .iter()
            .map(|orb| orb.iter().map(|&x| legendre(x + c, p) as f64).collect())
            .collect();
        let vr = orbit_variance_ratio(&vals);
        if vr < legendre_min_vr {
            legendre_min_vr = vr;
        }
    }
    let leg_x2_vals: Vec<Vec<f64>> = orbits
        .iter()
        .map(|orb| {
            orb.iter()
                .map(|&x| legendre(((x as u128 * x as u128 + 1) % p as u128) as u64, p) as f64)
                .collect()
        })
        .collect();
    let leg_x2_vr = orbit_variance_ratio(&leg_x2_vals);
    if leg_x2_vr < legendre_min_vr {
        legendre_min_vr = leg_x2_vr;
    }

    // Uniform random permutation null on f(x) = x
    let mut flat: Vec<f64> = orbits.iter().flat_map(|o| o.iter().map(|&x| x as f64)).collect();
    for i in (1..flat.len()).rev() {
        let j = (rng.next_u64() as usize) % (i + 1);
        flat.swap(i, j);
    }
    let mut idx = 0usize;
    let mut perm_orbs = Vec::with_capacity(orbits.len());
    for orb in orbits {
        perm_orbs.push(flat[idx..idx + orb.len()].to_vec());
        idx += orb.len();
    }
    let null_perm_vr = orbit_variance_ratio(&perm_orbs);

    let min_overall_vr = monomial_min_vr.min(random_poly_min_vr).min(legendre_min_vr);
    PartBCell {
        degree_nullspaces,
        monomial_min_vr,
        random_poly_min_vr,
        legendre_min_vr,
        null_perm_vr,
        min_overall_vr,
    }
}

fn mean_u64(xs: &[u64]) -> f64 {
    xs.iter().map(|&v| v as f64).sum::<f64>() / xs.len() as f64
}

fn fmt_ns(ns: &[(usize, usize)]) -> String {
    let items: Vec<String> = ns.iter().map(|(d, k)| format!("\"{d}\": {k}")).collect();
    format!("{{{}}}", items.join(", "))
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path = String::from("results.json");
    let mut trials = 32usize;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--trials" && i + 1 < args.len() {
            trials = args[i + 1].parse().expect("invalid --trials");
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let base_seed = 20261222u64;
    let seeds: Vec<u64> = (0..trials).map(|k| base_seed + k as u64).collect();

    struct GenericSpec<'a> {
        p: u64,
        a: u64,
        b: u64,
        order: u64,
        anomalous: bool,
        h_list: &'a [u64],
    }
    let generic_specs: &[GenericSpec<'_>] = &[
        GenericSpec { p: 1009, a: 1, b: 79, order: 1009, anomalous: true, h_list: &[2, 3, 6, 9, 12, 24, 48] },
        GenericSpec { p: 4099, a: 1, b: 76, order: 4177, anomalous: false, h_list: &[2, 3, 6, 12, 16, 24, 48] },
        GenericSpec { p: 16411, a: 1, b: 36, order: 16657, anomalous: false, h_list: &[2, 3, 6, 12, 24, 48] },
        GenericSpec { p: 65537, a: 1, b: 295, order: 65521, anomalous: false, h_list: &[2, 3, 6, 12, 24, 40, 48] },
    ];

    let aut_specs: &[(u64, u64, u64, u64, u64, u64, u64)] = &[
        (1009, 0, 0, 11, 967, 967, 6),
        (4099, 0, 0, 32, 4039, 577, 6),
        (16411, 0, 0, 243, 16531, 271, 6),
        (65537, 1728, 3, 0, 66050, 1321, 4),
    ];

    let mut part_a_entries = Vec::new();
    let mut part_b_entries = Vec::new();
    let mut aut_entries = Vec::new();

    let mut part_a_beat_primes_ge4099 = std::collections::BTreeSet::new();
    let mut part_b_vr_lt05_primes_ge4099 = std::collections::BTreeSet::new();

    for spec in generic_specs {
        let (p, a, b, order, anomalous, h_list) =
            (spec.p, spec.a, spec.b, spec.order, spec.anomalous, spec.h_list);
        let curve = Curve {
            p,
            a,
            b,
            order,
            subgroup_order: order,
        };
        let g = curve.find_generator();

        // Baseline cyclefree_pollard_rho
        let mut base_steps = Vec::with_capacity(trials);
        let mut base_ops = Vec::with_capacity(trials);
        for &seed in &seeds {
            let r = run_brent_rho(&curve, g, seed, CanonMode::None);
            assert!(r.collided, "baseline rho did not collide on p={p} seed={seed}");
            base_steps.push(r.steps);
            base_ops.push(r.total_ops);
        }
        let mean_base_steps = mean_u64(&base_steps);
        let mean_base_ops = mean_u64(&base_ops);

        for &h in h_list {
            let h_elems = subgroup_of_order(curve.subgroup_order, h);
            let (reps, has_neg_one) = subgroup_x_reps(&h_elems, curve.subgroup_order);
            let mode = CanonMode::ExplicitH {
                reps: &reps,
                has_neg_one,
            };

            let mut c_steps = Vec::with_capacity(trials);
            let mut c_ops = Vec::with_capacity(trials);
            let mut c_walk_ops = Vec::with_capacity(trials);
            let mut c_canon_ops = Vec::with_capacity(trials);
            for &seed in &seeds {
                let r = run_brent_rho(&curve, g, seed, mode);
                assert!(r.collided, "H-rho did not collide on p={p} h={h} seed={seed}");
                c_steps.push(r.steps);
                c_ops.push(r.total_ops);
                c_walk_ops.push(r.walk_ops);
                c_canon_ops.push(r.canon_ops);
            }
            let mean_c_steps = mean_u64(&c_steps);
            let mean_c_ops = mean_u64(&c_ops);
            let mean_c_walk = mean_u64(&c_walk_ops);
            let mean_c_canon = mean_u64(&c_canon_ops);
            let step_ratio = mean_c_steps / mean_base_steps;
            let ops_ratio = mean_c_ops / mean_base_ops;

            if p >= 4099 && h > 6 && ops_ratio < 1.0 {
                part_a_beat_primes_ge4099.insert(p);
            }

            part_a_entries.push(format!(
                "    {{\"p\": {p}, \"order\": {order}, \"anomalous\": {anomalous}, \"h\": {h}, \"has_neg_one\": {has_neg_one}, \"baseline_mean_steps\": {mean_base_steps:.4}, \"cand_mean_steps\": {mean_c_steps:.4}, \"step_ratio\": {step_ratio:.6}, \"baseline_mean_ops\": {mean_base_ops:.4}, \"cand_mean_ops\": {mean_c_ops:.4}, \"cand_mean_walk_ops\": {mean_c_walk:.4}, \"cand_mean_canon_ops\": {mean_c_canon:.4}, \"ops_ratio\": {ops_ratio:.6}, \"ops_per_step\": {:.4}}}",
                mean_c_ops / mean_c_steps
            ));

            // Part B for this (p, h)
            let num_orbits = 256usize.min((curve.subgroup_order as usize / (h as usize * 2)).max(64));
            let orbits = build_x_orbits_h(&curve, g, &h_elems, num_orbits, base_seed ^ p ^ h);
            let pb = analyze_part_b(&orbits, p, base_seed ^ (p << 8) ^ h);

            if p >= 4099 && h > 6 && pb.min_overall_vr < 0.50 {
                part_b_vr_lt05_primes_ge4099.insert(p);
            }

            part_b_entries.push(format!(
                "    {{\"p\": {p}, \"order\": {order}, \"h\": {h}, \"num_orbits\": {}, \"nullspace_dims\": {}, \"monomial_min_vr\": {:.6}, \"random_poly_min_vr\": {:.6}, \"legendre_min_vr\": {:.6}, \"null_perm_vr\": {:.6}, \"min_overall_vr\": {:.6}}}",
                orbits.len(),
                fmt_ns(&pb.degree_nullspaces),
                pb.monomial_min_vr,
                pb.random_poly_min_vr,
                pb.legendre_min_vr,
                pb.null_perm_vr,
                pb.min_overall_vr
            ));
        }
    }

    // Automorphism positive controls
    for &(p, j, a, b, order, sub_order, aut_order) in aut_specs {
        let curve = Curve {
            p,
            a,
            b,
            order,
            subgroup_order: sub_order,
        };
        let g = curve.find_generator();

        let mut base_steps = Vec::with_capacity(trials);
        let mut base_ops = Vec::with_capacity(trials);
        for &seed in &seeds {
            let r = run_brent_rho(&curve, g, seed, CanonMode::None);
            assert!(r.collided);
            base_steps.push(r.steps);
            base_ops.push(r.total_ops);
        }
        let mean_base_steps = mean_u64(&base_steps);
        let mean_base_ops = mean_u64(&base_ops);

        let (mode, orbits) = if j == 0 {
            let beta = find_cube_root_of_unity(p);
            let beta2 = ((beta as u128 * beta as u128) % p as u128) as u64;
            let orbs = build_x_orbits_j0(&curve, g, beta, beta2, 128, base_seed ^ p);
            (CanonMode::AutJ0 { beta, beta2 }, orbs)
        } else {
            let orbs = build_x_orbits_j1728(&curve, g, 128, base_seed ^ p);
            (CanonMode::AutJ1728, orbs)
        };

        let mut c_steps = Vec::with_capacity(trials);
        let mut c_ops = Vec::with_capacity(trials);
        for &seed in &seeds {
            let r = run_brent_rho(&curve, g, seed, mode);
            assert!(r.collided);
            c_steps.push(r.steps);
            c_ops.push(r.total_ops);
        }
        let mean_c_steps = mean_u64(&c_steps);
        let mean_c_ops = mean_u64(&c_ops);
        let pb = analyze_part_b(&orbits, p, base_seed ^ (p << 12));

        let inv_vr = if j == 0 {
            let x3_vals: Vec<Vec<f64>> = orbits
                .iter()
                .map(|orb| orb.iter().map(|&x| mod_pow(x, 3, p) as f64).collect())
                .collect();
            orbit_variance_ratio(&x3_vals)
        } else {
            let x2_vals: Vec<Vec<f64>> = orbits
                .iter()
                .map(|orb| orb.iter().map(|&x| mod_pow(x, 2, p) as f64).collect())
                .collect();
            orbit_variance_ratio(&x2_vals)
        };

        aut_entries.push(format!(
            "    {{\"p\": {p}, \"j\": {j}, \"subgroup_order\": {sub_order}, \"aut_order\": {aut_order}, \"baseline_mean_steps\": {mean_base_steps:.4}, \"cand_mean_steps\": {mean_c_steps:.4}, \"step_ratio\": {:.6}, \"baseline_mean_ops\": {mean_base_ops:.4}, \"cand_mean_ops\": {mean_c_ops:.4}, \"ops_ratio\": {:.6}, \"exact_invariant_vr\": {inv_vr:.6}, \"nullspace_dims\": {}, \"null_perm_vr\": {:.6}}}",
            mean_c_steps / mean_base_steps,
            mean_c_ops / mean_base_ops,
            fmt_ns(&pb.degree_nullspaces),
            pb.null_perm_vr
        ));
    }

    let falsifier_part_a = part_a_beat_primes_ge4099.len() >= 2;
    let falsifier_part_b = part_b_vr_lt05_primes_ge4099.len() >= 2;
    let falsifier_triggered = falsifier_part_a || falsifier_part_b;
    let verdict = if falsifier_triggered {
        "falsified"
    } else {
        "obstruction_confirmed"
    };
    let elapsed_ms = t0.elapsed().as_millis();

    let json = format!(
        "{{\n  \"experiment\": \"EWALK-NONAUT-EQUIV-20261222\",\n  \"trials_per_cell\": {trials},\n  \"elapsed_ms\": {elapsed_ms},\n  \"verdict\": \"{verdict}\",\n  \"falsifier_triggered\": {falsifier_triggered},\n  \"falsifier_part_a_primes_count\": {},\n  \"falsifier_part_b_primes_count\": {},\n  \"part_a\": [\n{}\n  ],\n  \"part_b\": [\n{}\n  ],\n  \"aut_controls\": [\n{}\n  ]\n}}\n",
        part_a_beat_primes_ge4099.len(),
        part_b_vr_lt05_primes_ge4099.len(),
        part_a_entries.join(",\n"),
        part_b_entries.join(",\n"),
        aut_entries.join(",\n")
    );

    fs::write(&out_path, json).expect("failed to write results json");
    println!("Wrote {out_path} in {elapsed_ms} ms — verdict={verdict}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_generators_and_orders() {
        let curves = [
            Curve { p: 1009, a: 1, b: 79, order: 1009, subgroup_order: 1009 },
            Curve { p: 4099, a: 1, b: 76, order: 4177, subgroup_order: 4177 },
            Curve { p: 16411, a: 1, b: 36, order: 16657, subgroup_order: 16657 },
            Curve { p: 65537, a: 1, b: 295, order: 65521, subgroup_order: 65521 },
        ];
        for c in curves {
            let g = c.find_generator();
            assert!(c.is_on_curve(g));
            assert_eq!(c.mul_scalar_raw(g, c.subgroup_order), Point::Inf);
            assert_ne!(c.mul_scalar_raw(g, c.subgroup_order - 1), Point::Inf);
        }
    }

    #[test]
    fn test_j0_and_j1728_invariants_exact_zero() {
        let c0 = Curve { p: 1009, a: 0, b: 11, order: 967, subgroup_order: 967 };
        let g0 = c0.find_generator();
        let beta = find_cube_root_of_unity(1009);
        let beta2 = ((beta as u128 * beta as u128) % 1009) as u64;
        let orbs0 = build_x_orbits_j0(&c0, g0, beta, beta2, 64, 42);
        let pb0 = analyze_part_b(&orbs0, 1009, 42);
        assert!(pb0.degree_nullspaces.iter().any(|&(d, k)| d == 3 && k >= 1));
        assert_eq!(pb0.monomial_min_vr, 0.0);

        let c1 = Curve { p: 65537, a: 3, b: 0, order: 66050, subgroup_order: 1321 };
        let g1 = c1.find_generator();
        let orbs1 = build_x_orbits_j1728(&c1, g1, 64, 43);
        let pb1 = analyze_part_b(&orbs1, 65537, 43);
        assert!(pb1.degree_nullspaces.iter().any(|&(d, k)| d == 2 && k >= 1));
        assert_eq!(pb1.monomial_min_vr, 0.0);
    }

    #[test]
    fn test_matrix_rank_fp_basic() {
        let mat = vec![vec![1, 2, 3], vec![2, 4, 6], vec![0, 1, 1]];
        assert_eq!(matrix_rank_fp(mat, 3, 1009), 2);
    }

    #[test]
    fn test_subgroup_sizes() {
        let h = subgroup_of_order(4177, 48);
        assert_eq!(h.len(), 48);
        let (reps, has_neg) = subgroup_x_reps(&h, 4177);
        assert!(has_neg);
        assert_eq!(reps.len(), 23);
    }
}
