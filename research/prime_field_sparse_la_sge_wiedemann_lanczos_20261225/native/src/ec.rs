#![forbid(unsafe_code)]

//! Prime-field elliptic curve arithmetic E(F_p), cold W=16 negation Pollard rho,
//! and real m=2 (S_3) & m=3 (S_4) prime-field index-calculus relation harvesters.

use crate::field::{
    is_prime_u64, jacobi_symbol, mod_add, mod_inv, mod_mul, mod_neg, mod_sqrt, mod_sub, Rng64,
};
use crate::sparse_la::{
    solve_block_wiedemann_4, solve_dense_gauss, solve_lanczos_mod_n, solve_scalar_wiedemann,
    solve_sge_peel, MatrixStructureStats, SolveStats, SparseMatrix,
};
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    #[cfg(test)]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_add(
                    mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    #[inline]
    pub fn canonical_neg(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff(x, y) => {
                if y > self.p / 2 {
                    (Point::Aff(x, self.p - y), true)
                } else {
                    (pt, false)
                }
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let Some(inv) = mod_inv(den, p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x1, p), p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let Some(inv) = mod_inv(den, p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn count_points(p: u64, a: u64, b: u64) -> u64 {
        let mut total = (p + 1) as i64;
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            total += i64::from(jacobi_symbol(rhs, p));
        }
        total as u64
    }
}

pub fn generate_prime_order_curves(bits: u32, count: usize, rng: &mut Rng64) -> Vec<Curve> {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let mut curves = Vec::with_capacity(count);
    let mut used_p = Vec::new();
    while curves.len() < count {
        let p = lo + (rng.gen_range(hi - lo) | 1);
        if !is_prime_u64(p) || used_p.contains(&p) || p <= 100 {
            continue;
        }
        for _ in 0..64 {
            let a = rng.gen_nonzero(p);
            let b = rng.gen_nonzero(p);
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let d1 = mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p);
            let d2 = mod_mul(27, mod_mul(b, b, p), p);
            if mod_add(d1, d2, p) == 0 {
                continue;
            }
            let ord = Curve::count_points(p, a, b);
            // Ordinary prime-order curve (ord != p)
            if ord == p || !is_prime_u64(ord) {
                continue;
            }
            // Find generator
            let mut gen = Point::Inf;
            for x in 1..p {
                let x2 = mod_mul(x, x, p);
                let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
                if let Some(y) = mod_sqrt(rhs, p) {
                    if y != 0 {
                        gen = Point::Aff(x, y);
                        break;
                    }
                }
            }
            let curve = Curve {
                p,
                a,
                b,
                order: ord,
                gen,
            };
            if gen != Point::Inf && curve.mul(ord, gen) == Point::Inf {
                used_p.push(p);
                curves.push(curve);
                break;
            }
        }
    }
    curves
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub ec_ops: u64,
    pub wall_us: u64,
    pub peak_bytes: usize,
    pub restarts: u32,
}

/// Cold W=16 negation-map (<-1>-rho) Pollard rho with Brent cycle detection & O(1) RAM.
pub fn pollard_rho_w16(curve: &Curve, q: Point, seed: u64) -> RhoResult {
    const W: usize = 16;
    let t0 = Instant::now();
    let n = curve.order;
    let mut rng = Rng64::new(seed ^ 0x9011_a4d1_u64);
    let mut ec_ops = 0u64;
    let mut restarts = 0u32;
    // Fixed O(1) working memory: 16 branch entries (point + a + b = 32B) + 4 walk states (96B) = 608B
    let peak_bytes = W * 32 + 96;

    for attempt in 0..32u32 {
        if attempt > 0 {
            restarts += 1;
        }
        let mut branch_pt = [Point::Inf; W];
        let mut branch_a = [0u64; W];
        let mut branch_b = [0u64; W];
        for j in 0..W {
            let aj = rng.gen_nonzero(n);
            let bj = rng.gen_nonzero(n);
            let pt = curve.add(curve.mul(aj, curve.gen), curve.mul(bj, q));
            branch_pt[j] = pt;
            branch_a[j] = aj;
            branch_b[j] = bj;
        }

        let step_fn = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let x_val = match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => x,
            };
            let mut idx = (x_val.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize;
            // W=16 Teske negation-map walk: 14 adding branches + 2 doubling branches (breaks 4-cycles!)
            // plus deterministic 2-cycle escape.
            for _ in 0..W {
                let (nxt, mut na, mut nb) = if idx >= 14 {
                    let d_pt = curve.add(pt, pt);
                    *ops += 1;
                    (d_pt, mod_add(a, a, n), mod_add(b, b, n))
                } else {
                    let s_pt = curve.add(pt, branch_pt[idx]);
                    *ops += 1;
                    (s_pt, mod_add(a, branch_a[idx], n), mod_add(b, branch_b[idx], n))
                };
                let (canon, flipped) = curve.canonical_neg(nxt);
                if flipped {
                    na = mod_neg(na, n);
                    nb = mod_neg(nb, n);
                }
                let nx = match canon {
                    Point::Inf => 0,
                    Point::Aff(xx, _) => xx,
                };
                let next_idx = (nx.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize;
                if canon != pt && !(idx < 14 && flipped && next_idx == idx) {
                    return (canon, na, nb);
                }
                idx = (idx + 1) & (W - 1);
            }
            let nxt = curve.add(pt, branch_pt[0]);
            *ops += 1;
            let mut na = mod_add(a, branch_a[0], n);
            let mut nb = mod_add(b, branch_b[0], n);
            let (canon, flipped) = curve.canonical_neg(nxt);
            if flipped {
                na = mod_neg(na, n);
                nb = mod_neg(nb, n);
            }
            (canon, na, nb)
        };

        let a0 = rng.gen_nonzero(n);
        let b0 = rng.gen_nonzero(n);
        let (mut hare_p, mut hare_a, mut hare_b) = {
            let p0 = curve.add(curve.mul(a0, curve.gen), curve.mul(b0, q));
            let (cp, fl) = curve.canonical_neg(p0);
            if fl {
                (cp, mod_neg(a0, n), mod_neg(b0, n))
            } else {
                (cp, a0, b0)
            }
        };
        let mut tort_p = hare_p;
        let mut tort_a = hare_a;
        let mut tort_b = hare_b;

        // Brent's cycle detection (1 step per iteration -> ~1.3x fewer ops than Floyd's 3 steps/iter!)
        let mut power = 1u64;
        let mut lam = 0u64;
        let max_steps = 12 * ((n as f64).sqrt() as u64 + 64);
        for _ in 0..max_steps {
            if lam == power {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_p, hare_a, hare_b, &mut ec_ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            if hare_p == tort_p {
                // Both canonical -> either exact match or negation match; check both signs.
                for sign_plus in [false, true] {
                    let (da, db) = if !sign_plus {
                        (mod_sub(tort_a, hare_a, n), mod_sub(hare_b, tort_b, n))
                    } else {
                        (mod_add(tort_a, hare_a, n), mod_neg(mod_add(tort_b, hare_b, n), n))
                    };
                    if db != 0 {
                        if let Some(inv_db) = mod_inv(db, n) {
                            let k_cand = mod_mul(da, inv_db, n);
                            if curve.mul(k_cand, curve.gen) == q {
                                return RhoResult {
                                    recovered_k: k_cand,
                                    verified: true,
                                    ec_ops,
                                    wall_us: t0.elapsed().as_micros() as u64,
                                    peak_bytes,
                                    restarts,
                                };
                            }
                        }
                    }
                }
                break;
            }
        }
    }

    RhoResult {
        recovered_k: 0,
        verified: false,
        ec_ops,
        wall_us: t0.elapsed().as_micros() as u64,
        peak_bytes,
        restarts,
    }
}

#[derive(Clone, Debug)]
pub struct EcIcRun {
    pub arity: usize,
    pub fb_size: usize,
    pub nrows: usize,
    pub harvest_trials: u64,
    pub harvest_ops: u64,
    pub oracle_harvest_floor_ops: u64,
    pub harvest_wall_us: u64,
    pub structure: MatrixStructureStats,
    pub solver_runs: Vec<(SolveStats, u64, bool)>,
}

fn recover_k_from_left_kernel(
    curve: &Curve,
    q: Point,
    w: &[u64],
    rel_a: &[u64],
    rel_b: &[u64],
) -> (u64, bool) {
    let n = curve.order;
    let mut sum_a = 0u64;
    let mut sum_b = 0u64;
    for i in 0..w.len() {
        let wi = w[i] % n;
        if wi == 0 {
            continue;
        }
        sum_a = mod_add(sum_a, mod_mul(wi, rel_a[i], n), n);
        sum_b = mod_add(sum_b, mod_mul(wi, rel_b[i], n), n);
    }
    if sum_b == 0 {
        return (0, false);
    }
    let Some(inv_b) = mod_inv(sum_b, n) else {
        return (0, false);
    };
    let k_rec = mod_neg(mod_mul(sum_a, inv_b, n), n);
    let ok = curve.mul(k_rec, curve.gen) == q;
    (k_rec, ok)
}

fn build_factor_base(curve: &Curve, fb_size: usize, rng: &mut Rng64) -> (Vec<Point>, HashMap<u64, (usize, u64)>) {
    let mut fb = Vec::with_capacity(fb_size);
    let mut map = HashMap::with_capacity(fb_size * 2);
    let mut x = rng.gen_range(curve.p);
    while fb.len() < fb_size {
        x = (x + 1) % curve.p;
        if map.contains_key(&x) {
            continue;
        }
        let x2 = mod_mul(x, x, curve.p);
        let rhs = mod_add(
            mod_add(mod_mul(x2, x, curve.p), mod_mul(curve.a, x, curve.p), curve.p),
            curve.b,
            curve.p,
        );
        if let Some(y_raw) = mod_sqrt(rhs, curve.p) {
            if y_raw == 0 {
                continue;
            }
            let y = if y_raw > curve.p / 2 {
                curve.p - y_raw
            } else {
                y_raw
            };
            let idx = fb.len();
            fb.push(Point::Aff(x, y));
            map.insert(x, (idx, y));
        }
    }
    (fb, map)
}

fn run_all_five_ec_solvers(
    curve: &Curve,
    q: Point,
    rel_mat: &SparseMatrix,
    rel_a: &[u64],
    rel_b: &[u64],
    solver_seed: u64,
) -> Vec<(SolveStats, u64, bool)> {
    // Solve A^T * w = 0 mod N (left kernel of relation matrix A).
    let at = rel_mat.transpose();
    let s1 = solve_dense_gauss(&at);
    let s2 = solve_sge_peel(&at, solver_seed);
    let s3 = solve_scalar_wiedemann(&at, solver_seed);
    let s4 = solve_block_wiedemann_4(&at, solver_seed);
    let s5 = solve_lanczos_mod_n(&at, solver_seed);

    let mut out = Vec::with_capacity(5);
    for st in [s1, s2, s3, s4, s5] {
        let (k_rec, ok) = recover_k_from_left_kernel(curve, q, &st.kernel, rel_a, rel_b);
        out.push((st, k_rec, ok));
    }
    out
}

/// Real prime-field E(F_p) m=2 (S_3) index calculus at the AM-GM optimal |B| = round(sqrt(2p)).
pub fn run_ec_ic_m2(curve: &Curve, q: Point, harvest_seed: u64, solver_seed: u64) -> EcIcRun {
    let t0 = Instant::now();
    let mut rng = Rng64::new(harvest_seed ^ 0xec1c_0002_u64);
    let fb_size = ((2.0 * (curve.p as f64)).sqrt().round() as usize).max(16);
    let target_rows = fb_size + 2;
    let (fb, fb_map) = build_factor_base(curve, fb_size, &mut rng);

    let mut rel_rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rows);
    let mut rel_a: Vec<u64> = Vec::with_capacity(target_rows);
    let mut rel_b: Vec<u64> = Vec::with_capacity(target_rows);
    let mut seen_pairs: HashMap<(usize, usize), ()> = HashMap::with_capacity(target_rows * 2);

    // Charge factor-base build = fb_size ops.
    let mut harvest_ops = fb_size as u64;
    let mut harvest_trials = 0u64;
    let n = curve.order;

    // 8-entry 2D-independent random walk T = a*G + b*Q (1 EC add per new target, full 2D (a,b) rank).
    let mut step_a = [0u64; 8];
    let mut step_b = [0u64; 8];
    let mut step_p = [Point::Inf; 8];
    for j in 0..8 {
        step_a[j] = rng.gen_nonzero(n);
        step_b[j] = rng.gen_nonzero(n);
        step_p[j] = curve.add(curve.mul(step_a[j], curve.gen), curve.mul(step_b[j], q));
    }
    let mut cur_a = rng.gen_nonzero(n);
    let mut cur_b = rng.gen_nonzero(n);
    let mut cur_t = curve.add(curve.mul(cur_a, curve.gen), curve.mul(cur_b, q));

    while rel_rows.len() < target_rows {
        let sidx = (rng.next_u64() & 7) as usize;
        cur_t = curve.add(cur_t, step_p[sidx]);
        cur_a = mod_add(cur_a, step_a[sidx], n);
        cur_b = mod_add(cur_b, step_b[sidx], n);
        harvest_trials += 1;
        harvest_ops += 1;

        for (i, &pi) in fb.iter().enumerate() {
            let diff = curve.add(cur_t, curve.neg(pi));
            harvest_ops += 1;
            if let Point::Aff(dx, dy) = diff {
                if let Some(&(j, jy)) = fb_map.get(&dx) {
                    if j != i {
                        let key = if i < j { (i, j) } else { (j, i) };
                        if let std::collections::hash_map::Entry::Vacant(e) = seen_pairs.entry(key) {
                            let sj = if dy == jy { 1u64 } else { n - 1 };
                            // cur_t = P_i + sj * P_j
                            rel_rows.push(vec![(i, 1u64), (j, sj)]);
                            rel_a.push(cur_a);
                            rel_b.push(cur_b);
                            e.insert(());
                            break;
                        }
                    }
                }
            }
        }
    }

    let harvest_wall_us = t0.elapsed().as_micros() as u64;
    let oracle_harvest_floor_ops = (fb_size as u64) + harvest_trials;
    let rel_mat = SparseMatrix::new(rel_rows.len(), fb_size, n, rel_rows);
    let structure = rel_mat.structure_stats();
    let solver_runs = run_all_five_ec_solvers(curve, q, &rel_mat, &rel_a, &rel_b, solver_seed);

    EcIcRun {
        arity: 2,
        fb_size,
        nrows: rel_mat.nrows,
        harvest_trials,
        harvest_ops,
        oracle_harvest_floor_ops,
        harvest_wall_us,
        structure,
        solver_runs,
    }
}

/// Real prime-field E(F_p) m=3 (S_4) index calculus via exact pair-sum MITM table H_2.
/// |B| = round(1.8 * p^(1/3)), m_rows = round(1.12 * |B|) (above random 3-XORSAT c_3 = 0.81847!).
pub fn run_ec_ic_m3(curve: &Curve, q: Point, harvest_seed: u64, solver_seed: u64) -> EcIcRun {
    let t0 = Instant::now();
    let mut rng = Rng64::new(harvest_seed ^ 0xec1c_0003_u64);
    let fb_size = (1.8 * (curve.p as f64).cbrt()).round() as usize;
    let fb_size = fb_size.max(24);
    // Above the random 3-XORSAT 2-core threshold c_3 = 0.81847 and full-rank threshold ~1.0
    let target_rows = ((fb_size as f64) * 1.12).ceil() as usize + 2;
    let (fb, _fb_map) = build_factor_base(curve, fb_size, &mut rng);

    let n = curve.order;
    let mut harvest_ops = fb_size as u64;
    // Build pair-sum table H_2: x(P_i + s_j P_j) -> (i, j, y, s_j) for i < j, s_j in {+1, -1}
    let mut pair_map: HashMap<u64, (usize, usize, u64, u64)> =
        HashMap::with_capacity(fb_size * fb_size);
    for i in 0..fb_size {
        for j in (i + 1)..fb_size {
            let sum_p = curve.add(fb[i], fb[j]);
            harvest_ops += 1;
            if let Point::Aff(sx, sy) = sum_p {
                pair_map.entry(sx).or_insert((i, j, sy, 1u64));
            }
            let diff_p = curve.add(fb[i], curve.neg(fb[j]));
            harvest_ops += 1;
            if let Point::Aff(dx, dy) = diff_p {
                pair_map.entry(dx).or_insert((i, j, dy, n - 1));
            }
        }
    }

    let mut rel_rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(target_rows);
    let mut rel_a: Vec<u64> = Vec::with_capacity(target_rows);
    let mut rel_b: Vec<u64> = Vec::with_capacity(target_rows);
    let mut seen_triples: HashMap<(usize, usize, usize), ()> = HashMap::with_capacity(target_rows * 2);

    let mut step_a = [0u64; 8];
    let mut step_b = [0u64; 8];
    let mut step_p = [Point::Inf; 8];
    for j in 0..8 {
        step_a[j] = rng.gen_nonzero(n);
        step_b[j] = rng.gen_nonzero(n);
        step_p[j] = curve.add(curve.mul(step_a[j], curve.gen), curve.mul(step_b[j], q));
    }
    let mut cur_a = rng.gen_nonzero(n);
    let mut cur_b = rng.gen_nonzero(n);
    let mut cur_t = curve.add(curve.mul(cur_a, curve.gen), curve.mul(cur_b, q));
    let mut harvest_trials = 0u64;

    while rel_rows.len() < target_rows {
        let sidx = (rng.next_u64() & 7) as usize;
        cur_t = curve.add(cur_t, step_p[sidx]);
        cur_a = mod_add(cur_a, step_a[sidx], n);
        cur_b = mod_add(cur_b, step_b[sidx], n);
        harvest_trials += 1;
        harvest_ops += 1;

        for (k, &pk) in fb.iter().enumerate() {
            let rem = curve.add(cur_t, curve.neg(pk));
            harvest_ops += 1;
            if let Point::Aff(rx, ry) = rem {
                if let Some(&(i, j, py, sj)) = pair_map.get(&rx) {
                    if k != i && k != j {
                        let mut key = [i, j, k];
                        key.sort_unstable();
                        let tkey = (key[0], key[1], key[2]);
                        if let std::collections::hash_map::Entry::Vacant(e) = seen_triples.entry(tkey) {
                            // rem = +- (P_i + sj * P_j) => cur_t = P_k + s_rem * (P_i + sj * P_j)
                            let (ci, cj) = if ry == py {
                                (1u64, sj)
                            } else {
                                (n - 1, if sj == 1 { n - 1 } else { 1u64 })
                            };
                            rel_rows.push(vec![(i, ci), (j, cj), (k, 1u64)]);
                            rel_a.push(cur_a);
                            rel_b.push(cur_b);
                            e.insert(());
                            break;
                        }
                    }
                }
            }
        }
    }

    let harvest_wall_us = t0.elapsed().as_micros() as u64;
    let oracle_harvest_floor_ops = (fb_size as u64) + harvest_trials;
    let rel_mat = SparseMatrix::new(rel_rows.len(), fb_size, n, rel_rows);
    let structure = rel_mat.structure_stats();
    let solver_runs = run_all_five_ec_solvers(curve, q, &rel_mat, &rel_a, &rel_b, solver_seed);

    EcIcRun {
        arity: 3,
        fb_size,
        nrows: rel_mat.nrows,
        harvest_trials,
        harvest_ops,
        oracle_harvest_floor_ops,
        harvest_wall_us,
        structure,
        solver_runs,
    }
}
