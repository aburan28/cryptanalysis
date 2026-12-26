//! Short-Weierstrass prime-field elliptic curves E(F_p), exact prime-order curve generation,
//! W=16 negation-map cycle-free Pollard rho, and Riemann-Roch L(m O) AG-code matrices.

use std::collections::HashMap;

use crate::field::{
    add_mod, inv_mod, is_prime, legendre, matrix_rank, mul_mod, sample_prime, sqrt_mod, sub_mod,
    SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    pub generator: Point,
    pub bits: u32,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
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

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { self.p - y }),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (q, Point::Infinity) => q,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        return Point::Infinity;
                    }
                    // Double
                    let num = add_mod(mul_mod(3, mul_mod(x1, x1, self.p), self.p), self.a, self.p);
                    let den = add_mod(y1, y1, self.p);
                    let Some(inv) = inv_mod(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x1, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let Some(inv) = inv_mod(den, self.p) else {
                        return Point::Infinity;
                    };
                    let lam = mul_mod(num, inv, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    pub fn canon_neg(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Infinity => (Point::Infinity, false),
            Point::Affine(x, y) => {
                let ny = if y == 0 { 0 } else { self.p - y };
                if ny < y {
                    (Point::Affine(x, ny), true)
                } else {
                    (Point::Affine(x, y), false)
                }
            }
        }
    }

    /// Evaluates Riemann-Roch basis L(m O) = {1, x, y, x^2, x y, ...} at affine point P.
    pub fn eval_rr_basis(&self, pt: Point, m: usize) -> Vec<u64> {
        let Point::Affine(x, y) = pt else {
            panic!("eval_rr_basis requires affine point");
        };
        let mut out = Vec::with_capacity(m);
        if m == 0 {
            return out;
        }
        out.push(1);
        let mut x_pow = 1u64;
        for pole in 2..=m {
            if pole % 2 == 0 {
                x_pow = mul_mod(x_pow, x, self.p);
                out.push(x_pow);
            } else {
                // pole = 2*r + 1 -> x^{r-1} * y
                let r_minus_1 = (pole - 3) / 2;
                let mut xp = 1u64;
                for _ in 0..r_minus_1 {
                    xp = mul_mod(xp, x, self.p);
                }
                out.push(mul_mod(xp, y, self.p));
            }
        }
        out
    }
}

fn find_affine_point(curve: &Curve, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..1024 {
        let x = rng.gen_range(curve.p);
        let x2 = mul_mod(x, x, curve.p);
        let x3 = mul_mod(x2, x, curve.p);
        let rhs = add_mod(add_mod(x3, mul_mod(curve.a, x, curve.p), curve.p), curve.b, curve.p);
        if let Some(y) = sqrt_mod(rhs, curve.p) {
            if y != 0 {
                return Some(Point::Affine(x, y));
            }
        }
    }
    None
}

fn count_points_exact_small(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1u64; // point at infinity
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let x3 = mul_mod(x2, x, p);
        let rhs = add_mod(add_mod(x3, mul_mod(a, x, p), p), b, p);
        let leg = legendre(rhs, p);
        count = (count as i64 + 1 + leg as i64) as u64;
    }
    count
}

/// Fast Mestre-BSGS exact order finder inside the Hasse interval for prime-order candidates.
fn find_prime_order_bsgs(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: j * pt for j in 0..m
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Infinity;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }

    // Giant steps: base = lo * pt, step = m * pt; look for (lo + i*m)*pt == -j*pt => (lo + i*m + j)*pt == O
    let step = curve.neg(cur); // -m * pt
    let mut gamma = curve.mul_scalar(lo, pt);
    let mut candidates = Vec::new();
    for i in 0..=m {
        if let Some(&j) = baby.get(&gamma) {
            // gamma == j * pt => (lo - i*m) * pt == j * pt? Wait: gamma = (lo - i*m) * pt
            // Let's use positive giant step +m * pt and look up neg(gamma) to avoid sign confusion!
            let _ = j;
        }
        let neg_gamma = curve.neg(gamma);
        if let Some(&j) = baby.get(&neg_gamma) {
            let n_cand = lo + i * m + j;
            if n_cand >= lo && n_cand <= hi && curve.mul_scalar(n_cand, pt) == Point::Infinity {
                candidates.push(n_cand);
            }
        }
        gamma = curve.add(gamma, cur); // +m * pt
    }
    let _ = step;
    candidates.sort_unstable();
    candidates.dedup();
    if candidates.len() == 1 {
        let n = candidates[0];
        if is_prime(n) && n != p {
            // Verify n is strictly in Hasse interval and > 4*sqrt(p) so no proper multiple fits
            if n > 2 * bound && curve.mul_scalar(n, pt) == Point::Infinity {
                return Some(n);
            }
        }
    }
    None
}

/// Generates a deterministic ordinary prime-order elliptic curve E(F_p) with exact order N in [2^{bits-1}, 2^bits).
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64, used_primes: &mut Vec<u64>) -> Curve {
    loop {
        let p = sample_prime(bits, rng, used_primes);
        for _ in 0..256 {
            let a = rng.gen_range(p);
            let b = rng.gen_range(p);
            let disc = add_mod(
                mul_mod(4, mul_mod(a, mul_mod(a, a, p), p), p),
                mul_mod(27, mul_mod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let tmp = Curve {
                p,
                a,
                b,
                order: 0,
                generator: Point::Infinity,
                bits,
            };
            let Some(pt) = find_affine_point(&tmp, rng) else {
                continue;
            };
            let order_opt = if bits <= 10 {
                let ord = count_points_exact_small(p, a, b);
                if is_prime(ord) && ord != p && ord > (1u64 << (bits - 1)) && ord < (1u64 << bits) {
                    Some(ord)
                } else {
                    None
                }
            } else {
                find_prime_order_bsgs(&tmp, pt).filter(|&ord| {
                    ord > (1u64 << (bits - 1)) && ord < (1u64 << bits)
                })
            };
            if let Some(order) = order_opt {
                if tmp.is_on_curve(pt) && tmp.mul_scalar(order, pt) == Point::Infinity {
                    used_primes.push(p);
                    return Curve {
                        p,
                        a,
                        b,
                        order,
                        generator: pt,
                        bits,
                    };
                }
            }
        }
    }
}

/// Exact W=16 negation-map cycle-free Pollard rho over E(F_p).
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: Option<u64>,
    pub group_ops: u64,
    pub restarts: u32,
    pub censored: bool,
    pub verified: bool,
}

#[derive(Clone, Copy)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

pub fn pollard_rho_w16_neg(
    curve: &Curve,
    target_q: Point,
    seed: u64,
    step_cap: u64,
) -> RhoResult {
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    for attempt in 0..16u32 {
        if attempt > 0 {
            restarts += 1;
        }
        // Precompute W=16 deterministic partition steps S_j = u_j * G + v_j * Q
        let mut steps_u = [0u64; 16];
        let mut steps_v = [0u64; 16];
        let mut steps_pt = [Point::Infinity; 16];
        for j in 0..16 {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            steps_u[j] = u;
            steps_v[j] = v;
            steps_pt[j] = curve.add(
                curve.mul_scalar(u, curve.generator),
                curve.mul_scalar(v, target_q),
            );
        }

        let step_fn = |st: RhoState, ops: &mut u64| -> RhoState {
            let base_idx = match st.pt {
                Point::Infinity => 0usize,
                Point::Affine(x, _) => (x as usize) & 15,
            };
            // Deterministic negation-map fruitless 2-cycle escape (Wiener-Zuccherato):
            // If canon(P + S_idx) flips sign AND lands in the same partition idx, then
            // Q + S_idx = -(P + S_idx) + S_idx = -P -> canon = P (fruitless 2-cycle).
            let mut idx = base_idx;
            for _ in 0..16 {
                let raw_next = curve.add(st.pt, steps_pt[idx]);
                *ops += 1;
                let (c_next, flipped) = curve.canon_neg(raw_next);
                let next_idx = match c_next {
                    Point::Infinity => idx,
                    Point::Affine(nx, _) => (nx as usize) & 15,
                };
                if c_next != st.pt && c_next != Point::Infinity && !(flipped && next_idx == idx) {
                    let mut na = add_mod(st.a, steps_u[idx], n);
                    let mut nb = add_mod(st.b, steps_v[idx], n);
                    if flipped {
                        na = if na == 0 { 0 } else { n - na };
                        nb = if nb == 0 { 0 } else { n - nb };
                    }
                    return RhoState {
                        pt: c_next,
                        a: na,
                        b: nb,
                    };
                }
                idx = (idx + 1) & 15;
            }
            st
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let raw0 = curve.add(
            curve.mul_scalar(a0, curve.generator),
            curve.mul_scalar(b0, target_q),
        );
        let (p0, fl0) = curve.canon_neg(raw0);
        let init = RhoState {
            pt: p0,
            a: if fl0 && a0 != 0 { n - a0 } else { a0 },
            b: if fl0 && b0 != 0 { n - b0 } else { b0 },
        };

        // Brent's cycle finding
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tortoise = init;
        let mut hare = step_fn(init, &mut total_ops);

        let mut collision = false;
        while total_ops < step_cap {
            if tortoise.pt == hare.pt {
                collision = true;
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &mut total_ops);
            lam += 1;
        }

        if !collision {
            return RhoResult {
                recovered_k: None,
                group_ops: total_ops,
                restarts,
                censored: true,
                verified: false,
            };
        }

        // Solve (a1 - a2) + (b1 - b2)*k == 0 (mod n)
        let db = sub_mod(tortoise.b, hare.b, n);
        if db == 0 {
            continue;
        }
        let da = sub_mod(hare.a, tortoise.a, n);
        if let Some(inv_db) = inv_mod(db, n) {
            let k_cand = mul_mod(da, inv_db, n);
            let check = curve.mul_scalar(k_cand, curve.generator);
            if check == target_q {
                return RhoResult {
                    recovered_k: Some(k_cand),
                    group_ops: total_ops,
                    restarts,
                    censored: false,
                    verified: true,
                };
            }
        }
    }

    RhoResult {
        recovered_k: None,
        group_ops: total_ops,
        restarts,
        censored: true,
        verified: false,
    }
}

/// Checks exact Riemann-Roch AG evaluation matrix rank for a planted w-split relation
/// P_1 + ... + P_w = Q (i.e. P_1 + ... + P_w + (-Q) = O) at m_pole = w + 1 and w + 2.
pub fn check_ag_w_split_rank(curve: &Curve, pts: &[Point], q: Point, w: usize) -> (usize, usize) {
    let mut support: Vec<Point> = pts.to_vec();
    support.push(curve.neg(q));
    let cols = w + 1;

    let build_mat = |m_pole: usize| -> Vec<Vec<u64>> {
        let mut mat = vec![vec![0u64; cols]; m_pole];
        for (c, &pt) in support.iter().enumerate() {
            let vals = curve.eval_rr_basis(pt, m_pole);
            for r in 0..m_pole {
                mat[r][c] = vals[r];
            }
        }
        mat
    };

    let mat_exact = build_mat(w + 1);
    let rank_at_w1 = matrix_rank(&mat_exact, cols, curve.p);
    let mat_over = build_mat(w + 2);
    let rank_at_w2 = matrix_rank(&mat_over, cols, curve.p);
    (rank_at_w1, rank_at_w2)
}
