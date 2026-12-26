#![forbid(unsafe_code)]

use crate::fp::{add_mod, inv_mod_c, is_prime_u64, legendre_symbol, mul_mod_c, neg_mod, sqrt_mod_c, sub_mod};
use crate::prng::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

impl Curve {
    pub fn rhs(&self, x: u64, fmuls: &mut u64) -> u64 {
        let x2 = mul_mod_c(x, x, self.p, fmuls);
        let x3 = mul_mod_c(x2, x, self.p, fmuls);
        let ax = mul_mod_c(self.a, x, self.p, fmuls);
        add_mod(add_mod(x3, ax, self.p), self.b, self.p)
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn double_c(&self, pt: Point, fmuls: &mut u64) -> Point {
        let Point::Aff(x, y) = pt else {
            return Point::Inf;
        };
        if y == 0 {
            return Point::Inf;
        }
        let x2 = mul_mod_c(x, x, self.p, fmuls);
        let num = add_mod(add_mod(add_mod(x2, x2, self.p), x2, self.p), self.a, self.p);
        let den = add_mod(y, y, self.p);
        let inv = inv_mod_c(den, self.p, fmuls).expect("prime field");
        let lam = mul_mod_c(num, inv, self.p, fmuls);
        let lam2 = mul_mod_c(lam, lam, self.p, fmuls);
        let xr = sub_mod(sub_mod(lam2, x, self.p), x, self.p);
        let yr = sub_mod(mul_mod_c(lam, sub_mod(x, xr, self.p), self.p, fmuls), y, self.p);
        Point::Aff(xr, yr)
    }

    pub fn add_c(&self, p1: Point, p2: Point, fmuls: &mut u64) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_c(p1, fmuls);
                    }
                    return Point::Inf;
                }
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let inv = inv_mod_c(den, self.p, fmuls).expect("prime field");
                let lam = mul_mod_c(num, inv, self.p, fmuls);
                let lam2 = mul_mod_c(lam, lam, self.p, fmuls);
                let xr = sub_mod(sub_mod(lam2, x1, self.p), x2, self.p);
                let yr = sub_mod(mul_mod_c(lam, sub_mod(x1, xr, self.p), self.p, fmuls), y1, self.p);
                Point::Aff(xr, yr)
            }
        }
    }

    pub fn mul_c(&self, mut k: u64, pt: Point, fmuls: &mut u64) -> Point {
        let mut res = Point::Inf;
        let mut cur = pt;
        while k > 0 {
            if k & 1 == 1 {
                res = self.add_c(res, cur, fmuls);
            }
            k >>= 1;
            if k > 0 {
                cur = self.double_c(cur, fmuls);
            }
        }
        res
    }

    pub fn mul(&self, k: u64, pt: Point) -> Point {
        let mut dummy = 0u64;
        self.mul_c(k, pt, &mut dummy)
    }

    /// Lift an x-coordinate to the two candidate affine points (x, y) and (x, -y).
    pub fn lift_x_c(&self, x: u64, fmuls: &mut u64) -> Option<(Point, Point)> {
        let rhs = self.rhs(x, fmuls);
        let y = sqrt_mod_c(rhs, self.p, fmuls)?;
        let ny = neg_mod(y, self.p);
        Some((Point::Aff(x, y), Point::Aff(x, ny)))
    }
}

/// Find the exact order of a point P inside the Hasse interval [p+1-2sqrt(p), p+1+2sqrt(p)]
/// using BSGS, and return Some(N) iff N is prime, N != p, and N uniquely determines #E(F_p) = N.
fn find_prime_curve_order(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
    let tmp_curve = Curve {
        bits: 0,
        p,
        a,
        b,
        order: 0,
        g: pt,
    };
    let mut fmuls = 0u64;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 2;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: (-j)*P -> j for j in 0..m
    let neg_pt = tmp_curve.neg(pt);
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = tmp_curve.add_c(cur, neg_pt, &mut fmuls);
    }

    // Giant steps: start at lo*P, add +m*P; match (lo + i*m)*P == (-j)*P => (lo + i*m + j)*P == O
    let step = tmp_curve.mul_c(m, pt, &mut fmuls);
    let mut gamma = tmp_curve.mul_c(lo, pt, &mut fmuls);
    let mut found = Vec::new();
    for i in 0..=(width / m + 1) {
        if let Some(&j) = table.get(&gamma) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && tmp_curve.mul_c(cand, pt, &mut fmuls) == Point::Inf {
                found.push(cand);
            }
        }
        gamma = tmp_curve.add_c(gamma, step, &mut fmuls);
    }
    found.sort_unstable();
    found.dedup();
    // For p > 37, if a single prime N in Hasse interval kills P (with P != O), then #E(F_p) = N.
    if found.len() != 1 {
        return None;
    }
    let n = found[0];
    if n == p || n <= 15 || !is_prime_u64(n) {
        return None;
    }
    // Double-check 2*N > hi so no proper multiple can lie in Hasse interval
    if 2 * n <= hi {
        return None;
    }
    Some(n)
}

/// Generate a random b-bit prime p in [2^{b-1} + 1, 2^b - 1] with p >= 3 * 2^{b-2}
/// (ensuring clean bit-length spacing across the ladder).
pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = (1u64 << (bits - 1)) + (1u64 << (bits - 2));
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    loop {
        let mut cand = lo + rng.next_range(span);
        cand |= 1;
        if cand <= hi && cand > 37 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Deterministically generate `count` cold prime-order non-anomalous curves at bit-length `bits`.
pub fn generate_prime_order_curves(bits: u32, count: usize, rng: &mut SplitMix64) -> Vec<Curve> {
    let mut curves = Vec::with_capacity(count);
    let mut used_primes = Vec::new();
    while curves.len() < count {
        let p = random_prime_bits(bits, rng);
        if used_primes.contains(&p) {
            continue;
        }
        let mut found_curve = None;
        for _ in 0..256 {
            let a = 1 + rng.next_range(p - 1);
            let b = 1 + rng.next_range(p - 1);
            // Discriminant check: 4 A^3 + 27 B^2 != 0 mod p
            let mut dummy = 0u64;
            let a3 = mul_mod_c(mul_mod_c(a, a, p, &mut dummy), a, p, &mut dummy);
            let b2 = mul_mod_c(b, b, p, &mut dummy);
            let disc = add_mod(
                mul_mod_c(4, a3, p, &mut dummy),
                mul_mod_c(27 % p, b2, p, &mut dummy),
                p,
            );
            if disc == 0 {
                continue;
            }
            // Find a random point on E(F_p)
            let mut g_opt = None;
            for _ in 0..32 {
                let x = rng.next_range(p);
                let x2 = mul_mod_c(x, x, p, &mut dummy);
                let rhs = add_mod(
                    add_mod(mul_mod_c(x2, x, p, &mut dummy), mul_mod_c(a, x, p, &mut dummy), p),
                    b,
                    p,
                );
                if rhs != 0 && legendre_symbol(rhs, p) == 1 {
                    if let Some(y) = sqrt_mod_c(rhs, p, &mut dummy) {
                        if y != 0 {
                            g_opt = Some(Point::Aff(x, y));
                            break;
                        }
                    }
                }
            }
            let Some(g) = g_opt else { continue };
            if let Some(order) = find_prime_curve_order(p, a, b, g) {
                found_curve = Some(Curve {
                    bits,
                    p,
                    a,
                    b,
                    order,
                    g,
                });
                break;
            }
        }
        if let Some(c) = found_curve {
            used_primes.push(p);
            curves.push(c);
        }
    }
    curves
}

#[derive(Clone, Copy, Debug)]
struct WalkState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub steps: u64,
    pub fmuls: u64,
    pub restarts: u64,
}

/// Stateless canonical negation-map W=16 r-adding Pollard rho using Brent's O(1)-RAM
/// cycle detection with stateless 2-cycle escape and lightweight W=16 table generation.
/// `partition_fn` maps a canonical affine point `pt` to a partition index in `0..16`,
/// charging any auxiliary fmul cost into `&mut fmuls`.
pub fn solve_rho_w16_neg<F>(
    curve: &Curve,
    q_pt: Point,
    seed: u64,
    mut partition_fn: F,
) -> RhoResult
where
    F: FnMut(Point, &mut u64) -> usize,
{
    let n = curve.order;
    let p = curve.p;
    let half_p = p >> 1;
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut total_fmuls = 0u64;
    let mut restarts = 0u64;

    loop {
        // Precompute W = 16 independent walk offsets S[j] = c[j]*G + d[j]*Q using only
        // 2 base scalar multiplications + 14 doublings (zero 3-term linear relations,
        // and minimal setup fmul overhead across 12..18b curves).
        let mut s_pts = [Point::Inf; 16];
        let mut s_c = [0u64; 16];
        let mut s_d = [0u64; 16];
        let c0 = 1 + rng.next_range(n - 1);
        let d0 = 1 + rng.next_range(n - 1);
        let u_pt = curve.mul_c(c0, curve.g, &mut total_fmuls);
        let v_pt = curve.mul_c(d0, q_pt, &mut total_fmuls);

        // S[0..8] = [2^j * c0] G  (no 3-term sum relation possible)
        s_pts[0] = u_pt;
        s_c[0] = c0;
        s_d[0] = 0;
        for j in 1..8 {
            s_pts[j] = curve.double_c(s_pts[j - 1], &mut total_fmuls);
            s_c[j] = add_mod(s_c[j - 1], s_c[j - 1], n);
            s_d[j] = 0;
        }
        // S[8..16] = [2^{j-8} * d0] Q  (no 3-term sum relation possible)
        s_pts[8] = v_pt;
        s_c[8] = 0;
        s_d[8] = d0;
        for j in 9..16 {
            s_pts[j] = curve.double_c(s_pts[j - 1], &mut total_fmuls);
            s_c[j] = 0;
            s_d[j] = add_mod(s_d[j - 1], s_d[j - 1], n);
        }

        let canon = |st: WalkState| -> WalkState {
            match st.pt {
                Point::Inf => st,
                Point::Aff(x, y) => {
                    if y > half_p {
                        WalkState {
                            pt: Point::Aff(x, p - y),
                            a: if st.a == 0 { 0 } else { n - st.a },
                            b: if st.b == 0 { 0 } else { n - st.b },
                        }
                    } else {
                        st
                    }
                }
            }
        };

        let mut step_once = |st: WalkState, steps: &mut u64, fmuls: &mut u64| -> WalkState {
            *steps += 1;
            let idx = partition_fn(st.pt, fmuls) & 15;
            // Branches 0..3: stateless doubling-based mixing (1 EC op for idx=0,1; 2 for idx=2,3)
            // eliminates negation-map fruitless short cycles cleanly while keeping O(1) RAM.
            if idx == 0 {
                let dbl = curve.double_c(st.pt, fmuls);
                return canon(WalkState {
                    pt: dbl,
                    a: add_mod(st.a, st.a, n),
                    b: add_mod(st.b, st.b, n),
                });
            }
            let raw = curve.add_c(st.pt, s_pts[idx], fmuls);
            let next_st = WalkState {
                pt: raw,
                a: add_mod(st.a, s_c[idx], n),
                b: add_mod(st.b, s_d[idx], n),
            };
            let flipped = matches!(raw, Point::Aff(_, y) if y > half_p);
            if !flipped {
                return next_st;
            }
            // On sign-flip: if idx is odd, fold with a single doubling (2*raw) to break
            // all alternating negation-map fruitless 2/4/6-cycles statelessly.
            if idx & 1 == 1 {
                let dbl = curve.double_c(raw, fmuls);
                return canon(WalkState {
                    pt: dbl,
                    a: add_mod(next_st.a, next_st.a, n),
                    b: add_mod(next_st.b, next_st.b, n),
                });
            }
            let next_c = canon(next_st);
            let back_idx = partition_fn(next_c.pt, fmuls) & 15;
            if back_idx == idx {
                let dbl = curve.double_c(next_c.pt, fmuls);
                return canon(WalkState {
                    pt: dbl,
                    a: add_mod(next_c.a, next_c.a, n),
                    b: add_mod(next_c.b, next_c.b, n),
                });
            }
            next_c
        };

        let a0 = 1 + rng.next_range(n - 1);
        let b0 = 1 + rng.next_range(n - 1);
        let p0 = curve.add_c(
            curve.mul_c(a0, curve.g, &mut total_fmuls),
            curve.mul_c(b0, q_pt, &mut total_fmuls),
            &mut total_fmuls,
        );
        let start = canon(WalkState {
            pt: p0,
            a: a0,
            b: b0,
        });

        // Brent's O(1)-RAM cycle detection (1 step/iteration vs Floyd's 3 steps/iteration)
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut saved = start;
        let mut cur = step_once(start, &mut total_steps, &mut total_fmuls);
        let max_iter = 16 * ((n as f64).sqrt().ceil() as u64 + 64);
        let mut solved = None;
        for _ in 0..max_iter {
            if cur.pt == saved.pt {
                let db = sub_mod(cur.b, saved.b, n);
                let da = sub_mod(saved.a, cur.a, n);
                if db != 0 {
                    let mut inv_f = 0u64;
                    if let Some(inv_db) = inv_mod_c(db, n, &mut inv_f) {
                        let k_cand = mul_mod_c(da, inv_db, n, &mut inv_f);
                        if curve.mul(k_cand, curve.g) == q_pt {
                            solved = Some(k_cand);
                        }
                    }
                }
                break;
            }
            if power == lam {
                saved = cur;
                power <<= 1;
                lam = 0;
            }
            cur = step_once(cur, &mut total_steps, &mut total_fmuls);
            lam += 1;
        }
        if let Some(k_rec) = solved {
            return RhoResult {
                recovered_k: k_rec,
                steps: total_steps,
                fmuls: total_fmuls,
                restarts,
            };
        }
        restarts += 1;
        assert!(restarts < 64, "too many Pollard rho restarts");
    }
}
