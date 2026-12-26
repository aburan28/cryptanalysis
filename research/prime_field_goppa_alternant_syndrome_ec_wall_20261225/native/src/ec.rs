//! Prime-field short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a x + b,
//! fast Hasse-interval BSGS prime-order curve generation, and W=16 negation Pollard rho.

use std::collections::HashMap;

use crate::field::{add_mod, gcd_u64, inv_mod, is_prime_u64, mul_mod, neg_mod, random_prime_bits, sqrt_mod_p, sub_mod};
use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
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
    pub bits: u32,
}

impl Curve {
    #[allow(dead_code)]
    #[inline]
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, neg_mod(y, self.p)),
        }
    }

    #[inline]
    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let x2 = mul_mod(x, x, self.p);
                let num = add_mod(mul_mod(3, x2, self.p), self.a, self.p);
                let den = add_mod(y, y, self.p);
                let inv_den = inv_mod(den, self.p).expect("prime modulus");
                let lam = mul_mod(num, inv_den, self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x, self.p), x, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
                Point::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if add_mod(y1, y2, self.p) == 0 {
                        Point::Inf
                    } else {
                        self.double(p1)
                    }
                } else {
                    let num = sub_mod(y2, y1, self.p);
                    let den = sub_mod(x2, x1, self.p);
                    let inv_den = inv_mod(den, self.p).expect("prime modulus");
                    let lam = mul_mod(num, inv_den, self.p);
                    let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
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
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        loop {
            let x = rng.range_u64(0, self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = sqrt_mod_p(rhs, self.p) {
                let pt = if (rng.next_u64() & 1) == 0 {
                    Point::Aff(x, y)
                } else {
                    Point::Aff(x, neg_mod(y, self.p))
                };
                if pt != Point::Inf {
                    return pt;
                }
            }
        }
    }
}

/// Find the exact prime order of a candidate Weierstrass curve over F_p via Hasse-interval BSGS.
/// Returns Some((order, generator)) iff #E(F_p) is prime and gcd(order, p) == 1.
fn find_prime_order_bsgs(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<(u64, Point)> {
    // Discriminant check: 4a^3 + 27b^2 != 0 mod p.
    let a3 = mul_mod(mul_mod(a, a, p), a, p);
    let b2 = mul_mod(b, b, p);
    let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
    if disc == 0 {
        return None;
    }
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        gen: Point::Inf,
        bits: 64 - p.leading_zeros(),
    };
    let pt = tmp.random_point(rng);
    let sqrt_p = (p as f64).sqrt().ceil() as u64;
    let lo = (p + 1).saturating_sub(2 * sqrt_p);
    let hi = p + 1 + 2 * sqrt_p;
    let span = hi - lo + 1;
    let m = ((span as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: -[j] * pt for j in 0..m so giant == baby[j] implies [lo + i*m + j]pt = O.
    let neg_pt = tmp.neg(pt);
    let mut baby: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        baby.entry(cur).or_insert(j);
        cur = tmp.add(cur, neg_pt);
    }

    let step = tmp.mul(m, pt); // +[m]pt
    let mut giant = tmp.mul(lo, pt);
    let mut hits = Vec::new();
    let max_i = (span / m) + 2;
    for i in 0..=max_i {
        if let Some(&j) = baby.get(&giant) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi {
                hits.push(cand);
                if hits.len() > 2 {
                    return None;
                }
            }
        }
        giant = tmp.add(giant, step);
    }
    // If order is prime and > 4*sqrt(p), there is a unique hit in the Hasse interval.
    if hits.len() != 1 {
        return None;
    }
    let n = hits[0];
    if n == p || gcd_u64(n, p) != 1 || !is_prime_u64(n) {
        return None;
    }
    // Cross-check on 4 additional independent random points.
    for _ in 0..4 {
        let q = tmp.random_point(rng);
        if tmp.mul(n, q) != Point::Inf {
            return None;
        }
    }
    Some((n, pt))
}

pub fn generate_prime_order_curve(rng: &mut SplitMix64, bits: u32) -> Curve {
    loop {
        let p = random_prime_bits(rng, bits);
        for _ in 0..24 {
            let a = rng.range_u64(1, p);
            let b = rng.range_u64(1, p);
            if let Some((order, gen)) = find_prime_order_bsgs(p, a, b, rng) {
                if 64 - order.leading_zeros() == bits {
                    return Curve {
                        p,
                        a,
                        b,
                        order,
                        gen,
                        bits,
                    };
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct RhoState {
    pt: Point,
    a: u64,
    b: u64,
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k_rec: u64,
    pub steps: u64,
    pub verified: bool,
    pub state_bytes: usize,
}

/// W=16 negation-map r-adding Pollard rho solver (O(1) RAM, Brent cycle detection).
pub fn pollard_rho_w16(curve: &Curve, q: Point, width: usize, rng: &mut SplitMix64) -> RhoResult {
    let n = curve.order;
    assert_eq!(width, 16);
    let state_bytes = std::mem::size_of::<RhoState>() * 2 + width * (std::mem::size_of::<Point>() + 16);

    for _attempt in 0..32 {
        let mut table_pt = [Point::Inf; 16];
        let mut table_a = [0u64; 16];
        let mut table_b = [0u64; 16];
        for i in 0..16 {
            let ra = rng.range_u64(1, n);
            let rb = rng.range_u64(1, n);
            table_a[i] = ra;
            table_b[i] = rb;
            table_pt[i] = curve.add(curve.mul(ra, curve.gen), curve.mul(rb, q));
        }

        let canon = |mut st: RhoState| -> RhoState {
            if let Point::Aff(x, y) = st.pt {
                if y > curve.p / 2 {
                    st.pt = Point::Aff(x, curve.p - y);
                    st.a = neg_mod(st.a, n);
                    st.b = neg_mod(st.b, n);
                }
            }
            st
        };

        let step_fn = |st: RhoState| -> RhoState {
            let idx = match st.pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => (x as usize) & 15,
            };
            let raw_pt = curve.add(st.pt, table_pt[idx]);
            // Avoid fruitless negation 2-cycle P <-> -(P + T_idx) when raw_pt gets negated and lands in bucket idx.
            let forms_neg_2cycle = match raw_pt {
                Point::Aff(rx, ry) => ry > curve.p / 2 && ((rx as usize) & 15) == idx,
                Point::Inf => false,
            };
            let next = if forms_neg_2cycle {
                RhoState {
                    pt: curve.double(st.pt),
                    a: add_mod(st.a, st.a, n),
                    b: add_mod(st.b, st.b, n),
                }
            } else {
                RhoState {
                    pt: raw_pt,
                    a: add_mod(st.a, table_a[idx], n),
                    b: add_mod(st.b, table_b[idx], n),
                }
            };
            canon(next)
        };

        let a0 = rng.range_u64(1, n);
        let b0 = rng.range_u64(1, n);
        let init = canon(RhoState {
            pt: curve.add(curve.mul(a0, curve.gen), curve.mul(b0, q)),
            a: a0,
            b: b0,
        });

        // Brent cycle detection with negation-map canonicalization.
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = init;
        let mut hare = step_fn(init);
        let mut steps = 1u64;
        let max_steps = 40 * ((n as f64).sqrt() as u64 + 64);

        while tort.pt != hare.pt && steps < max_steps {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare);
            lam += 1;
            steps += 1;
        }

        if tort.pt == hare.pt {
            // Check both + and - sign due to canonicalization (though canonicalized points match directly).
            for sign in [false, true] {
                let (ha, hb) = if sign {
                    (neg_mod(hare.a, n), neg_mod(hare.b, n))
                } else {
                    (hare.a, hare.b)
                };
                let db = sub_mod(hb, tort.b, n);
                if db != 0 {
                    let da = sub_mod(tort.a, ha, n);
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k_cand = mul_mod(da, inv_db, n);
                        if curve.mul(k_cand, curve.gen) == q {
                            return RhoResult {
                                k_rec: k_cand,
                                steps,
                                verified: true,
                                state_bytes,
                            };
                        }
                    }
                }
            }
        }
    }

    RhoResult {
        k_rec: 0,
        steps: 0,
        verified: false,
        state_bytes,
    }
}
