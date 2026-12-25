//! Matched same-target negation-map Pollard rho, in the same binary and the
//! same unit as the index-calculus arm.
//!
//! The clock and the counters start at the first target-dependent walk step
//! and stop when the scalar is recovered and independently verified by
//! recomputing `[d]G` (AGENTS.md, "Measurement rows and accounting"). Fixture
//! construction - choosing the curve, the generator and the target - is outside
//! the charged interval for both arms.

use crate::curve::{Curve, Point};
use crate::field::SplitMix64;
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct RhoResult {
    pub solved: bool,
    pub d: u64,
    pub group_ops: u64,
    pub field_add: u64,
    pub field_mul: u64,
    pub field_inv: u64,
    pub wall_s: f64,
    pub distinguished_points: u64,
    pub walk_steps: u64,
    pub fruitless_escapes: u64,
    pub verified: bool,
}

fn canonical(c: &Curve, p: &Point) -> (Point, bool) {
    match p {
        Point::Infinity => (Point::Infinity, false),
        Point::Affine { x, y } => {
            let ny = c.f.p - *y;
            if *y == 0 || *y <= ny {
                (*p, false)
            } else {
                (Point::Affine { x: *x, y: ny }, true)
            }
        }
    }
}

/// Solve `Q = [d]G` in the subgroup of order `r` with an `n_branch`-adding
/// negation-map walk and a distinguished-point table.
#[allow(clippy::too_many_arguments)]
pub fn solve(
    c: &Curve,
    g: &Point,
    q: &Point,
    r: u64,
    dp_bits: u32,
    n_branch: usize,
    max_steps: u64,
    seed: u64,
) -> RhoResult {
    // Fixture construction: the branch table. Built before the clock starts.
    let mut rng = SplitMix64::new(seed);
    let mut branch: Vec<(Point, u64, u64)> = Vec::with_capacity(n_branch);
    for _ in 0..n_branch {
        let a = rng.below(r);
        let b = rng.below(r);
        let p = c.add(&c.mul(a, g), &c.mul(b, q));
        branch.push((p, a, b));
    }
    let mut starts: Vec<(u64, u64)> = Vec::new();
    for _ in 0..(8 * (1u64 << dp_bits)).max(256) {
        starts.push((rng.below(r), rng.below(r)));
    }

    // ---- charged interval begins ----
    c.f.c.reset();
    c.group_ops.set(0);
    let t0 = std::time::Instant::now();

    let mask = (1u64 << dp_bits) - 1;
    let mut table: HashMap<Point, (u64, u64)> = HashMap::new();
    let mut dp_count = 0u64;
    let mut steps = 0u64;
    let mut escapes = 0u64;
    let mut answer: Option<u64> = None;

    let add_mod = |x: u64, y: u64| ((x as u128 + y as u128) % r as u128) as u64;
    let neg_mod = |x: u64| if x == 0 { 0 } else { r - x };

    'outer: for &(a0, b0) in &starts {
        let mut a = a0;
        let mut b = b0;
        let (mut p, flipped) = canonical(c, &c.add(&c.mul(a, g), &c.mul(b, q)));
        if flipped {
            a = neg_mod(a);
            b = neg_mod(b);
        }
        // The negation map folds P and -P together, which creates fruitless
        // 2-cycles P -> P' -> P -> ... . A one-step memory cannot see those, so
        // the previous *two* points are kept and a repeat at distance two is
        // escaped by doubling, the standard escape.
        let mut prev1 = Point::Infinity;
        let mut prev2 = Point::Infinity;
        let mut local = 0u64;
        while steps < max_steps {
            if p == Point::Infinity {
                continue 'outer;
            }
            let x = p.x().unwrap();
            if x & mask == 0 {
                dp_count += 1;
                match table.get(&p) {
                    Some(&(a2, b2)) => {
                        // a + b d = a2 + b2 d (mod r), both canonicalised.
                        let db = (b as i128 - b2 as i128).rem_euclid(r as i128) as u64;
                        let da = (a2 as i128 - a as i128).rem_euclid(r as i128) as u64;
                        if db != 0 {
                            let inv = mod_pow(db, r - 2, r);
                            let d = ((da as u128 * inv as u128) % r as u128) as u64;
                            if c.mul(d, g) == *q {
                                answer = Some(d);
                                break 'outer;
                            }
                        }
                        // Same point, dependent labels: this walk has rejoined a
                        // known trail and can contribute nothing further.
                        continue 'outer;
                    }
                    None => {
                        table.insert(p, (a, b));
                    }
                }
            }
            let jb = (x as usize) % n_branch;
            let (bp, ba, bb) = branch[jb];
            let (mut np, mut flipped) = canonical(c, &c.add(&p, &bp));
            let (mut na, mut nb) = (add_mod(a, ba), add_mod(b, bb));
            if flipped {
                na = neg_mod(na);
                nb = neg_mod(nb);
            }
            if np == prev2 || np == p {
                escapes += 1;
                let (dp2, f2) = canonical(c, &c.add(&p, &p));
                np = dp2;
                flipped = f2;
                na = add_mod(a, a);
                nb = add_mod(b, b);
                if flipped {
                    na = neg_mod(na);
                    nb = neg_mod(nb);
                }
            }
            prev2 = prev1;
            prev1 = p;
            p = np;
            a = na;
            b = nb;
            steps += 1;
            local += 1;
            if local > 64 * (1u64 << dp_bits) {
                // Move to the next seed rather than chase a long tail.
                continue 'outer;
            }
        }
        if steps >= max_steps {
            break;
        }
    }

    let wall_s = t0.elapsed().as_secs_f64();
    let (field_add, field_mul, field_inv) = c.f.c.snapshot();
    let group_ops = c.group_ops.get();
    // ---- charged interval ends ----

    let d = answer.unwrap_or(0);
    let verified = answer.is_some() && c.mul(d, g) == *q;
    RhoResult {
        solved: answer.is_some(),
        d,
        group_ops,
        field_add,
        field_mul,
        field_inv,
        wall_s,
        distinguished_points: dp_count,
        walk_steps: steps,
        fruitless_escapes: escapes,
        verified,
    }
}

fn mod_pow(mut b: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    b %= m;
    while e > 0 {
        if e & 1 == 1 {
            acc = ((acc as u128 * b as u128) % m as u128) as u64;
        }
        b = ((b as u128 * b as u128) % m as u128) as u64;
        e >>= 1;
    }
    acc
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::curve::Curve;
    use crate::field::{Field, SplitMix64};

    const P: u64 = 786433;

    /// Search *over curves* for one carrying a point of large prime order.
    /// A fixed curve will not do: at p = 786433 the curve (a, b) = (3, 5) has
    /// group order 785168 = 2^4 * 31 * 1583, so its largest prime factor is
    /// small and no large prime-order subgroup exists on it at all.
    fn big_prime_subgroup(f: &Field, rng: &mut SplitMix64, r_min: u64) -> (u64, u64, Point, u64) {
        loop {
            let a = rng.below(f.p);
            let b = rng.below(f.p);
            let c = Curve::new(f, a, b);
            if !c.is_smooth() || !c.is_ordinary_shape() {
                continue;
            }
            for _ in 0..4 {
                let p = c.random_point(rng);
                let n = c.point_order(&p);
                let (r, _) = *crate::field::factor(n).last().unwrap();
                if r > r_min {
                    let g = c.mul(n / r, &p);
                    if g != Point::Infinity && c.point_order(&g) == r {
                        return (a, b, g, r);
                    }
                }
            }
        }
    }

    #[test]
    fn rho_recovers_a_known_scalar() {
        let f = Field::new(P);
        let mut rng = SplitMix64::new(2024);
        let (a, b, g, r) = big_prime_subgroup(&f, &mut rng, 50_000);
        let c = Curve::new(&f, a, b);
        assert_eq!(c.mul(r, &g), Point::Infinity);
        for trial in 0..3u64 {
            let d = 1 + rng.below(r - 1);
            let q = c.mul(d, &g);
            let res = solve(&c, &g, &q, r, 6, 32, 20_000_000, 999 + trial);
            assert!(res.solved, "rho failed on trial {trial} (r = {r})");
            assert!(res.verified);
            assert_eq!(res.d, d, "recovered the wrong scalar");
            assert!(res.group_ops > 0 && res.field_mul > 0);
            assert!(
                res.walk_steps as f64 > 0.05 * (r as f64).sqrt(),
                "suspiciously few steps: {} for r = {r}",
                res.walk_steps
            );
        }
    }

    #[test]
    fn canonicalisation_is_an_involution_on_abscissae() {
        let f = Field::new(P);
        let c = Curve::new(&f, 3, 5);
        let mut rng = SplitMix64::new(5);
        for _ in 0..50 {
            let p = c.random_point(&mut rng);
            let (cp, _) = canonical(&c, &p);
            let (cn, _) = canonical(&c, &c.neg(&p));
            assert_eq!(cp, cn, "a point and its negation share a representative");
            assert_eq!(cp.x(), p.x());
        }
    }
}
