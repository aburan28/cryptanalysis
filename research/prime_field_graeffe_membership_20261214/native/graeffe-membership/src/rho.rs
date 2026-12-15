//! Matched same-target negation-map Pollard rho, in the same binary and the same process as the
//! membership arms and with the same counters (`PROTOCOL.md` section 2, "Reference arm").
//!
//! This is a **context anchor**: the membership test is one inner step of relation collection, so
//! no ratio between a membership-test cost and a rho DLP cost is a speedup claim.

use crate::ec::{Curve, Point};
use crate::field::Fp;
use crate::hash::SplitMix64;
use std::collections::HashMap;

#[derive(Clone, Copy, Debug)]
pub struct RhoRun {
    pub target_scalar: u64,
    pub recovered: u64,
    pub verified: bool,
    pub group_ops: u64,
    pub mul: u64,
    pub inv: u64,
    pub add: u64,
    pub steps: u64,
    pub restarts: u64,
    pub ns: u128,
}

/// Canonical representative under the negation map: keep the lexicographically smaller `y`.
fn canonical(f: &Fp, pt: Point) -> Point {
    match pt {
        Point::Infinity => Point::Infinity,
        Point::Affine { x, y } => {
            let ny = (f.p - y) % f.p;
            if y <= ny {
                Point::Affine { x, y }
            } else {
                Point::Affine { x, y: ny }
            }
        }
    }
}

fn key(pt: Point) -> (u64, u64) {
    match pt {
        Point::Infinity => (u64::MAX, u64::MAX),
        Point::Affine { x, y } => (x, y),
    }
}

/// Solve `Q = [d] G` for a single target by an `r`-adding walk with the negation map.
///
/// Every visited canonical point is stored, so a collision — fruitless or productive — is always
/// detected. A fruitless collision (a cycle whose coefficient vector returns to its start, e.g.
/// the negation-map 2-cycle through `-S_i / 2`) restarts the walk with a **fresh step table and
/// a fresh start point**: with a fixed table the walk's functional graph is fixed, so a restart
/// would fall back into the same fruitless cycle (that was the defect that trapped one of the
/// unit-test targets). Both the table and the start are drawn from the `rho` stream, which
/// `SEEDS.json` assigns to "the negation-map walk randomization". The restart count is reported
/// and all of its cost is charged to the same target.
#[allow(clippy::too_many_arguments)]
pub fn solve(
    f: &mut Fp,
    curve: &Curve,
    g: Point,
    n: u64,
    target_scalar: u64,
    rng: &mut SplitMix64,
    max_steps: u64,
) -> RhoRun {
    let base = f.snapshot();
    let t0 = std::time::Instant::now();
    let mut group_ops = 0u64;

    let q = curve.mul(f, target_scalar, g);
    group_ops += 64;

    let mut steps = 0u64;
    let mut restarts = 0u64;
    let mut recovered = 0u64;
    let mut verified = false;

    'outer: while steps < max_steps {
        // A fresh r-adding step table per walk (see the doc comment).
        const R: usize = 16;
        let mut step_a = [0u64; R];
        let mut step_b = [0u64; R];
        let mut step_pt = [Point::Infinity; R];
        for i in 0..R {
            step_a[i] = rng.below(n);
            step_b[i] = rng.below(n);
            let p1 = curve.mul(f, step_a[i], g);
            let p2 = curve.mul(f, step_b[i], q);
            step_pt[i] = curve.add(f, p1, p2);
            group_ops += 3;
        }

        let mut seen: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
        // Invariant, maintained exactly (not up to sign): cur == [ca]G + [cb]Q.
        // The negation map is applied by negating the coefficients whenever it negates the point.
        let mut ca = rng.below(n);
        let mut cb = rng.below(n);
        let p1 = curve.mul(f, ca, g);
        let p2 = curve.mul(f, cb, q);
        let raw = curve.add(f, p1, p2);
        group_ops += 3;
        let mut cur = canonical(f, raw);
        if cur != raw {
            ca = (n - ca % n) % n;
            cb = (n - cb % n) % n;
        }
        seen.insert(key(cur), (ca, cb));

        loop {
            steps += 1;
            if steps >= max_steps {
                break 'outer;
            }
            let idx = match cur {
                Point::Infinity => 0usize,
                Point::Affine { x, .. } => (x as usize) % R,
            };
            let raw = curve.add(f, cur, step_pt[idx]);
            group_ops += 1;
            let mut na = (ca + step_a[idx]) % n;
            let mut nb = (cb + step_b[idx]) % n;
            let next = canonical(f, raw);
            if next != raw {
                na = (n - na % n) % n;
                nb = (n - nb % n) % n;
            }
            cur = next;
            ca = na;
            cb = nb;
            if let Some(&(oa, ob)) = seen.get(&key(cur)) {
                // [ca]G + [cb]Q == [oa]G + [ob]Q, so (ca - oa) + (cb - ob) d == 0 (mod n).
                let db = (ob + n - cb % n) % n;
                let da = (ca + n - oa % n) % n;
                if db == 0 {
                    restarts += 1;
                    break; // fruitless cycle: restart, cost stays charged to this target
                }
                let fe = Fp::new(n);
                let d = fe.raw_mul(da, fe.raw_inv(db));
                group_ops += 64;
                if curve.mul(f, d, g) == q {
                    recovered = d;
                    verified = d == target_scalar % n;
                    break 'outer;
                }
                restarts += 1;
                break;
            }
            seen.insert(key(cur), (ca, cb));
        }
    }

    let d = f.snapshot().minus(base);
    RhoRun {
        target_scalar,
        recovered,
        verified,
        group_ops,
        mul: d.mul,
        inv: d.inv,
        add: d.add,
        steps,
        restarts,
        ns: t0.elapsed().as_nanos(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rho_recovers_and_verifies_the_scalar() {
        let mut f = Fp::new(12289);
        let curve = Curve::new(12289, 3, 9);
        let g = curve.first_point(&f).unwrap();
        let n = 12143u64;
        let mut rng = SplitMix64::from_state(4242);
        let mut ok = 0;
        for _ in 0..6 {
            let d = 1 + rng.below(n - 1);
            let run = solve(&mut f, &curve, g, n, d, &mut rng, 2_000_000);
            assert!(run.verified, "failed to recover d={d}");
            assert_eq!(run.recovered, d % n);
            assert!(run.mul > 0 && run.group_ops > 0);
            ok += 1;
        }
        assert_eq!(ok, 6);
    }
}
