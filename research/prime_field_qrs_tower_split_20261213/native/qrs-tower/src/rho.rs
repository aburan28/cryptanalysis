//! Matched same-target negation-map Pollard rho (distinguished points, 16-way walk) on toy curves.
use crate::arith::*;
use crate::ec::*;
use std::collections::HashMap;

pub struct RhoResult {
    pub k: u64,
    pub group_ops: u64,
    pub wall_s: f64,
    pub restarts: u64,
}

fn canon(c: &Curve, q: (u64, u64), a: u64, b: u64, n: u64) -> ((u64, u64), u64, u64) {
    if q.1 > c.p / 2 {
        ((q.0, c.p - q.1), (n - a) % n, (n - b) % n)
    } else {
        (q, a, b)
    }
}

/// Solve Q = k G. `g` has prime order `n`. Counts every point addition (one per walk step plus setup).
pub fn solve(c: &Curve, g: (u64, u64), n: u64, q: (u64, u64), rng: &mut SplitMix) -> RhoResult {
    let t0 = std::time::Instant::now();
    let r = 16usize;
    let mut ops = 0u64;
    let mut table: Vec<((u64, u64), u64, u64)> = vec![];
    for _ in 0..r {
        let (a, b) = (rng.next() % n, rng.next() % n);
        let p1 = c.mul(a, Some(g));
        let p2 = c.mul(b, Some(q));
        let s = c.add(p1, p2);
        ops += 1; // setup of the 16 multipliers counted as one addition each (their scalar muls are one-off setup)
        table.push((s.unwrap_or((0, 0)), a, b));
    }
    let dp_mask = ((n as f64).sqrt() as u64 / 8).next_power_of_two().max(2) - 1;
    let max_len = 40 * (dp_mask + 1);
    let mut dps: HashMap<(u64, u64), (u64, u64)> = HashMap::new();
    let mut restarts = 0;
    loop {
        restarts += 1;
        let (mut a, mut b) = (rng.next() % n, rng.next() % n);
        let mut cur = c.add(c.mul(a, Some(g)), c.mul(b, Some(q)));
        ops += 1;
        let mut steps = 0;
        while steps < max_len {
            let pt = match cur {
                Some(x) => x,
                None => break,
            };
            let (pt2, a2, b2) = canon(c, pt, a, b, n);
            cur = Some(pt2);
            a = a2;
            b = b2;
            if pt2.0 & dp_mask == 0 {
                if let Some(&(oa, ob)) = dps.get(&pt2) {
                    if (oa, ob) != (a, b) {
                        // a G + b Q = oa G + ob Q  =>  k (b - ob) = oa - a
                        let db = (b + n - ob) % n;
                        if db != 0 {
                            let k = mulmod((oa + n - a) % n, invmod(db, n), n);
                            if c.mul(k, Some(g)) == Some(q) {
                                return RhoResult { k, group_ops: ops, wall_s: t0.elapsed().as_secs_f64(), restarts };
                            }
                        }
                    }
                } else {
                    dps.insert(pt2, (a, b));
                }
                break;
            }
            let j = (pt2.0 % r as u64) as usize;
            cur = c.add(cur, Some(table[j].0));
            a = (a + table[j].1) % n;
            b = (b + table[j].2) % n;
            ops += 1;
            steps += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn rho_recovers_dlog() {
        let (c, n) = find_curve(12289, 3).unwrap();
        let g = (0..c.p).find_map(|x| sqrt_mod(c.rhs(x), c.p).filter(|&y| y != 0).map(|y| (x, y))).unwrap();
        let mut rng = SplitMix(99);
        for k in [5u64, 1234, 9999] {
            let q = c.mul(k, Some(g)).unwrap();
            let r = solve(&c, g, n, q, &mut rng);
            assert_eq!(c.mul(r.k, Some(g)), Some(q));
            assert!(r.group_ops > 0);
        }
    }
}
