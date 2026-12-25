//! Matched cycle-free W = 16 Pollard rho baseline over any prime-order elliptic curve group.

use crate::fp::{add_mod, inv_mod, mul_mod, sub_mod, SplitMix64};

pub trait PrimeOrderGroup {
    type Point: Copy + Eq;
    fn order(&self) -> u64;
    fn identity(&self) -> Self::Point;
    fn add(&self, a: Self::Point, b: Self::Point) -> Self::Point;
    fn mul(&self, k: u64, pt: Self::Point) -> Self::Point;
    fn partition_hash(&self, pt: Self::Point) -> usize;
}

#[derive(Clone, Debug)]
pub struct RhoBenchSummary {
    pub trials: usize,
    pub solved: usize,
    pub mean_group_ops: f64,
    pub median_group_ops: f64,
    pub theoretical_sqrt_pi_n_over_2: f64,
}

/// Deterministic W = 16 cycle-free Floyd Pollard rho on a prime-order group G of order `n`.
pub fn solve_rho_w16<G: PrimeOrderGroup>(
    group: &G,
    g: G::Point,
    q: G::Point,
    seed: u64,
) -> Option<(u64, u64)> {
    const W: usize = 16;
    let n = group.order();
    let mut rng = SplitMix64::new(seed);
    let mut step_a = [0u64; W];
    let mut step_b = [0u64; W];
    let mut step_pt = [group.identity(); W];
    let mut ops = 0u64;

    for i in 0..W {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        step_a[i] = a;
        step_b[i] = b;
        step_pt[i] = group.add(group.mul(a, g), group.mul(b, q));
    }

    for attempt in 0..16u64 {
        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let start = group.add(group.mul(a0, g), group.mul(b0, q));
        let mut tx = start;
        let mut ta = a0;
        let mut tb = b0;
        let mut hx = start;
        let mut ha = a0;
        let mut hb = b0;

        let step = |pt: G::Point, a: u64, b: u64, ops: &mut u64| -> (G::Point, u64, u64) {
            let idx = (group.partition_hash(pt) ^ (attempt as usize)) & (W - 1);
            *ops += 1;
            (
                group.add(pt, step_pt[idx]),
                add_mod(a, step_a[idx], n),
                add_mod(b, step_b[idx], n),
            )
        };

        let max_steps = 40 * ((n as f64).sqrt() as u64 + 16);
        for _ in 0..max_steps {
            let t1 = step(tx, ta, tb, &mut ops);
            tx = t1.0;
            ta = t1.1;
            tb = t1.2;
            let h1 = step(hx, ha, hb, &mut ops);
            let h2 = step(h1.0, h1.1, h1.2, &mut ops);
            hx = h2.0;
            ha = h2.1;
            hb = h2.2;
            if tx == hx {
                let db = sub_mod(hb, tb, n);
                if db != 0 {
                    let da = sub_mod(ta, ha, n);
                    let k = mul_mod(da, inv_mod(db, n), n);
                    if group.mul(k, g) == q {
                        return Some((k, ops));
                    }
                }
                break;
            }
        }
    }
    None
}

pub fn benchmark_rho_w16<G: PrimeOrderGroup>(
    group: &G,
    g: G::Point,
    trials: usize,
    seed: u64,
) -> RhoBenchSummary {
    let n = group.order();
    let mut rng = SplitMix64::new(seed);
    let mut counts = Vec::with_capacity(trials);
    let mut solved = 0usize;
    for t in 0..trials {
        let k_secret = 1 + rng.gen_range(n - 1);
        let q = group.mul(k_secret, g);
        if let Some((k_rec, ops)) = solve_rho_w16(group, g, q, seed ^ ((t as u64 + 1) * 0x517cc1b7)) {
            assert_eq!(k_rec, k_secret, "Pollard rho recovered wrong discrete log");
            solved += 1;
            counts.push(ops);
        }
    }
    counts.sort_unstable();
    let mean = if counts.is_empty() {
        0.0
    } else {
        counts.iter().sum::<u64>() as f64 / counts.len() as f64
    };
    let median = if counts.is_empty() {
        0.0
    } else if counts.len() % 2 == 1 {
        counts[counts.len() / 2] as f64
    } else {
        0.5 * (counts[counts.len() / 2 - 1] + counts[counts.len() / 2]) as f64
    };
    let theo = (std::f64::consts::FRAC_PI_2 * (n as f64)).sqrt();
    RhoBenchSummary {
        trials,
        solved,
        mean_group_ops: mean,
        median_group_ops: median,
        theoretical_sqrt_pi_n_over_2: theo,
    }
}
