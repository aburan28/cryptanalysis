//! Empirical distinguished-point precomputation time–memory–data tradeoff.
//!
//! This measures, on a toy prime-field curve, the classic precomputation law
//! for parallel distinguished-point collision search (van Oorschot–Wiener
//! 1999; Bernstein–Lange 2013, "Non-uniform cracks in the concrete"):
//! investing `P` steps of **target-independent** offline walking (from pure
//! multiples of `G`) lets each subsequent single-target solve finish in
//!
//! ```text
//!     A ≈ min( sqrt(pi*n/2),  c * n / P )
//! ```
//!
//! online steps.  The first term is the `sqrt(n)` floor: with no useful table a
//! single walk self-collides after `~sqrt(pi*n/2)` steps.  Precomputation only
//! buys anything once `P > sqrt(n)`, after which the online cost falls toward
//! `n/P` and the per-target speedup grows like `P / sqrt(n)`.  The product
//! `A * P` is then `~c * n`, independent of `P`.
//!
//! The walk is a plain r-adding walk on `G`-multiples (no automorphism fold,
//! no best-of-two): every jump adds a fixed multiple of `G`, so the `Q`
//! coefficient of a walker is invariant and a collision between an online
//! walker (started at `a·G + Q`) and either the offline table or the online
//! walker's own history yields the discrete log directly.  **Every** recovered
//! log is checked as `[d]·G == Q` before it counts; an unverified recovery is
//! discarded.  The negation lever (the `sqrt(2)` fold) is screened and measured
//! elsewhere (`docs/ecdlp-structural-screen-20261226.md`); it is deliberately
//! left out here so the precomputation law is isolated.
//!
//! Controls built in:
//!   * **baseline** — the same online solver with an *empty* offline table;
//!     it must still solve, via self-collision, at the `sqrt(n)` floor.
//!   * **sterile table (negative control)** — an offline table of the same size
//!     filled with fabricated distinguished points that are *not* real
//!     `G`-multiples.  Online walkers hit those x-coordinates at the same rate
//!     but the recovered `d` fails `[d]·G == Q`, so the solver falls back to
//!     self-collision.  The online cost must match the baseline: no speedup
//!     comes from merely populating a hash map.
//!
//! Toy tier; `[pcc:unverified]` until replayed by the harness.

use std::collections::HashMap;

use rand::rngs::StdRng;
use rand::{Rng, SeedableRng};

use crate::cryptanalysis::bsgs_fast::FastPoint;
use crate::cryptanalysis::ec_index_calculus_curves::CurveKind;
use crate::cryptanalysis::prime_orbit_index_calculus::{generate_instance, OrbitCurve, ScaledShape};

/// 32-way partition of the walk, independent of the private one in
/// `prime_rho_unified` (same SplitMix64 finaliser).
fn partition(x: u64) -> usize {
    let mut z = x.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    z ^= z >> 30;
    (z as usize) & 31
}

#[inline]
fn is_distinguished(x: u64, dp_bits: u32) -> bool {
    dp_bits == 0 || x & ((1u64 << dp_bits) - 1) == 0
}

#[inline]
fn add_mod(a: u64, b: u64, n: u64) -> u64 {
    ((a as u128 + b as u128) % n as u128) as u64
}

/// A fixed jump table of `G`-multiples shared by the offline and online phases.
struct Jumps {
    points: Vec<FastPoint>,
    coeffs: Vec<u64>,
}

impl Jumps {
    fn build(c: &OrbitCurve, seed: u64) -> Self {
        let mut rng = StdRng::seed_from_u64(seed ^ 0x6a75_6d70_5f74_626c);
        let (mut points, mut coeffs) = (Vec::with_capacity(32), Vec::with_capacity(32));
        for _ in 0..32 {
            let u = rng.gen_range(1..c.r);
            points.push(c.mul_g(u));
            coeffs.push(u);
        }
        Self { points, coeffs }
    }
}

/// One r-adding step: `point += jumps[part(x)]`, `a += coeff (mod n)`.
#[inline]
fn step(c: &OrbitCurve, jumps: &Jumps, point: FastPoint, a: u64) -> (FastPoint, u64) {
    let j = partition(point.x);
    let next = c.fast.add(point, jumps.points[j]);
    (next, add_mod(a, jumps.coeffs[j], c.r))
}

/// A stored distinguished point: its `G`-coefficient, `Q`-coefficient, and the
/// `y`-coordinate (to tell a point from its negation when x collides).
#[derive(Clone, Copy)]
struct Entry {
    a: u64,
    b: u64,
    y: u64,
}

/// A target-independent offline table of distinguished `G`-multiples.
pub struct PrecomputeTable {
    map: HashMap<u64, Entry>,
    /// Offline walk steps spent building it.
    pub steps: u64,
    /// Distinct distinguished points stored.
    pub size: usize,
}

impl PrecomputeTable {
    /// Walk from fresh random multiples of `G` (so `b = 0`) until `target_dps`
    /// distinct distinguished points are stored, or `max_steps` is hit.
    pub fn build(
        c: &OrbitCurve,
        jumps: &Jumps,
        dp_bits: u32,
        target_dps: usize,
        seed: u64,
        max_steps: u64,
    ) -> Self {
        let mut map: HashMap<u64, Entry> = HashMap::new();
        let mut steps = 0u64;
        if target_dps == 0 {
            return Self { map, steps, size: 0 };
        }
        let mut rng = StdRng::seed_from_u64(seed ^ 0x6f66_666c_696e_6565);
        let cap = 50u64 << dp_bits; // a DP is expected every 2^dp_bits steps
        // van Oorschot–Wiener segments: seed a·G, walk to a DP, store it, reseed.
        while map.len() < target_dps && steps < max_steps {
            let mut a = rng.gen_range(1..c.r);
            let mut point = c.mul_g(a);
            let mut seg = 0u64;
            loop {
                let (np, na) = step(c, jumps, point, a);
                point = np;
                a = na;
                steps += 1;
                seg += 1;
                if point.infinity || seg > cap {
                    break; // abandon this segment, reseed
                }
                if is_distinguished(point.x, dp_bits) {
                    map.entry(point.x).or_insert(Entry {
                        a,
                        b: 0,
                        y: point.y,
                    });
                    break;
                }
            }
        }
        let size = map.len();
        Self { map, steps, size }
    }

    /// A sterile table (negative control): `target_dps` fabricated entries at
    /// distinguished x-coordinates that are **not** real `G`-multiples. Hitting
    /// one yields a `d` that fails `[d]·G == Q`.
    fn sterile(c: &OrbitCurve, dp_bits: u32, target_dps: usize, seed: u64) -> Self {
        let mut map: HashMap<u64, Entry> = HashMap::new();
        let mut rng = StdRng::seed_from_u64(seed ^ 0x73_7465_7269_6c65);
        let mask = if dp_bits == 0 { 0 } else { (1u64 << dp_bits) - 1 };
        while map.len() < target_dps {
            // a distinguished x: low dp_bits zero, otherwise arbitrary in-field
            let x = (rng.gen_range(0..c.r) & !mask) % c.fast.f.modulus();
            map.insert(
                x,
                Entry {
                    a: rng.gen_range(0..c.r),
                    b: 0,
                    y: rng.gen_range(0..c.fast.f.modulus()),
                },
            );
        }
        Self {
            steps: 0,
            size: map.len(),
            map,
        }
    }
}

/// Outcome of one online single-target solve.
#[derive(Clone, Copy, Debug)]
pub struct OnlineSolve {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub steps: u64,
    /// true if the solving collision came from the offline table (vs. the
    /// online walker's own history).
    pub hit_table: bool,
}

/// Solve one target `q` online by van Oorschot–Wiener segments: each segment is
/// a fresh seed `a·G + b·Q` walked to its next distinguished point, then that DP
/// is checked against the offline `table` (whose entries have `b = 0`, so a hit
/// solves) and against the history of earlier segments (whose `b` differ, so a
/// repeat DP also solves — the `sqrt(n)` self-collision floor). Reseeding each
/// segment with a new `b` is essential: a single continuous walk keeps `b`
/// constant, so its self-collisions carry no information. Every candidate `d` is
/// verified `[d]·G == q`.
pub fn online_solve(
    c: &OrbitCurve,
    jumps: &Jumps,
    table: &PrecomputeTable,
    q: FastPoint,
    dp_bits: u32,
    seed: u64,
    max_steps: u64,
) -> OnlineSolve {
    let n = c.r;
    let mut rng = StdRng::seed_from_u64(seed ^ 0x6f6e_6c69_6e65_5f71);
    let mut seen: HashMap<u64, Entry> = HashMap::new();
    let cap = 50u64 << dp_bits;
    let mut steps = 0u64;
    while steps < max_steps {
        let (mut a, b) = (rng.gen_range(1..n), rng.gen_range(1..n));
        let mut point = c.fast.add(c.mul_g(a), c.fast.scalar_mul(q, b));
        let mut seg = 0u64;
        loop {
            let (np, na) = step(c, jumps, point, a);
            point = np;
            a = na;
            steps += 1;
            seg += 1;
            if point.infinity || seg > cap {
                break; // abandon this segment, reseed
            }
            if !is_distinguished(point.x, dp_bits) {
                continue;
            }
            let here = Entry { a, b, y: point.y };
            // offline table first, then self-history
            for (entry, from_table) in
                [(table.map.get(&point.x), true), (seen.get(&point.x), false)]
            {
                let Some(&other) = entry else { continue };
                if let Some(d) = solve(n, &here, &other) {
                    if c.mul_g(d) == q {
                        return OnlineSolve {
                            recovered: Some(d),
                            verified: true,
                            steps,
                            hit_table: from_table,
                        };
                    }
                }
            }
            seen.entry(point.x).or_insert(here);
            break; // segment ended at its DP, reseed
        }
    }
    OnlineSolve {
        recovered: None,
        verified: false,
        steps,
        hit_table: false,
    }
}

/// Recover `d` from two colliding walkers `here = a1·G + b1·Q` and
/// `other = a2·G + b2·Q` with the same distinguished x. If the y's agree the
/// points are equal; otherwise they are negatives. Returns `None` if the `Q`
/// coefficients are equal (no information).
fn solve(n: u64, here: &Entry, other: &Entry) -> Option<u64> {
    // same point:  a1·G + b1·Q == a2·G + b2·Q  =>  (b1−b2)·Q = (a2−a1)·G
    // negatives:   a1·G + b1·Q == −(a2·G + b2·Q) => (b1+b2)·Q = −(a1+a2)·G
    let (num, den) = if here.y == other.y {
        (sub_mod(other.a, here.a, n), sub_mod(here.b, other.b, n))
    } else {
        (
            sub_mod(0, add_mod(here.a, other.a, n), n),
            add_mod(here.b, other.b, n),
        )
    };
    let inv = inv_mod(den, n)?;
    Some(mul_mod(num, inv, n))
}

#[inline]
fn sub_mod(a: u64, b: u64, n: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + n - b
    }
}
#[inline]
fn mul_mod(a: u64, b: u64, n: u64) -> u64 {
    (a as u128 * b as u128 % n as u128) as u64
}
fn inv_mod(a: u64, n: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let (mut r0, mut r1) = (n as i128, (a % n) as i128);
    let (mut t0, mut t1) = (0i128, 1i128);
    while r1 != 0 {
        let q = r0 / r1;
        (r0, r1) = (r1, r0 - q * r1);
        (t0, t1) = (t1, t0 - q * t1);
    }
    if r0 != 1 {
        return None;
    }
    Some(((t0 % n as i128 + n as i128) % n as i128) as u64)
}

/// One `(precompute budget P)` row of the sweep: online cost averaged over
/// `targets` independent planted targets, for the real table and the sterile
/// control, plus the offline build cost.
#[derive(Clone, Debug)]
pub struct TmdRow {
    pub target_dps: usize,
    pub table_size: usize,
    pub precompute_steps: u64,
    /// per-target online steps, real table
    pub online_steps: Vec<u64>,
    /// per-target online steps, sterile control table
    pub control_steps: Vec<u64>,
    pub all_verified: bool,
    pub table_hits: usize,
}

/// Configuration for a full measurement.
#[derive(Clone, Debug)]
pub struct TmdConfig {
    pub bits: u32,
    pub dp_bits: u32,
    /// offline table sizes (distinct DPs) to sweep
    pub target_dps: Vec<usize>,
    /// independent planted targets per row
    pub targets: usize,
    pub seed: u64,
}

/// Result of a measurement, with the curve order the law is stated against.
#[derive(Clone, Debug)]
pub struct TmdReport {
    pub n: u64,
    pub sqrt_floor: f64,
    pub dp_bits: u32,
    pub rows: Vec<TmdRow>,
}

/// Run the full sweep on a freshly generated generic toy curve.
pub fn measure(cfg: &TmdConfig) -> Result<TmdReport, String> {
    let inst = generate_instance(ScaledShape::of_kind(CurveKind::Generic), cfg.bits, None, cfg.seed)?;
    let c = &inst.curve;
    let n = inst.certificate.subgroup_order;
    let jumps = Jumps::build(c, cfg.seed);
    let sqrt_floor = (std::f64::consts::PI * n as f64 / 2.0).sqrt();
    // generous online ceiling so the sqrt(n) floor is never clipped
    let max_online = (64.0 * sqrt_floor) as u64 + 1_000_000;
    let max_offline = n.saturating_mul(4).max(1_000_000);

    let mut rows = Vec::new();
    for (ri, &w) in cfg.target_dps.iter().enumerate() {
        let table = PrecomputeTable::build(c, &jumps, cfg.dp_bits, w, cfg.seed ^ (ri as u64 + 1), max_offline);
        let sterile = PrecomputeTable::sterile(c, cfg.dp_bits, table.size, cfg.seed ^ 0xA5A5 ^ ri as u64);
        let (mut online_steps, mut control_steps) = (Vec::new(), Vec::new());
        let (mut all_verified, mut table_hits) = (true, 0usize);
        for t in 0..cfg.targets {
            // plant an independent target d·G
            let d = StdRng::seed_from_u64(cfg.seed ^ 0xDEAD_0000 ^ ((ri as u64) << 20) ^ t as u64)
                .gen_range(1..n);
            let q = c.mul_g(d);
            let tseed = cfg.seed ^ 0xB0B0_0000 ^ ((ri as u64) << 24) ^ t as u64;
            let real = online_solve(c, &jumps, &table, q, cfg.dp_bits, tseed, max_online);
            let ctrl = online_solve(c, &jumps, &sterile, q, cfg.dp_bits, tseed, max_online);
            all_verified &= real.verified && real.recovered == Some(d);
            all_verified &= ctrl.verified && ctrl.recovered == Some(d);
            if real.hit_table {
                table_hits += 1;
            }
            online_steps.push(real.steps);
            control_steps.push(ctrl.steps);
        }
        rows.push(TmdRow {
            target_dps: w,
            table_size: table.size,
            precompute_steps: table.steps,
            online_steps,
            control_steps,
            all_verified,
            table_hits,
        });
    }
    Ok(TmdReport {
        n,
        sqrt_floor,
        dp_bits: cfg.dp_bits,
        rows,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn small_cfg() -> TmdConfig {
        TmdConfig {
            bits: 20,
            dp_bits: 4,
            // 0 = empty-table baseline (self-collision floor); a large final
            // table drives the online cost well below that floor.
            target_dps: vec![0, 256, 4096],
            targets: 8,
            seed: 20_261_226,
        }
    }

    #[test]
    fn every_recovered_log_verifies_against_q() {
        let rep = measure(&small_cfg()).expect("instance generated");
        for row in &rep.rows {
            assert!(
                row.all_verified,
                "row target_dps={} failed [d]G==Q verification",
                row.target_dps
            );
        }
    }

    #[test]
    fn baseline_sits_at_the_sqrt_n_floor() {
        // With an empty table (target_dps = 0), the online solve must finish by
        // self-collision in O(sqrt(n)): within a generous constant of the floor.
        let rep = measure(&small_cfg()).expect("instance");
        let base = &rep.rows[0];
        assert_eq!(base.table_size, 0);
        let mean: f64 =
            base.online_steps.iter().map(|&s| s as f64).sum::<f64>() / base.online_steps.len() as f64;
        assert!(
            mean < 40.0 * rep.sqrt_floor,
            "baseline online mean {mean} not near sqrt-floor {}",
            rep.sqrt_floor
        );
    }

    #[test]
    fn a_full_table_beats_the_baseline() {
        // The largest table (P well above sqrt(n)) must give a strictly lower
        // mean online cost than the empty-table baseline.
        let rep = measure(&small_cfg()).expect("instance");
        let mean = |r: &TmdRow| {
            r.online_steps.iter().map(|&s| s as f64).sum::<f64>() / r.online_steps.len() as f64
        };
        let base = mean(&rep.rows[0]);
        let full = mean(rep.rows.last().unwrap());
        assert!(
            full < base,
            "precompute mean {full} did not beat baseline {base}"
        );
    }

    #[test]
    fn the_sterile_control_shows_no_speedup() {
        // A table of fabricated DPs must not speed up the online solve: its
        // mean must stay near the baseline, never approach the real table's.
        let rep = measure(&small_cfg()).expect("instance");
        let mean = |v: &[u64]| v.iter().map(|&s| s as f64).sum::<f64>() / v.len() as f64;
        let full = rep.rows.last().unwrap();
        let real = mean(&full.online_steps);
        let ctrl = mean(&full.control_steps);
        assert!(
            ctrl > 2.0 * real,
            "sterile control mean {ctrl} too close to real table {real}: speedup is not real recovery"
        );
    }
}
