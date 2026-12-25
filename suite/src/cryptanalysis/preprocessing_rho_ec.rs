//! Precomputed-table Pollard rho: the distinguished-point time–memory–data
//! tradeoff for the discrete logarithm on a fixed group.
//!
//! This is the generic online/offline layer behind the "online" cost figure
//! quoted for fixed-curve challenges: one precomputation is amortised over
//! many targets on the same generator `P` of order `n`.
//!
//! # References
//!
//! - M. Lee, J. H. Cheon, J. Hong, *Accelerating ID-based encryption based on
//!   trapdoor DL using pre-computation* (PKI 2011).
//! - J. Mihalcik, dissertation (2010).
//! - D. J. Bernstein, T. Lange, *Computing small discrete logarithms faster*
//!   (INDOCRYPT 2012) and *Non-uniform cracks in the concrete: the power of
//!   free precomputation* (ASIACRYPT 2013).
//! - P. C. van Oorschot, M. J. Wiener, *Parallel collision search with
//!   cryptanalytic applications* (J. Cryptology 1999), distinguished points.
//!
//! # Algorithm
//!
//! Fix `P` of order `n`. An r-adding walk on the group adds a fixed multiple
//! `[s_j]P` determined by a bucket `j = bucket(key(X))` of the current point
//! `X`. Every step records the multiple `a` so `X = [a]P` (offline) or
//! `c` so `X = Q + [c]P` (online, for target `Q`).
//!
//! **Precomputation.** Start a walk at a random known multiple `[a0]P` and
//! follow the walk until a distinguished point (DP) — a point whose key hash
//! has `dp_bits` low bits zero. Store `DP -> a`. After `W` total walk steps
//! the table holds about `T = W / 2^dp_bits` entries.
//!
//! **Online phase.** For a new target `Q`, start at `Q + [c0]P` (the first
//! attempt has `c0 = 0`) and follow the *same* walk. When a DP is reached,
//! look its key up in the table. A hit with stored scalar `a` gives
//! `Q + [c]P = [a]P`, so `log_P Q = a - c (mod n)`; the answer is verified
//! by `[a - c]P == Q`. A miss restarts the walk from a fresh offset.
//!
//! With the table covering `T` of the `n / 2^dp_bits` DPs, an online walk
//! reaches a stored DP in about `2^dp_bits * (n / 2^dp_bits) / T = n / T`
//! steps on average — the Bernstein–Lange `W * A = n` tradeoff, valid while
//! the table is large enough that `A < sqrt(n)` and the walks fit.

use std::collections::hash_map::DefaultHasher;
use std::collections::HashMap;
use std::hash::{Hash, Hasher};

use num_bigint::{BigUint, RandBigInt};
use num_traits::{One, Zero};
use rand::rngs::StdRng;
use rand::SeedableRng;

use crate::ecc::curve::CurveParams;
use crate::ecc::point::Point;

/// Parameters of the r-adding walk and its distinguished-point rule.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct WalkParams {
    /// Number of r-adding buckets; must be a power of two (≥ 2).
    pub buckets: u32,
    /// A point is distinguished when the low `dp_bits` bits of the hash of
    /// its key are zero; the per-step DP probability is `2^-dp_bits`.
    /// `0` makes every point distinguished.
    pub dp_bits: u32,
    /// Seed of the walk (step multipliers and walk start points).
    pub seed: u64,
}

impl WalkParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.buckets < 2 || !self.buckets.is_power_of_two() {
            return Err(format!(
                "walk buckets must be a power of two ≥ 2, got {}",
                self.buckets
            ));
        }
        if self.dp_bits > 63 {
            return Err(format!("walk dp_bits must be ≤ 63, got {}", self.dp_bits));
        }
        Ok(())
    }

    /// The hash word of a table key.
    pub fn hash_key<K: Hash>(key: &K) -> u64 {
        let mut h = DefaultHasher::new();
        key.hash(&mut h);
        h.finish()
    }

    /// Bucket of a point, from the high bits of its key hash (kept disjoint
    /// from the low `dp_bits` used by [`Self::is_dp`]).
    pub fn bucket_of<K: Hash>(&self, key: &K) -> usize {
        let h = Self::hash_key(key);
        let shift = self.dp_bits.min(63);
        ((h >> shift) as usize) & (self.buckets as usize - 1)
    }

    /// Distinguished-point predicate: the low `dp_bits` hash bits are zero.
    pub fn is_dp<K: Hash>(&self, key: &K) -> bool {
        if self.dp_bits == 0 {
            return true;
        }
        let mask = (1u64 << self.dp_bits) - 1;
        Self::hash_key(key) & mask == 0
    }

    /// The r-adding step multipliers `s_j` (1 ≤ s_j < order), derived
    /// deterministically from `seed`. The same multipliers drive the
    /// precomputation and every online walk, which is what makes trails meet.
    pub fn step_multipliers(&self, order: &BigUint) -> Vec<BigUint> {
        let mut rng = StdRng::seed_from_u64(self.seed ^ 0x9E37_79B9_7F4A_7C15);
        let one = BigUint::one();
        (0..self.buckets)
            .map(|_| rng.gen_biguint_range(&one, order))
            .collect()
    }
}

/// Budget of the offline precomputation.
#[derive(Clone, Debug)]
pub struct PrecomputeOptions {
    pub walk: WalkParams,
    /// Total walk steps (group additions) allowed for the table.
    pub max_steps: u64,
    /// Table capacity in distinguished points.
    pub max_entries: usize,
    /// Longest single walk before it is abandoned (cycle escape).
    pub max_walk_steps: u64,
}

impl Default for PrecomputeOptions {
    fn default() -> Self {
        Self {
            walk: WalkParams {
                buckets: 32,
                dp_bits: 12,
                seed: 1,
            },
            max_steps: 1 << 20,
            max_entries: 1 << 16,
            max_walk_steps: 1 << 22,
        }
    }
}

/// One row of the precomputed table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TableEntry {
    /// Discrete log of the distinguished point: `DP = [scalar]P`, mod order.
    pub scalar: BigUint,
    /// Walk length (group additions) from the walk's start to this DP.
    pub steps: u64,
    /// Index of the walk that first reached this DP.
    pub walker: u64,
    /// The walk's starting scalar `a0` (`start = [a0]P`).
    pub start_scalar: BigUint,
}

/// Offline counters for one precomputation.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PrecomputeStats {
    /// Walk steps (group additions) spent.
    pub steps: u64,
    /// Scalar multiplications spent (r step points + one per walk start).
    pub scalar_muls: u64,
    /// Walks started.
    pub walks: u64,
    /// Table entries stored (`table.len()` at the end).
    pub entries: usize,
    /// Distinguished points reached that were already in the table.
    pub duplicate_dps: u64,
    /// Walks abandoned at `max_walk_steps` without a DP.
    pub capped_walks: u64,
    /// True when the run stopped at a budget/capacity limit.
    pub budget_exhausted: bool,
}

/// Result of the offline phase.
#[derive(Clone, Debug)]
pub struct PrecomputedTable<K> {
    pub walk: WalkParams,
    pub entries: HashMap<K, TableEntry>,
    pub stats: PrecomputeStats,
}

impl<K> PrecomputedTable<K> {
    pub fn len(&self) -> usize {
        self.entries.len()
    }
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }
}

/// Build the distinguished-point table for the fixed generator `P`.
///
/// `mul_gen(k)` returns `[k]P`, `add(x, y)` is the group law, and
/// `key(x)` is a hashable canonical key of a group element (for an elliptic
/// curve, the affine coordinates).
pub fn precompute<K, G, FAdd, FMul, FKey>(
    order: &BigUint,
    add: FAdd,
    mul_gen: FMul,
    key: FKey,
    opts: &PrecomputeOptions,
) -> Result<PrecomputedTable<K>, String>
where
    K: Eq + Hash,
    FAdd: Fn(&G, &G) -> G,
    FMul: Fn(&BigUint) -> G,
    FKey: Fn(&G) -> K,
{
    opts.walk.validate()?;
    if order <= &BigUint::one() {
        return Err("group order must be ≥ 2".into());
    }
    let steps_s = opts.walk.step_multipliers(order);
    // The step points [s_j]P, paid once.
    let step_points: Vec<G> = steps_s.iter().map(&mul_gen).collect();
    let mut stats = PrecomputeStats {
        scalar_muls: opts.walk.buckets as u64,
        ..PrecomputeStats::default()
    };
    let mut rng = StdRng::seed_from_u64(opts.walk.seed ^ 0xA076_1D64_78BD_642F);
    let mut entries: HashMap<K, TableEntry> = HashMap::new();
    let mut walker: u64 = 0;
    'walks: while stats.steps < opts.max_steps && entries.len() < opts.max_entries {
        let start_scalar = rng.gen_biguint_below(order);
        let mut x = mul_gen(&start_scalar);
        stats.scalar_muls += 1;
        let mut a = start_scalar.clone();
        let mut steps = 0u64;
        walker += 1;
        stats.walks += 1;
        loop {
            let k = key(&x);
            if opts.walk.is_dp(&k) {
                entries.entry(k).or_insert_with(|| TableEntry {
                    scalar: a.clone(),
                    steps,
                    walker,
                    start_scalar: start_scalar.clone(),
                });
                break;
            }
            if steps >= opts.max_walk_steps {
                stats.capped_walks += 1;
                break;
            }
            if stats.steps >= opts.max_steps {
                break 'walks;
            }
            let j = opts.walk.bucket_of(&k);
            x = add(&x, &step_points[j]);
            a = (&a + &steps_s[j]) % order;
            steps += 1;
            stats.steps += 1;
        }
    }
    stats.entries = entries.len();
    stats.budget_exhausted = stats.steps >= opts.max_steps || entries.len() >= opts.max_entries;
    Ok(PrecomputedTable {
        walk: opts.walk.clone(),
        entries,
        stats,
    })
}

/// Budget of one online solve.
#[derive(Clone, Debug)]
pub struct OnlineOptions {
    /// Total walk steps (group additions) allowed across all attempts.
    pub max_steps: u64,
    /// Longest single attempt before restarting.
    pub max_walk_steps: u64,
    /// Attempts (random offsets of Q) allowed.
    pub max_restarts: u32,
}

impl Default for OnlineOptions {
    fn default() -> Self {
        Self {
            max_steps: 1 << 22,
            max_walk_steps: 1 << 22,
            max_restarts: 8,
        }
    }
}

/// Result of the online phase.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct OnlineReport {
    /// The recovered discrete log, when found.
    pub scalar: Option<BigUint>,
    /// Walk steps (group additions) spent.
    pub steps: u64,
    /// Scalar multiplications spent (one per non-first attempt's offset).
    pub scalar_muls: u64,
    /// Attempts started.
    pub attempts: u32,
    /// Distinguished points reached (table lookups), hit or miss.
    pub dp_lookups: u64,
    /// Distinguished points whose key was in the table.
    pub dp_hits: u64,
    /// True when the recovered scalar was verified by `[log]P == Q`.
    pub verified: bool,
    /// Why the solve stopped without an answer.
    pub reason: Option<String>,
}

/// The online phase: recover `log_P Q` for `target = Q` using the table.
///
/// The walk, bucket function and DP predicate are the table's; the caller
/// must pass the same `add`, `mul_gen`, `key` closures and `order` that
/// built the table.
#[allow(clippy::too_many_arguments)]
pub fn online<K, G, FAdd, FMul, FKey>(
    target: &G,
    order: &BigUint,
    add: FAdd,
    mul_gen: FMul,
    key: FKey,
    table: &PrecomputedTable<K>,
    opts: &OnlineOptions,
) -> Result<OnlineReport, String>
where
    K: Eq + Hash,
    G: Clone + PartialEq,
    FAdd: Fn(&G, &G) -> G,
    FMul: Fn(&BigUint) -> G,
    FKey: Fn(&G) -> K,
{
    table.walk.validate()?;
    if order <= &BigUint::one() {
        return Err("group order must be ≥ 2".into());
    }
    if table.entries.is_empty() {
        return Ok(OnlineReport {
            reason: Some("empty precomputed table".into()),
            ..OnlineReport::default()
        });
    }
    let steps_s = table.walk.step_multipliers(order);
    let step_points: Vec<G> = steps_s.iter().map(&mul_gen).collect();
    let mut report = OnlineReport {
        scalar_muls: table.walk.buckets as u64,
        ..OnlineReport::default()
    };
    let mut rng = StdRng::seed_from_u64(table.walk.seed ^ 0x2545_F491_4F6C_DD1D);
    let zero = BigUint::zero();

    for attempt in 0..opts.max_restarts.max(1) {
        if report.steps >= opts.max_steps {
            break;
        }
        report.attempts += 1;
        let (mut x, mut c) = if attempt == 0 {
            ((*target).clone(), zero.clone())
        } else {
            let c0 = rng.gen_biguint_below(order);
            let x = add(target, &mul_gen(&c0));
            report.scalar_muls += 1;
            (x, c0)
        };
        let mut steps = 0u64;
        loop {
            let k = key(&x);
            if table.walk.is_dp(&k) {
                report.dp_lookups += 1;
                if let Some(entry) = table.entries.get(&k) {
                    report.dp_hits += 1;
                    // Q + [c]P = [entry.scalar]P  =>  Q = [entry.scalar - c]P.
                    let candidate = (&entry.scalar + order - (&c % order)) % order;
                    if mul_gen(&candidate) == *target {
                        report.scalar = Some(candidate);
                        report.verified = true;
                        return Ok(report);
                    }
                }
                break; // miss: restart from a fresh offset
            }
            if steps >= opts.max_walk_steps || report.steps >= opts.max_steps {
                break;
            }
            let j = table.walk.bucket_of(&k);
            x = add(&x, &step_points[j]);
            c = (&c + &steps_s[j]) % order;
            steps += 1;
            report.steps += 1;
        }
        if report.steps >= opts.max_steps {
            break;
        }
    }
    if report.scalar.is_none() {
        report.reason = Some("online budget exhausted without a table hit".into());
    }
    Ok(report)
}

/// Canonical table key of an elliptic-curve point: `(0, 0, 0)` for the
/// point at infinity, `(1, x, y)` for an affine point.
pub fn ec_point_key(p: &Point) -> (u8, BigUint, BigUint) {
    match p {
        Point::Affine { x, y } => (1, x.value.clone(), y.value.clone()),
        Point::Infinity => (0, BigUint::zero(), BigUint::zero()),
    }
}

/// Precompute a distinguished-point table on the exact curve `curve`
/// (generator `curve.generator()`, group order `curve.n`).
pub fn precompute_curve(
    curve: &CurveParams,
    opts: &PrecomputeOptions,
) -> Result<PrecomputedTable<(u8, BigUint, BigUint)>, String> {
    let a = curve.a_fe();
    let g = curve.generator();
    precompute(
        &curve.n,
        |x: &Point, y: &Point| x.add(y, &a),
        |k: &BigUint| g.scalar_mul(k, &a),
        ec_point_key,
        opts,
    )
}

/// Online solve on `curve`: recover `log_P Q` for `target` using a table
/// built by [`precompute_curve`] with the same curve and walk seed.
pub fn online_curve(
    curve: &CurveParams,
    target: &Point,
    table: &PrecomputedTable<(u8, BigUint, BigUint)>,
    opts: &OnlineOptions,
) -> Result<OnlineReport, String> {
    let a = curve.a_fe();
    let g = curve.generator();
    online(
        target,
        &curve.n,
        |x: &Point, y: &Point| x.add(y, &a),
        |k: &BigUint| g.scalar_mul(k, &a),
        ec_point_key,
        table,
        opts,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Toy prime-order curve used by the cheon attack tests: #E(F_211) = 199.
    fn toy_curve() -> CurveParams {
        CurveParams {
            name: "precomp-rho-199",
            p: BigUint::from(211u32),
            a: BigUint::zero(),
            b: BigUint::from(2u32),
            gx: BigUint::from(4u32),
            gy: BigUint::from(53u32),
            n: BigUint::from(199u32),
            h: 1,
        }
    }

    fn point_key(p: &Point) -> (BigUint, BigUint) {
        match p {
            Point::Affine { x, y } => (x.value.clone(), y.value.clone()),
            Point::Infinity => (BigUint::zero(), BigUint::zero()),
        }
    }

    fn setup(curve: &CurveParams) -> (crate::ecc::field::FieldElement, Point) {
        (curve.a_fe(), curve.generator())
    }

    #[test]
    fn walk_params_bucket_and_dp_are_disjoint_and_deterministic() {
        let (a_fe, g) = setup(&toy_curve());
        let w = WalkParams {
            buckets: 32,
            dp_bits: 4,
            seed: 7,
        };
        w.validate().unwrap();
        let k = point_key(&g);
        assert_eq!(w.bucket_of(&k), w.bucket_of(&k));
        assert!(w.bucket_of(&k) < 32);
        let n = BigUint::from(199u32);
        let s1 = w.step_multipliers(&n);
        let s2 = w.step_multipliers(&n);
        assert_eq!(s1, s2);
        assert_eq!(s1.len(), 32);
        assert!(s1.iter().all(|s| s >= &BigUint::one() && s < &n));
        // Step points are on the curve.
        for s in &s1 {
            let p = g.scalar_mul(s, &a_fe);
            assert!(matches!(p, Point::Affine { .. }));
        }
    }

    #[test]
    fn precompute_and_online_recover_planted_logs() {
        let curve = toy_curve();
        let order = curve.n.clone();
        let opts = PrecomputeOptions {
            walk: WalkParams {
                buckets: 16,
                dp_bits: 3,
                seed: 11,
            },
            max_steps: 5000,
            max_entries: 8,
            max_walk_steps: 500,
        };
        let table = precompute_curve(&curve, &opts).unwrap();
        assert!(!table.is_empty());
        assert!(table.len() <= 8);
        assert_eq!(table.stats.entries, table.len());
        // Every stored entry is a real DP with a correct log.
        for (k, e) in &table.entries {
            let p = curve.generator().scalar_mul(&e.scalar, &curve.a_fe());
            assert_eq!(&ec_point_key(&p), k);
            assert!(opts.walk.is_dp(k));
        }
        // Planted known answers: Q = [x]P for a spread of scalars.
        let online_opts = OnlineOptions {
            max_steps: 200_000,
            max_walk_steps: 1000,
            max_restarts: 64,
        };
        for x in [1u32, 2, 3, 17, 42, 100, 198] {
            let target = curve.generator().scalar_mul(&BigUint::from(x), &curve.a_fe());
            let rep = online_curve(&curve, &target, &table, &online_opts).unwrap();
            let sol = rep.scalar.expect("online phase must recover the planted log");
            assert!(rep.verified);
            assert_eq!(sol, BigUint::from(x) % &order, "wrong log for x={x}");
        }
    }

    #[test]
    fn precompute_table_covers_a_larger_toy_curve() {
        // y^2 = x^3 + 3x + 6 over F_10007, #E = 10039 prime.
        let curve = CurveParams {
            name: "precomp-rho-10039",
            p: BigUint::from(10007u32),
            a: BigUint::from(3u32),
            b: BigUint::from(6u32),
            gx: BigUint::from(5u32),
            gy: BigUint::from(4270u32),
            n: BigUint::from(10039u32),
            h: 1,
        };
        assert_eq!(curve.generator().scalar_mul(&curve.n, &curve.a_fe()), Point::Infinity);
        let opts = PrecomputeOptions {
            walk: WalkParams {
                buckets: 32,
                dp_bits: 4,
                seed: 5,
            },
            max_steps: 30_000,
            max_entries: 200,
            max_walk_steps: 2000,
        };
        let table = precompute_curve(&curve, &opts).unwrap();
        assert!(table.len() >= 100, "table too small: {}", table.len());
        let online_opts = OnlineOptions {
            max_steps: 200_000,
            max_walk_steps: 5000,
            max_restarts: 64,
        };
        let mut recovered = 0usize;
        for x in [1u32, 7, 99, 1234, 5000, 10000, 10038] {
            let target = curve.generator().scalar_mul(&BigUint::from(x), &curve.a_fe());
            let rep = online_curve(&curve, &target, &table, &online_opts).unwrap();
            if let Some(sol) = rep.scalar {
                assert!(rep.verified);
                assert_eq!(sol, BigUint::from(x));
                recovered += 1;
            }
        }
        assert_eq!(recovered, 7, "online phase missed planted targets");
    }

    #[test]
    fn empty_table_is_refused_and_wrong_table_is_not_verified() {
        let curve = toy_curve();
        let (a_fe, g) = setup(&curve);
        let order = curve.n.clone();
        let empty: PrecomputedTable<(BigUint, BigUint)> = PrecomputedTable {
            walk: WalkParams {
                buckets: 8,
                dp_bits: 2,
                seed: 1,
            },
            entries: HashMap::new(),
            stats: PrecomputeStats::default(),
        };
        let target = g.scalar_mul(&BigUint::from(5u32), &a_fe);
        let rep = online::<(BigUint, BigUint), Point, _, _, _>(
            &target,
            &order,
            |p, q| p.add(q, &a_fe),
            |k| g.scalar_mul(k, &a_fe),
            point_key,
            &empty,
            &OnlineOptions::default(),
        )
        .unwrap();
        assert!(rep.scalar.is_none());
        assert!(rep.reason.is_some());

        let mut bad = HashMap::new();
        // A table entry with the right key but a wrong scalar: the verifier
        // must reject it rather than return an unverified scalar.
        let dp_target = {
            let walk = WalkParams {
                buckets: 8,
                dp_bits: 0,
                seed: 1,
            };
            let mut p = target.clone();
            let steps = walk.step_multipliers(&order);
            for _ in 0..3 {
                let j = walk.bucket_of(&point_key(&p));
                let sp = g.scalar_mul(&steps[j], &a_fe);
                p = p.add(&sp, &a_fe);
            }
            p
        };
        bad.insert(
            point_key(&dp_target),
            TableEntry {
                scalar: BigUint::from(0u32), // wrong log
                steps: 0,
                walker: 0,
                start_scalar: BigUint::zero(),
            },
        );
        let lying = PrecomputedTable {
            walk: WalkParams {
                buckets: 8,
                dp_bits: 0,
                seed: 1,
            },
            entries: bad,
            stats: PrecomputeStats::default(),
        };
        let rep = online::<(BigUint, BigUint), Point, _, _, _>(
            &target,
            &order,
            |p, q| p.add(q, &a_fe),
            |k| g.scalar_mul(k, &a_fe),
            point_key,
            &lying,
            &OnlineOptions {
                max_steps: 4,
                max_walk_steps: 4,
                max_restarts: 1,
            },
        )
        .unwrap();
        assert!(rep.scalar.is_none(), "a wrong table scalar must not verify");
        assert!(!rep.verified);
    }
}
