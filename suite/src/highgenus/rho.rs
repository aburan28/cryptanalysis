//! Pollard rho with distinguished points on any [`JacobianGroup`].
//!
//! Solves `Q = k·P` in a subgroup of known prime order `N`. `r`-adding walk
//! (`r` precomputed steps `a_j P + b_j Q`), the negation map on the quotient
//! by `±1` when the group supplies a representative choice (fruitless
//! 2-cycles are escaped by a doubling step), and a distinguished-point
//! table keyed by the hash of the representative. Several independent walks
//! run in sequence from random starts; the first collision between
//! distinct walks (or within one) that yields `b ≠ b'` gives
//! `k = (a − a')/(b' − b) mod N`, which is **verified** by `[k]P = Q`
//! before being returned. Costs are reported in group operations, taken
//! from the group's own counter.
//!
//! This is a reference solver for the higher-genus engines; it is not the
//! tuned prime-field `rho.negation_v5` of `crypto`, and makes no speed claim.
//!
//! # Parallel distinguished-point rho
//!
//! [`pollard_rho_parallel`] (and [`pollard_rho_parallel_with`]) run
//! `params.threads` workers that walk independently and share one
//! distinguished-point table. `threads == 1` is the serial walk above,
//! unchanged (same random stream, same result, same group-operation counts).
//! `pollard_rho` / `pollard_rho_classes` stay serial and refuse
//! `threads > 1`, because a generic `&G` cannot be cloned.
//!
//! **Why a group per worker.** The curves count operations in `Cell`s, so a
//! curve is `Send` but not `Sync`: workers cannot share one `&G`. The solver
//! therefore takes one group value per worker, moved into its thread:
//! `G: Clone` (the curve types derive `Clone`; no change to any trait or
//! curve) or a factory closure. No locking sits on the hot path and each
//! worker's counter is its own; the summed counters are exact.
//!
//! **Streams (policy `isogeny-labs/experiment-seeds/v1`).** Every random
//! input derives from `params.seed` by [`stream_seed`]: the first 8 bytes,
//! little endian, of `SHA-256(STREAM_DOMAIN || kind || master_le8 ||
//! index_le8)` with `STREAM_DOMAIN = "isogeny-labs/highgenus-rho/stream/v1"`,
//! `kind = 0, index = 0` for the shared branch table and `kind = 1, index =
//! worker` for worker `worker`. The 64-bit result seeds `rand 0.8.8`
//! `StdRng::seed_from_u64` (ChaCha12). A worker's walk stream depends only on
//! `(seed, worker)`, not on scheduling, thread count or machine. For
//! `threads > 1` the table stream replaces the serial path's single
//! `seed_from_u64(seed)` stream, so a parallel run is not a replay of the
//! serial one; which worker wins, and hence the counts, are scheduling
//! dependent, while the recovered logarithm is always verified.
//!
//! Negation map: as in the serial walk (representative choice, fruitless
//! 2-cycle escaped by a doubling). Automorphism classes are serial only.

use std::collections::HashMap;
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Mutex;

use num_bigint::BigUint;
use num_integer::Integer;
use num_traits::{One, Zero};
use rand::rngs::StdRng;
use rand::{RngCore, SeedableRng};
use sha2::{Digest, Sha256};

use super::{HgError, JacobianGroup};

/// Parameters of the walk.
#[derive(Clone, Debug)]
pub struct RhoParams {
    /// Number of precomputed branches.
    pub branches: usize,
    /// Distinguished-point rate `2^-dp_bits`.
    pub dp_bits: u32,
    /// Use the negation map (walk on classes modulo `±1`).
    pub negation_map: bool,
    /// Give up after this many group operations (0 = `64·sqrt(N)` guard).
    pub max_ops: u64,
    /// Maximum walk length before restarting (0 = `20·2^dp_bits`).
    pub max_walk_len: u64,
    /// RNG seed.
    pub seed: u64,
    /// Worker threads of [`pollard_rho_parallel`] (default 1 = the serial
    /// walk, bit-identical). `pollard_rho` / `pollard_rho_classes` reject
    /// values above 1.
    pub threads: usize,
}

impl Default for RhoParams {
    fn default() -> Self {
        Self {
            branches: 32,
            dp_bits: 0,
            negation_map: true,
            max_ops: 0,
            max_walk_len: 0,
            seed: 1,
            threads: 1,
        }
    }
}

/// Result of a solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub k: BigUint,
    /// Group operations spent in the walks (table setup excluded).
    pub walk_ops: u64,
    /// Group operations spent building the branch table.
    pub setup_ops: u64,
    /// Distinguished points stored.
    pub distinguished_points: usize,
    /// Independent walks started.
    pub walks: u64,
    /// `walk_ops / sqrt(N)`.
    pub s_walk: f64,
}

#[derive(Clone)]
struct Branch<E> {
    a: BigUint,
    b: BigUint,
    pt: E,
}

/// An automorphism `σ` of the group of order `m` acting on the subgroup of
/// order `N` as multiplication by `λ` (`λ^m ≡ 1 mod N`): the walk then runs
/// on classes `{±σ^i(x)}` of size `2m` (with the negation map) or `m`.
pub struct Automorphism<'a, E> {
    pub map: &'a dyn Fn(&E) -> E,
    pub lambda: BigUint,
    pub order: u32,
}

/// Counters of a class walk beyond the group operations.
#[derive(Clone, Debug, Default)]
pub struct ClassStats {
    /// Applications of the automorphism (each one field Frobenius per
    /// coefficient).
    pub automorphism_applications: u64,
}

/// Solve `q = k·p` in the cyclic subgroup of prime order `n` generated by `p`.
pub fn pollard_rho<G: JacobianGroup>(
    group: &G,
    p: &G::Elem,
    q: &G::Elem,
    n: &BigUint,
    params: &RhoParams,
) -> Result<RhoResult, HgError> {
    pollard_rho_classes(group, p, q, n, params, None).map(|(r, _)| r)
}

/// [`pollard_rho`] on classes under an automorphism (and the negation map
/// when `params.negation_map`): every point of the walk is replaced by the
/// class representative with the smallest hash among `±σ^i(x)`, and its
/// coefficients `(a, b)` are multiplied by `±λ^i`. With `aut = None` this is
/// the plain walk.
pub fn pollard_rho_classes<G: JacobianGroup>(
    group: &G,
    p: &G::Elem,
    q: &G::Elem,
    n: &BigUint,
    params: &RhoParams,
    aut: Option<&Automorphism<'_, G::Elem>>,
) -> Result<(RhoResult, ClassStats), HgError> {
    let mut cstats = ClassStats::default();
    if n.is_zero() || n.is_one() {
        return Err(HgError::Unsupported("subgroup order must exceed 1"));
    }
    if params.threads > 1 {
        return Err(HgError::Unsupported(
            "threads > 1 needs pollard_rho_parallel (one group per worker)",
        ));
    }
    let mut rng = StdRng::seed_from_u64(params.seed);
    let sqrt_n = n.sqrt();
    let aut_pows: Vec<BigUint> = match aut {
        Some(a) => {
            let mut v = vec![BigUint::one()];
            for _ in 1..a.order {
                let last = v.last().expect("non-empty");
                v.push((last * &a.lambda) % n);
            }
            v
        }
        None => vec![BigUint::one()],
    };
    let sqrt_f = sqrt_n.to_string().parse::<f64>().unwrap_or(1.0).max(1.0);
    let dp_bits = if params.dp_bits == 0 {
        // About sqrt(sqrt N)/4 points per DP: keeps the table small and walks short.
        ((sqrt_n.bits() as f64 / 2.0).floor() as u32)
            .saturating_sub(2)
            .min(24)
    } else {
        params.dp_bits
    };
    let dp_mask: u64 = if dp_bits == 0 {
        0
    } else {
        (1u64 << dp_bits) - 1
    };
    let max_ops = if params.max_ops == 0 {
        (sqrt_f * 64.0).max(1_000_000.0) as u64
    } else {
        params.max_ops
    };
    let max_walk_len = if params.max_walk_len == 0 {
        20u64 << dp_bits
    } else {
        params.max_walk_len
    };

    let start_ops = group.group_ops();
    // Branch table.
    let mut branches: Vec<Branch<G::Elem>> = Vec::with_capacity(params.branches);
    for _ in 0..params.branches.max(2) {
        let a = random_below(&mut rng, n);
        let b = random_below(&mut rng, n);
        let pt = group.add(&group.scalar_mul(&a, p), &group.scalar_mul(&b, q));
        branches.push(Branch { a, b, pt });
    }
    let setup_ops = group.group_ops() - start_ops;
    let r = branches.len() as u64;

    // Distinguished points: key → (a, b, walk id).
    let mut table: HashMap<u64, (BigUint, BigUint, u64)> = HashMap::new();
    let mut walks = 0u64;
    let walk_start_ops = group.group_ops();

    let neg = params.negation_map;
    let aut_apps = std::cell::Cell::new(0u64);
    // Normalise an element to its class representative, adjusting (a, b).
    let normalise = |x: G::Elem, a: &mut BigUint, b: &mut BigUint| -> G::Elem {
        if let Some(au) = aut {
            // Smallest hash among ±σ^i(x), i < m.
            let mut best: Option<(u64, usize, bool, G::Elem)> = None;
            let mut cur = x;
            for i in 0..au.order as usize {
                if i > 0 {
                    cur = (au.map)(&cur);
                    aut_apps.set(aut_apps.get() + 1);
                }
                let h = group.hash64(&cur);
                if best.as_ref().is_none_or(|b| h < b.0) {
                    best = Some((h, i, false, cur.clone()));
                }
                if neg {
                    let m = group.neg(&cur);
                    let hm = group.hash64(&m);
                    if best.as_ref().is_none_or(|b| hm < b.0) {
                        best = Some((hm, i, true, m));
                    }
                }
            }
            let (_, i, negated, rep) = best.expect("non-empty orbit");
            let f = &aut_pows[i];
            *a = (&*a * f) % n;
            *b = (&*b * f) % n;
            if negated {
                *a = (n - &*a) % n;
                *b = (n - &*b) % n;
            }
            return rep;
        }
        if neg && !group.is_negation_representative(&x) {
            *a = (n - &*a) % n;
            *b = (n - &*b) % n;
            group.neg(&x)
        } else {
            x
        }
    };

    loop {
        if group.group_ops() - walk_start_ops > max_ops {
            return Err(HgError::Exhausted("rho walk budget"));
        }
        walks += 1;
        let mut a = random_below(&mut rng, n);
        let mut b = random_below(&mut rng, n);
        let mut x = group.add(&group.scalar_mul(&a, p), &group.scalar_mul(&b, q));
        x = normalise(x, &mut a, &mut b);
        let mut len = 0u64;
        let mut prev_hash = u64::MAX;
        loop {
            len += 1;
            if len > max_walk_len {
                break; // restart from a fresh random point
            }
            let h = group.hash64(&x);
            if h & dp_mask == 0 {
                // Distinguished.
                if let Some((a2, b2, w2)) = table.get(&h) {
                    if *w2 != walks || (*a2 != a && *b2 != b) {
                        if let Some(k) = combine(&a, &b, a2, b2, n) {
                            let check = group.scalar_mul(&k, p);
                            if check == *q {
                                let walk_ops = group.group_ops() - walk_start_ops;
                                cstats.automorphism_applications = aut_apps.get();
                                return Ok((
                                    RhoResult {
                                        k,
                                        walk_ops,
                                        setup_ops,
                                        distinguished_points: table.len(),
                                        walks,
                                        s_walk: walk_ops as f64 / sqrt_f,
                                    },
                                    cstats,
                                ));
                            }
                        }
                        // Hash collision of distinct points, or useless relation: restart.
                        break;
                    }
                    // Same walk, same point: cycle; restart.
                    break;
                }
                table.insert(h, (a.clone(), b.clone(), walks));
            }
            let j = (h % r) as usize;
            let br = &branches[j];
            let mut na = (&a + &br.a) % n;
            let mut nb = (&b + &br.b) % n;
            let mut nx = group.add(&x, &br.pt);
            nx = normalise(nx, &mut na, &mut nb);
            let nh = group.hash64(&nx);
            if (neg || aut.is_some()) && nh == prev_hash {
                // Fruitless 2-cycle: escape by doubling.
                na = (&a * 2u32) % n;
                nb = (&b * 2u32) % n;
                nx = group.double(&x);
                nx = normalise(nx, &mut na, &mut nb);
            }
            prev_hash = h;
            a = na;
            b = nb;
            x = nx;
        }
    }
}

// ---------------------------------------------------------------------
// Parallel distinguished-point walk.
// ---------------------------------------------------------------------

/// Domain-separation string of [`stream_seed`].
pub const STREAM_DOMAIN: &[u8] = b"isogeny-labs/highgenus-rho/stream/v1";
/// `kind` of the shared branch-table stream.
pub const STREAM_TABLE: u8 = 0;
/// `kind` of a worker's walk stream (`index` = worker number).
pub const STREAM_WORKER: u8 = 1;
/// Mutex shards of the distinguished-point table.
const DP_SHARDS: usize = 16;

/// Versioned stable child seed: the first 8 bytes (little endian) of
/// `SHA-256(STREAM_DOMAIN || kind || master.to_le_bytes() ||
/// index.to_le_bytes())`.
pub fn stream_seed(master: u64, kind: u8, index: u64) -> u64 {
    let mut h = Sha256::new();
    h.update(STREAM_DOMAIN);
    h.update([kind]);
    h.update(master.to_le_bytes());
    h.update(index.to_le_bytes());
    let d = h.finalize();
    u64::from_le_bytes(d[..8].try_into().expect("32-byte digest"))
}

/// Result of [`pollard_rho_parallel`].
#[derive(Clone, Debug)]
pub struct ParallelRhoResult {
    /// The verified logarithm and the summed counts: `walk_ops` is the sum of
    /// `worker_ops` (verification multiplications included, as in the serial
    /// walk), `walks` the sum of `worker_walks`.
    pub result: RhoResult,
    /// Worker threads run.
    pub threads: usize,
    /// Group operations of each worker's walks.
    pub worker_ops: Vec<u64>,
    /// Walks started by each worker.
    pub worker_walks: Vec<u64>,
    /// Worker that found the verified logarithm.
    pub winner: usize,
}

/// Quantities derived from `(n, params)` exactly as in the serial walk.
struct Settings {
    sqrt_f: f64,
    dp_mask: u64,
    max_ops: u64,
    max_walk_len: u64,
}

fn settings(n: &BigUint, params: &RhoParams) -> Settings {
    let sqrt_n = n.sqrt();
    let sqrt_f = sqrt_n.to_string().parse::<f64>().unwrap_or(1.0).max(1.0);
    let dp_bits = if params.dp_bits == 0 {
        ((sqrt_n.bits() as f64 / 2.0).floor() as u32)
            .saturating_sub(2)
            .min(24)
    } else {
        params.dp_bits
    };
    Settings {
        sqrt_f,
        dp_mask: if dp_bits == 0 {
            0
        } else {
            (1u64 << dp_bits) - 1
        },
        max_ops: if params.max_ops == 0 {
            (sqrt_f * 64.0).max(1_000_000.0) as u64
        } else {
            params.max_ops
        },
        max_walk_len: if params.max_walk_len == 0 {
            20u64 << dp_bits
        } else {
            params.max_walk_len
        },
    }
}

/// The shared `r`-adding step table, from the table stream.
fn build_branch_table<G: JacobianGroup>(
    group: &G,
    p: &G::Elem,
    q: &G::Elem,
    n: &BigUint,
    params: &RhoParams,
) -> Vec<Branch<G::Elem>> {
    let mut rng = StdRng::seed_from_u64(stream_seed(params.seed, STREAM_TABLE, 0));
    (0..params.branches.max(2))
        .map(|_| {
            let a = random_below(&mut rng, n);
            let b = random_below(&mut rng, n);
            let pt = group.add(&group.scalar_mul(&a, p), &group.scalar_mul(&b, q));
            Branch { a, b, pt }
        })
        .collect()
}

/// One worker's private walk state (its own group, branch table and RNG).
struct Walker<'a, G: JacobianGroup> {
    group: G,
    p: G::Elem,
    q: G::Elem,
    n: &'a BigUint,
    branches: Vec<Branch<G::Elem>>,
    neg: bool,
    rng: StdRng,
    a: BigUint,
    b: BigUint,
    x: G::Elem,
    prev_hash: u64,
    len: u64,
    walk_no: u64,
}

impl<'a, G: JacobianGroup> Walker<'a, G> {
    fn new(
        group: G,
        p: &G::Elem,
        q: &G::Elem,
        n: &'a BigUint,
        branches: &[Branch<G::Elem>],
        params: &RhoParams,
        worker: usize,
    ) -> Self {
        let x = group.identity();
        Self {
            group,
            p: p.clone(),
            q: q.clone(),
            n,
            branches: branches.to_vec(),
            neg: params.negation_map,
            rng: StdRng::seed_from_u64(stream_seed(params.seed, STREAM_WORKER, worker as u64)),
            a: BigUint::zero(),
            b: BigUint::zero(),
            x,
            prev_hash: u64::MAX,
            len: 0,
            walk_no: 0,
        }
    }

    /// Class representative under the negation map (adjusting `(a, b)`), as
    /// in the serial walk.
    fn normalise(&self, x: G::Elem, a: &mut BigUint, b: &mut BigUint) -> G::Elem {
        let n = self.n;
        if self.neg && !self.group.is_negation_representative(&x) {
            *a = (n - &*a) % n;
            *b = (n - &*b) % n;
            self.group.neg(&x)
        } else {
            x
        }
    }

    /// Start a fresh walk at a random point `aP + bQ`.
    fn start_walk(&mut self) {
        self.walk_no += 1;
        let mut a = random_below(&mut self.rng, self.n);
        let mut b = random_below(&mut self.rng, self.n);
        let x = self.group.add(
            &self.group.scalar_mul(&a, &self.p),
            &self.group.scalar_mul(&b, &self.q),
        );
        self.x = self.normalise(x, &mut a, &mut b);
        self.a = a;
        self.b = b;
        self.len = 0;
        self.prev_hash = u64::MAX;
    }

    fn hash(&self) -> u64 {
        self.group.hash64(&self.x)
    }

    /// One `r`-adding step from the current point, whose hash is `h`.
    fn advance(&mut self, h: u64) {
        let n = self.n;
        let j = (h % self.branches.len() as u64) as usize;
        let mut na = (&self.a + &self.branches[j].a) % n;
        let mut nb = (&self.b + &self.branches[j].b) % n;
        let mut nx = self.group.add(&self.x, &self.branches[j].pt);
        nx = self.normalise(nx, &mut na, &mut nb);
        if self.neg && self.group.hash64(&nx) == self.prev_hash {
            // Fruitless 2-cycle: escape by doubling.
            na = (&self.a * 2u32) % n;
            nb = (&self.b * 2u32) % n;
            nx = self.group.double(&self.x);
            nx = self.normalise(nx, &mut na, &mut nb);
        }
        self.prev_hash = h;
        self.a = na;
        self.b = nb;
        self.x = nx;
    }
}

/// State shared by the workers of one solve.
struct Shared {
    /// Sharded distinguished-point table: key → `(a, b, worker, walk)`.
    table: Vec<Mutex<HashMap<u64, (BigUint, BigUint, usize, u64)>>>,
    done: AtomicBool,
    /// Group operations reported by the workers at walk boundaries.
    spent: AtomicU64,
    found: Mutex<Option<(usize, BigUint)>>,
    s: Settings,
}

/// Run one worker to completion; returns `(group ops, walks)`.
fn run_worker<G: JacobianGroup>(w: &mut Walker<'_, G>, idx: usize, sh: &Shared) -> (u64, u64) {
    let start_ops = w.group.group_ops();
    let mut synced = 0u64;
    'walks: loop {
        let spent_here = w.group.group_ops() - start_ops;
        sh.spent.fetch_add(spent_here - synced, Ordering::Relaxed);
        synced = spent_here;
        if sh.done.load(Ordering::Acquire) || sh.spent.load(Ordering::Relaxed) > sh.s.max_ops {
            break;
        }
        w.start_walk();
        loop {
            w.len += 1;
            if w.len > sh.s.max_walk_len {
                break; // restart from a fresh random point
            }
            if sh.done.load(Ordering::Acquire) {
                break 'walks;
            }
            let h = w.hash();
            if h & sh.s.dp_mask == 0 {
                let prior = {
                    let mut t = sh.table[(h >> 32) as usize % DP_SHARDS]
                        .lock()
                        .expect("dp shard");
                    match t.get(&h) {
                        Some(v) => Some(v.clone()),
                        None => {
                            t.insert(h, (w.a.clone(), w.b.clone(), idx, w.walk_no));
                            None
                        }
                    }
                };
                if let Some((a2, b2, w2, walk2)) = prior {
                    let same_walk = w2 == idx && walk2 == w.walk_no;
                    // Same walk with equal exponent in either slot: a
                    // cycle, discarded. Otherwise a usable relation.
                    if !same_walk || (a2 != w.a && b2 != w.b) {
                        if let Some(k) = combine(&w.a, &w.b, &a2, &b2, w.n) {
                            if w.group.scalar_mul(&k, &w.p) == w.q {
                                let mut f = sh.found.lock().expect("found");
                                if f.is_none() {
                                    *f = Some((idx, k));
                                }
                                sh.done.store(true, Ordering::Release);
                                break 'walks;
                            }
                        }
                    }
                    // Trivial collision, hash collision of distinct points
                    // or useless relation: restart.
                    break;
                }
            }
            w.advance(h);
        }
    }
    (w.group.group_ops() - start_ops, w.walk_no)
}

/// [`pollard_rho_parallel_with`] with `params.threads` clones of `group`.
pub fn pollard_rho_parallel<G>(
    group: &G,
    p: &G::Elem,
    q: &G::Elem,
    n: &BigUint,
    params: &RhoParams,
) -> Result<ParallelRhoResult, HgError>
where
    G: JacobianGroup + Clone + Send,
    G::Elem: Send,
{
    pollard_rho_parallel_with(|| group.clone(), p, q, n, params)
}

/// Parallel distinguished-point rho: `params.threads` workers (at least 1),
/// each with its own group from `make_group` (called once per worker, on the
/// calling thread) and its own stream, sharing one branch table and one
/// sharded distinguished-point table. `threads <= 1` runs the serial walk
/// unchanged. See the module documentation for streams and counts.
pub fn pollard_rho_parallel_with<G, F>(
    mut make_group: F,
    p: &G::Elem,
    q: &G::Elem,
    n: &BigUint,
    params: &RhoParams,
) -> Result<ParallelRhoResult, HgError>
where
    G: JacobianGroup + Send,
    G::Elem: Send,
    F: FnMut() -> G,
{
    if n.is_zero() || n.is_one() {
        return Err(HgError::Unsupported("subgroup order must exceed 1"));
    }
    let threads = params.threads.max(1);
    if threads == 1 {
        let group = make_group();
        let serial = RhoParams {
            threads: 1,
            ..params.clone()
        };
        let (r, _) = pollard_rho_classes(&group, p, q, n, &serial, None)?;
        return Ok(ParallelRhoResult {
            threads: 1,
            worker_ops: vec![r.walk_ops],
            worker_walks: vec![r.walks],
            winner: 0,
            result: r,
        });
    }
    let mut groups: Vec<G> = (0..threads).map(|_| make_group()).collect();
    let s = settings(n, params);
    let sqrt_f = s.sqrt_f;
    let setup0 = groups[0].group_ops();
    let branches = build_branch_table(&groups[0], p, q, n, params);
    let setup_ops = groups[0].group_ops() - setup0;
    let sh = Shared {
        table: (0..DP_SHARDS).map(|_| Mutex::new(HashMap::new())).collect(),
        done: AtomicBool::new(false),
        spent: AtomicU64::new(0),
        found: Mutex::new(None),
        s,
    };
    let mut walkers: Vec<Walker<'_, G>> = groups
        .drain(..)
        .enumerate()
        .map(|(i, g)| Walker::new(g, p, q, n, &branches, params, i))
        .collect();
    let counts: Vec<(u64, u64)> = std::thread::scope(|scope| {
        let handles: Vec<_> = walkers
            .iter_mut()
            .enumerate()
            .map(|(i, w)| {
                let sh = &sh;
                scope.spawn(move || run_worker(w, i, sh))
            })
            .collect();
        handles
            .into_iter()
            .map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e)))
            .collect()
    });
    let found = sh.found.lock().expect("found").take();
    let Some((winner, k)) = found else {
        return Err(HgError::Exhausted("rho walk budget"));
    };
    let walk_ops: u64 = counts.iter().map(|c| c.0).sum();
    let walks: u64 = counts.iter().map(|c| c.1).sum();
    let distinguished_points = sh
        .table
        .iter()
        .map(|t| t.lock().expect("dp shard").len())
        .sum();
    Ok(ParallelRhoResult {
        result: RhoResult {
            k,
            walk_ops,
            setup_ops,
            distinguished_points,
            walks,
            s_walk: walk_ops as f64 / sqrt_f,
        },
        threads,
        worker_ops: counts.iter().map(|c| c.0).collect(),
        worker_walks: counts.iter().map(|c| c.1).collect(),
        winner,
    })
}

/// Hashes of the first `steps` points of worker `worker`'s first walk (the
/// raw `r`-adding path, distinguished points not acted upon), for replay
/// checks of the per-worker stream. Depends only on `(params.seed, worker)`
/// and the instance.
pub fn worker_trace<G: JacobianGroup + Clone>(
    group: &G,
    p: &G::Elem,
    q: &G::Elem,
    n: &BigUint,
    params: &RhoParams,
    worker: usize,
    steps: usize,
) -> Vec<u64> {
    let branches = build_branch_table(group, p, q, n, params);
    let mut w = Walker::new(group.clone(), p, q, n, &branches, params, worker);
    w.start_walk();
    (0..steps)
        .map(|_| {
            let h = w.hash();
            w.advance(h);
            h
        })
        .collect()
}

/// From `a P + b Q = a' P + b' Q` get `k = (a − a')/(b' − b) mod N`.
fn combine(a: &BigUint, b: &BigUint, a2: &BigUint, b2: &BigUint, n: &BigUint) -> Option<BigUint> {
    let num = (a + n - a2) % n;
    let den = (b2 + n - b) % n;
    if den.is_zero() {
        return None;
    }
    let inv = mod_inverse(&den, n)?;
    Some((num * inv) % n)
}

/// Modular inverse via the extended Euclidean algorithm (`n` prime here).
pub fn mod_inverse(a: &BigUint, n: &BigUint) -> Option<BigUint> {
    let ab = num_bigint::BigInt::from(a.clone());
    let nn = num_bigint::BigInt::from(n.clone());
    let e = ab.extended_gcd(&nn);
    if !e.gcd.is_one() {
        return None;
    }
    let x = ((e.x % &nn) + &nn) % &nn;
    x.to_biguint()
}

/// Uniform random integer in `[0, n)`.
pub fn random_below(rng: &mut impl RngCore, n: &BigUint) -> BigUint {
    let bits = n.bits();
    let bytes = bits.div_ceil(8) as usize;
    loop {
        let mut buf = vec![0u8; bytes];
        rng.fill_bytes(&mut buf);
        let mut x = BigUint::from_bytes_le(&buf);
        let excess = bytes as u64 * 8 - bits;
        if excess > 0 {
            x >>= 0u32; // no-op; mask below
            let mask = (BigUint::one() << bits) - BigUint::one();
            x &= mask;
        }
        if x < *n {
            return x;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::highgenus::cantor::HyperellipticCurve;
    use crate::highgenus::fp::Fp;
    use crate::highgenus::poly::Poly;

    /// `y² = x⁵ + 3x³ + 2x² + x + 1` over `F_31`, the subgroup of largest
    /// prime order of a random element, with a planted `k = 12345 mod n`.
    type Small = (
        HyperellipticCurve,
        crate::highgenus::cantor::Divisor,
        crate::highgenus::cantor::Divisor,
        BigUint,
        BigUint,
    );

    fn small_instance() -> Small {
        let k = Fp::new(31).unwrap();
        let c = HyperellipticCurve::new(k, Poly::from_coeffs(vec![1, 1, 2, 3, 0, 1], &k)).unwrap();
        let mut rng = StdRng::seed_from_u64(9);
        let base = c.random_element(2, &mut rng);
        // Brute-force the order.
        let mut acc = base.clone();
        let mut ord = 1u64;
        while !acc.is_identity() {
            acc = c.add_divisors(&acc, &base);
            ord += 1;
            assert!(ord < 10_000_000);
        }
        // Largest prime factor of ord.
        let mut n = ord;
        let mut largest = 1;
        let mut d = 2;
        while d * d <= n {
            while n.is_multiple_of(d) {
                largest = d;
                n /= d;
            }
            d += 1;
        }
        if n > 1 {
            largest = n;
        }
        let cof = BigUint::from(ord / largest);
        let p = c.scalar_mul(&cof, &base);
        assert!(!p.is_identity());
        let n = BigUint::from(largest);
        let kk = BigUint::from(12345u32) % &n;
        let q = c.scalar_mul(&kk, &p);
        (c, p, q, n, kk)
    }

    #[test]
    fn solves_a_small_hyperelliptic_dlp() {
        let (c, p, q, n, kk) = small_instance();
        let res = pollard_rho(&c, &p, &q, &n, &RhoParams::default()).unwrap();
        assert_eq!(res.k, kk);
    }

    /// Planted genus-5 instance `y² = x¹¹ + 16` over `F_23` with an 18-bit
    /// prime subgroup (`hyperelliptic_instance(5, 3, (16, 20), 1)`).
    fn genus5() -> crate::highgenus::instances::Instance<HyperellipticCurve> {
        let inst = crate::highgenus::instances::hyperelliptic_instance(5, 3, (16, 20), 1).unwrap();
        assert_eq!(inst.n, BigUint::from(218923u32));
        assert_eq!(inst.k, BigUint::from(155114u32));
        inst
    }

    /// Values of the serial walk recorded BEFORE `rho.rs` was edited (commit
    /// state of this branch at the start of task G3): `(seed, walk_ops,
    /// setup_ops, distinguished_points, walks)` on [`genus5`], default
    /// parameters.
    const PRE_EDIT_SERIAL: [(u64, u64, u64, usize, u64); 3] = [
        (1, 787, 1493, 112, 6),
        (2, 854, 1531, 126, 7),
        (3, 715, 1546, 102, 6),
    ];

    #[test]
    fn threads_one_reproduces_pre_edit_serial_result() {
        let inst = genus5();
        for (seed, walk_ops, setup_ops, dps, walks) in PRE_EDIT_SERIAL {
            // `threads: 1` is the default and must not change the walk.
            let params = RhoParams {
                seed,
                threads: 1,
                ..Default::default()
            };
            let ops0 = inst.group.group_ops();
            let r = pollard_rho(&inst.group, &inst.d1, &inst.d2, &inst.n, &params).unwrap();
            assert_eq!(r.k, inst.k);
            assert_eq!(
                (r.walk_ops, r.setup_ops, r.distinguished_points, r.walks),
                (walk_ops, setup_ops, dps, walks),
                "seed {seed}"
            );
            // The group's own counter agrees with the reported costs.
            assert_eq!(inst.group.group_ops() - ops0, walk_ops + setup_ops);
            // The parallel entry point with threads == 1 is the same walk.
            let pr =
                pollard_rho_parallel(&inst.group, &inst.d1, &inst.d2, &inst.n, &params).unwrap();
            assert_eq!(pr.result.k, inst.k);
            assert_eq!(
                (
                    pr.result.walk_ops,
                    pr.result.setup_ops,
                    pr.result.distinguished_points,
                    pr.result.walks
                ),
                (walk_ops, setup_ops, dps, walks)
            );
            assert_eq!(pr.worker_ops, vec![walk_ops]);
        }
        assert_eq!(RhoParams::default().threads, 1);
    }

    #[test]
    fn serial_entry_rejects_threads_above_one() {
        let (c, p, q, n, _) = small_instance();
        let params = RhoParams {
            threads: 2,
            ..Default::default()
        };
        assert!(matches!(
            pollard_rho(&c, &p, &q, &n, &params),
            Err(HgError::Unsupported(_))
        ));
    }

    #[test]
    fn parallel_recovers_planted_log_genus5() {
        let inst = genus5();
        for threads in [2usize, 4] {
            for seed in 1..=5u64 {
                let params = RhoParams {
                    seed,
                    threads,
                    ..Default::default()
                };
                let r = pollard_rho_parallel(&inst.group, &inst.d1, &inst.d2, &inst.n, &params)
                    .unwrap_or_else(|e| panic!("threads {threads} seed {seed}: {e}"));
                assert_eq!(r.result.k, inst.k, "threads {threads} seed {seed}");
                // Verified independently of the solver's own check.
                assert_eq!(inst.group.scalar_mul(&r.result.k, &inst.d1), inst.d2);
                assert_eq!(r.threads, threads);
                assert_eq!(r.worker_ops.len(), threads);
                assert_eq!(r.worker_walks.len(), threads);
                assert_eq!(r.result.walk_ops, r.worker_ops.iter().sum::<u64>());
                assert_eq!(r.result.walks, r.worker_walks.iter().sum::<u64>());
                assert!(r.winner < threads);
                assert!(r.worker_ops[r.winner] > 0);
            }
        }
    }

    #[test]
    fn parallel_counts_match_the_workers_own_counters() {
        // Workers own their groups, so the caller's counter sees only the
        // branch-table setup (done on the first worker's clone, which is
        // not the caller's): the reported counts come from the workers.
        let inst = genus5();
        let params = RhoParams {
            seed: 7,
            threads: 3,
            ..Default::default()
        };
        let before = inst.group.group_ops();
        let r = pollard_rho_parallel(&inst.group, &inst.d1, &inst.d2, &inst.n, &params).unwrap();
        assert_eq!(inst.group.group_ops(), before);
        assert!(r.result.setup_ops > 0 && r.result.walk_ops > 0);
        // Setup is `branches` x (2 scalar mults + 1 add).
        assert!(r.result.setup_ops >= 32);
    }

    #[test]
    fn stream_seed_is_stable() {
        // SHA-256 based, recorded values (computed independently with
        // Python hashlib).
        assert_eq!(stream_seed(1, STREAM_TABLE, 0), 5597575778681150362);
        assert_eq!(stream_seed(1, STREAM_WORKER, 0), 5765398498826737759);
        assert_eq!(stream_seed(1, STREAM_WORKER, 1), 4532785933259102096);
        assert_eq!(stream_seed(42, STREAM_WORKER, 3), 14967799414421008266);
    }

    #[test]
    fn worker_stream_is_deterministic_and_independent() {
        let inst = genus5();
        let params = RhoParams {
            seed: 5,
            threads: 4,
            ..Default::default()
        };
        let t = |w: usize, k: usize| {
            worker_trace(&inst.group, &inst.d1, &inst.d2, &inst.n, &params, w, k)
        };
        let first = t(2, 64);
        assert_eq!(first, t(2, 64), "same (seed, worker) must replay");
        // A longer trace extends the shorter one.
        assert_eq!(&t(2, 200)[..64], &first[..]);
        // The stream does not depend on the configured thread count.
        let p8 = RhoParams {
            threads: 8,
            ..params.clone()
        };
        assert_eq!(
            first,
            worker_trace(&inst.group, &inst.d1, &inst.d2, &inst.n, &p8, 2, 64)
        );
        // Different workers and different seeds walk different paths.
        assert_ne!(first, t(3, 64));
        let other = RhoParams {
            seed: 6,
            ..params.clone()
        };
        assert_ne!(
            first,
            worker_trace(&inst.group, &inst.d1, &inst.d2, &inst.n, &other, 2, 64)
        );
    }

    #[test]
    fn tiny_group_many_threads_terminates() {
        let (c, p, q, n, kk) = small_instance();
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            for threads in [2usize, 16] {
                for seed in 1..=4u64 {
                    let params = RhoParams {
                        seed,
                        threads,
                        ..Default::default()
                    };
                    let r = pollard_rho_parallel(&c, &p, &q, &n, &params);
                    tx.send((threads, seed, r.map(|r| r.result.k))).unwrap();
                }
            }
        });
        for _ in 0..8 {
            let (threads, seed, r) = rx
                .recv_timeout(std::time::Duration::from_secs(20))
                .expect("parallel rho on a tiny group deadlocked or stalled");
            assert_eq!(
                r.unwrap_or_else(|e| panic!("threads {threads} seed {seed}: {e}")),
                kk
            );
        }
    }

    #[test]
    fn parallel_budget_exhaustion_returns_error() {
        let inst = genus5();
        let params = RhoParams {
            threads: 4,
            max_ops: 1,
            ..Default::default()
        };
        let r = pollard_rho_parallel(&inst.group, &inst.d1, &inst.d2, &inst.n, &params);
        assert!(matches!(r, Err(HgError::Exhausted(_))));
    }

    /// Timing/ops table for the report: `cargo test --release --lib --
    /// highgenus::rho::tests::measure_threads --ignored --nocapture`.
    #[test]
    #[ignore]
    fn measure_threads() {
        // N bits window; default ~24 bits, override with HG_RHO_BITS=lo,hi.
        let (lo, hi) = std::env::var("HG_RHO_BITS")
            .ok()
            .and_then(|v| {
                let (a, b) = v.split_once(',')?;
                Some((a.parse().ok()?, b.parse().ok()?))
            })
            .unwrap_or((23u32, 25u32));
        let inst = crate::highgenus::instances::hyperelliptic_instance(5, 3, (lo, hi), 1).unwrap();
        println!(
            "INSTANCE {} N={} ({} bits)",
            inst.description,
            inst.n,
            inst.n.bits()
        );
        for threads in [1usize, 2, 4] {
            for seed in 1..=5u64 {
                let params = RhoParams {
                    seed,
                    threads,
                    ..Default::default()
                };
                let t0 = std::time::Instant::now();
                let r = pollard_rho_parallel(&inst.group, &inst.d1, &inst.d2, &inst.n, &params)
                    .unwrap();
                let wall = t0.elapsed().as_secs_f64();
                assert_eq!(r.result.k, inst.k);
                println!(
                    "ROW threads={threads} seed={seed} wall_s={wall:.4} total_walk_ops={} setup_ops={} worker_ops={:?} winner={}",
                    r.result.walk_ops, r.result.setup_ops, r.worker_ops, r.winner
                );
            }
        }
    }
}
