//! Panels 2, 3A, 3B, and 4:
//! - Panel 2: Additive F_p^+ K-bucket GaussSieve contraction & O(log p) DLP solve + near-collision control.
//! - Panel 3A: Cold prime-order E(F_p) chord-slope pole blowup (28,000 tight-bucket pairs) & live EC LSH GaussSieve.
//! - Panel 3B: Cold prime-order E(F_p) near-collision zero-information wall (AUC, MI_bc, Z).
//! - Panel 4: W=16 negation Pollard rho E2E benchmark (112 verified solves, O(1) RAM).

use std::collections::HashMap;
use std::time::Instant;

use crate::stats::{
    is_prime, mean_std, mod_inv, mod_mul, mod_pow, mutual_info_bc, random_prime_bits, roc_auc,
    welch_z, SplitMix64,
};

// ============================================================================
// Panel 2: Additive F_p^+ GaussSieve Interval-Bucketing Contraction
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2Params {
    pub k_buckets: usize,
    pub pool_size: usize,
    pub rounds_slack: usize,
    pub nc_bucket_div: u64,
    pub nc_pairs_per_prime: usize,
    pub seed_primes: u64,
    pub seed_inst: u64,
    pub seed_pool: u64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub solved: bool,
    pub rounds_used: usize,
    pub rounds_bound: usize,
    pub bucket_pairs_tested: u64,
    pub bucket_pairs_contracted: u64,
    pub contraction_rate: f64,
    pub total_ops: u64,
    pub wall_us: f64,
    pub nc_prox_mean: f64,
    pub nc_z_prox: f64,
    pub nc_mi_bc: f64,
}

pub fn run_panel2(bits_list: &[u32], params: &Panel2Params) -> Vec<Panel2Row> {
    let k_buckets = params.k_buckets;
    let pool_size = params.pool_size;
    let rounds_slack = params.rounds_slack;
    let nc_bucket_div = params.nc_bucket_div;
    let nc_pairs_per_prime = params.nc_pairs_per_prime;
    let mut rng_p = SplitMix64::new(params.seed_primes);
    let mut rng_i = SplitMix64::new(params.seed_inst);
    let mut rng_pool = SplitMix64::new(params.seed_pool);
    let mut rows = Vec::with_capacity(bits_list.len());

    for (id, &bits) in bits_list.iter().enumerate() {
        let p = random_prime_bits(&mut rng_p, bits);
        let g = 1 + rng_i.gen_range(p - 1);
        let k_secret = 1 + rng_i.gen_range(p - 1);
        let q_target = mod_mul(k_secret, g, p);

        let log_k_ceil = ((p as f64).ln() / (k_buckets as f64).ln()).ceil() as usize;
        let rounds_bound = log_k_ceil + rounds_slack;

        let t0 = Instant::now();
        let mut pool: Vec<(u64, u64, u64)> = Vec::with_capacity(pool_size);
        for _ in 0..pool_size {
            let a = rng_pool.gen_range(p);
            let b = 1 + rng_pool.gen_range(p - 1);
            let x = (mod_mul(a, g, p) + mod_mul(b, q_target, p)) % p;
            pool.push((a, b, x));
        }

        let mut domain_bound = p;
        let mut rounds_used = 0usize;
        let mut bucket_pairs_tested = 0u64;
        let mut bucket_pairs_contracted = 0u64;
        let mut total_ops = pool_size as u64;
        let mut solved = false;

        'rounds: for round in 1..=(rounds_bound + 4) {
            rounds_used = round;
            let width = domain_bound.div_ceil(k_buckets as u64).max(1);
            let mut buckets: Vec<Vec<(u64, u64, u64)>> = vec![Vec::new(); k_buckets];
            for &(a, b, x) in &pool {
                let idx = ((x / width) as usize).min(k_buckets - 1);
                buckets[idx].push((a, b, x));
            }
            let mut next_pool: Vec<(u64, u64, u64)> = Vec::with_capacity(pool_size);
            for bkt in &mut buckets {
                bkt.sort_by_key(|t| t.2);
                let m = bkt.len();
                if m < 2 {
                    continue;
                }
                // First take all adjacent pairs, then offset-2/3 pairs if pool needs refilling
                for step in 1..m {
                    if step > 1 && next_pool.len() >= pool_size {
                        break;
                    }
                    for j in 0..(m - step) {
                        let (a_lo, b_lo, x_lo) = bkt[j];
                        let (a_hi, b_hi, x_hi) = bkt[j + step];
                        let dx = x_hi - x_lo;
                        let da = (a_hi + p - a_lo) % p;
                        let db = (b_hi + p - b_lo) % p;
                        total_ops += 1;
                        bucket_pairs_tested += 1;
                        // Verify exact algebraic invariant and deterministic norm contraction
                        let check_x = (mod_mul(da, g, p) + mod_mul(db, q_target, p)) % p;
                        assert_eq!(check_x, dx, "F_p^+ relation invariant violated");
                        if dx < width {
                            bucket_pairs_contracted += 1;
                        }
                        if dx == 0 {
                            if db != 0 {
                                let inv_db = mod_inv(db, p).expect("prime p");
                                let k_cand = mod_mul((p - da) % p, inv_db, p);
                                if mod_mul(k_cand, g, p) == q_target && k_cand == k_secret {
                                    solved = true;
                                    break 'rounds;
                                }
                            }
                        } else if next_pool.len() < pool_size {
                            next_pool.push((da, db, dx));
                        }
                    }
                }
            }
            domain_bound = width;
            pool = next_pool;
            if pool.len() < 2 {
                break;
            }
        }
        let wall_us = t0.elapsed().as_secs_f64() * 1e6;

        // Positive control for Panel 3B near-collision leakage (G = 1 in F_p^+):
        // P_i = (a_i + k) mod p vs P_j = a_j mod p with 0 < |P_i - P_j| < p / 64.
        let thresh = (p / nc_bucket_div).max(2);
        let mut nc_prox = Vec::with_capacity(nc_pairs_per_prime);
        let mut bx_bins = Vec::with_capacity(nc_pairs_per_prime);
        let mut by_bins = Vec::with_capacity(nc_pairs_per_prime);
        for _ in 0..nc_pairs_per_prime {
            let a_i = rng_pool.gen_range(p);
            let x_i = (a_i + k_secret) % p;
            let delta = 1 + rng_pool.gen_range(thresh - 1);
            let x_j = if (rng_pool.next_u64() & 1) == 0 && x_i + delta < p {
                x_i + delta
            } else if x_i >= delta {
                x_i - delta
            } else {
                x_i + delta
            };
            let a_j = x_j;
            let k_est = (a_j + p - a_i) % p;
            let d_mod = ((k_est + p - k_secret) % p).min((k_secret + p - k_est) % p);
            let prox = (d_mod as f64) / ((p as f64) / 2.0);
            nc_prox.push(prox);
            let bx = (((delta as f64) / (thresh as f64)) * 4.0).floor() as usize;
            let by = (((d_mod as f64) / (thresh as f64)) * 4.0).floor() as usize;
            bx_bins.push(bx.min(3));
            by_bins.push(by.min(3));
        }
        let (nc_prox_mean, _) = mean_std(&nc_prox);
        let nc_z_prox = (nc_prox_mean - 0.5) / (1.0 / (12.0 * (nc_prox.len() as f64)).sqrt());
        let (_, nc_mi_bc) = mutual_info_bc(4, 4, &bx_bins, &by_bins);

        let contraction_rate = if bucket_pairs_tested > 0 {
            (bucket_pairs_contracted as f64) / (bucket_pairs_tested as f64)
        } else {
            0.0
        };

        rows.push(Panel2Row {
            id,
            bits,
            p,
            solved,
            rounds_used,
            rounds_bound,
            bucket_pairs_tested,
            bucket_pairs_contracted,
            contraction_rate,
            total_ops,
            wall_us,
            nc_prox_mean,
            nc_z_prox,
            nc_mi_bc,
        });
    }
    rows
}

// ============================================================================
// Short Weierstrass Prime-Order Elliptic Curve E(F_p): y^2 = x^3 + a x + b
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct EcCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: EcPoint,
}

impl EcCurve {
    pub fn on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Inf => true,
            EcPoint::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = (x3 + ax + self.b) % self.p;
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Inf => EcPoint::Inf,
            EcPoint::Aff(x, y) => {
                if y == 0 {
                    EcPoint::Aff(x, 0)
                } else {
                    EcPoint::Aff(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        match (p1, p2) {
            (EcPoint::Inf, q) => q,
            (p, EcPoint::Inf) => p,
            (EcPoint::Aff(x1, y1), EcPoint::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if (y1 + y2) % p == 0 {
                        return EcPoint::Inf;
                    }
                    let num = (3 * mod_mul(x1, x1, p) + self.a) % p;
                    let den = (2 * y1) % p;
                    let lam = mod_mul(num, mod_inv(den, p).expect("odd prime"), p);
                    let x3 = (mod_mul(lam, lam, p) + 2 * p - x1 - x2) % p;
                    let y3 = (mod_mul(lam, (x1 + p - x3) % p, p) + p - y1) % p;
                    EcPoint::Aff(x3, y3)
                } else {
                    let num = (y2 + p - y1) % p;
                    let den = (x2 + p - x1) % p;
                    let lam = mod_mul(num, mod_inv(den, p).expect("distinct x"), p);
                    let x3 = (mod_mul(lam, lam, p) + 2 * p - x1 - x2) % p;
                    let y3 = (mod_mul(lam, (x1 + p - x3) % p, p) + p - y1) % p;
                    EcPoint::Aff(x3, y3)
                }
            }
        }
    }

    pub fn sub(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn canon_neg(&self, pt: EcPoint) -> (EcPoint, bool) {
        match pt {
            EcPoint::Inf => (EcPoint::Inf, false),
            EcPoint::Aff(x, y) => {
                let ny = self.p - y;
                if ny < y {
                    (EcPoint::Aff(x, ny), true)
                } else {
                    (EcPoint::Aff(x, y), false)
                }
            }
        }
    }
}

fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = mod_mul(t, t, p);
        while t2 != 1 {
            t2 = mod_mul(t2, t2, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Fast Hasse-interval BSGS order finder for candidate curve E(F_p) using a random point P.
/// Returns Some(N) only when N is a prime in [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)] with
/// N != p and N != p + 1 and [N]P == O (which uniquely certifies #E(F_p) == N for p >= 37).
fn find_prime_curve_order(p: u64, a: u64, b: u64, pt: EcPoint) -> Option<u64> {
    let curve = EcCurve {
        p,
        a,
        b,
        order: 0,
        gen: pt,
    };
    let h_rad = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 1;
    let lo = (p + 1).saturating_sub(h_rad);
    let hi = p + 1 + h_rad;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    let mut baby: HashMap<EcPoint, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = EcPoint::Inf;
    for j in 0..m {
        baby.entry(curve.neg(cur)).or_insert(j);
        cur = curve.add(cur, pt);
    }
    let step = cur; // +[m]P
    let mut giant = curve.mul(pt, lo);
    let num_giants = width / m + 2;
    for i in 0..=num_giants {
        if let Some(&j) = baby.get(&giant) {
            let cand = lo + i * m + j;
            if cand >= lo
                && cand <= hi
                && cand != p
                && cand != p + 1
                && is_prime(cand)
                && curve.mul(pt, cand) == EcPoint::Inf
            {
                return Some(cand);
            }
        }
        giant = curve.add(giant, step);
    }
    None
}

pub fn generate_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> EcCurve {
    loop {
        let p = random_prime_bits(rng, bits);
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let disc = (4 * mod_mul(a, mod_mul(a, a, p), p) + 27 * mod_mul(b, b, p)) % p;
            if disc == 0 {
                continue;
            }
            // Pick a random point on the curve
            let mut gen = EcPoint::Inf;
            for _ in 0..32 {
                let x = rng.gen_range(p);
                let rhs = (mod_mul(x, mod_mul(x, x, p), p) + mod_mul(a, x, p) + b) % p;
                if let Some(y) = tonelli_shanks(rhs, p) {
                    if y != 0 {
                        gen = EcPoint::Aff(x, y);
                        break;
                    }
                }
            }
            if gen == EcPoint::Inf {
                continue;
            }
            if let Some(order) = find_prime_curve_order(p, a, b, gen) {
                let curve = EcCurve {
                    p,
                    a,
                    b,
                    order,
                    gen,
                };
                assert!(curve.on_curve(gen));
                assert_eq!(curve.mul(gen, order), EcPoint::Inf);
                return curve;
            }
        }
    }
}

// ============================================================================
// Panel 3A, 3B, and 4 Per-Curve Structures and Execution
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub id: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    // Panel 3A.1: Tight-bucket chord-pole blowup
    pub pairs_tested: usize,
    pub pole_identities_verified: usize,
    pub tight_x_norm_mean: f64,
    pub tight_x_norm_std: f64,
    pub tight_sym_norm_mean: f64,
    pub tight_frac_in_64: f64,
    pub tight_obs_exp_64: f64,
    pub tight_inv_dx_norm_mean: f64,
    pub random_x_norm_mean: f64,
    pub welch_z_vs_random: f64,
    pub contracts_flag: bool,
    // Panel 3A.2: Live cold E(F_p) LSH-bucketed GaussSieve
    pub ec_sieve_solved: bool,
    pub ec_sieve_ops: u64,
    pub ec_sieve_rounds: usize,
    pub ec_sieve_init_min_norm: f64,
    pub ec_sieve_final_min_norm: f64,
    pub ec_sieve_contractions: u64,
    // Panel 3B: Near-collision zero-information wall
    pub nc_auc_lsb: f64,
    pub nc_lsb_hit_rate: f64,
    pub nc_z_lsb: f64,
    pub nc_prox_mean: f64,
    pub nc_z_prox: f64,
    pub nc_mi_raw: f64,
    pub nc_mi_bc: f64,
    pub nc_max_abs_z: f64,
    pub nc_leaks_flag: bool,
    // Panel 4: W=16 negation Pollard rho (4 targets/curve)
    pub rho_targets: usize,
    pub rho_solved: usize,
    pub rho_mean_ops: f64,
    pub rho_mean_wall_us: f64,
    pub rho_ram_bytes: usize,
    pub rho_restarts: u64,
}

#[derive(Clone, Copy)]
struct KnownPoint {
    a: u64,
    b: u64,
    x: u64,
    y: u64,
}

fn sym_norm(x: u64, p: u64) -> u64 {
    x.min(p - x)
}

fn run_ec_lsh_gauss_sieve(
    curve: &EcCurve,
    q_pt: EcPoint,
    k_buckets: usize,
    pool_size: usize,
    rounds_slack: usize,
    rng: &mut SplitMix64,
) -> (bool, u64, usize, f64, f64, u64) {
    let p = curve.p;
    let n = curve.order;
    let log_k_ceil = ((p as f64).ln() / (k_buckets as f64).ln()).ceil() as usize;
    let max_rounds = log_k_ceil + rounds_slack;

    // Sample initial pool with strictly distinct x-coordinates
    let mut used_x = HashMap::with_capacity(pool_size * 2);
    let mut pool: Vec<KnownPoint> = Vec::with_capacity(pool_size);
    let mut ops = 0u64;
    while pool.len() < pool_size {
        let a = rng.gen_range(n);
        let b = 1 + rng.gen_range(n - 1);
        let pt = curve.add(curve.mul(curve.gen, a), curve.mul(q_pt, b));
        ops += 1;
        if let EcPoint::Aff(x, y) = pt {
            if let std::collections::hash_map::Entry::Vacant(e) = used_x.entry(x) {
                e.insert(true);
                pool.push(KnownPoint { a, b, x, y });
            }
        }
    }

    let half_p = (p as f64) / 2.0;
    let init_min = pool
        .iter()
        .map(|kp| sym_norm(kp.x, p))
        .min()
        .unwrap_or(p / 2);
    let mut best_norm = init_min;
    let mut contractions = 0u64;
    let mut rounds_run = 0usize;

    for round in 1..=max_rounds {
        rounds_run = round;
        let max_n = pool
            .iter()
            .map(|kp| sym_norm(kp.x, p))
            .max()
            .unwrap_or(p / 2)
            .max(1);
        let width = (max_n + 1).div_ceil(k_buckets as u64).max(1);
        let mut buckets: Vec<Vec<KnownPoint>> = vec![Vec::new(); k_buckets];
        for &kp in &pool {
            let idx = ((sym_norm(kp.x, p) / width) as usize).min(k_buckets - 1);
            buckets[idx].push(kp);
        }

        let mut next_pool: Vec<KnownPoint> = Vec::with_capacity(pool_size);
        let mut seen_round_x = HashMap::with_capacity(pool_size * 2);
        for bkt in &mut buckets {
            bkt.sort_by_key(|kp| sym_norm(kp.x, p));
            let m = bkt.len();
            if m < 2 {
                continue;
            }
            for j in 0..(m - 1) {
                let p1 = bkt[j];
                let p2 = bkt[j + 1];
                let n1 = sym_norm(p1.x, p);
                let n2 = sym_norm(p2.x, p);
                let bound = n1.max(n2);
                let pt1 = EcPoint::Aff(p1.x, p1.y);
                let pt2 = EcPoint::Aff(p2.x, p2.y);

                // Try both P1 - P2 and P1 + P2 (signed GaussSieve reduction)
                for &is_sub in &[true, false] {
                    ops += 1;
                    let res = if is_sub {
                        curve.sub(pt1, pt2)
                    } else {
                        curve.add(pt1, pt2)
                    };
                    let da = if is_sub {
                        (p1.a + n - p2.a) % n
                    } else {
                        (p1.a + p2.a) % n
                    };
                    let db = if is_sub {
                        (p1.b + n - p2.b) % n
                    } else {
                        (p1.b + p2.b) % n
                    };
                    match res {
                        EcPoint::Inf => {
                            if db != 0 {
                                let inv_db = mod_inv(db, n).expect("prime order");
                                let k_cand = mod_mul((n - da) % n, inv_db, n);
                                if curve.mul(curve.gen, k_cand) == q_pt {
                                    return (
                                        true,
                                        ops,
                                        rounds_run,
                                        (init_min as f64) / half_p,
                                        0.0,
                                        contractions,
                                    );
                                }
                            }
                        }
                        EcPoint::Aff(rx, ry) => {
                            let rn = sym_norm(rx, p);
                            if rn < bound {
                                contractions += 1;
                                if rn < best_norm {
                                    best_norm = rn;
                                }
                                if next_pool.len() < pool_size {
                                    if let std::collections::hash_map::Entry::Vacant(e) =
                                        seen_round_x.entry(rx)
                                    {
                                        e.insert(true);
                                        next_pool.push(KnownPoint {
                                            a: da,
                                            b: db,
                                            x: rx,
                                            y: ry,
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        if next_pool.len() < 2 {
            break;
        }
        pool = next_pool;
    }

    (
        false,
        ops,
        rounds_run,
        (init_min as f64) / half_p,
        (best_norm as f64) / half_p,
        contractions,
    )
}

/// W=16 negation-map Teske Pollard rho with 1-step 2-cycle escape and O(1) RAM (< 1 KiB).
pub fn solve_pollard_rho_w16(
    curve: &EcCurve,
    q_pt: EcPoint,
    seed: u64,
) -> (Option<u64>, u64, usize, u64) {
    const W: usize = 16;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u64;

    // Working memory: 16 branch entries (Point + a + b = 32 B each = 512 B) + 2 walk states (64 B) = 576 B
    let ram_bytes = W * (std::mem::size_of::<EcPoint>() + 16) + 2 * (std::mem::size_of::<EcPoint>() + 16);

    #[derive(Clone, Copy)]
    struct WalkState {
        pt: EcPoint,
        a: u64,
        b: u64,
    }

    let step_fn = |st: WalkState,
                   steps: &[(EcPoint, u64, u64); W],
                   ops: &mut u64|
     -> WalkState {
        let mut idx = match st.pt {
            EcPoint::Inf => 0usize,
            EcPoint::Aff(x, _) => (x as usize) & (W - 1),
        };
        let orig_x = match st.pt {
            EcPoint::Inf => u64::MAX,
            EcPoint::Aff(x, _) => x,
        };
        for _ in 0..W {
            let (rp, ra, rb) = steps[idx];
            let raw = curve.add(st.pt, rp);
            *ops += 1;
            let (cp, flipped) = curve.canon_neg(raw);
            let na = (st.a + ra) % n;
            let nb = (st.b + rb) % n;
            let (fa, fb) = if flipped {
                ((n - na) % n, (n - nb) % n)
            } else {
                (na, nb)
            };
            // Stateless 2-cycle escape: avoid returning to Inf or same x, or immediate bounce-back
            let ok = match cp {
                EcPoint::Inf => false,
                EcPoint::Aff(nx, _) => {
                    if nx == orig_x {
                        false
                    } else {
                        let next_idx = (nx as usize) & (W - 1);
                        let (nrp, _, _) = steps[next_idx];
                        let look = curve.add(cp, nrp);
                        *ops += 1;
                        match look {
                            EcPoint::Inf => false,
                            EcPoint::Aff(lx, _) => lx != orig_x,
                        }
                    }
                }
            };
            if ok {
                return WalkState {
                    pt: cp,
                    a: fa,
                    b: fb,
                };
            }
            idx = (idx + 1) & (W - 1);
        }
        let (rp, ra, rb) = steps[0];
        let (cp, flipped) = curve.canon_neg(curve.add(st.pt, rp));
        *ops += 1;
        let na = (st.a + ra) % n;
        let nb = (st.b + rb) % n;
        if flipped {
            WalkState {
                pt: cp,
                a: (n - na) % n,
                b: (n - nb) % n,
            }
        } else {
            WalkState {
                pt: cp,
                a: na,
                b: nb,
            }
        }
    };

    for attempt in 0..32u64 {
        if attempt > 0 {
            restarts += 1;
        }
        let mut steps = [(EcPoint::Inf, 0u64, 0u64); W];
        for slot in &mut steps {
            let ra = 1 + rng.gen_range(n - 1);
            let rb = 1 + rng.gen_range(n - 1);
            let rp = curve.add(curve.mul(curve.gen, ra), curve.mul(q_pt, rb));
            *slot = (rp, ra, rb);
        }

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let (p0, fl0) = curve.canon_neg(curve.add(curve.mul(curve.gen, a0), curve.mul(q_pt, b0)));
        let init = if fl0 {
            WalkState {
                pt: p0,
                a: (n - a0) % n,
                b: (n - b0) % n,
            }
        } else {
            WalkState {
                pt: p0,
                a: a0,
                b: b0,
            }
        };

        // Brent's cycle finding (fewer evaluations than Floyd, O(1) memory)
        let mut power = 1u64;
        let mut lam = 1u64;
        let mut tort = init;
        let mut hare = step_fn(init, &steps, &mut total_ops);
        let step_cap = ((n as f64).sqrt() * 24.0) as u64 + 500;
        let mut steps_taken = 0u64;

        while tort.pt != hare.pt && steps_taken < step_cap {
            if power == lam {
                tort = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step_fn(hare, &steps, &mut total_ops);
            lam += 1;
            steps_taken += 1;
        }

        if tort.pt == hare.pt {
            let db = (tort.b + n - hare.b) % n;
            let da = (hare.a + n - tort.a) % n;
            if db != 0 {
                if let Some(inv_db) = mod_inv(db, n) {
                    let k_cand = mod_mul(da, inv_db, n);
                    if curve.mul(curve.gen, k_cand) == q_pt {
                        return (Some(k_cand), total_ops, ram_bytes, restarts);
                    }
                    let k_alt = (n - k_cand) % n;
                    if curve.mul(curve.gen, k_alt) == q_pt {
                        return (Some(k_alt), total_ops, ram_bytes, restarts);
                    }
                }
            }
        }
    }

    (None, total_ops, ram_bytes, restarts)
}

pub struct Panel34Params {
    pub bucket_divisor: u64,
    pub pairs_per_curve: usize,
    pub ec_sieve_buckets_k: usize,
    pub ec_sieve_pool_size: usize,
    pub ec_sieve_rounds_slack: usize,
    pub mi_bins_x: usize,
    pub mi_bins_y: usize,
    pub rho_targets_per_curve: usize,
}

pub struct Panel34Output {
    pub rows: Vec<Panel3CurveRow>,
    pub pooled_tight_u: Vec<f64>,
    pub pooled_rand_u: Vec<f64>,
}

pub struct Panel34Seeds {
    pub curves: u64,
    pub targets: u64,
    pub bucket: u64,
    pub random: u64,
    pub sieve: u64,
    pub rho_targets: u64,
    pub rho_walks: u64,
}

pub fn run_panels_3_and_4(
    curve_bits: &[u32],
    params: &Panel34Params,
    seeds: &Panel34Seeds,
) -> Panel34Output {
    let mut rng_c = SplitMix64::new(seeds.curves);
    let mut rng_t = SplitMix64::new(seeds.targets);
    let mut rng_b = SplitMix64::new(seeds.bucket);
    let mut rng_r = SplitMix64::new(seeds.random);
    let mut rng_s = SplitMix64::new(seeds.sieve);
    let mut rng_rt = SplitMix64::new(seeds.rho_targets);
    let seed_rho_walks = seeds.rho_walks;

    let mut rows = Vec::with_capacity(curve_bits.len());
    let mut pooled_tight_u = Vec::with_capacity(curve_bits.len() * params.pairs_per_curve);
    let mut pooled_rand_u = Vec::with_capacity(curve_bits.len() * params.pairs_per_curve);

    for (id, &bits) in curve_bits.iter().enumerate() {
        let curve = generate_cold_prime_order_curve(bits, &mut rng_c);
        let p = curve.p;
        let n = curve.order;
        let k_secret = 1 + rng_t.gen_range(n - 1);
        let q_pt = curve.mul(curve.gen, k_secret);

        let thresh = (p / params.bucket_divisor).max(2);

        // Collect 1,000 tight-bucket distinct point pairs (P_i, P_j) with P_i = [a_i]G + Q,
        // P_j = [a_j]G, and 0 < |x(P_i) - x(P_j)| < p / 64.
        let mut tight_pairs: Vec<(KnownPoint, KnownPoint)> =
            Vec::with_capacity(params.pairs_per_curve);
        let mut batch_size = 512usize;
        while tight_pairs.len() < params.pairs_per_curve {
            let mut list_q: Vec<KnownPoint> = Vec::with_capacity(batch_size);
            let mut list_g: Vec<KnownPoint> = Vec::with_capacity(batch_size);
            for _ in 0..batch_size {
                let ai = rng_b.gen_range(n);
                if let EcPoint::Aff(x, y) = curve.add(curve.mul(curve.gen, ai), q_pt) {
                    list_q.push(KnownPoint { a: ai, b: 1, x, y });
                }
                let aj = rng_b.gen_range(n);
                if let EcPoint::Aff(x, y) = curve.mul(curve.gen, aj) {
                    list_g.push(KnownPoint { a: aj, b: 0, x, y });
                }
            }
            list_q.sort_by_key(|kp| kp.x);
            list_g.sort_by_key(|kp| kp.x);

            let mut j_lo = 0usize;
            for &pi in &list_q {
                if tight_pairs.len() >= params.pairs_per_curve {
                    break;
                }
                while j_lo < list_g.len() && list_g[j_lo].x + thresh <= pi.x {
                    j_lo += 1;
                }
                let mut j = j_lo;
                while j < list_g.len() && list_g[j].x < pi.x + thresh {
                    let pj = list_g[j];
                    let dx = pi.x.abs_diff(pj.x);
                    if dx > 0 && dx < thresh {
                        tight_pairs.push((pi, pj));
                        if tight_pairs.len() >= params.pairs_per_curve {
                            break;
                        }
                    }
                    j += 1;
                }
            }
            batch_size = (batch_size + 256).min(1536);
        }

        // Analyze Panel 3A.1 + Panel 3B on the 1,000 tight-bucket pairs
        let mut tight_u = Vec::with_capacity(params.pairs_per_curve);
        let mut tight_sym = Vec::with_capacity(params.pairs_per_curve);
        let mut inv_dx_norms = Vec::with_capacity(params.pairs_per_curve);
        let mut pole_identities_verified = 0usize;
        let mut count_in_64 = 0usize;

        let mut auc_scores = Vec::with_capacity(params.pairs_per_curve);
        let mut auc_labels = Vec::with_capacity(params.pairs_per_curve);
        let mut lsb_hits = 0usize;
        let mut prox_vals = Vec::with_capacity(params.pairs_per_curve);
        let mut bx_bins = Vec::with_capacity(params.pairs_per_curve);
        let mut by_bins = Vec::with_capacity(params.pairs_per_curve);

        for &(pi, pj) in &tight_pairs {
            let pt_r = curve.sub(EcPoint::Aff(pi.x, pi.y), EcPoint::Aff(pj.x, pj.y));
            let EcPoint::Aff(xr, _) = pt_r else {
                panic!("distinct x must yield non-Inf difference");
            };

            // Verify exact chord-slope pole identity:
            // (x_P - x_Q)^2 * (x(P - Q) + x_P + x_Q) == (y_P + y_Q)^2 (mod p)
            let dx_mod = (pi.x + p - pj.x) % p;
            let dx_sq = mod_mul(dx_mod, dx_mod, p);
            let sum_x = (xr + pi.x + pj.x) % p;
            let lhs = mod_mul(dx_sq, sum_x, p);
            let sum_y = (pi.y + pj.y) % p;
            let rhs = mod_mul(sum_y, sum_y, p);
            if lhs == rhs {
                pole_identities_verified += 1;
            }

            let dx_abs = pi.x.abs_diff(pj.x);
            let inv_dx = mod_inv(dx_abs, p).expect("0 < dx < p");
            inv_dx_norms.push((inv_dx as f64) / (p as f64));

            let u = (xr as f64) / (p as f64);
            let d_sym = (sym_norm(xr, p) as f64) / ((p as f64) / 2.0);
            tight_u.push(u);
            pooled_tight_u.push(u);
            tight_sym.push(d_sym);
            if xr < thresh {
                count_in_64 += 1;
            }

            // Panel 3B near-collision linear estimator: P_i - P_j = [a_i - a_j]G + Q -> k^- = (a_j - a_i) mod N
            let k_est = (pj.a + n - pi.a) % n;
            let lsb_match = (k_est & 1) == (k_secret & 1);
            if lsb_match {
                lsb_hits += 1;
            }
            let score = 1.0 - (dx_abs as f64) / (thresh as f64);
            auc_scores.push(score);
            auc_labels.push(lsb_match);

            let d_mod = ((k_est + n - k_secret) % n).min((k_secret + n - k_est) % n);
            let prox = (d_mod as f64) / ((n as f64) / 2.0);
            prox_vals.push(prox);

            let bx = (((dx_abs as f64) / (thresh as f64)) * (params.mi_bins_x as f64)).floor()
                as usize;
            let by = (prox * (params.mi_bins_y as f64)).floor() as usize;
            bx_bins.push(bx.min(params.mi_bins_x - 1));
            by_bins.push(by.min(params.mi_bins_y - 1));
        }

        // Unbucketed random distinct pairs null control (1,000 pairs)
        let mut rand_u = Vec::with_capacity(params.pairs_per_curve);
        while rand_u.len() < params.pairs_per_curve {
            let ai = rng_r.gen_range(n);
            let aj = rng_r.gen_range(n);
            let p1 = curve.add(curve.mul(curve.gen, ai), q_pt);
            let p2 = curve.mul(curve.gen, aj);
            if let (EcPoint::Aff(x1, _), EcPoint::Aff(x2, _)) = (p1, p2) {
                if x1 != x2 {
                    if let EcPoint::Aff(xr, _) = curve.sub(p1, p2) {
                        let u = (xr as f64) / (p as f64);
                        rand_u.push(u);
                        pooled_rand_u.push(u);
                    }
                }
            }
        }

        let (tight_x_norm_mean, tight_x_norm_std) = mean_std(&tight_u);
        let (tight_sym_norm_mean, _) = mean_std(&tight_sym);
        let (tight_inv_dx_norm_mean, _) = mean_std(&inv_dx_norms);
        let (random_x_norm_mean, _) = mean_std(&rand_u);
        let wz = welch_z(&tight_u, &rand_u);

        let tight_frac_in_64 = (count_in_64 as f64) / (params.pairs_per_curve as f64);
        let exp_frac = (thresh as f64) / (p as f64);
        let tight_obs_exp_64 = tight_frac_in_64 / exp_frac;
        let contracts_flag = tight_x_norm_mean < 0.45 && wz < -3.5;

        // Panel 3A.2: Live cold E(F_p) LSH-bucketed GaussSieve
        let (
            ec_sieve_solved,
            ec_sieve_ops,
            ec_sieve_rounds,
            ec_sieve_init_min_norm,
            ec_sieve_final_min_norm,
            ec_sieve_contractions,
        ) = run_ec_lsh_gauss_sieve(
            &curve,
            q_pt,
            params.ec_sieve_buckets_k,
            params.ec_sieve_pool_size,
            params.ec_sieve_rounds_slack,
            &mut rng_s,
        );

        // Panel 3B metrics
        let nc_auc_lsb = roc_auc(&auc_scores, &auc_labels);
        let np = params.pairs_per_curve as f64;
        let nc_lsb_hit_rate = (lsb_hits as f64) / np;
        let nc_z_lsb = ((lsb_hits as f64) - 0.5 * np) / (0.25 * np).sqrt();
        let (nc_prox_mean, _) = mean_std(&prox_vals);
        let nc_z_prox = (nc_prox_mean - 0.5) / (1.0 / (12.0 * np).sqrt());
        let (nc_mi_raw, nc_mi_bc) =
            mutual_info_bc(params.mi_bins_x, params.mi_bins_y, &bx_bins, &by_bins);
        let nc_max_abs_z = nc_z_lsb.abs().max(nc_z_prox.abs());
        let nc_leaks_flag = nc_max_abs_z >= 3.5 || nc_mi_bc >= 0.05 || (nc_auc_lsb - 0.5).abs() >= 0.08;

        // Panel 4: W=16 negation Pollard rho (4 independent targets per curve)
        let mut rho_solved = 0usize;
        let mut rho_ops_sum = 0u64;
        let mut rho_wall_sum = 0.0f64;
        let mut rho_ram_bytes = 0usize;
        let mut rho_restarts = 0u64;
        for t_idx in 0..params.rho_targets_per_curve {
            let k_t = 1 + rng_rt.gen_range(n - 1);
            let q_t = curve.mul(curve.gen, k_t);
            let walk_seed = seed_rho_walks
                ^ ((id as u64 + 1) * 0x9e37_79b9_7f4a_7c15)
                ^ ((t_idx as u64 + 1) * 0xbf58_476d_1ce4_e5b9);
            let t0 = Instant::now();
            let (rec, ops, ram, rst) = solve_pollard_rho_w16(&curve, q_t, walk_seed);
            let wall_us = t0.elapsed().as_secs_f64() * 1e6;
            if let Some(k_rec) = rec {
                if k_rec == k_t && curve.mul(curve.gen, k_rec) == q_t {
                    rho_solved += 1;
                }
            }
            rho_ops_sum += ops;
            rho_wall_sum += wall_us;
            rho_ram_bytes = ram;
            rho_restarts += rst;
        }

        rows.push(Panel3CurveRow {
            id,
            bits,
            p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            pairs_tested: params.pairs_per_curve,
            pole_identities_verified,
            tight_x_norm_mean,
            tight_x_norm_std,
            tight_sym_norm_mean,
            tight_frac_in_64,
            tight_obs_exp_64,
            tight_inv_dx_norm_mean,
            random_x_norm_mean,
            welch_z_vs_random: wz,
            contracts_flag,
            ec_sieve_solved,
            ec_sieve_ops,
            ec_sieve_rounds,
            ec_sieve_init_min_norm,
            ec_sieve_final_min_norm,
            ec_sieve_contractions,
            nc_auc_lsb,
            nc_lsb_hit_rate,
            nc_z_lsb,
            nc_prox_mean,
            nc_z_prox,
            nc_mi_raw,
            nc_mi_bc,
            nc_max_abs_z,
            nc_leaks_flag,
            rho_targets: params.rho_targets_per_curve,
            rho_solved,
            rho_mean_ops: (rho_ops_sum as f64) / (params.rho_targets_per_curve as f64),
            rho_mean_wall_us: rho_wall_sum / (params.rho_targets_per_curve as f64),
            rho_ram_bytes,
            rho_restarts,
        });
    }

    Panel34Output {
        rows,
        pooled_tight_u,
        pooled_rand_u,
    }
}
