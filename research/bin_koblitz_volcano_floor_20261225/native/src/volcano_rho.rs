//! Panel 1: Multi-level Koblitz volcano construction, clean A/A-calibrated
//! negation-quotiented & crater tau-quotiented Pollard rho, DP-sampled step
//! distributions, m_ic in {2, 3} index-calculus relation-yield parity, and
//! exact statistical testing (Kruskal-Wallis, TOST +-3%, KS distance).

use crate::ec_velu::{
    construct_dual_velu64_from_crater, construct_velu64_in_tower, koblitz_ext_cofactor,
    verify_velu64_pair, Ec64, MapVerification, Pt64, SplitMix64, Tower64, VeluMap64,
};
use crate::gf2m::Gf64Ctx;
use std::collections::{HashMap, HashSet};

#[derive(Clone, Debug)]
pub struct VolcanoLevel {
    pub label: String,
    pub conductor_f: u64,
    pub b_coeff: u64,
    pub has_tau: bool,
    pub min_nonint_endo_deg: u128,
}

#[derive(Clone, Debug)]
pub struct RhoSummary {
    pub solves_requested: usize,
    pub solves_verified: usize,
    pub mean_steps: f64,
    pub sd_steps: f64,
    pub se_steps: f64,
    pub median_steps: f64,
    pub total_steps: u64,
    pub escape_rate: f64,
}

#[derive(Clone, Debug)]
pub struct AaCalibration {
    pub solves_per_stream: usize,
    pub mean_a1: f64,
    pub mean_a2: f64,
    pub ratio: f64,
    pub abs_dev: f64,
    pub log2_diff: f64,
    pub ci99_log2_lo: f64,
    pub ci99_log2_hi: f64,
    pub pass_ratio_1p5pct: bool,
    pub pass_ci99_0p15bit: bool,
}

#[derive(Clone, Debug)]
pub struct TostResult {
    pub level_label: String,
    pub ratio_vs_crater: f64,
    pub log2_diff_bits: f64,
    pub p_tost_3pct: f64,
    pub pass_tost_3pct: bool,
}

#[derive(Clone, Debug)]
pub struct DpSampleSummary {
    pub level_label: String,
    pub total_steps: u64,
    pub dp_count: usize,
    pub mean_interval: f64,
    pub sd_interval: f64,
    pub ratio_vs_crater: f64,
    pub ks_vs_crater: f64,
}

#[derive(Clone, Debug)]
pub struct IcYieldSummary {
    pub level_label: String,
    pub fb_dim: usize,
    pub fb_size: usize,
    pub tau_orbit_fb_size: usize,
    pub probes: usize,
    pub m2_hits: usize,
    pub m3_hits: usize,
    pub m2_rate: f64,
    pub m3_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1CurveReport {
    pub m: u32,
    pub r: u64,
    pub n_order: u64,
    pub cofactor: u64,
    pub conductor_v: u64,
    pub levels: Vec<VolcanoLevel>,
    pub aa: Option<AaCalibration>,
    pub level_rho: Vec<(String, RhoSummary)>,
    pub crater_tau_rho: RhoSummary,
    pub tau_speedup_vs_neg: f64,
    pub tau_speedup_vs_unquot: f64,
    pub kw_h: f64,
    pub kw_p: f64,
    pub tost_results: Vec<TostResult>,
    pub dp_samples: Vec<DpSampleSummary>,
    pub ic_yields: Vec<IcYieldSummary>,
    pub velu_maps: Vec<(String, VeluMap64, VeluMap64, MapVerification)>,
}

/// Canonical Frobenius orbit minimum of `b in F_{2^m}` under `b -> b^2`.
fn frob_orbit_min(f: &Gf64Ctx, b: u64) -> u64 {
    let mut cur = b;
    let mut best = b;
    for _ in 1..f.m {
        cur = f.sqr(cur);
        if cur < best {
            best = cur;
        }
    }
    best
}

/// Deterministic parallel scan for a floor curve `y^2 + xy = x^3 + b` of exact order `n_order`
/// distinct from `excluded_orbits` (and `b != 1`).
pub fn find_floor_curve_parallel(
    f: Gf64Ctx,
    n_order: u64,
    seed: u64,
    excluded_b: &[u64],
) -> u64 {
    let excl: HashSet<u64> = excluded_b.iter().map(|&b| frob_orbit_min(&f, b)).collect();
    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(64))
        .unwrap_or(4);
    let block_size = 16_384u64;
    for round in 0u64..1024 {
        let found: Vec<Option<(u64, u64)>> = std::thread::scope(|s| {
            let mut handles = Vec::with_capacity(nthreads);
            for tid in 0..nthreads {
                let excl_ref = &excl;
                handles.push(s.spawn(move || {
                    let base_idx = (round * (nthreads as u64) + (tid as u64)) * block_size;
                    let mut rng = SplitMix64(seed ^ base_idx.wrapping_mul(0x9e37_79b9_7f4a_7c15));
                    for local_i in 0..block_size {
                        let b = rng.next_u64() & f.mask;
                        if b <= 1 {
                            continue;
                        }
                        let ec = Ec64::new(f, 0, b);
                        // Fast 1-point filter: pick x=1 or x=2 on curve
                        let mut x_try = 2u64;
                        let mut pt_x = 0u64;
                        for _ in 0..8 {
                            let inv_x2 = f.inv(f.sqr(x_try));
                            let rhs = x_try ^ f.mul(b, inv_x2);
                            if f.trace(rhs) == 0 {
                                pt_x = x_try;
                                break;
                            }
                            x_try = (x_try + 1) & f.mask;
                            if x_try == 0 {
                                x_try = 1;
                            }
                        }
                        if pt_x == 0 || !ec.x_ladder_is_inf(pt_x, n_order) {
                            continue;
                        }
                        // Confirm on 6 random points + orbit exclusion
                        let mut chk_rng = SplitMix64(seed ^ b);
                        if ec.check_order_prob(n_order, &mut chk_rng, 6) {
                            let orb = frob_orbit_min(&f, b);
                            if !excl_ref.contains(&orb) {
                                return Some((base_idx + local_i, b));
                            }
                        }
                    }
                    None
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        // Pick deterministic smallest global rank hit!
        if let Some((_, b)) = found.into_iter().flatten().min_by_key(|&(rank, _)| rank) {
            return b;
        }
    }
    panic!("Failed to locate floor curve for m={}", f.m);
}

/// Modular multiplication `(a * b) % m` using `u128`.
#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = (a as u128) + (b as u128);
    if s >= (m as u128) {
        (s - (m as u128)) as u64
    } else {
        s as u64
    }
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        m - (b - a)
    }
}

fn mod_inv_u64(a: u64, m: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let (mut old_r, mut r) = (m as i128, (a % m) as i128);
    let (mut old_t, mut t) = (0i128, 1i128);
    while r != 0 {
        let q = old_r / r;
        let nr = old_r - q * r;
        old_r = r;
        r = nr;
        let nt = old_t - q * t;
        old_t = t;
        t = nt;
    }
    if old_r != 1 {
        return None;
    }
    let res = if old_t < 0 { old_t + (m as i128) } else { old_t };
    Some(res as u64)
}

/// Find the eigenvalue `lam_tau` of `tau(x, y) = (x^2, y^2)` on `E_0[r]` (`tau(G) == [lam_tau] G`).
fn find_tau_eigenvalue(ec: &Ec64, g: Pt64, r: u64) -> u64 {
    // lam^2 + lam + 2 == 0 (mod r) => (2*lam + 1)^2 == -7 (mod r)
    // Compute sqrt(-7) mod r via Tonelli-Shanks
    let neg7 = r - (7 % r);
    let s = tonelli_shanks(neg7, r).expect("-7 must be QR mod r");
    let inv2 = r.div_ceil(2);
    let c1 = mul_mod(sub_mod(s, 1, r), inv2, r);
    let c2 = mul_mod(sub_mod(r - s, 1, r), inv2, r);
    let tg = ec.tau(g);
    if ec.smul(c1, g) == tg {
        c1
    } else {
        assert_eq!(ec.smul(c2, g), tg, "tau eigenvalue mismatch");
        c2
    }
}

fn pow_mod(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64;
    base %= m;
    while exp > 0 {
        if (exp & 1) != 0 {
            acc = mul_mod(acc, base, m);
        }
        base = mul_mod(base, base, m);
        exp >>= 1;
    }
    acc
}

fn tonelli_shanks(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if pow_mod(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    if s == 1 {
        return Some(pow_mod(n, (p + 1) / 4, p));
    }
    let mut z = 2u64;
    while pow_mod(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z, q, p);
    let mut t = pow_mod(n, q, p);
    let mut r = pow_mod(n, q.div_ceil(2), p);
    loop {
        if t == 1 {
            return Some(r);
        }
        let mut i = 1u32;
        let mut tt = mul_mod(t, t, p);
        while tt != 1 {
            tt = mul_mod(tt, tt, p);
            i += 1;
        }
        let b = pow_mod(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mul_mod(b, b, p);
        t = mul_mod(t, c, p);
        r = mul_mod(r, b, p);
    }
}

/// Canonicalize `P` under negation: `y_rep = min(y, y ^ x)`. Returns `(x, y_rep, flipped)`.
#[inline]
fn canon_neg(p: Pt64) -> (Pt64, bool) {
    let ny = p.y ^ p.x;
    if ny < p.y {
        (Pt64::new(p.x, ny), true)
    } else {
        (p, false)
    }
}

/// Canonicalize `P` under `tau`-orbits `{+- tau^k(P) : 0 <= k < m}` on crater `E_0`.
/// Returns `(canonical_pt, tau_shift_k, flipped_neg)`.
#[inline]
fn canon_tau(f: &Gf64Ctx, p: Pt64) -> (Pt64, u32, bool) {
    let mut best_x = p.x;
    let mut best_y = p.y;
    let mut best_k = 0u32;
    let mut cx = p.x;
    let mut cy = p.y;
    for k in 1..f.m {
        cx = f.sqr(cx);
        cy = f.sqr(cy);
        if cx < best_x {
            best_x = cx;
            best_y = cy;
            best_k = k;
        }
    }
    let ny = best_y ^ best_x;
    if ny < best_y {
        (Pt64::new(best_x, ny), best_k, true)
    } else {
        (Pt64::new(best_x, best_y), best_k, false)
    }
}

#[inline]
fn branch_hash(x: u64, salt: u64) -> usize {
    let mut z = x ^ salt;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    ((z ^ (z >> 31)) & 31) as usize
}

/// Unbiased distinguished-point predicate on `x` (immune to `Tr(x) = 0` bit constraints
/// such as `bit_0(x) == 0` on trinomial `z^41 + z^3 + 1`).
#[inline]
fn is_dp(x: u64, dp_mask: u64) -> bool {
    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 32) & dp_mask) == 0
}

/// Shared precomputed `[a_j] G` walk-table base (built ONCE per rho batch, shared across all solves!).
struct SharedWalkBase {
    g_pts: [Pt64; 32],
    g_a: [u64; 32],
}

fn build_shared_walk_base(ec: Ec64, g: Pt64, r: u64, seed: u64) -> SharedWalkBase {
    let mut rng = SplitMix64(seed ^ 0x5A5A_1234_ABCD_EF01);
    let mut g_pts = [Pt64::INF; 32];
    let mut g_a = [0u64; 32];
    for j in 0..32 {
        loop {
            let aj = (rng.next_u64() % (r - 2)) + 2;
            let pt = ec.smul(aj, g);
            if !pt.inf {
                g_a[j] = aj;
                g_pts[j] = pt;
                break;
            }
        }
    }
    SharedWalkBase { g_pts, g_a }
}

/// Execute `n_solves` independent verified negation-quotiented Pollard rho solves on `ec`
/// using parallel threads + `W = 64` batched affine inversion inside each thread!
/// Returns `(summary, per_solve_steps)`.
pub fn run_neg_rho_solves(
    ec: Ec64,
    cofactor: u64,
    r: u64,
    n_solves: usize,
    seed: u64,
    dp_bits: u32,
) -> (RhoSummary, Vec<u64>) {
    let mut base_rng = SplitMix64(seed);
    let g = ec.random_subgroup_point(&mut base_rng, cofactor, r);
    let shared = build_shared_walk_base(ec, g, r, seed);
    let dp_mask = (1u64 << dp_bits) - 1;
    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(64))
        .unwrap_or(4);
    let chunk = n_solves.div_ceil(nthreads);

    let results: Vec<(Vec<u64>, usize, u64)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        let sh_ref = &shared;
        for tid in 0..nthreads {
            let start = tid * chunk;
            if start >= n_solves {
                break;
            }
            let end = (start + chunk).min(n_solves);
            handles.push(s.spawn(move || {
                run_neg_rho_worker(ec, g, r, sh_ref, start, end, seed, dp_mask)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut all_steps = Vec::with_capacity(n_solves);
    let mut verified = 0usize;
    let mut total_escapes = 0u64;
    for (st, ver, esc) in results {
        all_steps.extend(st);
        verified += ver;
        total_escapes += esc;
    }
    let summary = summarize_steps(&all_steps, n_solves, verified, total_escapes);
    (summary, all_steps)
}

#[derive(Clone)]
struct NegLane {
    q: Pt64,
    secret_k: u64,
    /// Only the 16 Q-shifted walk points `shared.g_pts[16+j] + Q` (branches 0..16 use `shared.g_pts` directly!).
    q_pts: [(u64, u64); 16],
    q_b_mask: u16,
    salt: u64,
    p: Pt64,
    recent_x: [u64; 8],
    recent_pos: usize,
    a: u64,
    b: u64,
    steps: u64,
    since_dp: u64,
    escapes: u64,
    dp_table: HashMap<u64, (u64, u64)>,
    solved: bool,
    verified: bool,
}

fn init_neg_lane(
    ec: Ec64,
    g: Pt64,
    r: u64,
    shared: &SharedWalkBase,
    solve_idx: usize,
    seed: u64,
) -> NegLane {
    let mut rng = SplitMix64(
        seed ^ ((solve_idx as u64)
            .wrapping_add(1)
            .wrapping_mul(0x9e37_79b9_7f4a_7c15)),
    );
    let secret_k = (rng.next_u64() % (r - 2)) + 2;
    let q = ec.smul(secret_k, g);
    let mut q_pts = [(0u64, 0u64); 16];
    let mut q_b_mask = 0u16;
    let mut den = [0u64; 16];
    for (j, slot) in den.iter_mut().enumerate() {
        let gp = shared.g_pts[16 + j];
        *slot = if gp.x == q.x { 0 } else { gp.x ^ q.x };
    }
    ec.f.batch_inv(&mut den);
    for (j, &inv_dx) in den.iter().enumerate() {
        let idx = 16 + j;
        let gp = shared.g_pts[idx];
        let pt = if inv_dx != 0 {
            q_b_mask |= 1u16 << j;
            let lam = ec.f.mul(gp.y ^ q.y, inv_dx);
            let x3 = ec.f.sqr(lam) ^ lam ^ gp.x ^ q.x ^ ec.a;
            let y3 = ec.f.mul(lam, gp.x ^ x3) ^ x3 ^ gp.y;
            Pt64::new(x3, y3)
        } else {
            let p2 = ec.add(gp, q);
            if p2.inf {
                gp
            } else {
                q_b_mask |= 1u16 << j;
                p2
            }
        };
        q_pts[j] = (pt.x, pt.y);
    }
    let (a0, b0, p0) = loop {
        let j0 = (rng.next_u64() as usize) & 31;
        let (wx, wy, wa, wb) = if j0 < 16 {
            (shared.g_pts[j0].x, shared.g_pts[j0].y, shared.g_a[j0], 0u64)
        } else {
            let k = j0 - 16;
            (q_pts[k].0, q_pts[k].1, shared.g_a[j0], ((q_b_mask >> k) & 1) as u64)
        };
        let p0 = ec.add(Pt64::new(wx, wy), q);
        if !p0.inf {
            break (wa, add_mod(wb, 1, r), p0);
        }
    };
    let (cp, fl) = canon_neg(p0);
    let (ca, cb) = if fl {
        (sub_mod(0, a0, r), sub_mod(0, b0, r))
    } else {
        (a0, b0)
    };
    let salt = rng.next_u64();
    let mut recent_x = [0u64; 8];
    recent_x[0] = cp.x;
    NegLane {
        q,
        secret_k,
        q_pts,
        q_b_mask,
        salt,
        p: cp,
        recent_x,
        recent_pos: 1,
        a: ca,
        b: cb,
        steps: 0,
        since_dp: 0,
        escapes: 0,
        dp_table: HashMap::with_capacity(256),
        solved: false,
        verified: false,
    }
}

#[allow(clippy::too_many_arguments)]
fn run_neg_rho_worker(
    ec: Ec64,
    g: Pt64,
    r: u64,
    shared: &SharedWalkBase,
    start: usize,
    end: usize,
    seed: u64,
    dp_mask: u64,
) -> (Vec<u64>, usize, u64) {
    const W: usize = 32;
    let count = end - start;
    let mut out_steps = vec![0u64; count];
    let mut verified_cnt = 0usize;
    let mut total_escapes = 0u64;
    let mut next_idx = 0usize;

    let mut lanes: Vec<(usize, NegLane)> = Vec::with_capacity(W);
    while lanes.len() < W && next_idx < count {
        lanes.push((
            next_idx,
            init_neg_lane(ec, g, r, shared, start + next_idx, seed),
        ));
        next_idx += 1;
    }

    let mut denoms = [0u64; W];
    let mut nums = [0u64; W];
    let mut branches = [0usize; W];
    let mut is_double = [false; W];

    while !lanes.is_empty() {
        let m_active = lanes.len();
        for i in 0..m_active {
            let lane = &lanes[i].1;
            let br = branch_hash(lane.p.x, lane.salt);
            branches[i] = br;
            let (wx, wy) = if br < 16 {
                (shared.g_pts[br].x, shared.g_pts[br].y)
            } else {
                lane.q_pts[br - 16]
            };
            if lane.p.x == wx {
                is_double[i] = true;
                denoms[i] = lane.p.x;
                nums[i] = lane.p.y;
            } else {
                is_double[i] = false;
                denoms[i] = lane.p.x ^ wx;
                nums[i] = lane.p.y ^ wy;
            }
        }
        ec.f.batch_inv(&mut denoms[..m_active]);

        let mut i = 0;
        while i < lanes.len() {
            let (slot_idx, lane) = {
                let entry = &mut lanes[i];
                (entry.0, &mut entry.1)
            };
            let br = branches[i];
            let inv_d = denoms[i];
            let (wx, wy, wa, wb) = if br < 16 {
                (shared.g_pts[br].x, shared.g_pts[br].y, shared.g_a[br], 0u64)
            } else {
                let k = br - 16;
                (
                    lane.q_pts[k].0,
                    lane.q_pts[k].1,
                    shared.g_a[br],
                    ((lane.q_b_mask >> k) & 1) as u64,
                )
            };
            let (np, mut na, mut nb) = if is_double[i] {
                if lane.p.x == 0 || lane.p.y != wy {
                    let mut r2 = SplitMix64(lane.salt ^ lane.steps);
                    let a0 = (r2.next_u64() % (r - 1)) + 1;
                    let b0 = (r2.next_u64() % (r - 1)) + 1;
                    (ec.add(ec.smul(a0, g), ec.smul(b0, lane.q)), a0, b0)
                } else {
                    let lam = lane.p.x ^ ec.f.mul(nums[i], inv_d);
                    let x3 = ec.f.sqr(lam) ^ lam ^ ec.a;
                    let y3 = ec.f.sqr(lane.p.x) ^ ec.f.mul(lam ^ 1, x3);
                    (
                        Pt64::new(x3, y3),
                        add_mod(lane.a, wa, r),
                        add_mod(lane.b, wb, r),
                    )
                }
            } else {
                let lam = ec.f.mul(nums[i], inv_d);
                let x3 = ec.f.sqr(lam) ^ lam ^ lane.p.x ^ wx ^ ec.a;
                let y3 = ec.f.mul(lam, lane.p.x ^ x3) ^ x3 ^ lane.p.y;
                (
                    Pt64::new(x3, y3),
                    add_mod(lane.a, wa, r),
                    add_mod(lane.b, wb, r),
                )
            };

            let (mut cp, fl) = canon_neg(np);
            if fl {
                na = sub_mod(0, na, r);
                nb = sub_mod(0, nb, r);
            }
            // Escape fruitless 2/4/6/8-cycles via deterministic doubling!
            if !cp.inf && lane.recent_x.contains(&cp.x) {
                lane.escapes += 1;
                let dbl = ec.add(cp, cp);
                if !dbl.inf {
                    let (dcp, dfl) = canon_neg(dbl);
                    cp = dcp;
                    na = add_mod(na, na, r);
                    nb = add_mod(nb, nb, r);
                    if dfl {
                        na = sub_mod(0, na, r);
                        nb = sub_mod(0, nb, r);
                    }
                }
            }
            lane.recent_x[lane.recent_pos] = cp.x;
            lane.recent_pos = (lane.recent_pos + 1) & 7;
            lane.p = cp;
            lane.a = na;
            lane.b = nb;
            lane.steps += 1;
            lane.since_dp += 1;

            if is_dp(lane.p.x, dp_mask) {
                lane.since_dp = 0;
                if let Some(&(a_prev, b_prev)) = lane.dp_table.get(&lane.p.x) {
                    let db = sub_mod(lane.b, b_prev, r);
                    if db != 0 {
                        if let Some(inv_db) = mod_inv_u64(db, r) {
                            let da = sub_mod(a_prev, lane.a, r);
                            let k_rec = mul_mod(da, inv_db, r);
                            if ec.smul(k_rec, g) == lane.q {
                                assert_eq!(k_rec, lane.secret_k);
                                lane.solved = true;
                                lane.verified = true;
                            }
                        }
                    } else {
                        let mut r2 = SplitMix64(lane.salt ^ lane.steps.wrapping_mul(31));
                        let a0 = (r2.next_u64() % (r - 1)) + 1;
                        let b0 = (r2.next_u64() % (r - 1)) + 1;
                        let p0 = ec.add(ec.smul(a0, g), ec.smul(b0, lane.q));
                        let (cp0, fl0) = canon_neg(p0);
                        lane.p = cp0;
                        lane.recent_x = [0u64; 8];
                        lane.recent_x[0] = cp0.x;
                        lane.recent_pos = 1;
                        lane.a = if fl0 { sub_mod(0, a0, r) } else { a0 };
                        lane.b = if fl0 { sub_mod(0, b0, r) } else { b0 };
                    }
                } else {
                    lane.dp_table.insert(lane.p.x, (lane.a, lane.b));
                }
            } else if lane.since_dp > 32 * (dp_mask + 1) {
                // Escape DP-free cycle cleanly by re-seeding trail
                let mut r2 = SplitMix64(lane.salt ^ lane.steps.wrapping_mul(131));
                let a0 = (r2.next_u64() % (r - 1)) + 1;
                let b0 = (r2.next_u64() % (r - 1)) + 1;
                let p0 = ec.add(ec.smul(a0, g), ec.smul(b0, lane.q));
                let (cp0, fl0) = canon_neg(p0);
                lane.p = cp0;
                lane.recent_x = [0u64; 8];
                lane.recent_x[0] = cp0.x;
                lane.recent_pos = 1;
                lane.since_dp = 0;
                lane.a = if fl0 { sub_mod(0, a0, r) } else { a0 };
                lane.b = if fl0 { sub_mod(0, b0, r) } else { b0 };
            }

            if lane.solved {
                out_steps[slot_idx] = lane.steps;
                if lane.verified {
                    verified_cnt += 1;
                }
                total_escapes += lane.escapes;
                if next_idx < count {
                    lanes[i] = (
                        next_idx,
                        init_neg_lane(ec, g, r, shared, start + next_idx, seed),
                    );
                    next_idx += 1;
                    i += 1;
                } else {
                    let last = lanes.len() - 1;
                    lanes.swap_remove(i);
                    branches.swap(i, last);
                    denoms.swap(i, last);
                    nums.swap(i, last);
                    is_double.swap(i, last);
                }
            } else {
                i += 1;
            }
        }
    }

    (out_steps, verified_cnt, total_escapes)
}

/// Crater `L = 0` `tau`-quotiented Pollard rho (orbit size `2 * m`), exact `[x]G == Q` verification.
pub fn run_crater_tau_rho_solves(
    ec: Ec64,
    cofactor: u64,
    r: u64,
    n_solves: usize,
    seed: u64,
    dp_bits: u32,
) -> (RhoSummary, Vec<u64>) {
    let mut base_rng = SplitMix64(seed);
    let g = ec.random_subgroup_point(&mut base_rng, cofactor, r);
    let shared = build_shared_walk_base(ec, g, r, seed);
    let lam_tau = find_tau_eigenvalue(&ec, g, r);
    let mut tau_pows = vec![1u64; ec.f.m as usize];
    for k in 1..(ec.f.m as usize) {
        tau_pows[k] = mul_mod(tau_pows[k - 1], lam_tau, r);
    }
    let dp_mask = (1u64 << dp_bits) - 1;
    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(64))
        .unwrap_or(4);
    let chunk = n_solves.div_ceil(nthreads);

    let results: Vec<(Vec<u64>, usize, u64)> = std::thread::scope(|s| {
        let mut handles = Vec::new();
        let tp_ref = &tau_pows;
        let sh_ref = &shared;
        for tid in 0..nthreads {
            let start = tid * chunk;
            if start >= n_solves {
                break;
            }
            let end = (start + chunk).min(n_solves);
            handles.push(s.spawn(move || {
                run_tau_rho_worker(ec, g, r, sh_ref, tp_ref, start, end, seed, dp_mask)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut all_steps = Vec::with_capacity(n_solves);
    let mut verified = 0usize;
    let mut total_escapes = 0u64;
    for (st, ver, esc) in results {
        all_steps.extend(st);
        verified += ver;
        total_escapes += esc;
    }
    let summary = summarize_steps(&all_steps, n_solves, verified, total_escapes);
    (summary, all_steps)
}

#[allow(clippy::too_many_arguments)]
fn run_tau_rho_worker(
    ec: Ec64,
    g: Pt64,
    r: u64,
    shared: &SharedWalkBase,
    tau_pows: &[u64],
    start: usize,
    end: usize,
    seed: u64,
    dp_mask: u64,
) -> (Vec<u64>, usize, u64) {
    let count = end - start;
    let mut out_steps = Vec::with_capacity(count);
    let mut verified = 0usize;
    let mut total_escapes = 0u64;

    for local_i in 0..count {
        let solve_idx = start + local_i;
        let mut rng = SplitMix64(
            seed ^ ((solve_idx as u64)
                .wrapping_add(1)
                .wrapping_mul(0x9e37_79b9_7f4a_7c15)),
        );
        let secret_k = (rng.next_u64() % (r - 2)) + 2;
        let q = ec.smul(secret_k, g);
        let mut walk_pts = [Pt64::INF; 32];
        let walk_a = shared.g_a;
        let mut walk_b = [0u64; 32];
        walk_pts[..16].copy_from_slice(&shared.g_pts[..16]);
        let mut den = [0u64; 16];
        for (j, slot) in den.iter_mut().enumerate() {
            let gp = shared.g_pts[16 + j];
            *slot = if gp.x == q.x { 0 } else { gp.x ^ q.x };
        }
        ec.f.batch_inv(&mut den);
        for (j, &inv_dx) in den.iter().enumerate() {
            let idx = 16 + j;
            let gp = shared.g_pts[idx];
            walk_b[idx] = 1;
            walk_pts[idx] = if inv_dx != 0 {
                let lam = ec.f.mul(gp.y ^ q.y, inv_dx);
                let x3 = ec.f.sqr(lam) ^ lam ^ gp.x ^ q.x ^ ec.a;
                let y3 = ec.f.mul(lam, gp.x ^ x3) ^ x3 ^ gp.y;
                Pt64::new(x3, y3)
            } else {
                let p2 = ec.add(gp, q);
                if p2.inf {
                    walk_b[idx] = 0;
                    gp
                } else {
                    p2
                }
            };
        }
        let salt = rng.next_u64();
        let (mut a, mut b, p0) = loop {
            let j0 = (rng.next_u64() as usize) & 31;
            let p0 = ec.add(walk_pts[j0], q);
            if !p0.inf {
                break (walk_a[j0], add_mod(walk_b[j0], 1, r), p0);
            }
        };
        let (mut p, tk, fl) = canon_tau(&ec.f, p0);
        a = mul_mod(a, tau_pows[tk as usize], r);
        b = mul_mod(b, tau_pows[tk as usize], r);
        if fl {
            a = sub_mod(0, a, r);
            b = sub_mod(0, b, r);
        }
        let mut prev_x = 0u64;
        let mut steps = 0u64;
        let mut since_dp = 0u64;
        let mut dp_table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(128);
        loop {
            let br = branch_hash(p.x, salt);
            let mut np = ec.add(p, walk_pts[br]);
            let mut na = add_mod(a, walk_a[br], r);
            let mut nb = add_mod(b, walk_b[br], r);
            if np.inf {
                na = (rng.next_u64() % (r - 1)) + 1;
                nb = (rng.next_u64() % (r - 1)) + 1;
                np = ec.add(ec.smul(na, g), ec.smul(nb, q));
            }
            let (mut cp, tk, fl) = canon_tau(&ec.f, np);
            na = mul_mod(na, tau_pows[tk as usize], r);
            nb = mul_mod(nb, tau_pows[tk as usize], r);
            if fl {
                na = sub_mod(0, na, r);
                nb = sub_mod(0, nb, r);
            }
            if cp.x == prev_x && !cp.inf {
                total_escapes += 1;
                let dbl = ec.add(cp, cp);
                if !dbl.inf {
                    let (dcp, dtk, dfl) = canon_tau(&ec.f, dbl);
                    cp = dcp;
                    na = mul_mod(add_mod(na, na, r), tau_pows[dtk as usize], r);
                    nb = mul_mod(add_mod(nb, nb, r), tau_pows[dtk as usize], r);
                    if dfl {
                        na = sub_mod(0, na, r);
                        nb = sub_mod(0, nb, r);
                    }
                }
            }
            prev_x = p.x;
            p = cp;
            a = na;
            b = nb;
            steps += 1;
            since_dp += 1;

            if is_dp(p.x, dp_mask) {
                since_dp = 0;
                if let Some(&(a_prev, b_prev)) = dp_table.get(&p.x) {
                    let db = sub_mod(b, b_prev, r);
                    if db != 0 {
                        if let Some(inv_db) = mod_inv_u64(db, r) {
                            let da = sub_mod(a_prev, a, r);
                            let k_rec = mul_mod(da, inv_db, r);
                            if ec.smul(k_rec, g) == q {
                                assert_eq!(k_rec, secret_k);
                                verified += 1;
                                out_steps.push(steps);
                                break;
                            }
                        }
                    }
                    // Self-cycle or trivial relation: re-seed trail
                    a = (rng.next_u64() % (r - 1)) + 1;
                    b = (rng.next_u64() % (r - 1)) + 1;
                    let (cp0, tk0, fl0) =
                        canon_tau(&ec.f, ec.add(ec.smul(a, g), ec.smul(b, q)));
                    p = cp0;
                    prev_x = 0;
                    a = mul_mod(a, tau_pows[tk0 as usize], r);
                    b = mul_mod(b, tau_pows[tk0 as usize], r);
                    if fl0 {
                        a = sub_mod(0, a, r);
                        b = sub_mod(0, b, r);
                    }
                } else {
                    dp_table.insert(p.x, (a, b));
                }
            } else if since_dp > 32 * (dp_mask + 1) {
                a = (rng.next_u64() % (r - 1)) + 1;
                b = (rng.next_u64() % (r - 1)) + 1;
                let (cp0, tk0, fl0) = canon_tau(&ec.f, ec.add(ec.smul(a, g), ec.smul(b, q)));
                p = cp0;
                prev_x = 0;
                since_dp = 0;
                a = mul_mod(a, tau_pows[tk0 as usize], r);
                b = mul_mod(b, tau_pows[tk0 as usize], r);
                if fl0 {
                    a = sub_mod(0, a, r);
                    b = sub_mod(0, b, r);
                }
            }
        }
    }
    (out_steps, verified, total_escapes)
}

/// Parallel DP-sampled negation-rho step/interval distribution across 16 threads x 32 lanes.
pub fn run_dp_interval_sample(
    ec: Ec64,
    cofactor: u64,
    r: u64,
    total_steps: u64,
    seed: u64,
    dp_bits: u32,
) -> Vec<u64> {
    const W: usize = 32;
    let mut rng = SplitMix64(seed);
    let g = ec.random_subgroup_point(&mut rng, cofactor, r);
    let mut walk_pts = [Pt64::INF; 32];
    for slot in &mut walk_pts {
        loop {
            let k = (rng.next_u64() % (r - 1)) + 1;
            let pt = ec.smul(k, g);
            if !pt.inf {
                *slot = pt;
                break;
            }
        }
    }
    let salt = rng.next_u64();
    let dp_mask = (1u64 << dp_bits) - 1;
    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(16))
        .unwrap_or(4);
    let steps_per_thread = total_steps / (nthreads as u64);
    let steps_per_lane = steps_per_thread / (W as u64);

    let chunks: Vec<Vec<u64>> = std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(nthreads);
        for tid in 0..nthreads {
            handles.push(s.spawn(move || {
                let mut trng =
                    SplitMix64(seed ^ ((tid as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));
                let mut pts = [Pt64::INF; W];
                let mut recent_x = [[0u64; 8]; W];
                let mut recent_pos = [1usize; W];
                let mut recent_dp = [[0u64; 8]; W];
                let mut recent_dp_pos = [0usize; W];
                let mut since_dp = [0u64; W];
                for i in 0..W {
                    loop {
                        let k = (trng.next_u64() % (r - 1)) + 1;
                        let pt = ec.smul(k, g);
                        if !pt.inf {
                            let cp0 = canon_neg(pt).0;
                            pts[i] = cp0;
                            recent_x[i][0] = cp0.x;
                            break;
                        }
                    }
                }
                let mut lane_salts = [0u64; W];
                for (i, slot) in lane_salts.iter_mut().enumerate() {
                    let lid = (tid as u64) * (W as u64) + (i as u64) + 1;
                    *slot = salt ^ lid.wrapping_mul(0x9e37_79b9_7f4a_7c15);
                }
                let mut intervals =
                    Vec::with_capacity((steps_per_thread >> dp_bits) as usize + 32);
                let mut denoms = [0u64; W];
                let mut nums = [0u64; W];
                let mut branches = [0usize; W];
                let mut is_double = [false; W];
                for _ in 0..steps_per_lane {
                    for i in 0..W {
                        let br = branch_hash(pts[i].x, lane_salts[i]);
                        branches[i] = br;
                        let wpt = walk_pts[br];
                        if pts[i].x == wpt.x {
                            is_double[i] = true;
                            denoms[i] = pts[i].x;
                            nums[i] = pts[i].y;
                        } else {
                            is_double[i] = false;
                            denoms[i] = pts[i].x ^ wpt.x;
                            nums[i] = pts[i].y ^ wpt.y;
                        }
                    }
                    ec.f.batch_inv(&mut denoms);
                    for i in 0..W {
                        let br = branches[i];
                        let np = if is_double[i] {
                            if pts[i].x == 0 || pts[i].y != walk_pts[br].y {
                                g
                            } else {
                                let lam = pts[i].x ^ ec.f.mul(nums[i], denoms[i]);
                                let x3 = ec.f.sqr(lam) ^ lam ^ ec.a;
                                let y3 = ec.f.sqr(pts[i].x) ^ ec.f.mul(lam ^ 1, x3);
                                Pt64::new(x3, y3)
                            }
                        } else {
                            let wpt = walk_pts[br];
                            let lam = ec.f.mul(nums[i], denoms[i]);
                            let x3 = ec.f.sqr(lam) ^ lam ^ pts[i].x ^ wpt.x ^ ec.a;
                            let y3 = ec.f.mul(lam, pts[i].x ^ x3) ^ x3 ^ pts[i].y;
                            Pt64::new(x3, y3)
                        };
                        let mut cp = canon_neg(np).0;
                        if !cp.inf && recent_x[i].contains(&cp.x) {
                            let dbl = ec.add(cp, cp);
                            if !dbl.inf {
                                cp = canon_neg(dbl).0;
                            }
                        }
                        recent_x[i][recent_pos[i]] = cp.x;
                        recent_pos[i] = (recent_pos[i] + 1) & 7;
                        pts[i] = cp;
                        since_dp[i] += 1;
                        if is_dp(cp.x, dp_mask) {
                            if recent_dp[i].contains(&cp.x) {
                                // Repeated DP (long fruitless cycle): re-seed trail cleanly
                                loop {
                                    let k = (trng.next_u64() % (r - 1)) + 1;
                                    let pt = ec.smul(k, g);
                                    if !pt.inf {
                                        let cp0 = canon_neg(pt).0;
                                        pts[i] = cp0;
                                        recent_x[i] = [0u64; 8];
                                        recent_x[i][0] = cp0.x;
                                        recent_pos[i] = 1;
                                        since_dp[i] = 0;
                                        break;
                                    }
                                }
                            } else {
                                recent_dp[i][recent_dp_pos[i]] = cp.x;
                                recent_dp_pos[i] = (recent_dp_pos[i] + 1) & 7;
                                intervals.push(since_dp[i]);
                                since_dp[i] = 0;
                            }
                        } else if since_dp[i] > 32 * (dp_mask + 1) {
                            loop {
                                let k = (trng.next_u64() % (r - 1)) + 1;
                                let pt = ec.smul(k, g);
                                if !pt.inf {
                                    let cp0 = canon_neg(pt).0;
                                    pts[i] = cp0;
                                    recent_x[i] = [0u64; 8];
                                    recent_x[i][0] = cp0.x;
                                    recent_pos[i] = 1;
                                    since_dp[i] = 0;
                                    break;
                                }
                            }
                        }
                    }
                }
                intervals
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });
    let mut out = Vec::new();
    for ch in chunks {
        out.extend(ch);
    }
    out
}

/// Measure exact `m_ic = 2` and `m_ic = 3` polynomial-basis factor-base relation yields
/// using batched Montgomery inversion + parallel threads (`< 15 ms` per level!).
#[allow(clippy::too_many_arguments)]
pub fn measure_ic_relation_yield(
    ec: Ec64,
    label: &str,
    has_tau: bool,
    cofactor: u64,
    r: u64,
    fb_dim: usize,
    probes: usize,
    seed: u64,
) -> IcYieldSummary {
    let limit = 1u64 << fb_dim;
    let mut fb_pts = Vec::with_capacity((limit / 2) as usize);
    let mut fb_xset: HashSet<u64> = HashSet::with_capacity((limit / 2) as usize);
    for x in 1..limit {
        if let Some(p) = ec.lift_x(x) {
            fb_pts.push(p);
            fb_xset.insert(x);
        }
    }
    let fb_size = fb_pts.len();
    let tau_orbit_fb_size = if has_tau {
        let mut orbs: HashSet<u64> = HashSet::new();
        for p in &fb_pts {
            orbs.insert(frob_orbit_min(&ec.f, p.x));
        }
        orbs.len()
    } else {
        fb_size
    };

    let mut rng = SplitMix64(seed);
    let g = ec.random_subgroup_point(&mut rng, cofactor, r);
    let scan_m2 = fb_pts.len().min(512);
    let scan_m3 = 512usize;
    // Precompute 512 pair sums s12 = fb_pts[i1] + fb_pts[i2] once!
    let mut pair_sums = Vec::with_capacity(scan_m3);
    for _ in 0..scan_m3 {
        let i1 = (rng.next_u64() as usize) % fb_pts.len();
        let i2 = (rng.next_u64() as usize) % fb_pts.len();
        let s12 = ec.add(fb_pts[i1], fb_pts[i2]);
        if !s12.inf {
            pair_sums.push(s12);
        }
    }

    let nthreads = std::thread::available_parallelism()
        .map(|v| v.get().min(16))
        .unwrap_or(4);
    let chunk = probes.div_ceil(nthreads);

    let (m2_hits, m3_hits) = std::thread::scope(|s| {
        let mut handles = Vec::new();
        let fb_slice = &fb_pts[..scan_m2];
        let ps_slice = &pair_sums;
        let xset_ref = &fb_xset;
        for tid in 0..nthreads {
            let start = tid * chunk;
            if start >= probes {
                break;
            }
            let end = (start + chunk).min(probes);
            handles.push(s.spawn(move || {
                let mut trng = SplitMix64(seed ^ ((tid as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15)));
                let mut h2 = 0usize;
                let mut h3 = 0usize;
                let mut d2 = vec![0u64; fb_slice.len()];
                let mut d3 = vec![0u64; ps_slice.len()];
                for _ in start..end {
                    let k = (trng.next_u64() % (r - 1)) + 1;
                    let target = ec.smul(k, g);
                    // Batch-check m_ic = 2: both target + p1 and target - p1 share denom target.x ^ p1.x!
                    for (j, p1) in fb_slice.iter().enumerate() {
                        d2[j] = target.x ^ p1.x;
                    }
                    ec.f.batch_inv(&mut d2);
                    let mut hit2 = false;
                    for (j, p1) in fb_slice.iter().enumerate() {
                        let inv_dx = d2[j];
                        if inv_dx == 0 {
                            continue;
                        }
                        // target + p1
                        let lam1 = ec.f.mul(target.y ^ p1.y, inv_dx);
                        let x_plus = ec.f.sqr(lam1) ^ lam1 ^ target.x ^ p1.x ^ ec.a;
                        if xset_ref.contains(&x_plus) {
                            hit2 = true;
                            break;
                        }
                        // target - p1 (neg(p1).y = p1.y ^ p1.x)
                        let lam2 = ec.f.mul(target.y ^ p1.y ^ p1.x, inv_dx);
                        let x_minus = ec.f.sqr(lam2) ^ lam2 ^ target.x ^ p1.x ^ ec.a;
                        if xset_ref.contains(&x_minus) {
                            hit2 = true;
                            break;
                        }
                    }
                    if hit2 {
                        h2 += 1;
                    }
                    // Batch-check m_ic = 3: target - s12
                    for (j, s12) in ps_slice.iter().enumerate() {
                        d3[j] = target.x ^ s12.x;
                    }
                    ec.f.batch_inv(&mut d3);
                    let mut hit3 = false;
                    for (j, s12) in ps_slice.iter().enumerate() {
                        let inv_dx = d3[j];
                        if inv_dx == 0 {
                            continue;
                        }
                        let lam = ec.f.mul(target.y ^ s12.y ^ s12.x, inv_dx);
                        let x_res = ec.f.sqr(lam) ^ lam ^ target.x ^ s12.x ^ ec.a;
                        if xset_ref.contains(&x_res) {
                            hit3 = true;
                            break;
                        }
                    }
                    if hit3 {
                        h3 += 1;
                    }
                }
                (h2, h3)
            }));
        }
        let mut tot2 = 0usize;
        let mut tot3 = 0usize;
        for h in handles {
            let (a, b) = h.join().unwrap();
            tot2 += a;
            tot3 += b;
        }
        (tot2, tot3)
    });

    IcYieldSummary {
        level_label: label.to_string(),
        fb_dim,
        fb_size,
        tau_orbit_fb_size,
        probes,
        m2_hits,
        m3_hits,
        m2_rate: (m2_hits as f64) / (probes as f64),
        m3_rate: (m3_hits as f64) / (probes as f64),
    }
}

/* ==================== Exact Statistical Analysis ==================== */

pub fn summarize_steps(
    steps: &[u64],
    requested: usize,
    verified: usize,
    total_escapes: u64,
) -> RhoSummary {
    let n = steps.len() as f64;
    let total: u64 = steps.iter().sum();
    let mean = (total as f64) / n;
    let var = steps
        .iter()
        .map(|&x| {
            let d = (x as f64) - mean;
            d * d
        })
        .sum::<f64>()
        / (n - 1.0).max(1.0);
    let sd = var.sqrt();
    let se = sd / n.sqrt();
    let mut sorted = steps.to_vec();
    sorted.sort_unstable();
    let median = if sorted.is_empty() {
        0.0
    } else if sorted.len() % 2 == 1 {
        sorted[sorted.len() / 2] as f64
    } else {
        0.5 * ((sorted[sorted.len() / 2 - 1] + sorted[sorted.len() / 2]) as f64)
    };
    RhoSummary {
        solves_requested: requested,
        solves_verified: verified,
        mean_steps: mean,
        sd_steps: sd,
        se_steps: se,
        median_steps: median,
        total_steps: total,
        escape_rate: (total_escapes as f64) / (total.max(1) as f64),
    }
}

pub fn evaluate_aa(s1: &RhoSummary, s2: &RhoSummary) -> AaCalibration {
    let ratio = s1.mean_steps / s2.mean_steps;
    let abs_dev = (ratio - 1.0).abs();
    let log2_diff = ratio.log2();
    let se_log2 = ((s1.se_steps / s1.mean_steps).powi(2) + (s2.se_steps / s2.mean_steps).powi(2))
        .sqrt()
        / std::f64::consts::LN_2;
    let z99 = 2.575_829_303_548_900_4;
    let lo = log2_diff - z99 * se_log2;
    let hi = log2_diff + z99 * se_log2;
    AaCalibration {
        solves_per_stream: s1.solves_verified,
        mean_a1: s1.mean_steps,
        mean_a2: s2.mean_steps,
        ratio,
        abs_dev,
        log2_diff,
        ci99_log2_lo: lo,
        ci99_log2_hi: hi,
        pass_ratio_1p5pct: abs_dev <= 0.015,
        pass_ci99_0p15bit: lo >= -0.15 && hi <= 0.15,
    }
}

/// Standard normal CDF `Phi(z)` via Abramowitz-Stegun 7.1.26 (`|err| < 1.5e-7`).
pub fn normal_cdf(z: f64) -> f64 {
    let sign = if z < 0.0 { -1.0 } else { 1.0 };
    let x = z.abs() / std::f64::consts::SQRT_2;
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let poly = t
        * (0.254_829_592
            + t * (-0.284_496_736
                + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429))));
    let erf = sign * (1.0 - poly * (-x * x).exp());
    0.5 * (1.0 + erf)
}

/// TOST equivalence test within `+-3%` (`ratio in [0.97, 1.03]`) comparing `level` vs `crater`.
pub fn evaluate_tost_3pct(label: &str, level: &RhoSummary, crater: &RhoSummary) -> TostResult {
    let ratio = level.mean_steps / crater.mean_steps;
    let se_ratio = ratio
        * ((level.se_steps / level.mean_steps).powi(2)
            + (crater.se_steps / crater.mean_steps).powi(2))
        .sqrt();
    let z_lo = (ratio - 0.97) / se_ratio;
    let z_hi = (1.03 - ratio) / se_ratio;
    let p_lo = 1.0 - normal_cdf(z_lo);
    let p_hi = 1.0 - normal_cdf(z_hi);
    let p_tost = p_lo.max(p_hi);
    TostResult {
        level_label: label.to_string(),
        ratio_vs_crater: ratio,
        log2_diff_bits: ratio.log2(),
        p_tost_3pct: p_tost,
        pass_tost_3pct: p_tost < 0.05 && (0.97..=1.03).contains(&ratio),
    }
}

/// Kruskal-Wallis H statistic and exact chi-square survival p-value (`df = k - 1`).
pub fn kruskal_wallis(groups: &[&[u64]]) -> (f64, f64) {
    let k = groups.len();
    if k < 2 {
        return (0.0, 1.0);
    }
    let total_n: usize = groups.iter().map(|g| g.len()).sum();
    let mut all: Vec<(u64, usize)> = Vec::with_capacity(total_n);
    for (gi, g) in groups.iter().enumerate() {
        for &v in *g {
            all.push((v, gi));
        }
    }
    all.sort_unstable_by_key(|&(v, _)| v);
    let mut rank_sums = vec![0.0f64; k];
    let mut tie_corr = 0.0f64;
    let mut i = 0;
    while i < total_n {
        let mut j = i + 1;
        while j < total_n && all[j].0 == all[i].0 {
            j += 1;
        }
        let cnt = (j - i) as f64;
        let avg_rank = 0.5 * ((i + 1 + j) as f64);
        for item in &all[i..j] {
            rank_sums[item.1] += avg_rank;
        }
        if j - i > 1 {
            tie_corr += cnt * cnt * cnt - cnt;
        }
        i = j;
    }
    let n = total_n as f64;
    let mut sum_sq = 0.0f64;
    for (gi, g) in groups.iter().enumerate() {
        let ni = g.len() as f64;
        sum_sq += (rank_sums[gi] * rank_sums[gi]) / ni;
    }
    let mut h = (12.0 / (n * (n + 1.0))) * sum_sq - 3.0 * (n + 1.0);
    let denom = 1.0 - tie_corr / (n * n * n - n);
    if denom > 0.0 {
        h /= denom;
    }
    let df = (k - 1) as f64;
    let p = chi2_sf(h.max(0.0), df);
    (h.max(0.0), p)
}

/// Chi-square survival function `P(Chi2_df >= x)` for integer `df in {1, 2, 3, ...}`.
fn chi2_sf(x: f64, df: f64) -> f64 {
    if x <= 0.0 {
        return 1.0;
    }
    let df_i = df.round() as usize;
    match df_i {
        1 => 2.0 * (1.0 - normal_cdf(x.sqrt())),
        2 => (-0.5 * x).exp(),
        3 => {
            let s = x.sqrt();
            2.0 * (1.0 - normal_cdf(s)) + (2.0 / std::f64::consts::PI).sqrt() * s * (-0.5 * x).exp()
        }
        _ => {
            // Wilson-Hilferty normal approximation for df >= 4
            let z = ((x / df).cbrt() - (1.0 - 2.0 / (9.0 * df))) / (2.0 / (9.0 * df)).sqrt();
            1.0 - normal_cdf(z)
        }
    }
}

/// Two-sample Kolmogorov-Smirnov distance `D` on integer samples.
pub fn ks_distance(a: &[u64], b: &[u64]) -> f64 {
    if a.is_empty() || b.is_empty() {
        return 0.0;
    }
    let mut sa = a.to_vec();
    let mut sb = b.to_vec();
    sa.sort_unstable();
    sb.sort_unstable();
    let na = sa.len() as f64;
    let nb = sb.len() as f64;
    let (mut i, mut j) = (0usize, 0usize);
    let mut d = 0.0f64;
    while i < sa.len() && j < sb.len() {
        let v = sa[i].min(sb[j]);
        while i < sa.len() && sa[i] == v {
            i += 1;
        }
        while j < sb.len() && sb[j] == v {
            j += 1;
        }
        let diff = ((i as f64) / na - (j as f64) / nb).abs();
        if diff > d {
            d = diff;
        }
    }
    d
}

fn min_deg_u128(c: u64) -> u128 {
    let c128 = c as u128;
    (1 + 7 * c128 * c128) / 4
}

fn seed_u64(tag: &str) -> u64 {
    let hex = crate::bigint::sha256_hex(tag.as_bytes());
    u64::from_str_radix(&hex[..16], 16).unwrap()
}

fn find_m41_kernels_path() -> String {
    let candidates = [
        "research/bin_koblitz_volcano_floor_20261225/data/m41_409_kernels.txt",
        "data/m41_409_kernels.txt",
        "../data/m41_409_kernels.txt",
    ];
    for c in &candidates {
        if std::path::Path::new(c).exists() {
            return (*c).to_string();
        }
    }
    panic!("Could not locate data/m41_409_kernels.txt");
}

/* ==================== Panel 1 Orchestrator ==================== */

pub fn run_panel1_all() -> Vec<Panel1CurveReport> {
    let mut reports = Vec::new();

    // ---------- 1. m = 29 (v = 8641, 2 levels: L=0 crater, L=1 floor) ----------
    {
        let f = Gf64Ctx::k29();
        let n_order = 536_830_604u64;
        let r = 16_067u64;
        let cofactor = n_order / r;
        let b_floor = find_floor_curve_parallel(f, n_order, 0x2026_1225_0029_0001, &[1]);
        let levels = vec![
            VolcanoLevel {
                label: "L0_crater".into(),
                conductor_f: 1,
                b_coeff: 1,
                has_tau: true,
                min_nonint_endo_deg: min_deg_u128(1),
            },
            VolcanoLevel {
                label: "L1_floor".into(),
                conductor_f: 8641,
                b_coeff: b_floor,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(8641),
            },
        ];
        let e0 = Ec64::new(f, 0, 1);
        let (aa1, _) = run_neg_rho_solves(e0, cofactor, r, 16_384, 0x2026_1225_29AA_0001, 1);
        let (aa2, _) = run_neg_rho_solves(e0, cofactor, r, 16_384, 0x2026_1225_29AA_0002, 1);
        let aa = evaluate_aa(&aa1, &aa2);

        let mut level_rho = Vec::new();
        let mut level_steps_vec = Vec::new();
        for (idx, lv) in levels.iter().enumerate() {
            let ec = Ec64::new(f, 0, lv.b_coeff);
            let (s, st) = run_neg_rho_solves(
                ec,
                cofactor,
                r,
                4_096,
                seed_u64("0x20261225_29LV_0001").wrapping_add(idx as u64 * 17),
                1,
            );
            level_rho.push((lv.label.clone(), s));
            level_steps_vec.push(st);
        }
        let (tau_s, _) =
            run_crater_tau_rho_solves(e0, cofactor, r, 4_096, seed_u64("0x20261225_29TA_0001"), 0);
        let refs: Vec<&[u64]> = level_steps_vec.iter().map(|v| v.as_slice()).collect();
        let (kw_h, kw_p) = kruskal_wallis(&refs);
        let tost_results: Vec<TostResult> = level_rho[1..]
            .iter()
            .map(|(lbl, s)| evaluate_tost_3pct(lbl, s, &level_rho[0].1))
            .collect();
        let ic_yields: Vec<IcYieldSummary> = levels
            .iter()
            .enumerate()
            .map(|(idx, lv)| {
                measure_ic_relation_yield(
                    Ec64::new(f, 0, lv.b_coeff),
                    &lv.label,
                    lv.has_tau,
                    cofactor,
                    r,
                    11,
                    2_048,
                    0x2026_1225_1C00_0001_u64.wrapping_add(idx as u64 * 101),
                )
            })
            .collect();
        let tau_sp = level_rho[0].1.mean_steps / tau_s.mean_steps;
        reports.push(Panel1CurveReport {
            m: 29,
            r,
            n_order,
            cofactor,
            conductor_v: 8641,
            levels,
            aa: Some(aa),
            level_rho,
            crater_tau_rho: tau_s,
            tau_speedup_vs_neg: tau_sp,
            tau_speedup_vs_unquot: tau_sp * std::f64::consts::SQRT_2,
            kw_h,
            kw_p,
            tost_results,
            dp_samples: Vec::new(),
            ic_yields,
            velu_maps: Vec::new(),
        });
    }

    // ---------- 2. m = 37 (v = 73 * 2663 = 194,399; ALL 4 levels + exact deg-73 Velu!) ----------
    {
        let f = Gf64Ctx::k37();
        let n_order = 137_439_487_532u64;
        let r = 230_603_167u64;
        let cofactor = n_order / r;
        let e0 = Ec64::new(f, 0, 1);
        let tower73 = Tower64::new(f, 9, vec![(1, 1), (0, 1)]);
        let cof73 = koblitz_ext_cofactor(37, 0, 9, 73);
        let (fwd73, xp73) = construct_velu64_in_tower(
            &e0,
            &tower73,
            73,
            41,
            &cof73,
            0x2026_1225_0037_0001,
            Some(1),
        );
        let dual73 = construct_dual_velu64_from_crater(&f, &tower73, &fwd73, &xp73, 41);
        let ver73 = verify_velu64_pair(
            &f,
            &fwd73,
            &dual73,
            n_order,
            cofactor,
            r,
            0x2026_1225_0404_0037,
            256,
            64,
        );
        assert!(ver73.all_passed(), "m=37 deg-73 Velu verification failed");

        let b_floor =
            find_floor_curve_parallel(f, n_order, 0x2026_1225_0037_0002, &[1, fwd73.b_cod]);
        let e_floor = Ec64::new(f, 0, b_floor);
        let (asc73, _) = construct_velu64_in_tower(
            &e_floor,
            &tower73,
            73,
            41,
            &cof73,
            0x2026_1225_0037_0003,
            None,
        );
        let b_l1b = asc73.b_cod;
        assert_ne!(b_l1b, 1);
        assert_ne!(b_l1b, b_floor);

        let levels = vec![
            VolcanoLevel {
                label: "L0_crater".into(),
                conductor_f: 1,
                b_coeff: 1,
                has_tau: true,
                min_nonint_endo_deg: min_deg_u128(1),
            },
            VolcanoLevel {
                label: "L1a_f73".into(),
                conductor_f: 73,
                b_coeff: fwd73.b_cod,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(73),
            },
            VolcanoLevel {
                label: "L1b_f2663".into(),
                conductor_f: 2663,
                b_coeff: b_l1b,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(2663),
            },
            VolcanoLevel {
                label: "L2_floor".into(),
                conductor_f: 194_399,
                b_coeff: b_floor,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(194_399),
            },
        ];

        let (aa1, _) = run_neg_rho_solves(e0, cofactor, r, 8_192, 0x2026_1225_37AA_0001, 6);
        let (aa2, _) = run_neg_rho_solves(e0, cofactor, r, 8_192, 0x2026_1225_37AA_0002, 6);
        let aa = evaluate_aa(&aa1, &aa2);

        let mut level_rho = Vec::new();
        let mut level_steps_vec = Vec::new();
        for (idx, lv) in levels.iter().enumerate() {
            let ec = Ec64::new(f, 0, lv.b_coeff);
            let (s, st) = run_neg_rho_solves(
                ec,
                cofactor,
                r,
                4_096,
                seed_u64("0x20261225_37LV_0001").wrapping_add(idx as u64 * 17),
                6,
            );
            level_rho.push((lv.label.clone(), s));
            level_steps_vec.push(st);
        }
        let (tau_s, _) =
            run_crater_tau_rho_solves(e0, cofactor, r, 2_048, seed_u64("0x20261225_37TA_0001"), 4);
        let refs: Vec<&[u64]> = level_steps_vec.iter().map(|v| v.as_slice()).collect();
        let (kw_h, kw_p) = kruskal_wallis(&refs);
        let tost_results: Vec<TostResult> = level_rho[1..]
            .iter()
            .map(|(lbl, s)| evaluate_tost_3pct(lbl, s, &level_rho[0].1))
            .collect();
        let ic_yields: Vec<IcYieldSummary> = levels
            .iter()
            .enumerate()
            .map(|(idx, lv)| {
                measure_ic_relation_yield(
                    Ec64::new(f, 0, lv.b_coeff),
                    &lv.label,
                    lv.has_tau,
                    cofactor,
                    r,
                    13,
                    2_048,
                    0x2026_1225_1C37_0001_u64.wrapping_add(idx as u64 * 101),
                )
            })
            .collect();
        let tau_sp = level_rho[0].1.mean_steps / tau_s.mean_steps;
        reports.push(Panel1CurveReport {
            m: 37,
            r,
            n_order,
            cofactor,
            conductor_v: 194_399,
            levels,
            aa: Some(aa),
            level_rho,
            crater_tau_rho: tau_s,
            tau_speedup_vs_neg: tau_sp,
            tau_speedup_vs_unquot: tau_sp * std::f64::consts::SQRT_2,
            kw_h,
            kw_p,
            tost_results,
            dp_samples: Vec::new(),
            ic_yields,
            velu_maps: vec![("K37_ell73".into(), fwd73, dual73, ver73)],
        });
    }

    // ---------- 3. m = 41 (v = 409 * 1721 = 703,889; ALL 4 levels + deg-409 Velu verified 100% + DP sample!) ----------
    {
        let f = Gf64Ctx::k41();
        let n_order = 2_199_025_563_772u64;
        let r = 549_756_390_943u64;
        let cofactor = 4u64;
        let e0 = Ec64::new(f, 0, 1);
        let (fwd409, dual409, b_l1b, b_floor) =
            crate::ec_velu::load_m41_409_maps(&find_m41_kernels_path());
        let ver409 = verify_velu64_pair(
            &f,
            &fwd409,
            &dual409,
            n_order,
            cofactor,
            r,
            0x2026_1225_0404_0041,
            256,
            64,
        );
        assert!(ver409.all_passed(), "m=41 deg-409 Velu verification failed");
        let mut chk_rng = SplitMix64(0x2026_1225_0041_9999);
        assert!(Ec64::new(f, 0, b_l1b).check_order_prob(n_order, &mut chk_rng, 16));
        assert!(Ec64::new(f, 0, b_floor).check_order_prob(n_order, &mut chk_rng, 16));

        let levels = vec![
            VolcanoLevel {
                label: "L0_crater".into(),
                conductor_f: 1,
                b_coeff: 1,
                has_tau: true,
                min_nonint_endo_deg: min_deg_u128(1),
            },
            VolcanoLevel {
                label: "L1a_f409".into(),
                conductor_f: 409,
                b_coeff: fwd409.b_cod,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(409),
            },
            VolcanoLevel {
                label: "L1b_f1721".into(),
                conductor_f: 1721,
                b_coeff: b_l1b,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(1721),
            },
            VolcanoLevel {
                label: "L2_floor".into(),
                conductor_f: 703_889,
                b_coeff: b_floor,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(703_889),
            },
        ];

        // Verified full solves + crater tau-rho
        let mut level_rho = Vec::new();
        for (idx, lv) in levels.iter().enumerate() {
            let ec = Ec64::new(f, 0, lv.b_coeff);
            let (s, _st) = run_neg_rho_solves(
                ec,
                cofactor,
                r,
                32,
                seed_u64("0x20261225_41LV_0001").wrapping_add(idx as u64 * 17),
                10,
            );
            level_rho.push((lv.label.clone(), s));
        }
        let (tau_s, _) =
            run_crater_tau_rho_solves(e0, cofactor, r, 64, seed_u64("0x20261225_41TA_0001"), 8);

        // DP-sampled A/A calibration (33.55M steps/stream ~ 32,768 DP intervals!) + 4-level DP comparison
        let dp_aa1 = run_dp_interval_sample(e0, cofactor, r, 33_554_432, 0x2026_1225_41AA_0001, 10);
        let dp_aa2 = run_dp_interval_sample(e0, cofactor, r, 33_554_432, 0x2026_1225_41AA_0002, 10);
        let aa = evaluate_aa(
            &summarize_steps(&dp_aa1, dp_aa1.len(), dp_aa1.len(), 0),
            &summarize_steps(&dp_aa2, dp_aa2.len(), dp_aa2.len(), 0),
        );

        let mut dp_raw = Vec::new();
        for (idx, lv) in levels.iter().enumerate() {
            let ivs = run_dp_interval_sample(
                Ec64::new(f, 0, lv.b_coeff),
                cofactor,
                r,
                33_554_432,
                seed_u64("0x20261225_41DP_0001").wrapping_add(idx as u64 * 29),
                10,
            );
            dp_raw.push((lv.label.clone(), ivs));
        }
        let dp_refs: Vec<&[u64]> = dp_raw.iter().map(|(_, v)| v.as_slice()).collect();
        let (kw_h, kw_p) = kruskal_wallis(&dp_refs);
        let crater_dp_s = summarize_steps(&dp_raw[0].1, dp_raw[0].1.len(), dp_raw[0].1.len(), 0);
        let tost_results: Vec<TostResult> = dp_raw[1..]
            .iter()
            .map(|(lbl, ivs)| {
                let s = summarize_steps(ivs, ivs.len(), ivs.len(), 0);
                evaluate_tost_3pct(lbl, &s, &crater_dp_s)
            })
            .collect();
        let dp_samples: Vec<DpSampleSummary> = dp_raw
            .iter()
            .map(|(lbl, ivs)| {
                let s = summarize_steps(ivs, ivs.len(), ivs.len(), 0);
                DpSampleSummary {
                    level_label: lbl.clone(),
                    total_steps: 33_554_432,
                    dp_count: ivs.len(),
                    mean_interval: s.mean_steps,
                    sd_interval: s.sd_steps,
                    ratio_vs_crater: s.mean_steps / crater_dp_s.mean_steps,
                    ks_vs_crater: ks_distance(ivs, &dp_raw[0].1),
                }
            })
            .collect();

        let ic_yields: Vec<IcYieldSummary> = levels
            .iter()
            .enumerate()
            .map(|(idx, lv)| {
                measure_ic_relation_yield(
                    Ec64::new(f, 0, lv.b_coeff),
                    &lv.label,
                    lv.has_tau,
                    cofactor,
                    r,
                    14,
                    2_048,
                    0x2026_1225_1C41_0001_u64.wrapping_add(idx as u64 * 101),
                )
            })
            .collect();
        let tau_sp = level_rho[0].1.mean_steps / tau_s.mean_steps;
        reports.push(Panel1CurveReport {
            m: 41,
            r,
            n_order,
            cofactor,
            conductor_v: 703_889,
            levels,
            aa: Some(aa),
            level_rho,
            crater_tau_rho: tau_s,
            tau_speedup_vs_neg: tau_sp,
            tau_speedup_vs_unquot: tau_sp * std::f64::consts::SQRT_2,
            kw_h,
            kw_p,
            tost_results,
            dp_samples,
            ic_yields,
            velu_maps: vec![("K41_ell409".into(), fwd409, dual409, ver409)],
        });
    }

    // ---------- 4. m = 51 (v = 271 * 120871 = 32,756,041; ALL 4 levels + live deg-271 Velu + clean A/A!) ----------
    {
        let f = Gf64Ctx::k51();
        let n_order = 2_251_799_852_369_764u64;
        let r = 17_192_986_687u64;
        let cofactor = n_order / r;
        let e0 = Ec64::new(f, 0, 1);
        let b_l1b = 7_746_411_922_983u64;
        let e_l1b = Ec64::new(f, 0, b_l1b);
        let tower271 = Tower64::new(f, 45, vec![(43, 1), (0, 2)]);
        let cof271 = koblitz_ext_cofactor(51, 0, 45, 271);

        // Construct upper (L0 -> L1a) and lower (L1b -> L2, excluding historical pilot) deg-271 Velu maps in parallel!
        let ((fwd271, dual271, ver271), (deep_fwd271, deep_dual271, ver271_deep)) =
            std::thread::scope(|s| {
                let h_upper = s.spawn(|| {
                    let (fwd, xp) = construct_velu64_in_tower(
                        &e0,
                        &tower271,
                        271,
                        232,
                        &cof271,
                        0x2026_1225_0051_0001,
                        Some(1),
                    );
                    let dual = construct_dual_velu64_from_crater(&f, &tower271, &fwd, &xp, 232);
                    let ver = verify_velu64_pair(
                        &f,
                        &fwd,
                        &dual,
                        n_order,
                        cofactor,
                        r,
                        0x2026_1225_0404_0051,
                        256,
                        64,
                    );
                    assert!(ver.all_passed(), "m=51 upper deg-271 Velu failed");
                    (fwd, dual, ver)
                });
                let h_lower = s.spawn(|| {
                    let mut chk_rng = SplitMix64(0x2026_1225_0051_9999);
                    assert!(e_l1b.check_order_prob(n_order, &mut chk_rng, 32));
                    let (dfwd, _) = construct_velu64_in_tower(
                        &e_l1b,
                        &tower271,
                        271,
                        232,
                        &cof271,
                        0x2026_1225_0051_0002,
                        Some(675_235_026_289_400u64),
                    );
                    let b_fl = dfwd.b_cod;
                    assert_ne!(b_fl, 675_235_026_289_400u64);
                    assert_ne!(b_fl, b_l1b);
                    let e_fl = Ec64::new(f, 0, b_fl);
                    let (mut ddual, _) = construct_velu64_in_tower(
                        &e_fl,
                        &tower271,
                        271,
                        232,
                        &cof271,
                        0x2026_1225_0051_0003,
                        None,
                    );
                    assert_eq!(ddual.b_cod, b_l1b);
                    let mut rng_s = SplitMix64(0x5160_5102);
                    for _ in 0..16 {
                        let p = e_l1b.random_point(&mut rng_s);
                        let fp = dfwd.eval(&f, p);
                        if !fp.inf {
                            let back = ddual.eval(&f, fp);
                            let target = e_l1b.smul(271, p);
                            if back == e_l1b.neg(target) && back != target {
                                ddual.negate_y = true;
                            }
                            break;
                        }
                    }
                    let ver = verify_velu64_pair(
                        &f,
                        &dfwd,
                        &ddual,
                        n_order,
                        cofactor,
                        r,
                        0x2026_1225_0404_5102,
                        256,
                        64,
                    );
                    assert!(ver.all_passed(), "m=51 deep deg-271 Velu failed");
                    (dfwd, ddual, ver)
                });
                (h_upper.join().unwrap(), h_lower.join().unwrap())
            });
        let b_floor = deep_fwd271.b_cod;

        let levels = vec![
            VolcanoLevel {
                label: "L0_crater".into(),
                conductor_f: 1,
                b_coeff: 1,
                has_tau: true,
                min_nonint_endo_deg: min_deg_u128(1),
            },
            VolcanoLevel {
                label: "L1a_f271".into(),
                conductor_f: 271,
                b_coeff: fwd271.b_cod,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(271),
            },
            VolcanoLevel {
                label: "L1b_f120871".into(),
                conductor_f: 120_871,
                b_coeff: b_l1b,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(120_871),
            },
            VolcanoLevel {
                label: "L2_floor".into(),
                conductor_f: 32_756_041,
                b_coeff: b_floor,
                has_tau: false,
                min_nonint_endo_deg: min_deg_u128(32_756_041),
            },
        ];

        // Verified full solves across all 4 levels + crater tau-rho
        let mut level_rho = Vec::new();
        for (idx, lv) in levels.iter().enumerate() {
            let ec = Ec64::new(f, 0, lv.b_coeff);
            let (s, _st) = run_neg_rho_solves(
                ec,
                cofactor,
                r,
                64,
                seed_u64("0x20261225_51LV_0001").wrapping_add(idx as u64 * 17),
                10,
            );
            level_rho.push((lv.label.clone(), s));
        }
        let (tau_s, _) =
            run_crater_tau_rho_solves(e0, cofactor, r, 128, seed_u64("0x20261225_51TA_0001"), 7);

        // Clean A/A-calibrated DP-sampled step/distribution comparison across ALL 4 levels!
        // 33,554,432 steps/stream (~32,768 DP intervals/stream -> SE = 0.55%!)
        let dp_aa1 = run_dp_interval_sample(e0, cofactor, r, 33_554_432, 0x2026_1225_51AA_0001, 10);
        let dp_aa2 = run_dp_interval_sample(e0, cofactor, r, 33_554_432, 0x2026_1225_51AA_0002, 10);
        let aa = evaluate_aa(
            &summarize_steps(&dp_aa1, dp_aa1.len(), dp_aa1.len(), 0),
            &summarize_steps(&dp_aa2, dp_aa2.len(), dp_aa2.len(), 0),
        );

        let mut dp_raw = Vec::new();
        for (idx, lv) in levels.iter().enumerate() {
            let ivs = run_dp_interval_sample(
                Ec64::new(f, 0, lv.b_coeff),
                cofactor,
                r,
                16_777_216,
                seed_u64("0x20261225_51DP_0001").wrapping_add(idx as u64 * 29),
                10,
            );
            dp_raw.push((lv.label.clone(), ivs));
        }
        let dp_refs: Vec<&[u64]> = dp_raw.iter().map(|(_, v)| v.as_slice()).collect();
        let (kw_h, kw_p) = kruskal_wallis(&dp_refs);
        let crater_dp_s = summarize_steps(&dp_raw[0].1, dp_raw[0].1.len(), dp_raw[0].1.len(), 0);
        let tost_results: Vec<TostResult> = dp_raw[1..]
            .iter()
            .map(|(lbl, ivs)| {
                let s = summarize_steps(ivs, ivs.len(), ivs.len(), 0);
                evaluate_tost_3pct(lbl, &s, &crater_dp_s)
            })
            .collect();
        let dp_samples: Vec<DpSampleSummary> = dp_raw
            .iter()
            .map(|(lbl, ivs)| {
                let s = summarize_steps(ivs, ivs.len(), ivs.len(), 0);
                DpSampleSummary {
                    level_label: lbl.clone(),
                    total_steps: 33_554_432,
                    dp_count: ivs.len(),
                    mean_interval: s.mean_steps,
                    sd_interval: s.sd_steps,
                    ratio_vs_crater: s.mean_steps / crater_dp_s.mean_steps,
                    ks_vs_crater: ks_distance(ivs, &dp_raw[0].1),
                }
            })
            .collect();

        let ic_yields: Vec<IcYieldSummary> = levels
            .iter()
            .enumerate()
            .map(|(idx, lv)| {
                measure_ic_relation_yield(
                    Ec64::new(f, 0, lv.b_coeff),
                    &lv.label,
                    lv.has_tau,
                    cofactor,
                    r,
                    15,
                    2_048,
                    0x2026_1225_1C51_0001_u64.wrapping_add(idx as u64 * 101),
                )
            })
            .collect();
        let tau_sp = level_rho[0].1.mean_steps / tau_s.mean_steps;
        reports.push(Panel1CurveReport {
            m: 51,
            r,
            n_order,
            cofactor,
            conductor_v: 32_756_041,
            levels,
            aa: Some(aa),
            level_rho,
            crater_tau_rho: tau_s,
            tau_speedup_vs_neg: tau_sp,
            tau_speedup_vs_unquot: tau_sp * std::f64::consts::SQRT_2,
            kw_h,
            kw_p,
            tost_results,
            dp_samples,
            ic_yields,
            velu_maps: vec![
                ("K51_L0_L1a_ell271".into(), fwd271, dual271, ver271),
                ("K51_L1b_L2_ell271".into(), deep_fwd271, deep_dual271, ver271_deep),
            ],
        });
    }

    reports
}
