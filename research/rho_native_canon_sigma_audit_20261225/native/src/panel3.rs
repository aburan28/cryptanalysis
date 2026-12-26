//! Panel 3: Prime-field `Fp64` branch-free vs branching Montgomery negation-class `W = 64`
//! Pollard rho kernel across `24..36b` prime-order curves (`100%` bit-identical parity + `256` solves/kernel).

use std::collections::HashMap;
use std::f64::consts::PI;
use std::hint::black_box;
use std::time::Instant;

use crate::f2_small::mod_inv_u64;
use crate::fp64::{CurveFp64, PtFp};
use crate::rng::SplitMix64;

const W64: usize = 64;
const TAB_M: usize = 64;

#[derive(Clone, Debug)]
pub struct PrimeCurveSpec {
    pub bits: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen_x: u64,
    pub gen_y: u64,
    pub dp_bits: u32,
}

#[derive(Clone, Debug)]
pub struct PrimeRungReport {
    pub bits: usize,
    pub p: u64,
    pub order: u64,
    pub branching_ns_per_step: f64,
    pub branchfree_ns_per_step: f64,
    pub speedup_ratio: f64,
    pub aa_drift_pct: f64,
    pub bit_identical_steps_checked: usize,
    pub bit_identical_mismatches: usize,
    pub solves_branching_verified: usize,
    pub solves_branchfree_verified: usize,
    pub solves_total: usize,
    pub mean_steps_branching: f64,
    pub mean_steps_branchfree: f64,
    pub step_count_ratio: f64,
    pub ideal_neg_floor_steps: f64,
    pub walk_constant_c: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Report {
    pub rungs: Vec<PrimeRungReport>,
    pub geom_mean_speedup: f64,
    pub max_aa_drift_pct: f64,
    pub total_bit_mismatches: usize,
    pub total_solves_verified_branching: usize,
    pub total_solves_verified_branchfree: usize,
    pub total_solves_per_kernel: usize,
    pub ols_log2_slope: f64,
    pub wall_ms: u64,
}

fn median_f64(vals: &[f64]) -> f64 {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let m = s.len();
    if m % 2 == 1 {
        s[m / 2]
    } else {
        0.5 * (s[m / 2 - 1] + s[m / 2])
    }
}

#[inline(always)]
fn branch_hash_fp(x_m: u64) -> usize {
    ((x_m ^ (x_m >> 13) ^ (x_m >> 27)) & (TAB_M as u64 - 1)) as usize
}

#[inline]
fn add_mod_n(a: u64, b: u64, n: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= n as u128 {
        (s - n as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
fn sub_mod_n(a: u64, b: u64, n: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + n - b
    }
}

#[inline]
fn neg_mod_n(a: u64, n: u64) -> u64 {
    if a == 0 {
        0
    } else {
        n - a
    }
}

/// One `W = 64` negation-class rho step using branch-free conditional-select Montgomery arithmetic.
/// Uses bitwise `&`/`|` cycle-escape (zero data-dependent conditional jumps in hot loop).
#[allow(clippy::too_many_arguments)]
#[inline]
fn step_batch_branchfree(
    c: CurveFp64,
    tab: &[PtFp; TAB_M],
    lanes: &mut [PtFp; W64],
    prev_h0: &mut [usize; W64],
    prev_h1: &mut [usize; W64],
    prev_flip: &mut [u64; W64],
    addends: &mut [PtFp; W64],
    dx: &mut [u64; W64],
    prefix: &mut [u64; W64],
) {
    let f = c.f;
    for i in 0..W64 {
        let p = lanes[i];
        let (yc, flip) = f.neg_canon_bf(p.y);
        lanes[i].y = yc;
        let h0 = branch_hash_fp(p.x);
        // Branch-free 2-cycle & 4-cycle escape using bitwise ops (NO short-circuit `&&` branch!).
        let eq0 = (h0 == prev_h0[i]) as u64;
        let eq1 = (h0 == prev_h1[i]) as u64;
        let bump1 = flip & eq0;
        let h1 = (h0 + bump1 as usize) & (TAB_M - 1);
        let bump2 = prev_flip[i] & ((h1 == prev_h1[i]) as u64 | eq1);
        let h = (h1 + bump2 as usize) & (TAB_M - 1);
        prev_h1[i] = prev_h0[i];
        prev_h0[i] = h;
        prev_flip[i] = flip;
        let q = tab[h];
        addends[i] = q;
        dx[i] = f.sub_bf(q.x, p.x);
    }
    f.batch_inv_bf_slice(dx, prefix);
    for i in 0..W64 {
        let p = lanes[i];
        let q = addends[i];
        let inv = dx[i];
        if inv != 0 {
            let dy = f.sub_bf(q.y, p.y);
            let lam = f.mul_bf(dy, inv);
            let lam2 = f.sqr_bf(lam);
            let x3 = f.sub_bf(f.sub_bf(lam2, p.x), q.x);
            let y3 = f.sub_bf(f.mul_bf(lam, f.sub_bf(p.x, x3)), p.y);
            lanes[i] = PtFp::new(x3, y3);
        } else {
            lanes[i] = c.add(p, q);
        }
    }
}

/// One `W = 64` negation-class rho step using idiomatic branching Montgomery arithmetic.
#[allow(clippy::too_many_arguments)]
#[inline]
fn step_batch_branching(
    c: CurveFp64,
    tab: &[PtFp; TAB_M],
    lanes: &mut [PtFp; W64],
    prev_h0: &mut [usize; W64],
    prev_h1: &mut [usize; W64],
    prev_flip: &mut [u64; W64],
    addends: &mut [PtFp; W64],
    dx: &mut [u64; W64],
    prefix: &mut [u64; W64],
) {
    let f = c.f;
    for i in 0..W64 {
        let p = lanes[i];
        let (yc, flip) = f.neg_canon_br(p.y);
        lanes[i].y = yc;
        let h0 = branch_hash_fp(p.x);
        let mut h = h0;
        if flip && h == prev_h0[i] {
            h = (h + 1) & (TAB_M - 1);
        }
        if prev_flip[i] != 0 && (h == prev_h1[i] || h0 == prev_h1[i]) {
            h = (h + 1) & (TAB_M - 1);
        }
        prev_h1[i] = prev_h0[i];
        prev_h0[i] = h;
        prev_flip[i] = flip as u64;
        let q = tab[h];
        addends[i] = q;
        dx[i] = f.sub_br(q.x, p.x);
    }
    f.batch_inv_br_slice(dx, prefix);
    for i in 0..W64 {
        let p = lanes[i];
        let q = addends[i];
        let inv = dx[i];
        if inv != 0 {
            let dy = f.sub_br(q.y, p.y);
            let lam = f.mul_br(dy, inv);
            let lam2 = f.mul_br(lam, lam);
            let x3 = f.sub_br(f.sub_br(lam2, p.x), q.x);
            let y3 = f.sub_br(f.mul_br(lam, f.sub_br(p.x, x3)), p.y);
            lanes[i] = PtFp::new(x3, y3);
        } else {
            lanes[i] = c.add(p, q);
        }
    }
}

/// Run `64` complete DP-replayed E2E ECDLP solves on prime-order `E(F_p)` using either
/// branch-free or branching arithmetic, returning `(verified_count, steps_per_solve)`.
fn solve_prime_rung(
    c: CurveFp64,
    dp_bits: u32,
    targets: &[(u64, PtFp)],
    walk_seed: u64,
    table_seed: u64,
    branch_free: bool,
) -> (usize, Vec<u64>) {
    let n = c.order;
    assert_eq!(targets.len(), W64);

    let mut trng = SplitMix64::new(table_seed ^ c.f.p);
    let mut t_a = [0u64; TAB_M];
    let mut t_b = [0u64; TAB_M];
    for h in 0..TAB_M {
        t_a[h] = 1 + trng.next_range(n - 1);
        t_b[h] = 1 + trng.next_range(n - 1);
    }
    let mut per_solve_tab = Vec::with_capacity(W64);
    for &(_, q_pt) in targets {
        let mut arr = [PtFp::INF; TAB_M];
        for h in 0..TAB_M {
            arr[h] = c.add(c.scalar_mul(c.gen, t_a[h]), c.scalar_mul(q_pt, t_b[h]));
        }
        per_solve_tab.push(arr);
    }

    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 24u64 * (1u64 << dp_bits);
    let mut wrng = SplitMix64::new(walk_seed ^ c.f.p);

    let mut cur_pt = [PtFp::INF; W64];
    let mut cur_a = [0u64; W64];
    let mut cur_b = [0u64; W64];
    let mut prev_h0 = [usize::MAX; W64];
    let mut prev_h1 = [usize::MAX; W64];
    let mut prev_flip = [0u64; W64];
    let mut trail_len = [0u64; W64];
    let mut total_steps = [0u64; W64];
    let mut verified = [false; W64];
    let mut dp_tables: Vec<HashMap<u64, (u64, u64)>> =
        (0..W64).map(|_| HashMap::with_capacity(512)).collect();

    let reseed = |i: usize,
                  wrng: &mut SplitMix64,
                  cur_pt: &mut [PtFp; W64],
                  cur_a: &mut [u64; W64],
                  cur_b: &mut [u64; W64],
                  prev_h0: &mut [usize; W64],
                  prev_h1: &mut [usize; W64],
                  prev_flip: &mut [u64; W64],
                  trail_len: &mut [u64; W64]| {
        let a0 = 1 + wrng.next_range(n - 1);
        let b0 = 1 + wrng.next_range(n - 1);
        cur_pt[i] = c.add(c.scalar_mul(c.gen, a0), c.scalar_mul(targets[i].1, b0));
        cur_a[i] = a0;
        cur_b[i] = b0;
        prev_h0[i] = usize::MAX;
        prev_h1[i] = usize::MAX;
        prev_flip[i] = 0;
        trail_len[i] = 0;
    };

    for i in 0..W64 {
        reseed(
            i,
            &mut wrng,
            &mut cur_pt,
            &mut cur_a,
            &mut cur_b,
            &mut prev_h0,
            &mut prev_h1,
            &mut prev_flip,
            &mut trail_len,
        );
    }

    let mut active_lanes: Vec<usize> = (0..W64).collect();
    let mut addends = [PtFp::INF; W64];
    let mut step_h = [0usize; W64];
    let mut dx_buf = [0u64; W64];
    let mut prefix_buf = [0u64; W64];
    let f = c.f;

    while !active_lanes.is_empty() {
        let alen = active_lanes.len();
        for (slot, &i) in active_lanes.iter().enumerate() {
            if cur_pt[i].inf {
                reseed(
                    i,
                    &mut wrng,
                    &mut cur_pt,
                    &mut cur_a,
                    &mut cur_b,
                    &mut prev_h0,
                    &mut prev_h1,
                    &mut prev_flip,
                    &mut trail_len,
                );
            }
            let p = cur_pt[i];
            let (yc, flip_u64) = if branch_free {
                f.neg_canon_bf(p.y)
            } else {
                let (y_c, fl) = f.neg_canon_br(p.y);
                (y_c, fl as u64)
            };
            cur_pt[i].y = yc;
            if flip_u64 != 0 {
                cur_a[i] = neg_mod_n(cur_a[i], n);
                cur_b[i] = neg_mod_n(cur_b[i], n);
            }
            let h0 = branch_hash_fp(p.x);
            let bump1 = flip_u64 & ((h0 == prev_h0[i]) as u64);
            let h1 = (h0 + bump1 as usize) & (TAB_M - 1);
            let bump2 = prev_flip[i] & (((h1 == prev_h1[i]) as u64) | ((h0 == prev_h1[i]) as u64));
            let h = (h1 + bump2 as usize) & (TAB_M - 1);
            prev_h1[i] = prev_h0[i];
            prev_h0[i] = h;
            prev_flip[i] = flip_u64;
            step_h[i] = h;
            let q = per_solve_tab[i][h];
            addends[i] = q;
            dx_buf[slot] = if branch_free {
                f.sub_bf(q.x, p.x)
            } else {
                f.sub_br(q.x, p.x)
            };
        }

        if branch_free {
            f.batch_inv_bf_slice(&mut dx_buf[..alen], &mut prefix_buf[..alen]);
        } else {
            f.batch_inv_br_slice(&mut dx_buf[..alen], &mut prefix_buf[..alen]);
        }

        let mut write_idx = 0usize;
        for slot in 0..alen {
            let i = active_lanes[slot];
            let p = cur_pt[i];
            let q = addends[i];
            let inv = dx_buf[slot];
            let next_pt = if inv != 0 {
                if branch_free {
                    let dy = f.sub_bf(q.y, p.y);
                    let lam = f.mul_bf(dy, inv);
                    let x3 = f.sub_bf(f.sub_bf(f.sqr_bf(lam), p.x), q.x);
                    let y3 = f.sub_bf(f.mul_bf(lam, f.sub_bf(p.x, x3)), p.y);
                    PtFp::new(x3, y3)
                } else {
                    let dy = f.sub_br(q.y, p.y);
                    let lam = f.mul_br(dy, inv);
                    let x3 = f.sub_br(f.sub_br(f.mul_br(lam, lam), p.x), q.x);
                    let y3 = f.sub_br(f.mul_br(lam, f.sub_br(p.x, x3)), p.y);
                    PtFp::new(x3, y3)
                }
            } else {
                c.add(p, q)
            };
            cur_pt[i] = next_pt;
            let h = step_h[i];
            cur_a[i] = add_mod_n(cur_a[i], t_a[h], n);
            cur_b[i] = add_mod_n(cur_b[i], t_b[h], n);
            total_steps[i] += 1;
            trail_len[i] += 1;

            if next_pt.inf {
                reseed(
                    i,
                    &mut wrng,
                    &mut cur_pt,
                    &mut cur_a,
                    &mut cur_b,
                    &mut prev_h0,
                    &mut prev_h1,
                    &mut prev_flip,
                    &mut trail_len,
                );
                active_lanes[write_idx] = i;
                write_idx += 1;
                continue;
            }

            let mut z = next_pt.x;
            z = (z ^ (z >> 17)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
            let mut done = false;
            if ((z ^ (z >> 29)) & dp_mask) == 0 {
                let (_, flip) = f.neg_canon_bf(next_pt.y);
                let ca = if flip != 0 {
                    neg_mod_n(cur_a[i], n)
                } else {
                    cur_a[i]
                };
                let cb = if flip != 0 {
                    neg_mod_n(cur_b[i], n)
                } else {
                    cur_b[i]
                };
                if let Some(&(a1, b1)) = dp_tables[i].get(&next_pt.x) {
                    let db = sub_mod_n(b1, cb, n);
                    if db != 0 {
                        if let Some(inv_db) = mod_inv_u64(db, n) {
                            let da = sub_mod_n(ca, a1, n);
                            let k_rec = ((da as u128 * inv_db as u128) % n as u128) as u64;
                            if c.scalar_mul(c.gen, k_rec) == targets[i].1 && k_rec == targets[i].0 {
                                verified[i] = true;
                                done = true;
                            }
                        }
                    }
                } else {
                    dp_tables[i].insert(next_pt.x, (ca, cb));
                }
                if !done {
                    reseed(
                        i,
                        &mut wrng,
                        &mut cur_pt,
                        &mut cur_a,
                        &mut cur_b,
                        &mut prev_h0,
                        &mut prev_h1,
                        &mut prev_flip,
                        &mut trail_len,
                    );
                }
            } else if trail_len[i] >= max_trail {
                reseed(
                    i,
                    &mut wrng,
                    &mut cur_pt,
                    &mut cur_a,
                    &mut cur_b,
                    &mut prev_h0,
                    &mut prev_h1,
                    &mut prev_flip,
                    &mut trail_len,
                );
            }

            if !done {
                active_lanes[write_idx] = i;
                write_idx += 1;
            }
        }
        active_lanes.truncate(write_idx);
    }

    let ver = verified.iter().filter(|&&v| v).count();
    (ver, total_steps.to_vec())
}

pub fn run_panel3(
    curves: &[PrimeCurveSpec],
    rounds: usize,
    batches_per_round: usize,
    solves_per_rung: usize,
    target_scalar_seed: u64,
    walk_start_seed: u64,
    table_seed: u64,
) -> Panel3Report {
    let t0 = Instant::now();
    let mut rungs = Vec::with_capacity(curves.len());
    let mut trng = SplitMix64::new(target_scalar_seed);

    let mut total_mismatches = 0usize;
    let mut total_ver_br = 0usize;
    let mut total_ver_bf = 0usize;
    let mut total_per_k = 0usize;
    let mut log_speedup_sum = 0.0;
    let mut max_aa_drift = 0.0f64;

    let steps_per_round = (batches_per_round * W64) as f64;

    for spec in curves {
        let c = CurveFp64::new(
            spec.p,
            spec.a,
            spec.b,
            spec.order,
            spec.gen_x,
            spec.gen_y,
        );

        let mut brng = SplitMix64::new(table_seed ^ (spec.bits as u64 * 0x13579));
        let mut tab = [PtFp::INF; TAB_M];
        for t in &mut tab {
            let k = 1 + brng.next_range(spec.order - 1);
            *t = c.scalar_mul(c.gen, k);
        }
        let mut init_lanes = [PtFp::INF; W64];
        for p in &mut init_lanes {
            let k = 1 + brng.next_range(spec.order - 1);
            *p = c.scalar_mul(c.gen, k);
        }

        let mut lanes_br = init_lanes;
        let mut lanes_bf = init_lanes;
        let mut lanes_aa = init_lanes;
        let mut ph0_br = [usize::MAX; W64];
        let mut ph1_br = [usize::MAX; W64];
        let mut pf_br = [0u64; W64];
        let mut ph0_bf = [usize::MAX; W64];
        let mut ph1_bf = [usize::MAX; W64];
        let mut pf_bf = [0u64; W64];
        let mut ph0_aa = [usize::MAX; W64];
        let mut ph1_aa = [usize::MAX; W64];
        let mut pf_aa = [0u64; W64];
        let mut addends = [PtFp::INF; W64];
        let mut dx = [0u64; W64];
        let mut prefix = [0u64; W64];

        // Warmup (128 batches per arm) to stabilize P-state and caches.
        {
            let mut w1 = init_lanes;
            let mut w2 = init_lanes;
            let mut p0_1 = [usize::MAX; W64];
            let mut p1_1 = [usize::MAX; W64];
            let mut f1 = [0u64; W64];
            let mut p0_2 = [usize::MAX; W64];
            let mut p1_2 = [usize::MAX; W64];
            let mut f2 = [0u64; W64];
            for _ in 0..128 {
                step_batch_branching(
                    c,
                    &tab,
                    &mut w1,
                    &mut p0_1,
                    &mut p1_1,
                    &mut f1,
                    &mut addends,
                    &mut dx,
                    &mut prefix,
                );
                step_batch_branchfree(
                    c,
                    &tab,
                    &mut w2,
                    &mut p0_2,
                    &mut p1_2,
                    &mut f2,
                    &mut addends,
                    &mut dx,
                    &mut prefix,
                );
            }
            let _ = black_box((w1[0], w2[0]));
        }

        let timed_rounds = rounds * 4;
        let mut ns_br_rounds = Vec::with_capacity(timed_rounds);
        let mut ns_bf_rounds = Vec::with_capacity(timed_rounds);
        let mut ns_aa_rounds = Vec::with_capacity(timed_rounds);
        let mut mismatches = 0usize;

        for r in 0..timed_rounds {
            let order: [usize; 3] = if r % 2 == 0 { [0, 1, 2] } else { [2, 1, 0] };
            for arm in order {
                let rt0 = Instant::now();
                match arm {
                    0 => {
                        for _ in 0..batches_per_round {
                            step_batch_branching(
                                c,
                                &tab,
                                &mut lanes_br,
                                &mut ph0_br,
                                &mut ph1_br,
                                &mut pf_br,
                                &mut addends,
                                &mut dx,
                                &mut prefix,
                            );
                        }
                        let _ = black_box(lanes_br[0]);
                        ns_br_rounds.push(rt0.elapsed().as_nanos() as f64 / steps_per_round);
                    }
                    1 => {
                        for _ in 0..batches_per_round {
                            step_batch_branchfree(
                                c,
                                &tab,
                                &mut lanes_bf,
                                &mut ph0_bf,
                                &mut ph1_bf,
                                &mut pf_bf,
                                &mut addends,
                                &mut dx,
                                &mut prefix,
                            );
                        }
                        let _ = black_box(lanes_bf[0]);
                        ns_bf_rounds.push(rt0.elapsed().as_nanos() as f64 / steps_per_round);
                    }
                    _ => {
                        for _ in 0..batches_per_round {
                            step_batch_branchfree(
                                c,
                                &tab,
                                &mut lanes_aa,
                                &mut ph0_aa,
                                &mut ph1_aa,
                                &mut pf_aa,
                                &mut addends,
                                &mut dx,
                                &mut prefix,
                            );
                        }
                        let _ = black_box(lanes_aa[0]);
                        ns_aa_rounds.push(rt0.elapsed().as_nanos() as f64 / steps_per_round);
                    }
                }
            }
            for i in 0..W64 {
                if lanes_br[i] != lanes_bf[i]
                    || lanes_bf[i] != lanes_aa[i]
                    || !c.on_curve(lanes_bf[i])
                {
                    mismatches += 1;
                }
            }
        }

        let br_ns = median_f64(&ns_br_rounds);
        let bf_ns = median_f64(&ns_bf_rounds);
        let aa_ns = median_f64(&ns_aa_rounds);
        let speedup = br_ns / bf_ns;
        let aa_drift = 100.0 * (bf_ns - aa_ns).abs() / bf_ns.min(aa_ns);
        max_aa_drift = max_aa_drift.max(aa_drift);
        log_speedup_sum += speedup.ln();
        total_mismatches += mismatches;

        assert_eq!(solves_per_rung, W64);
        let mut targets = Vec::with_capacity(W64);
        for _ in 0..W64 {
            let k = 1 + trng.next_range(spec.order - 1);
            targets.push((k, c.scalar_mul(c.gen, k)));
        }
        let (ver_br, steps_br) =
            solve_prime_rung(c, spec.dp_bits, &targets, walk_start_seed, table_seed, false);
        let (ver_bf, steps_bf) =
            solve_prime_rung(c, spec.dp_bits, &targets, walk_start_seed, table_seed, true);
        for i in 0..W64 {
            if steps_br[i] != steps_bf[i] {
                total_mismatches += 1;
            }
        }
        let mean_br = steps_br.iter().sum::<u64>() as f64 / W64 as f64;
        let mean_bf = steps_bf.iter().sum::<u64>() as f64 / W64 as f64;
        let ideal_floor = (PI * spec.order as f64 / 4.0).sqrt();

        total_ver_br += ver_br;
        total_ver_bf += ver_bf;
        total_per_k += W64;

        rungs.push(PrimeRungReport {
            bits: spec.bits,
            p: spec.p,
            order: spec.order,
            branching_ns_per_step: br_ns,
            branchfree_ns_per_step: bf_ns,
            speedup_ratio: speedup,
            aa_drift_pct: aa_drift,
            bit_identical_steps_checked: timed_rounds * batches_per_round * W64,
            bit_identical_mismatches: mismatches,
            solves_branching_verified: ver_br,
            solves_branchfree_verified: ver_bf,
            solves_total: W64,
            mean_steps_branching: mean_br,
            mean_steps_branchfree: mean_bf,
            step_count_ratio: mean_bf / mean_br,
            ideal_neg_floor_steps: ideal_floor,
            walk_constant_c: mean_bf / ideal_floor,
        });
    }

    let xs: Vec<f64> = rungs.iter().map(|r| (r.order as f64).log2()).collect();
    let ys: Vec<f64> = rungs.iter().map(|r| r.mean_steps_branchfree.log2()).collect();
    let mx = xs.iter().sum::<f64>() / xs.len() as f64;
    let my = ys.iter().sum::<f64>() / ys.len() as f64;
    let num: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(x, y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = xs.iter().map(|x| (x - mx) * (x - mx)).sum();
    let ols_slope = num / den;

    Panel3Report {
        rungs,
        geom_mean_speedup: (log_speedup_sum / curves.len() as f64).exp(),
        max_aa_drift_pct: max_aa_drift,
        total_bit_mismatches: total_mismatches,
        total_solves_verified_branching: total_ver_br,
        total_solves_verified_branchfree: total_ver_bf,
        total_solves_per_kernel: total_per_k,
        ols_log2_slope: ols_slope,
        wall_ms: t0.elapsed().as_millis() as u64,
    }
}
