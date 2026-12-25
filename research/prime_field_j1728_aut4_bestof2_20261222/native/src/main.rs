#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

const W: usize = 16;
const R: usize = 32;
const R_MASK: usize = R - 1;
const DP_BITS: u32 = 5;
const DP_MASK: u64 = (1u64 << DP_BITS) - 1;
const MAX_STEPS_PER_WALK: u64 = 20 * (1u64 << DP_BITS); // 640
const N_SOLVES: usize = 200;
const BOOTSTRAP_RESAMPLES: usize = 10_000;

#[derive(Clone, Copy, Debug)]
struct Curve {
    bits: u32,
    p: u64,
    a: u64,
    #[cfg_attr(not(test), allow(dead_code))]
    h: u64,
    n: u64,
    gx: u64,
    gy: u64,
    i_root: u64,
    lambda: u64,
    neg_lambda: u64,
}

const CURVES: [Curve; 3] = [
    Curve {
        bits: 20,
        p: 1_572_997,
        a: 6,
        h: 2,
        n: 786_613,
        gx: 1_197_623,
        gy: 680_031,
        i_root: 317_370,
        lambda: 492_499,
        neg_lambda: 786_613 - 492_499,
    },
    Curve {
        bits: 22,
        p: 6_291_653,
        a: 3,
        h: 2,
        n: 3_145_589,
        gx: 4_718_740,
        gy: 3_932_284,
        i_root: 1_559_685,
        lambda: 743_251,
        neg_lambda: 3_145_589 - 743_251,
    },
    Curve {
        bits: 24,
        p: 25_165_913,
        a: 3,
        h: 2,
        n: 12_577_949,
        gx: 18_874_435,
        gy: 3_145_740,
        i_root: 6_527_660,
        lambda: 10_646_165,
        neg_lambda: 12_577_949 - 10_646_165,
    },
];

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Arm {
    RhoPlainNoAut,
    Aut4Only,
    Aut4BestOf2Canon,
    Aut4BestOf3Canon,
}

impl Arm {
    fn name(self) -> &'static str {
        match self {
            Arm::RhoPlainNoAut => "rho_plain_no_aut",
            Arm::Aut4Only => "aut4_only",
            Arm::Aut4BestOf2Canon => "aut4_bestof2_canon",
            Arm::Aut4BestOf3Canon => "aut4_bestof3_canon",
        }
    }
}

const ARMS: [Arm; 4] = [
    Arm::RhoPlainNoAut,
    Arm::Aut4Only,
    Arm::Aut4BestOf2Canon,
    Arm::Aut4BestOf3Canon,
];

#[derive(Clone, Copy, Debug)]
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    fn below(&mut self, m: u64) -> u64 {
        self.next_u64() % m
    }
}

#[derive(Clone, Copy, Default, Debug)]
struct Counters {
    muls: u64,
    sqrs: u64,
    invs: u64,
}

impl Counters {
    #[inline]
    fn fpm(self) -> u64 {
        self.muls + self.sqrs
    }
    #[inline]
    fn ops30(self) -> u64 {
        self.fpm() + 30 * self.invs
    }
}

#[inline]
fn fadd(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p {
        s - p
    } else {
        s
    }
}

#[inline]
fn fsub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + p - b
    }
}

#[inline]
fn fneg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
fn fmul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn fmul(a: u64, b: u64, p: u64, c: &mut Counters) -> u64 {
    c.muls += 1;
    fmul_raw(a, b, p)
}

#[inline]
fn fsqr(a: u64, p: u64, c: &mut Counters) -> u64 {
    c.sqrs += 1;
    fmul_raw(a, a, p)
}

#[inline]
fn finv_raw(a: u64, m: u64) -> u64 {
    assert!(a != 0 && a < m);
    let mut t: i128 = 0;
    let mut newt: i128 = 1;
    let mut r: i128 = m as i128;
    let mut newr: i128 = a as i128;
    while newr != 0 {
        let q = r / newr;
        let tmp_t = t - q * newt;
        t = newt;
        newt = tmp_t;
        let tmp_r = r - q * newr;
        r = newr;
        newr = tmp_r;
    }
    assert_eq!(r, 1);
    if t < 0 {
        t += m as i128;
    }
    t as u64
}

#[inline]
fn finv(a: u64, p: u64, c: &mut Counters) -> u64 {
    c.invs += 1;
    finv_raw(a, p)
}

#[inline]
fn mix_x(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

/// 0-mul canonical abscissa on j = 1728 curves: min(x, p - x).
#[inline]
fn canon_x(x: u64, p: u64) -> u64 {
    let nx = fneg(x, p);
    if x <= nx {
        x
    } else {
        nx
    }
}

/// Canonicalize P = (x, y) under mu_4 = {1, -1, psi, -psi} where psi(x, y) = (-x, i*y).
/// Returns (cx, cy, mult mod n) such that (cx, cy) = [mult]P.
/// Uses 0 muls when x <= p - x, and 1 mul (i * y mod p) when p - x < x.
#[inline]
fn canon_point_mu4(x: u64, y: u64, curve: &Curve, c: &mut Counters) -> (u64, u64, u64) {
    let p = curve.p;
    let nx = fneg(x, p);
    if x <= nx {
        let ny = fneg(y, p);
        if y <= ny {
            (x, y, 1)
        } else {
            (x, ny, curve.n - 1)
        }
    } else {
        let iy = fmul(curve.i_root, y, p, c);
        let niy = fneg(iy, p);
        if iy <= niy {
            (nx, iy, curve.lambda)
        } else {
            (nx, niy, curve.neg_lambda)
        }
    }
}

/// Affine point (Option<(x, y)>).
type Point = Option<(u64, u64)>;

fn ec_add(p1: Point, p2: Point, curve: &Curve) -> Point {
    let p = curve.p;
    match (p1, p2) {
        (None, q) => q,
        (q, None) => q,
        (Some((x1, y1)), Some((x2, y2))) => {
            if x1 == x2 {
                if fadd(y1, y2, p) == 0 {
                    return None;
                }
                let num = fadd(fmul_raw(3, fmul_raw(x1, x1, p), p), curve.a, p);
                let den = fadd(y1, y1, p);
                let lam = fmul_raw(num, finv_raw(den, p), p);
                let x3 = fsub(fsub(fmul_raw(lam, lam, p), x1, p), x2, p);
                let y3 = fsub(fmul_raw(lam, fsub(x1, x3, p), p), y1, p);
                Some((x3, y3))
            } else {
                let lam = fmul_raw(fsub(y2, y1, p), finv_raw(fsub(x2, x1, p), p), p);
                let x3 = fsub(fsub(fmul_raw(lam, lam, p), x1, p), x2, p);
                let y3 = fsub(fmul_raw(lam, fsub(x1, x3, p), p), y1, p);
                Some((x3, y3))
            }
        }
    }
}

fn ec_mul(mut k: u64, base: Point, curve: &Curve) -> Point {
    let mut acc = None;
    let mut cur = base;
    while k > 0 {
        if (k & 1) == 1 {
            acc = ec_add(acc, cur, curve);
        }
        cur = ec_add(cur, cur, curve);
        k >>= 1;
    }
    acc
}

/// Counted affine point doubling on `y^2 = x^3 + ax mod p` (stateless cycle escape).
fn ec_double_counted(x: u64, y: u64, curve: &Curve, c: &mut Counters) -> Point {
    let p = curve.p;
    if y == 0 {
        return None;
    }
    let xx = fsqr(x, p, c);
    let num = fadd(fmul_raw(3, xx, p), curve.a, p);
    let den = fadd(y, y, p);
    let lam = fmul(num, finv(den, p, c), p, c);
    let x3 = fsub(fsub(fsqr(lam, p, c), x, p), x, p);
    let y3 = fsub(fmul(lam, fsub(x, x3, p), p, c), y, p);
    Some((x3, y3))
}

#[derive(Clone, Copy)]
struct StepEntry {
    x: u64,
    y: u64,
    neg_y: u64,
    alpha: u64,
    beta: u64,
}

#[derive(Clone, Copy)]
struct WalkLane {
    x: u64,
    y: u64,
    a: u64,
    b: u64,
    prev_x: u64,
    steps_since_dp: u64,
}

#[derive(Clone, Copy)]
struct DpEntry {
    y: u64,
    a: u64,
    b: u64,
}

fn spawn_lane(
    curve: &Curve,
    g: Point,
    q: Point,
    rng: &mut Rng,
    use_aut4: bool,
    c: &mut Counters,
) -> WalkLane {
    loop {
        let a = rng.below(curve.n);
        let b = rng.below(curve.n);
        let pt = ec_add(ec_mul(a, g, curve), ec_mul(b, q, curve), curve);
        if let Some((x, y)) = pt {
            if x == 0 || y == 0 {
                continue;
            }
            if use_aut4 {
                let (cx, cy, mult) = canon_point_mu4(x, y, curve, c);
                let ca = fmul_raw(a, mult, curve.n);
                let cb = fmul_raw(b, mult, curve.n);
                return WalkLane {
                    x: cx,
                    y: cy,
                    a: ca,
                    b: cb,
                    prev_x: u64::MAX,
                    steps_since_dp: 0,
                };
            } else {
                return WalkLane {
                    x,
                    y,
                    a,
                    b,
                    prev_x: u64::MAX,
                    steps_since_dp: 0,
                };
            }
        }
    }
}

/// Montgomery batch inversion on `vals[..len]`, writing inverses into `out[..len]`.
/// Assumes all `vals[i] != 0`.
fn batch_inv(vals: &[u64], out: &mut [u64], len: usize, p: u64, c: &mut Counters) {
    if len == 0 {
        return;
    }
    let mut prefix = [0u64; 2 * W];
    prefix[0] = vals[0];
    for i in 1..len {
        prefix[i] = fmul(prefix[i - 1], vals[i], p, c);
    }
    let mut inv_all = finv(prefix[len - 1], p, c);
    for i in (1..len).rev() {
        out[i] = fmul(inv_all, prefix[i - 1], p, c);
        inv_all = fmul(inv_all, vals[i], p, c);
    }
    out[0] = inv_all;
}

#[derive(Clone, Copy, Debug)]
struct SolveResult {
    x_hat: u64,
    steps: u64,
    restarts: u64,
    muls: u64,
    sqrs: u64,
    invs: u64,
    ops30: u64,
    wall_ns: u64,
    walk_ns: u64,
}

fn solve_instance(curve: &Curve, q: (u64, u64), arm: Arm, walk_seed: u64) -> SolveResult {
    let t_start = Instant::now();
    let p = curve.p;
    let n = curve.n;
    let g_pt = Some((curve.gx, curve.gy));
    let q_pt = Some(q);
    let use_aut4 = arm != Arm::RhoPlainNoAut;
    let mut rng = Rng(walk_seed | 1);
    let mut counters = Counters::default();

    // Build step table S_j = [alpha_j]G + [beta_j]Q
    let mut table = [StepEntry {
        x: 0,
        y: 0,
        neg_y: 0,
        alpha: 0,
        beta: 0,
    }; R];
    for entry in &mut table {
        loop {
            let alpha = rng.below(n);
            let beta = rng.below(n);
            if alpha == 0 && beta == 0 {
                continue;
            }
            if let Some((sx, sy)) = ec_add(ec_mul(alpha, g_pt, curve), ec_mul(beta, q_pt, curve), curve) {
                if sx != 0 && sy != 0 {
                    *entry = StepEntry {
                        x: sx,
                        y: sy,
                        neg_y: fneg(sy, p),
                        alpha,
                        beta,
                    };
                    break;
                }
            }
        }
    }

    let mut lanes = [WalkLane {
        x: 0,
        y: 0,
        a: 0,
        b: 0,
        prev_x: u64::MAX,
        steps_since_dp: 0,
    }; W];
    for lane in &mut lanes {
        *lane = spawn_lane(curve, g_pt, q_pt, &mut rng, use_aut4, &mut counters);
    }

    let mut dp_table: HashMap<u64, DpEntry> = HashMap::with_capacity(256);
    let mut steps = 0u64;
    let mut restarts = 0u64;

    let mut dx_buf = [0u64; 2 * W];
    let mut inv_buf = [0u64; 2 * W];
    let mut lane_idx = [0usize; W];
    let mut s0_idx = [0usize; W];
    let mut inv_pos0 = [0usize; W];
    let mut inv_pos1 = [0usize; W];

    let t_walk = Instant::now();
    loop {
        // Check DP / respawn before stepping? No: step first, then check DP.
        let mut n_batch = 0usize;
        let mut n_inv = 0usize;

        for (i, lane) in lanes.iter_mut().enumerate() {
            let h = mix_x(lane.x);
            let j0 = (h as usize) & R_MASK;
            let s0 = &table[j0];
            let dx0 = fsub(s0.x, lane.x, p);

            if arm == Arm::Aut4BestOf3Canon {
                let j1 = (j0 + 1) & R_MASK;
                let s1 = &table[j1];
                let dx1 = fsub(s1.x, lane.x, p);
                if dx0 == 0 || dx1 == 0 {
                    restarts += 1;
                    *lane = spawn_lane(curve, g_pt, q_pt, &mut rng, use_aut4, &mut counters);
                    continue;
                }
                lane_idx[n_batch] = i;
                s0_idx[n_batch] = j0;
                inv_pos0[n_batch] = n_inv;
                dx_buf[n_inv] = dx0;
                n_inv += 1;
                inv_pos1[n_batch] = n_inv;
                dx_buf[n_inv] = dx1;
                n_inv += 1;
                n_batch += 1;
            } else {
                if dx0 == 0 {
                    restarts += 1;
                    *lane = spawn_lane(curve, g_pt, q_pt, &mut rng, use_aut4, &mut counters);
                    continue;
                }
                lane_idx[n_batch] = i;
                s0_idx[n_batch] = j0;
                inv_pos0[n_batch] = n_inv;
                dx_buf[n_inv] = dx0;
                n_inv += 1;
                n_batch += 1;
            }
        }

        batch_inv(&dx_buf, &mut inv_buf, n_inv, p, &mut counters);

        for bi in 0..n_batch {
            let i = lane_idx[bi];
            let j0 = s0_idx[bi];
            let s0 = &table[j0];
            let inv_dx0 = inv_buf[inv_pos0[bi]];
            let lane = &mut lanes[i];
            let old_x = lane.x;
            let old_y = lane.y;

            let (new_x, new_y, new_a, new_b) = match arm {
                Arm::RhoPlainNoAut => {
                    let dy = fsub(s0.y, old_y, p);
                    let lam = fmul(dy, inv_dx0, p, &mut counters);
                    let x3 = fsub(fsub(fsqr(lam, p, &mut counters), old_x, p), s0.x, p);
                    if x3 == old_x || x3 == lane.prev_x {
                        match ec_double_counted(old_x, old_y, curve, &mut counters) {
                            Some((dx, dy)) => (dx, dy, fadd(lane.a, lane.a, n), fadd(lane.b, lane.b, n)),
                            None => (0, 0, 0, 0),
                        }
                    } else {
                        let y3 = fsub(fmul(lam, fsub(old_x, x3, p), p, &mut counters), old_y, p);
                        (x3, y3, fadd(lane.a, s0.alpha, n), fadd(lane.b, s0.beta, n))
                    }
                }
                Arm::Aut4Only => {
                    let dy = fsub(s0.y, old_y, p);
                    let lam = fmul(dy, inv_dx0, p, &mut counters);
                    let x3 = fsub(fsub(fsqr(lam, p, &mut counters), old_x, p), s0.x, p);
                    let cx3 = canon_x(x3, p);
                    if cx3 == old_x || cx3 == lane.prev_x {
                        match ec_double_counted(old_x, old_y, curve, &mut counters) {
                            Some((dx, dy)) => (dx, dy, fadd(lane.a, lane.a, n), fadd(lane.b, lane.b, n)),
                            None => (0, 0, 0, 0),
                        }
                    } else {
                        let y3 = fsub(fmul(lam, fsub(old_x, x3, p), p, &mut counters), old_y, p);
                        (x3, y3, fadd(lane.a, s0.alpha, n), fadd(lane.b, s0.beta, n))
                    }
                }
                Arm::Aut4BestOf2Canon => {
                    let lam_p = fmul(fsub(s0.y, old_y, p), inv_dx0, p, &mut counters);
                    let lam_m = fmul(fsub(s0.neg_y, old_y, p), inv_dx0, p, &mut counters);
                    let x_p = fsub(fsub(fsqr(lam_p, p, &mut counters), old_x, p), s0.x, p);
                    let x_m = fsub(fsub(fsqr(lam_m, p, &mut counters), old_x, p), s0.x, p);
                    // 0-mul canonical abscissa scoring!
                    let cx_p = canon_x(x_p, p);
                    let cx_m = canon_x(x_m, p);
                    let bt_p = cx_p == old_x || cx_p == lane.prev_x;
                    let bt_m = cx_m == old_x || cx_m == lane.prev_x;

                    if bt_p && bt_m {
                        match ec_double_counted(old_x, old_y, curve, &mut counters) {
                            Some((dx, dy)) => (dx, dy, fadd(lane.a, lane.a, n), fadd(lane.b, lane.b, n)),
                            None => (0, 0, 0, 0),
                        }
                    } else {
                        let pick_plus = if bt_p {
                            false
                        } else if bt_m {
                            true
                        } else {
                            mix_x(cx_p) <= mix_x(cx_m)
                        };
                        if pick_plus {
                            let y_p = fsub(fmul(lam_p, fsub(old_x, x_p, p), p, &mut counters), old_y, p);
                            (x_p, y_p, fadd(lane.a, s0.alpha, n), fadd(lane.b, s0.beta, n))
                        } else {
                            let y_m = fsub(fmul(lam_m, fsub(old_x, x_m, p), p, &mut counters), old_y, p);
                            (x_m, y_m, fsub(lane.a, s0.alpha, n), fsub(lane.b, s0.beta, n))
                        }
                    }
                }
                Arm::Aut4BestOf3Canon => {
                    let s1 = &table[(j0 + 1) & R_MASK];
                    let inv_dx1 = inv_buf[inv_pos1[bi]];

                    let lam_p = fmul(fsub(s0.y, old_y, p), inv_dx0, p, &mut counters);
                    let lam_m = fmul(fsub(s0.neg_y, old_y, p), inv_dx0, p, &mut counters);
                    let lam_1 = fmul(fsub(s1.y, old_y, p), inv_dx1, p, &mut counters);

                    let x_p = fsub(fsub(fsqr(lam_p, p, &mut counters), old_x, p), s0.x, p);
                    let x_m = fsub(fsub(fsqr(lam_m, p, &mut counters), old_x, p), s0.x, p);
                    let x_1 = fsub(fsub(fsqr(lam_1, p, &mut counters), old_x, p), s1.x, p);

                    // 0-mul canonical abscissa scoring on all 3 candidates!
                    let cx_p = canon_x(x_p, p);
                    let cx_m = canon_x(x_m, p);
                    let cx_1 = canon_x(x_1, p);
                    let bt_p = cx_p == old_x || cx_p == lane.prev_x;
                    let bt_m = cx_m == old_x || cx_m == lane.prev_x;
                    let bt_1 = cx_1 == old_x || cx_1 == lane.prev_x;

                    if bt_p && bt_m && bt_1 {
                        match ec_double_counted(old_x, old_y, curve, &mut counters) {
                            Some((dx, dy)) => (dx, dy, fadd(lane.a, lane.a, n), fadd(lane.b, lane.b, n)),
                            None => (0, 0, 0, 0),
                        }
                    } else {
                        let key_p = (bt_p as u8, mix_x(cx_p));
                        let key_m = (bt_m as u8, mix_x(cx_m));
                        let key_1 = (bt_1 as u8, mix_x(cx_1));
                        if key_p <= key_m && key_p <= key_1 {
                            let y_p = fsub(fmul(lam_p, fsub(old_x, x_p, p), p, &mut counters), old_y, p);
                            (x_p, y_p, fadd(lane.a, s0.alpha, n), fadd(lane.b, s0.beta, n))
                        } else if key_m <= key_1 {
                            let y_m = fsub(fmul(lam_m, fsub(old_x, x_m, p), p, &mut counters), old_y, p);
                            (x_m, y_m, fsub(lane.a, s0.alpha, n), fsub(lane.b, s0.beta, n))
                        } else {
                            let y_1 = fsub(fmul(lam_1, fsub(old_x, x_1, p), p, &mut counters), old_y, p);
                            (x_1, y_1, fadd(lane.a, s1.alpha, n), fadd(lane.b, s1.beta, n))
                        }
                    }
                }
            };

            steps += 1;

            if new_x == 0 || new_y == 0 {
                restarts += 1;
                *lane = spawn_lane(curve, g_pt, q_pt, &mut rng, use_aut4, &mut counters);
                continue;
            }

            let (fx, fy, fa, fb) = if use_aut4 {
                let (cx, cy, mult) = canon_point_mu4(new_x, new_y, curve, &mut counters);
                (cx, cy, fmul_raw(new_a, mult, n), fmul_raw(new_b, mult, n))
            } else {
                (new_x, new_y, new_a, new_b)
            };

            lane.prev_x = old_x;
            lane.x = fx;
            lane.y = fy;
            lane.a = fa;
            lane.b = fb;
            lane.steps_since_dp += 1;

            let is_dp = (mix_x(fx) & DP_MASK) == 0;
            if is_dp {
                if let Some(prev) = dp_table.get(&fx) {
                    let (a2, b2) = if prev.y == fy {
                        (prev.a, prev.b)
                    } else {
                        (fneg(prev.a, n), fneg(prev.b, n))
                    };
                    let db = fsub(fb, b2, n);
                    if db == 0 {
                        restarts += 1;
                        *lane = spawn_lane(curve, g_pt, q_pt, &mut rng, use_aut4, &mut counters);
                        continue;
                    }
                    let da = fsub(a2, fa, n);
                    let x_hat = fmul_raw(da, finv_raw(db, n), n);
                    let walk_ns = t_walk.elapsed().as_nanos() as u64;
                    let wall_ns = t_start.elapsed().as_nanos() as u64;
                    return SolveResult {
                        x_hat,
                        steps,
                        restarts,
                        muls: counters.muls,
                        sqrs: counters.sqrs,
                        invs: counters.invs,
                        ops30: counters.ops30(),
                        wall_ns,
                        walk_ns,
                    };
                } else {
                    dp_table.insert(fx, DpEntry { y: fy, a: fa, b: fb });
                    lane.steps_since_dp = 0;
                }
            } else if lane.steps_since_dp >= MAX_STEPS_PER_WALK {
                restarts += 1;
                *lane = spawn_lane(curve, g_pt, q_pt, &mut rng, use_aut4, &mut counters);
            }
        }
    }
}

fn paired_ratio_bootstrap(num: &[f64], den: &[f64], seed: u64) -> (f64, f64, f64) {
    assert_eq!(num.len(), den.len());
    let k = num.len();
    let total_num: f64 = num.iter().sum();
    let total_den: f64 = den.iter().sum();
    let ratio = total_num / total_den;

    let mut rng = Rng(seed | 1);
    let mut samples = Vec::with_capacity(BOOTSTRAP_RESAMPLES);
    for _ in 0..BOOTSTRAP_RESAMPLES {
        let mut sn = 0.0;
        let mut sd = 0.0;
        for _ in 0..k {
            let idx = rng.below(k as u64) as usize;
            sn += num[idx];
            sd += den[idx];
        }
        samples.push(sn / sd);
    }
    samples.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let lo = samples[(BOOTSTRAP_RESAMPLES as f64 * 0.025) as usize];
    let hi = samples[(BOOTSTRAP_RESAMPLES as f64 * 0.975) as usize];
    (ratio, lo, hi)
}

#[derive(Clone, Debug)]
struct CellSummary {
    stream: &'static str,
    bits: u32,
    arm: &'static str,
    n: u64,
    solves: usize,
    verified: usize,
    mean_steps: f64,
    steps_over_sqrt_n: f64,
    mean_restarts: f64,
    mean_muls: f64,
    mean_sqrs: f64,
    mean_invs: f64,
    mean_ops30: f64,
    ops30_over_sqrt_n: f64,
    mean_wall_ns: f64,
    mean_walk_ns: f64,
}

fn mean_u64(xs: &[u64]) -> f64 {
    xs.iter().map(|&v| v as f64).sum::<f64>() / xs.len() as f64
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = if args.len() > 2 && args[1] == "--out" {
        args[2].clone()
    } else {
        "results/measurements.json".to_string()
    };

    let streams = [
        ("A", 2026122261u64, 2026122271u64),
        ("A_prime", 2026122262u64, 2026122272u64),
    ];

    let mut cells: Vec<CellSummary> = Vec::new();
    let mut total_solves = 0usize;
    let mut total_verified = 0usize;
    let mut max_mean_restarts = 0.0f64;

    // Pooled {22, 24}-bit paired arrays across Stream A + A' (800 solves/arm)
    let mut pooled_steps: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
    let mut pooled_ops30: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
    let mut pooled_wall: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];
    let mut pooled_walk: [Vec<f64>; 4] = [vec![], vec![], vec![], vec![]];

    for &(stream_name, target_seed, walk_seed) in &streams {
        for curve in &CURVES {
            let mut trng = Rng(target_seed ^ (curve.bits as u64 * 0x9e37_79b9));
            let g_pt = Some((curve.gx, curve.gy));
            let mut targets = Vec::with_capacity(N_SOLVES);
            for _ in 0..N_SOLVES {
                let x = 1 + trng.below(curve.n - 1);
                let q = ec_mul(x, g_pt, curve).expect("Q != O");
                targets.push((x, q));
            }

            let sqrt_n = (curve.n as f64).sqrt();

            for (ai, &arm) in ARMS.iter().enumerate() {
                let mut steps_v = Vec::with_capacity(N_SOLVES);
                let mut restarts_v = Vec::with_capacity(N_SOLVES);
                let mut muls_v = Vec::with_capacity(N_SOLVES);
                let mut sqrs_v = Vec::with_capacity(N_SOLVES);
                let mut invs_v = Vec::with_capacity(N_SOLVES);
                let mut ops30_v = Vec::with_capacity(N_SOLVES);
                let mut wall_v = Vec::with_capacity(N_SOLVES);
                let mut walk_v = Vec::with_capacity(N_SOLVES);
                let mut verified = 0usize;

                for (si, &(secret_x, q)) in targets.iter().enumerate() {
                    let s_seed = walk_seed
                        .wrapping_add((curve.bits as u64) * 100_000)
                        .wrapping_add((ai as u64) * 10_000)
                        .wrapping_add(si as u64 * 7 + 1);
                    let res = solve_instance(curve, q, arm, s_seed);
                    let check = ec_mul(res.x_hat, g_pt, curve);
                    assert_eq!(
                        check,
                        Some(q),
                        "failed verification: stream={stream_name} bits={} arm={} idx={si} x={secret_x} x_hat={}",
                        curve.bits,
                        arm.name(),
                        res.x_hat
                    );
                    assert_eq!(res.x_hat, secret_x);
                    verified += 1;
                    steps_v.push(res.steps);
                    restarts_v.push(res.restarts);
                    muls_v.push(res.muls);
                    sqrs_v.push(res.sqrs);
                    invs_v.push(res.invs);
                    ops30_v.push(res.ops30);
                    wall_v.push(res.wall_ns);
                    walk_v.push(res.walk_ns);

                    if curve.bits == 22 || curve.bits == 24 {
                        pooled_steps[ai].push(res.steps as f64);
                        pooled_ops30[ai].push(res.ops30 as f64);
                        pooled_wall[ai].push(res.wall_ns as f64);
                        pooled_walk[ai].push(res.walk_ns as f64);
                    }
                }

                total_solves += N_SOLVES;
                total_verified += verified;
                let mean_steps = mean_u64(&steps_v);
                let mean_restarts = mean_u64(&restarts_v);
                if mean_restarts > max_mean_restarts {
                    max_mean_restarts = mean_restarts;
                }
                let mean_ops30 = mean_u64(&ops30_v);
                let mean_wall = mean_u64(&wall_v);
                let mean_walk = mean_u64(&walk_v);

                eprintln!(
                    "stream={:<7} bits={} arm={:<19} steps/sqrt(n)={:.4} ops30/sqrt(n)={:.4} restarts={:.4} wall_ns={:.0} walk_ns={:.0} ok={}/{}",
                    stream_name,
                    curve.bits,
                    arm.name(),
                    mean_steps / sqrt_n,
                    mean_ops30 / sqrt_n,
                    mean_restarts,
                    mean_wall,
                    mean_walk,
                    verified,
                    N_SOLVES
                );

                cells.push(CellSummary {
                    stream: stream_name,
                    bits: curve.bits,
                    arm: arm.name(),
                    n: curve.n,
                    solves: N_SOLVES,
                    verified,
                    mean_steps,
                    steps_over_sqrt_n: mean_steps / sqrt_n,
                    mean_restarts,
                    mean_muls: mean_u64(&muls_v),
                    mean_sqrs: mean_u64(&sqrs_v),
                    mean_invs: mean_u64(&invs_v),
                    mean_ops30,
                    ops30_over_sqrt_n: mean_ops30 / sqrt_n,
                    mean_wall_ns: mean_wall,
                    mean_walk_ns: mean_walk,
                });
            }
        }
    }

    // Bootstrap CIs on pooled {22, 24} bits (n = 800 solves/arm)
    // Indices: 0=plain, 1=aut4_only, 2=bestof2, 3=bestof3
    let a4_vs_plain_steps = paired_ratio_bootstrap(&pooled_steps[1], &pooled_steps[0], 101);
    let a4_vs_plain_ops30 = paired_ratio_bootstrap(&pooled_ops30[1], &pooled_ops30[0], 102);
    let a4_vs_plain_wall = paired_ratio_bootstrap(&pooled_wall[1], &pooled_wall[0], 103);

    let b2_vs_a4_steps = paired_ratio_bootstrap(&pooled_steps[2], &pooled_steps[1], 201);
    let b2_vs_a4_ops30 = paired_ratio_bootstrap(&pooled_ops30[2], &pooled_ops30[1], 202);
    let b2_vs_a4_wall = paired_ratio_bootstrap(&pooled_wall[2], &pooled_wall[1], 203);
    let b2_vs_a4_walk = paired_ratio_bootstrap(&pooled_walk[2], &pooled_walk[1], 204);
    let b2_vs_plain_steps = paired_ratio_bootstrap(&pooled_steps[2], &pooled_steps[0], 205);

    let b3_vs_a4_steps = paired_ratio_bootstrap(&pooled_steps[3], &pooled_steps[1], 301);
    let b3_vs_a4_ops30 = paired_ratio_bootstrap(&pooled_ops30[3], &pooled_ops30[1], 302);
    let b3_vs_a4_wall = paired_ratio_bootstrap(&pooled_wall[3], &pooled_wall[1], 303);
    let b3_vs_a4_walk = paired_ratio_bootstrap(&pooled_walk[3], &pooled_walk[1], 304);
    let b3_vs_plain_steps = paired_ratio_bootstrap(&pooled_steps[3], &pooled_steps[0], 305);

    let b2_pass = b2_vs_a4_steps.0 < 0.94
        && b2_vs_a4_steps.2 < 1.00
        && b2_vs_a4_wall.0 < 0.97
        && b2_vs_a4_wall.2 < 1.00
        && max_mean_restarts < 1.0
        && total_verified == total_solves;

    let b3_pass = b3_vs_a4_steps.0 < 0.94
        && b3_vs_a4_steps.2 < 1.00
        && b3_vs_a4_wall.0 < 0.97
        && b3_vs_a4_wall.2 < 1.00
        && max_mean_restarts < 1.0
        && total_verified == total_solves;

    let verdict = if b2_pass || b3_pass {
        "PASS"
    } else {
        "FAIL"
    };

    eprintln!(
        "\nPOOLED 22-24b (n=800 paired solves/arm) VERDICT={verdict} (b2_pass={b2_pass}, b3_pass={b3_pass})"
    );
    eprintln!(
        "  aut4_only vs plain: steps={:.4} [{:.4}, {:.4}], ops30={:.4} [{:.4}, {:.4}], wall={:.4} [{:.4}, {:.4}]",
        a4_vs_plain_steps.0, a4_vs_plain_steps.1, a4_vs_plain_steps.2,
        a4_vs_plain_ops30.0, a4_vs_plain_ops30.1, a4_vs_plain_ops30.2,
        a4_vs_plain_wall.0, a4_vs_plain_wall.1, a4_vs_plain_wall.2
    );
    eprintln!(
        "  bestof2   vs aut4:  steps={:.4} [{:.4}, {:.4}], ops30={:.4} [{:.4}, {:.4}], wall={:.4} [{:.4}, {:.4}], walk={:.4} [{:.4}, {:.4}]",
        b2_vs_a4_steps.0, b2_vs_a4_steps.1, b2_vs_a4_steps.2,
        b2_vs_a4_ops30.0, b2_vs_a4_ops30.1, b2_vs_a4_ops30.2,
        b2_vs_a4_wall.0, b2_vs_a4_wall.1, b2_vs_a4_wall.2,
        b2_vs_a4_walk.0, b2_vs_a4_walk.1, b2_vs_a4_walk.2
    );
    eprintln!(
        "  bestof3   vs aut4:  steps={:.4} [{:.4}, {:.4}], ops30={:.4} [{:.4}, {:.4}], wall={:.4} [{:.4}, {:.4}], walk={:.4} [{:.4}, {:.4}]",
        b3_vs_a4_steps.0, b3_vs_a4_steps.1, b3_vs_a4_steps.2,
        b3_vs_a4_ops30.0, b3_vs_a4_ops30.1, b3_vs_a4_ops30.2,
        b3_vs_a4_wall.0, b3_vs_a4_wall.1, b3_vs_a4_wall.2,
        b3_vs_a4_walk.0, b3_vs_a4_walk.1, b3_vs_a4_walk.2
    );

    let mut json = String::new();
    json.push_str("{\n");
    json.push_str("  \"experiment_id\": \"J1728-AUT4-BESTOF2-20261222\",\n");
    json.push_str(&format!("  \"batch_width\": {W},\n"));
    json.push_str(&format!("  \"step_table_size\": {R},\n"));
    json.push_str(&format!("  \"dp_bits\": {DP_BITS},\n"));
    json.push_str(&format!("  \"max_steps_per_walk\": {MAX_STEPS_PER_WALK},\n"));
    json.push_str(&format!("  \"n_solves_per_cell\": {N_SOLVES},\n"));
    json.push_str(&format!("  \"total_solves\": {total_solves},\n"));
    json.push_str(&format!("  \"total_verified\": {total_verified},\n"));
    json.push_str(&format!("  \"max_mean_restarts\": {max_mean_restarts:.6},\n"));
    json.push_str(&format!("  \"verdict\": \"{verdict}\",\n"));
    json.push_str(&format!("  \"bestof2_pass\": {b2_pass},\n"));
    json.push_str(&format!("  \"bestof3_pass\": {b3_pass},\n"));

    let fmt_ci = |k: &str, v: (f64, f64, f64)| -> String {
        format!(
            "    \"{k}\": {{\"ratio\": {:.6}, \"ci_lo\": {:.6}, \"ci_hi\": {:.6}}}",
            v.0, v.1, v.2
        )
    };
    json.push_str("  \"pooled_22_24\": {\n");
    let entries = [
        fmt_ci("aut4_vs_plain_steps", a4_vs_plain_steps),
        fmt_ci("aut4_vs_plain_ops30", a4_vs_plain_ops30),
        fmt_ci("aut4_vs_plain_wall", a4_vs_plain_wall),
        fmt_ci("bestof2_vs_aut4_steps", b2_vs_a4_steps),
        fmt_ci("bestof2_vs_aut4_ops30", b2_vs_a4_ops30),
        fmt_ci("bestof2_vs_aut4_wall", b2_vs_a4_wall),
        fmt_ci("bestof2_vs_aut4_walk", b2_vs_a4_walk),
        fmt_ci("bestof2_vs_plain_steps", b2_vs_plain_steps),
        fmt_ci("bestof3_vs_aut4_steps", b3_vs_a4_steps),
        fmt_ci("bestof3_vs_aut4_ops30", b3_vs_a4_ops30),
        fmt_ci("bestof3_vs_aut4_wall", b3_vs_a4_wall),
        fmt_ci("bestof3_vs_aut4_walk", b3_vs_a4_walk),
        fmt_ci("bestof3_vs_plain_steps", b3_vs_plain_steps),
    ];
    json.push_str(&entries.join(",\n"));
    json.push_str("\n  },\n");

    json.push_str("  \"cells\": [\n");
    for (idx, c) in cells.iter().enumerate() {
        let comma = if idx + 1 < cells.len() { "," } else { "" };
        json.push_str(&format!(
            "    {{\"stream\": \"{}\", \"bits\": {}, \"arm\": \"{}\", \"n\": {}, \"solves\": {}, \"verified\": {}, \"mean_steps\": {:.4}, \"steps_over_sqrt_n\": {:.6}, \"mean_restarts\": {:.6}, \"mean_muls\": {:.4}, \"mean_sqrs\": {:.4}, \"mean_invs\": {:.4}, \"mean_ops30\": {:.4}, \"ops30_over_sqrt_n\": {:.6}, \"mean_wall_ns\": {:.2}, \"mean_walk_ns\": {:.2}}}{comma}\n",
            c.stream,
            c.bits,
            c.arm,
            c.n,
            c.solves,
            c.verified,
            c.mean_steps,
            c.steps_over_sqrt_n,
            c.mean_restarts,
            c.mean_muls,
            c.mean_sqrs,
            c.mean_invs,
            c.mean_ops30,
            c.ops30_over_sqrt_n,
            c.mean_wall_ns,
            c.mean_walk_ns
        ));
    }
    json.push_str("  ]\n}\n");

    if let Some(parent) = Path::new(&out_path).parent() {
        fs::create_dir_all(parent).expect("create output dir");
    }
    fs::write(&out_path, json).expect("write measurements.json");
}

#[cfg(test)]
mod tests {
    use super::*;

    fn is_prime(n: u64) -> bool {
        if n < 2 {
            return false;
        }
        if n.is_multiple_of(2) {
            return n == 2;
        }
        let mut d = 3u64;
        while d * d <= n {
            if n.is_multiple_of(d) {
                return false;
            }
            d += 2;
        }
        true
    }

    #[test]
    fn verify_frozen_curves() {
        for c in &CURVES {
            assert!(is_prime(c.p), "p must be prime");
            assert_eq!(c.p % 4, 1, "p must be 1 mod 4");
            assert!(is_prime(c.n), "n must be prime");
            assert_eq!(c.h, 2);
            // i^2 == -1 mod p
            assert_eq!(fmul_raw(c.i_root, c.i_root, c.p), c.p - 1);
            // lambda^2 == -1 mod n
            assert_eq!(fmul_raw(c.lambda, c.lambda, c.n), c.n - 1);
            assert_eq!(fadd(c.lambda, c.neg_lambda, c.n), 0);
            // G on curve y^2 = x^3 + ax
            let lhs = fmul_raw(c.gy, c.gy, c.p);
            let rhs = fadd(
                fmul_raw(fmul_raw(c.gx, c.gx, c.p), c.gx, c.p),
                fmul_raw(c.a, c.gx, c.p),
                c.p,
            );
            assert_eq!(lhs, rhs);
            // [n]G == O
            let g = Some((c.gx, c.gy));
            assert_eq!(ec_mul(c.n, g, c), None);
            // psi(G) == [lambda]G
            let psi_g = Some((fneg(c.gx, c.p), fmul_raw(c.i_root, c.gy, c.p)));
            assert_eq!(ec_mul(c.lambda, g, c), psi_g);
        }
    }

    #[test]
    fn verify_mu4_orbit_canonicalization() {
        for c in &CURVES {
            let g = Some((c.gx, c.gy));
            for k in [1u64, 7, 42, 12345] {
                let Some((x, y)) = ec_mul(k, g, c) else {
                    continue;
                };
                let orb = [
                    (x, y),
                    (x, fneg(y, c.p)),
                    (fneg(x, c.p), fmul_raw(c.i_root, y, c.p)),
                    (fneg(x, c.p), fneg(fmul_raw(c.i_root, y, c.p), c.p)),
                ];
                let mut cnt = Counters::default();
                let (cx0, cy0, m0) = canon_point_mu4(orb[0].0, orb[0].1, c, &mut cnt);
                assert_eq!(cx0, canon_x(x, c.p));
                assert_eq!(ec_mul(m0, Some(orb[0]), c), Some((cx0, cy0)));
                for &pt in &orb[1..] {
                    let (cx, cy, m) = canon_point_mu4(pt.0, pt.1, c, &mut cnt);
                    assert_eq!((cx, cy), (cx0, cy0));
                    assert_eq!(cx, canon_x(pt.0, c.p));
                    assert_eq!(ec_mul(m, Some(pt), c), Some((cx, cy)));
                }
            }
        }
    }

    #[test]
    fn smoke_solve_all_arms() {
        let c = &CURVES[0];
        let g = Some((c.gx, c.gy));
        let secret = 314_159u64;
        let q = ec_mul(secret, g, c).unwrap();
        for (ai, &arm) in ARMS.iter().enumerate() {
            let res = solve_instance(c, q, arm, 9999 + ai as u64);
            assert_eq!(res.x_hat, secret);
            assert_eq!(ec_mul(res.x_hat, g, c), Some(q));
        }
    }
}
