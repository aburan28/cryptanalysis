//! Panel 1: `sect113r1` (`n = 113`) binary elliptic curve arithmetic, exact point halving,
//! lazy-state `(x, y) <-> (x, lambda)` batched Zhang-Wang step walk, Lopez-Dahab projective
//! mixed addition, and paired interleaved A/B + A/A throughput benchmarks across `W in {1, 16, 64}`.

#![forbid(unsafe_code)]

use crate::gf2_113::{F113, F113Tables};
use std::hint::black_box;
use std::time::Instant;

// SEC 2 v2 `sect113r1` parameters: y^2 + xy = x^3 + a x^2 + b over F_2[z]/(z^113 + z^9 + 1)
pub const SECT113_A: F113 = F113(0x0000_3088_250c_a6e7_c7fe_649c_e858_20f7);
pub const SECT113_B: F113 = F113(0x0000_e8be_e4d3_e226_0744_188b_e0e9_c723);
pub const SECT113_GX: F113 = F113(0x0000_9d73_616f_35f4_ab14_07d7_3562_c10f);
pub const SECT113_GY: F113 = F113(0x0000_a528_3027_7958_ee84_d131_5ed3_1886);
pub const SECT113_R: u128 = 0x0001_0000_0000_0000_00d9_ccec_8a39_e56f;
pub const SECT113_INV2: u128 = (SECT113_R + 1) >> 1;

pub const PARTITION_K: usize = 1024;
pub const VERIFY_HALVING_POINTS: usize = 10_000;
pub const VERIFY_MIXED_WALK_STEPS: usize = 10_000;
pub const INTERLEAVED_ROUNDS: usize = 16;
pub const STEPS_PER_ROUND: usize = 4_096;
pub const MICROBENCH_ITERS: usize = 200_000;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct AffinePt {
    pub x: F113,
    pub y: F113,
    pub inf: bool,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct LambdaPt {
    pub x: F113,
    pub lam: F113,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct LdPt {
    pub x: F113,
    pub y: F113,
    pub z: F113,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LaneRepr {
    AffineXY,
    Lambda,
}

#[derive(Clone, Copy, Debug)]
pub struct AffineLane {
    pub x: F113,
    pub y: F113,
    pub prev_x: F113,
    pub prev2_x: F113,
}

#[derive(Clone, Copy, Debug)]
pub struct LazyLane {
    pub x: F113,
    pub v: F113, // y if AffineXY, lam if Lambda
    pub repr: LaneRepr,
    pub prev_x: F113,
    pub prev2_x: F113,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounts {
    pub muls: u64,
    pub sqrs: u64,
    pub invs: u64,
    pub ht_ops: u64,
    pub sqrt_ops: u64,
}

#[derive(Clone, Debug)]
pub struct MicroBenchResult {
    pub mul_ns: f64,
    pub sqr_ns: f64,
    pub inv_ns: f64,
    pub half_trace_ns: f64,
    pub sqrt_ns: f64,
    pub trace_ns: f64,
    pub inv_over_mul: f64,
    pub ht_over_mul: f64,
    pub sqrt_over_mul: f64,
    pub sink: u128,
}

#[derive(Clone, Debug)]
pub struct ArmRow {
    pub w: usize,
    pub arm: String,
    pub p_h: f64,
    pub median_ns_per_step: f64,
    pub mean_ns_per_step: f64,
    pub iqr_ns_per_step: f64,
    pub ratio_vs_affine: f64,
    pub empirical_mul_eq: f64,
    pub muls_per_step: f64,
    pub invs_per_step: f64,
    pub ht_per_step: f64,
    pub sqrt_per_step: f64,
}

#[derive(Clone, Debug)]
pub struct AaControlRow {
    pub w: usize,
    pub median_a_ns: f64,
    pub median_b_ns: f64,
    pub ratio_a_over_b: f64,
    pub max_abs_dev_from_1: f64,
    pub pass: bool,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub verify_halving_total: usize,
    pub verify_halving_passed: usize,
    pub verify_mixed_steps_total: usize,
    pub verify_mixed_steps_passed: usize,
    pub verify_ld_passed: bool,
    pub microbench: MicroBenchResult,
    pub aa_controls: Vec<AaControlRow>,
    pub arm_rows: Vec<ArmRow>,
    pub sink: u128,
}

#[inline(always)]
pub fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

#[inline(always)]
pub fn branch_idx_113(x: F113) -> usize {
    let lo = x.0 as u64;
    let hi = (x.0 >> 64) as u64;
    (splitmix64(lo ^ hi.rotate_left(17)) & ((PARTITION_K - 1) as u64)) as usize
}

pub fn is_on_curve(tab: &F113Tables, p: AffinePt) -> bool {
    if p.inf {
        return true;
    }
    let lhs = tab.sqr(p.y).add(tab.mul(p.x, p.y));
    let x2 = tab.sqr(p.x);
    let rhs = tab.mul(x2, p.x).add(tab.mul(SECT113_A, x2)).add(SECT113_B);
    lhs == rhs
}

pub fn affine_add(tab: &F113Tables, p: AffinePt, q: AffinePt) -> AffinePt {
    if p.inf {
        return q;
    }
    if q.inf {
        return p;
    }
    if p.x == q.x {
        if p.y.add(q.y) == p.x || p.x.is_zero() {
            return AffinePt {
                x: F113::ZERO,
                y: F113::ZERO,
                inf: true,
            };
        }
        let lam = p.x.add(tab.mul(p.y, tab.inv(p.x)));
        let x3 = tab.sqr(lam).add(lam).add(SECT113_A);
        let y3 = tab.sqr(p.x).add(tab.mul(lam.add(F113::ONE), x3));
        return AffinePt {
            x: x3,
            y: y3,
            inf: false,
        };
    }
    let s = tab.mul(p.y.add(q.y), tab.inv(p.x.add(q.x)));
    let x3 = tab.sqr(s).add(s).add(p.x).add(q.x).add(SECT113_A);
    let y3 = tab.mul(s, p.x.add(x3)).add(x3).add(p.y);
    AffinePt {
        x: x3,
        y: y3,
        inf: false,
    }
}

pub fn scalar_mul(tab: &F113Tables, mut k: u128, mut base: AffinePt) -> AffinePt {
    let mut acc = AffinePt {
        x: F113::ZERO,
        y: F113::ZERO,
        inf: true,
    };
    while k != 0 {
        if (k & 1) != 0 {
            acc = affine_add(tab, acc, base);
        }
        base = affine_add(tab, base, base);
        k >>= 1;
    }
    acc
}

#[inline(always)]
pub fn xy_to_lambda(tab: &F113Tables, p: AffinePt) -> LambdaPt {
    let lam = p.x.add(tab.mul(p.y, tab.inv(p.x)));
    LambdaPt { x: p.x, lam }
}

#[inline(always)]
pub fn lambda_to_xy(tab: &F113Tables, p: LambdaPt) -> AffinePt {
    let y = tab.mul(p.x, p.x.add(p.lam));
    AffinePt {
        x: p.x,
        y,
        inf: false,
    }
}

/// Exact binary point halving in lambda-coordinates: 1 field mul + 1 half-trace + 1 sqrt, 0 inversions!
#[inline(always)]
pub fn point_halve(tab: &F113Tables, q: LambdaPt) -> LambdaPt {
    let mut u = tab.half_trace(q.x.add(SECT113_A));
    let mut t = tab.mul(q.x, q.x.add(q.lam).add(u).add(F113::ONE));
    if tab.trace(t) == 0 {
        u = u.add(F113::ONE);
        t = t.add(q.x);
    }
    let xp = tab.sqrt(t);
    LambdaPt { x: xp, lam: u }
}

/// Exact Lopez-Dahab projective mixed addition (`(X1, Y1, Z1) + (x2, y2, 1)`): 9M + 5S + 0I for general `a`.
#[inline(always)]
pub fn ld_mixed_add(tab: &F113Tables, p: LdPt, x2: F113, y2: F113, x2_plus_y2: F113) -> LdPt {
    let z1_2 = tab.sqr(p.z);
    let a_val = p.y.add(tab.mul(y2, z1_2));
    let b_val = p.x.add(tab.mul(x2, p.z));
    let c_val = tab.mul(b_val, p.z);
    let z3 = tab.sqr(c_val);
    let e_val = tab.mul(a_val, c_val);
    let b2 = tab.sqr(b_val);
    let ac = tab.mul(SECT113_A, c_val);
    let x3 = tab.sqr(a_val).add(e_val).add(tab.mul(c_val, b2.add(ac)));
    let f_val = tab.mul(x2, z3);
    let y3 = tab
        .mul(f_val.add(x3), e_val.add(z3))
        .add(tab.mul(x2_plus_y2, tab.sqr(z3)));
    LdPt {
        x: x3,
        y: y3,
        z: z3,
    }
}

#[inline(always)]
fn canon_y(x: F113, y: F113) -> F113 {
    let neg_y = x.add(y);
    if neg_y.0 < y.0 { neg_y } else { y }
}

/// Build deterministic table of `PARTITION_K` affine walk steps `R_0..R_{K-1}` on `sect113r1`.
fn build_walk_table(tab: &F113Tables, seed: u64) -> Vec<(F113, F113, F113)> {
    let g = AffinePt {
        x: SECT113_GX,
        y: SECT113_GY,
        inf: false,
    };
    let mut table = Vec::with_capacity(PARTITION_K);
    let mut st = seed;
    for _ in 0..PARTITION_K {
        st = splitmix64(st);
        let hi = splitmix64(st);
        let k = (((hi as u128) << 64) | (st as u128)) % (SECT113_R - 1) + 1;
        let pt = scalar_mul(tab, k, g);
        table.push((pt.x, pt.y, pt.x.add(pt.y)));
    }
    table
}

/// Step `W` lanes of `affine_batched_add_rho` (`p_H = 0.0`) with single Montgomery batch inversion
/// and stateless 2-cycle escape (matching production negation-map rho).
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn step_affine_batched(
    tab: &F113Tables,
    lanes: &mut [AffineLane],
    table: &[(F113, F113, F113)],
    d_buf: &mut [F113],
    inv_buf: &mut [F113],
    scratch: &mut [F113],
    r_idx: &mut [usize],
    counts: Option<&mut OpCounts>,
) {
    let w = lanes.len();
    for i in 0..w {
        let x = lanes[i].x;
        let y = canon_y(x, lanes[i].y);
        lanes[i].y = y;
        let mut idx = branch_idx_113(x);
        if x == lanes[i].prev2_x {
            idx = (idx + 1) & (PARTITION_K - 1);
        }
        r_idx[i] = idx;
        let dx = x.add(table[idx].0);
        d_buf[i] = if dx.is_zero() { F113::ONE } else { dx };
    }
    tab.batch_inv(&d_buf[..w], &mut inv_buf[..w], &mut scratch[..w]);
    for i in 0..w {
        let x1 = lanes[i].x;
        let y1 = lanes[i].y;
        let (x2, y2, _) = table[r_idx[i]];
        let s = tab.mul(y1.add(y2), inv_buf[i]);
        let x3 = tab.sqr(s).add(s).add(x1).add(x2).add(SECT113_A);
        let y3 = tab.mul(s, x1.add(x3)).add(x3).add(y1);
        lanes[i].prev2_x = lanes[i].prev_x;
        lanes[i].prev_x = x1;
        lanes[i].x = x3;
        lanes[i].y = y3;
    }
    if let Some(c) = counts {
        let batch_m = if w > 1 { 3 * (w as u64 - 1) } else { 0 };
        c.muls += (2 * w as u64) + batch_m;
        c.sqrs += w as u64;
        c.invs += 1;
    }
}

/// Single-pass ordering for `step_zw_lazy_batched_clean`: inversion-free Lambda->Lambda halving
/// runs BEFORE Pass 2 updates AffineXY lanes into Lambda, guaranteeing zero double-halving,
/// with matched 2-cycle escape so lanes stay on the stationary halving fraction `p_H`!
#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn step_zw_lazy_batched_clean(
    tab: &F113Tables,
    lanes: &mut [LazyLane],
    table: &[(F113, F113, F113)],
    halve_thresh: usize,
    inv_in: &mut [F113],
    inv_out: &mut [F113],
    scratch: &mut [F113],
    inv_lane_map: &mut [usize],
    action_idx: &mut [usize],
    counts: Option<&mut OpCounts>,
) {
    let w = lanes.len();
    let mut inv_count = 0usize;
    let mut muls = 0u64;
    let mut sqrs = 0u64;
    let mut ht_ops = 0u64;
    let mut sqrt_ops = 0u64;

    // Pass 1: classify lanes; execute inversion-free Lambda->Lambda halvings immediately,
    // and collect denominators for the remaining lanes into one Montgomery batch.
    for i in 0..w {
        let x_cur = lanes[i].x;
        let mut idx = branch_idx_113(x_cur);
        if x_cur == lanes[i].prev2_x {
            idx = (idx + 1) & (PARTITION_K - 1);
        }
        if idx < halve_thresh {
            action_idx[i] = usize::MAX;
            if lanes[i].repr == LaneRepr::Lambda {
                let h = point_halve(
                    tab,
                    LambdaPt {
                        x: x_cur,
                        lam: lanes[i].v,
                    },
                );
                lanes[i].prev2_x = lanes[i].prev_x;
                lanes[i].prev_x = x_cur;
                lanes[i].x = h.x;
                lanes[i].v = h.lam;
                lanes[i].repr = LaneRepr::Lambda;
                muls += 1;
                ht_ops += 1;
                sqrt_ops += 1;
            } else {
                inv_in[inv_count] = x_cur;
                inv_lane_map[inv_count] = i;
                inv_count += 1;
            }
        } else {
            action_idx[i] = idx;
            if lanes[i].repr == LaneRepr::Lambda {
                lanes[i].v = tab.mul(x_cur, x_cur.add(lanes[i].v));
                lanes[i].repr = LaneRepr::AffineXY;
                muls += 1;
            }
            lanes[i].v = canon_y(x_cur, lanes[i].v);
            let dx = x_cur.add(table[idx].0);
            inv_in[inv_count] = if dx.is_zero() { F113::ONE } else { dx };
            inv_lane_map[inv_count] = i;
            inv_count += 1;
        }
    }

    if inv_count > 0 {
        tab.batch_inv(
            &inv_in[..inv_count],
            &mut inv_out[..inv_count],
            &mut scratch[..inv_count],
        );
        for k in 0..inv_count {
            let i = inv_lane_map[k];
            let act = action_idx[i];
            let x_cur = lanes[i].x;
            if act == usize::MAX {
                let lam = x_cur.add(tab.mul(lanes[i].v, inv_out[k]));
                let h = point_halve(tab, LambdaPt { x: x_cur, lam });
                lanes[i].prev2_x = lanes[i].prev_x;
                lanes[i].prev_x = x_cur;
                lanes[i].x = h.x;
                lanes[i].v = h.lam;
                lanes[i].repr = LaneRepr::Lambda;
                muls += 2;
                ht_ops += 1;
                sqrt_ops += 1;
            } else {
                let y1 = lanes[i].v;
                let (x2, y2, _) = table[act];
                let s = tab.mul(y1.add(y2), inv_out[k]);
                let x3 = tab.sqr(s).add(s).add(x_cur).add(x2).add(SECT113_A);
                let y3 = tab.mul(s, x_cur.add(x3)).add(x3).add(y1);
                lanes[i].prev2_x = lanes[i].prev_x;
                lanes[i].prev_x = x_cur;
                lanes[i].x = x3;
                lanes[i].v = y3;
                lanes[i].repr = LaneRepr::AffineXY;
                muls += 2;
                sqrs += 1;
            }
        }
    }

    if let Some(c) = counts {
        let batch_m = if inv_count > 1 {
            3 * (inv_count as u64 - 1)
        } else {
            0
        };
        c.muls += muls + batch_m;
        c.sqrs += sqrs;
        c.invs += if inv_count > 0 { 1 } else { 0 };
        c.ht_ops += ht_ops;
        c.sqrt_ops += sqrt_ops;
    }
}

#[inline(never)]
fn step_ld_projective(
    tab: &F113Tables,
    lanes: &mut [LdPt],
    table: &[(F113, F113, F113)],
    counts: Option<&mut OpCounts>,
) {
    let w = lanes.len();
    for pt in lanes.iter_mut() {
        let idx = branch_idx_113(pt.x);
        let (x2, y2, x2py2) = table[idx];
        *pt = ld_mixed_add(tab, *pt, x2, y2, x2py2);
    }
    if let Some(c) = counts {
        c.muls += 9 * (w as u64);
        c.sqrs += 5 * (w as u64);
    }
}

#[inline(never)]
fn step_pure_halving(tab: &F113Tables, lanes: &mut [LambdaPt], counts: Option<&mut OpCounts>) {
    let w = lanes.len();
    for pt in lanes.iter_mut() {
        *pt = point_halve(tab, *pt);
    }
    if let Some(c) = counts {
        c.muls += w as u64;
        c.ht_ops += w as u64;
        c.sqrt_ops += w as u64;
    }
}

fn median_and_iqr(vals: &[f64]) -> (f64, f64, f64) {
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let n = s.len();
    let med = if n % 2 == 1 {
        s[n / 2]
    } else {
        0.5 * (s[n / 2 - 1] + s[n / 2])
    };
    let q1 = s[n / 4];
    let q3 = s[(3 * n) / 4];
    let mean = s.iter().sum::<f64>() / (n as f64);
    (med, mean, q3 - q1)
}

fn run_microbench(tab: &F113Tables, seed: u64) -> MicroBenchResult {
    let mut a = F113((splitmix64(seed) as u128) | ((splitmix64(seed + 1) as u128) << 49));
    let b = F113((splitmix64(seed + 2) as u128) | ((splitmix64(seed + 3) as u128) << 49));
    a.0 &= crate::gf2_113::MASK113;
    let b = F113(b.0 & crate::gf2_113::MASK113 | 1);
    if a.is_zero() {
        a = F113::ONE;
    }

    // Warmup
    let mut x = a;
    for _ in 0..10_000 {
        x = tab.mul(x, b);
    }
    let mut sink = x.0;

    // mul
    let t0 = Instant::now();
    let mut acc = black_box(a);
    let bv = black_box(b);
    for _ in 0..MICROBENCH_ITERS {
        acc = tab.mul(acc, bv);
    }
    let mul_ns = t0.elapsed().as_nanos() as f64 / MICROBENCH_ITERS as f64;
    sink ^= black_box(acc.0);

    // sqr
    let t0 = Instant::now();
    let mut acc = black_box(a);
    for _ in 0..MICROBENCH_ITERS {
        acc = tab.sqr(acc);
    }
    let sqr_ns = t0.elapsed().as_nanos() as f64 / MICROBENCH_ITERS as f64;
    sink ^= black_box(acc.0);

    // inv (fewer iters since ~500-700 ns each -> 25,000 iters ~ 15 ms)
    let inv_iters = 25_000usize;
    let t0 = Instant::now();
    let mut acc = black_box(a);
    for _ in 0..inv_iters {
        acc = tab.inv(acc);
        acc = acc.add(F113::ONE);
        if acc.is_zero() {
            acc = b;
        }
    }
    let inv_ns = t0.elapsed().as_nanos() as f64 / inv_iters as f64;
    sink ^= black_box(acc.0);

    // half_trace
    let t0 = Instant::now();
    let mut acc = black_box(a);
    for _ in 0..MICROBENCH_ITERS {
        acc = tab.half_trace(acc);
    }
    let half_trace_ns = t0.elapsed().as_nanos() as f64 / MICROBENCH_ITERS as f64;
    sink ^= black_box(acc.0);

    // sqrt
    let t0 = Instant::now();
    let mut acc = black_box(a);
    for _ in 0..MICROBENCH_ITERS {
        acc = tab.sqrt(acc);
    }
    let sqrt_ns = t0.elapsed().as_nanos() as f64 / MICROBENCH_ITERS as f64;
    sink ^= black_box(acc.0);

    // trace
    let t0 = Instant::now();
    let mut t_acc = 0u64;
    let mut cur = black_box(a);
    for _ in 0..MICROBENCH_ITERS {
        t_acc ^= tab.trace(cur) as u64;
        cur.0 ^= 0x10001;
    }
    let trace_ns = t0.elapsed().as_nanos() as f64 / MICROBENCH_ITERS as f64;
    sink ^= black_box(t_acc as u128);

    MicroBenchResult {
        mul_ns,
        sqr_ns,
        inv_ns,
        half_trace_ns,
        sqrt_ns,
        trace_ns,
        inv_over_mul: inv_ns / mul_ns,
        ht_over_mul: half_trace_ns / mul_ns,
        sqrt_over_mul: sqrt_ns / mul_ns,
        sink,
    }
}

pub fn run_panel1(verify_seed: u64, table_seed: u64, bench_seed: u64) -> Panel1Report {
    let tab = F113Tables::new();
    let g = AffinePt {
        x: SECT113_GX,
        y: SECT113_GY,
        inf: false,
    };
    assert!(is_on_curve(&tab, g), "sect113r1 G must lie on curve");

    // 1. Verify 10,000 random subgroup points: [2](half(P)) == P and half(P) == [(r+1)/2]P
    let mut cur = g;
    let step_pt = scalar_mul(&tab, splitmix64(verify_seed) as u128 % (SECT113_R - 1) + 1, g);
    let mut halving_passed = 0usize;
    for i in 0..VERIFY_HALVING_POINTS {
        let lp = xy_to_lambda(&tab, cur);
        let hp_lam = point_halve(&tab, lp);
        let hp = lambda_to_xy(&tab, hp_lam);
        let doubled = affine_add(&tab, hp, hp);
        let on_curve_ok = is_on_curve(&tab, hp) && tab.trace(hp.x) == 1;
        let subgroup_ok = if i < 64 {
            // Also spot-check full scalar mul [(r+1)/2]P on first 64 points (and [2]H==P + Tr(x)==1 proves G membership for all 10,000!)
            hp == scalar_mul(&tab, SECT113_INV2, cur)
        } else {
            true
        };
        if doubled == cur && on_curve_ok && subgroup_ok {
            halving_passed += 1;
        }
        cur = affine_add(&tab, cur, step_pt);
    }

    // 2. Verify Lopez-Dahab mixed addition on non-trivial Z != 1
    let z_init = F113(0x1234_5678_9abc_def1_2345_6789);
    let p_ld = LdPt {
        x: tab.mul(g.x, z_init),
        y: tab.mul(g.y, tab.sqr(z_init)),
        z: z_init,
    };
    let q_pt = scalar_mul(&tab, 7, g);
    let ld_res = ld_mixed_add(&tab, p_ld, q_pt.x, q_pt.y, q_pt.x.add(q_pt.y));
    let inv_z = tab.inv(ld_res.z);
    let ld_aff = AffinePt {
        x: tab.mul(ld_res.x, inv_z),
        y: tab.mul(ld_res.y, tab.sqr(inv_z)),
        inf: false,
    };
    let verify_ld_passed = ld_aff == affine_add(&tab, g, q_pt);

    // 3. Build walk table and verify 10,000 steps of lazy-state mixed stepper (p_H = 0.50)
    // against canonical affine (x, y) reference stepper!
    let table = build_walk_table(&tab, table_seed);
    let mut ref_pt = scalar_mul(&tab, 123_456_789, g);
    let mut ref_prev_x = F113::ZERO;
    let mut ref_prev2_x = F113::ZERO;
    let mut lazy = [LazyLane {
        x: ref_pt.x,
        v: ref_pt.y,
        repr: LaneRepr::AffineXY,
        prev_x: F113::ZERO,
        prev2_x: F113::ZERO,
    }];
    let mut inv_in = [F113::ZERO; 1];
    let mut inv_out = [F113::ZERO; 1];
    let mut scratch = [F113::ZERO; 1];
    let mut inv_map = [0usize; 1];
    let mut act_idx = [0usize; 1];
    let mut mixed_passed = 0usize;
    let half_50 = PARTITION_K / 2;
    for _ in 0..VERIFY_MIXED_WALK_STEPS {
        step_zw_lazy_batched_clean(
            &tab,
            &mut lazy,
            &table,
            half_50,
            &mut inv_in,
            &mut inv_out,
            &mut scratch,
            &mut inv_map,
            &mut act_idx,
            None,
        );
        // Reference canonical step with identical 2-cycle escape
        let x_cur = ref_pt.x;
        let mut idx = branch_idx_113(x_cur);
        if x_cur == ref_prev2_x {
            idx = (idx + 1) & (PARTITION_K - 1);
        }
        ref_prev2_x = ref_prev_x;
        ref_prev_x = x_cur;
        if idx < half_50 {
            let hp_lam = point_halve(&tab, xy_to_lambda(&tab, ref_pt));
            ref_pt = lambda_to_xy(&tab, hp_lam);
        } else {
            let yc = canon_y(ref_pt.x, ref_pt.y);
            let r_pt = AffinePt {
                x: table[idx].0,
                y: table[idx].1,
                inf: false,
            };
            ref_pt = affine_add(
                &tab,
                AffinePt {
                    x: ref_pt.x,
                    y: yc,
                    inf: false,
                },
                r_pt,
            );
        }
        let lazy_aff = match lazy[0].repr {
            LaneRepr::AffineXY => AffinePt {
                x: lazy[0].x,
                y: lazy[0].v,
                inf: false,
            },
            LaneRepr::Lambda => lambda_to_xy(
                &tab,
                LambdaPt {
                    x: lazy[0].x,
                    lam: lazy[0].v,
                },
            ),
        };
        // Both represent the same point (or exact negation if ref_pt was halved from either ±)
        let same_class = lazy_aff.x == ref_pt.x
            && (lazy_aff.y == ref_pt.y || lazy_aff.y == ref_pt.x.add(ref_pt.y));
        if same_class {
            mixed_passed += 1;
        }
    }

    // 4. Micro-benchmark F_{2^113} primitives
    let microbench = run_microbench(&tab, bench_seed);
    let mut sink = microbench.sink;

    // 5. Paired interleaved A/B + A/A benchmarks across W in {1, 16, 64}
    let batch_widths = [1usize, 16, 64];
    // 7 interleaved slots per round:
    // 0: affine_batched_add_rho (A)
    // 1: affine_batched_add_rho (A' for A/A control)
    // 2: zw_mixed_p25
    // 3: zw_mixed_p50
    // 4: zw_mixed_p75
    // 5: ld_projective_add_rho
    // 6: halving_only_degenerate_ctrl (p_H = 1.00)
    let arm_specs: [(&str, f64, usize); 6] = [
        ("affine_batched_add_rho", 0.00, 0),
        ("zw_mixed_p25", 0.25, PARTITION_K / 4),
        ("zw_mixed_p50", 0.50, PARTITION_K / 2),
        ("zw_mixed_p75", 0.75, (3 * PARTITION_K) / 4),
        ("ld_projective_add_rho", 0.00, 0),
        ("halving_only_degenerate_ctrl", 1.00, PARTITION_K),
    ];

    let mut aa_controls = Vec::new();
    let mut arm_rows = Vec::new();

    // Generate 64 starting points on sect113r1
    let mut start_pts = Vec::with_capacity(64);
    let mut st = bench_seed ^ 0x55aa_55aa_1234_5678;
    for _ in 0..64 {
        st = splitmix64(st);
        let k = ((st as u128) | ((splitmix64(st) as u128) << 48)) % (SECT113_R - 1) + 1;
        start_pts.push(scalar_mul(&tab, k, g));
    }

    for &w in &batch_widths {
        let waves_per_round = STEPS_PER_ROUND / w;
        let total_steps_round = (waves_per_round * w) as f64;

        let mut aff_a: Vec<AffineLane> = start_pts[..w]
            .iter()
            .map(|p| AffineLane {
                x: p.x,
                y: p.y,
                prev_x: F113::ZERO,
                prev2_x: F113::ZERO,
            })
            .collect();
        let mut aff_b = aff_a.clone();
        let mut zw25: Vec<LazyLane> = start_pts[..w]
            .iter()
            .map(|p| LazyLane {
                x: p.x,
                v: p.y,
                repr: LaneRepr::AffineXY,
                prev_x: F113::ZERO,
                prev2_x: F113::ZERO,
            })
            .collect();
        let mut zw50 = zw25.clone();
        let mut zw75 = zw25.clone();
        let mut ld_lanes: Vec<LdPt> = start_pts[..w]
            .iter()
            .map(|p| LdPt {
                x: p.x,
                y: p.y,
                z: F113::ONE,
            })
            .collect();
        let mut pure_h: Vec<LambdaPt> = start_pts[..w]
            .iter()
            .map(|p| xy_to_lambda(&tab, *p))
            .collect();

        let mut d_buf = vec![F113::ZERO; w];
        let mut inv_buf = vec![F113::ZERO; w];
        let mut scratch = vec![F113::ZERO; w];
        let mut r_idx = vec![0usize; w];
        let mut inv_map = vec![0usize; w];
        let mut act_idx = vec![0usize; w];

        // Warmup all states into steady-state representation distribution
        for _ in 0..(128 / w).max(8) {
            step_affine_batched(
                &tab,
                &mut aff_a,
                &table,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut r_idx,
                None,
            );
            step_zw_lazy_batched_clean(
                &tab,
                &mut zw25,
                &table,
                PARTITION_K / 4,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut inv_map,
                &mut act_idx,
                None,
            );
            step_zw_lazy_batched_clean(
                &tab,
                &mut zw50,
                &table,
                PARTITION_K / 2,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut inv_map,
                &mut act_idx,
                None,
            );
            step_zw_lazy_batched_clean(
                &tab,
                &mut zw75,
                &table,
                (3 * PARTITION_K) / 4,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut inv_map,
                &mut act_idx,
                None,
            );
            step_ld_projective(&tab, &mut ld_lanes, &table, None);
            step_pure_halving(&tab, &mut pure_h, None);
        }

        let mut samples: [Vec<f64>; 7] = Default::default();
        for round in 0..INTERLEAVED_ROUNDS {
            // Cyclic rotation across the 7 slots cancels any linear thermal/host drift
            for slot_off in 0..7usize {
                let slot = (round + slot_off) % 7;
                let t0 = Instant::now();
                match slot {
                    0 => {
                        for _ in 0..waves_per_round {
                            step_affine_batched(
                                &tab,
                                &mut aff_a,
                                &table,
                                &mut d_buf,
                                &mut inv_buf,
                                &mut scratch,
                                &mut r_idx,
                                None,
                            );
                        }
                        sink ^= black_box(aff_a[0].x.0);
                    }
                    1 => {
                        for _ in 0..waves_per_round {
                            step_affine_batched(
                                &tab,
                                &mut aff_b,
                                &table,
                                &mut d_buf,
                                &mut inv_buf,
                                &mut scratch,
                                &mut r_idx,
                                None,
                            );
                        }
                        sink ^= black_box(aff_b[0].x.0);
                    }
                    2 => {
                        for _ in 0..waves_per_round {
                            step_zw_lazy_batched_clean(
                                &tab,
                                &mut zw25,
                                &table,
                                PARTITION_K / 4,
                                &mut d_buf,
                                &mut inv_buf,
                                &mut scratch,
                                &mut inv_map,
                                &mut act_idx,
                                None,
                            );
                        }
                        sink ^= black_box(zw25[0].x.0);
                    }
                    3 => {
                        for _ in 0..waves_per_round {
                            step_zw_lazy_batched_clean(
                                &tab,
                                &mut zw50,
                                &table,
                                PARTITION_K / 2,
                                &mut d_buf,
                                &mut inv_buf,
                                &mut scratch,
                                &mut inv_map,
                                &mut act_idx,
                                None,
                            );
                        }
                        sink ^= black_box(zw50[0].x.0);
                    }
                    4 => {
                        for _ in 0..waves_per_round {
                            step_zw_lazy_batched_clean(
                                &tab,
                                &mut zw75,
                                &table,
                                (3 * PARTITION_K) / 4,
                                &mut d_buf,
                                &mut inv_buf,
                                &mut scratch,
                                &mut inv_map,
                                &mut act_idx,
                                None,
                            );
                        }
                        sink ^= black_box(zw75[0].x.0);
                    }
                    5 => {
                        for _ in 0..waves_per_round {
                            step_ld_projective(&tab, &mut ld_lanes, &table, None);
                        }
                        sink ^= black_box(ld_lanes[0].x.0);
                    }
                    6 => {
                        for _ in 0..waves_per_round {
                            step_pure_halving(&tab, &mut pure_h, None);
                        }
                        sink ^= black_box(pure_h[0].x.0);
                    }
                    _ => unreachable!(),
                }
                let ns_step = t0.elapsed().as_nanos() as f64 / total_steps_round;
                samples[slot].push(ns_step);
            }
        }

        // Exact operation-count shadow pass (1 round = 4096 lane-steps per arm, outside timing!)
        let mut op_counts = [OpCounts::default(); 6];
        for _ in 0..waves_per_round {
            step_affine_batched(
                &tab,
                &mut aff_a,
                &table,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut r_idx,
                Some(&mut op_counts[0]),
            );
            step_zw_lazy_batched_clean(
                &tab,
                &mut zw25,
                &table,
                PARTITION_K / 4,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut inv_map,
                &mut act_idx,
                Some(&mut op_counts[1]),
            );
            step_zw_lazy_batched_clean(
                &tab,
                &mut zw50,
                &table,
                PARTITION_K / 2,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut inv_map,
                &mut act_idx,
                Some(&mut op_counts[2]),
            );
            step_zw_lazy_batched_clean(
                &tab,
                &mut zw75,
                &table,
                (3 * PARTITION_K) / 4,
                &mut d_buf,
                &mut inv_buf,
                &mut scratch,
                &mut inv_map,
                &mut act_idx,
                Some(&mut op_counts[3]),
            );
            step_ld_projective(&tab, &mut ld_lanes, &table, Some(&mut op_counts[4]));
            step_pure_halving(&tab, &mut pure_h, Some(&mut op_counts[5]));
        }

        let (med_a, _, _) = median_and_iqr(&samples[0]);
        let (med_b, _, _) = median_and_iqr(&samples[1]);
        let aa_ratio = med_a / med_b;
        let aa_dev = (aa_ratio - 1.0).abs();
        aa_controls.push(AaControlRow {
            w,
            median_a_ns: med_a,
            median_b_ns: med_b,
            ratio_a_over_b: aa_ratio,
            max_abs_dev_from_1: aa_dev,
            pass: aa_dev <= 0.10,
        });

        let slot_for_arm = [0usize, 2, 3, 4, 5, 6];
        for (ai, &(name, p_h, _)) in arm_specs.iter().enumerate() {
            let (med, mean, iqr) = median_and_iqr(&samples[slot_for_arm[ai]]);
            let c = op_counts[ai];
            arm_rows.push(ArmRow {
                w,
                arm: name.to_string(),
                p_h,
                median_ns_per_step: med,
                mean_ns_per_step: mean,
                iqr_ns_per_step: iqr,
                ratio_vs_affine: med / med_a,
                empirical_mul_eq: med / microbench.mul_ns,
                muls_per_step: c.muls as f64 / total_steps_round,
                invs_per_step: c.invs as f64 / total_steps_round,
                ht_per_step: c.ht_ops as f64 / total_steps_round,
                sqrt_per_step: c.sqrt_ops as f64 / total_steps_round,
            });
        }
    }

    Panel1Report {
        verify_halving_total: VERIFY_HALVING_POINTS,
        verify_halving_passed: halving_passed,
        verify_mixed_steps_total: VERIFY_MIXED_WALK_STEPS,
        verify_mixed_steps_passed: mixed_passed,
        verify_ld_passed,
        microbench,
        aa_controls,
        arm_rows,
        sink,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sect113r1_group_and_halving_exact() {
        let tab = F113Tables::new();
        let g = AffinePt {
            x: SECT113_GX,
            y: SECT113_GY,
            inf: false,
        };
        assert!(is_on_curve(&tab, g));
        assert_eq!(tab.trace(SECT113_A), 1);
        assert_eq!(tab.trace(SECT113_GX), 1);
        assert!(scalar_mul(&tab, SECT113_R, g).inf);

        // Verify halving on 100 points
        let mut p = g;
        for _ in 0..100 {
            let lp = xy_to_lambda(&tab, p);
            let h = lambda_to_xy(&tab, point_halve(&tab, lp));
            assert!(is_on_curve(&tab, h));
            assert_eq!(tab.trace(h.x), 1);
            assert_eq!(affine_add(&tab, h, h), p);
            p = affine_add(&tab, p, g);
        }
    }
}
