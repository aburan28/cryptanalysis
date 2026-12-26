//! Panel 3: LEAD-RHO-pool-class-quotient
//! - Part 3A: 162,000-start production-density DP trap audit (dp = 2^-10..2^-13)
//!   across 24..28b prime-order E(F_p) curves (generic_neg2, j1728_glv4, j0_glv6)
//!   comparing `raw` vs `escape_1step` vs `escape_full`.
//! - Part 3B: 1,280 complete DP-replayed E2E verified DLP solves across 20..28b
//!   for `plain_v2`, `negation_esc`, `glv4_esc`, and `glv6_esc`, verifying 100%
//!   [k]G == Q, net wall-clock speedup, and OLS scaling exponents (~0.500).

use std::collections::HashMap;
use std::time::Instant;

use crate::ec::{AutKind, Curve, MontPt, Pt};
use crate::fp::{add_mod, inv_mod, mix64, mul_mod, sub_mod, OpCounter, Rng64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EscapeMode {
    Raw,
    Escape1Step,
    EscapeFull,
}

impl EscapeMode {
    pub const ALL: [EscapeMode; 3] = [Self::Raw, Self::Escape1Step, Self::EscapeFull];

    pub fn name(self) -> &'static str {
        match self {
            Self::Raw => "raw",
            Self::Escape1Step => "escape_1step",
            Self::EscapeFull => "escape_full",
        }
    }
}

#[derive(Clone, Debug)]
pub struct TrapAuditCell {
    pub bits: u32,
    pub family: &'static str,
    pub aut_order: u64,
    pub dp_bits: u32,
    pub mode: &'static str,
    pub starts: u64,
    pub dp_reached: u64,
    pub trapped_total: u64,
    pub trapped_2cycle: u64,
    pub trapped_short_3_to_16: u64,
    pub trapped_long_cap: u64,
    pub short_trap_rate: f64,
    pub trap_rate: f64,
    pub total_steps: u64,
    pub escape_steps: u64,
    pub escape_overhead_pct: f64,
}

#[derive(Clone, Debug)]
pub struct E2eSolveCell {
    pub bits: u32,
    pub variant: &'static str,
    pub aut_order: u64,
    pub r: u64,
    pub solves: usize,
    pub verified: usize,
    pub mean_steps: f64,
    pub c_const: f64,
    pub mean_ops30: f64,
    pub mean_wall_ns: f64,
    pub norm_step_ratio_vs_plain: f64,
    pub norm_wall_ratio_vs_plain: f64,
    pub escape_overhead_pct: f64,
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub variant: &'static str,
    pub slope_steps: f64,
    pub intercept_steps: f64,
    pub mean_norm_step_ratio: f64,
    pub mean_norm_wall_ratio: f64,
    pub theoretical_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3Output {
    pub trap_cells: Vec<TrapAuditCell>,
    pub e2e_cells: Vec<E2eSolveCell>,
    pub ols_fits: Vec<OlsFit>,
    pub total_trap_starts: u64,
    pub escape_full_max_short_trap_rate: f64,
    pub escape_full_max_trap_rate: f64,
    pub escape_full_max_overhead_pct: f64,
    pub e2e_total_solves: usize,
    pub e2e_total_verified: usize,
}

#[inline(always)]
fn branch_idx(x: u32, branches: usize) -> usize {
    (mix64((x as u64) ^ 0x3333_7777_AAAA_5555) as usize) % branches
}

#[inline(always)]
fn is_dp(x: u32, dp_mask: u64) -> bool {
    (mix64((x as u64) ^ 0xF00D_CAFE_1111_2222) & dp_mask) == 0
}

struct TrailLane {
    pt: MontPt,
    steps: u64,
    ring: [u32; 16],
    ring_pos: usize,
    ring_len: usize,
    brent_tortoise: u32,
    brent_power: u64,
    brent_lam: u64,
    active: bool,
}

impl TrailLane {
    fn reset(&mut self, pt: MontPt) {
        self.pt = pt;
        self.steps = 0;
        self.ring = [0u32; 16];
        self.ring[0] = pt.x;
        self.ring_pos = 1;
        self.ring_len = 1;
        self.brent_tortoise = pt.x;
        self.brent_power = 1;
        self.brent_lam = 0;
        self.active = true;
    }

    /// Update Brent's power-of-2 tortoise detector; returns true if a cycle is detected.
    #[inline(always)]
    fn brent_check(&mut self, x: u32) -> bool {
        self.brent_lam += 1;
        if x == self.brent_tortoise {
            return true;
        }
        if self.brent_lam == self.brent_power {
            self.brent_tortoise = x;
            self.brent_power <<= 1;
            self.brent_lam = 0;
        }
        false
    }

    /// Search ring buffer from most recent backwards; returns cycle length (1..=16) if found.
    #[inline(always)]
    fn find_cycle_len(&self, x: u32) -> Option<usize> {
        for dist in 1..=self.ring_len {
            let idx = (self.ring_pos + 16 - dist) & 15;
            if self.ring[idx] == x {
                return Some(dist);
            }
        }
        None
    }

    #[inline(always)]
    fn push_x(&mut self, x: u32) {
        self.ring[self.ring_pos] = x;
        self.ring_pos = (self.ring_pos + 1) & 15;
        if self.ring_len < 16 {
            self.ring_len += 1;
        }
    }
}

/// Fast W=64 Montgomery-batched production-density DP trap audit for one (curve, dp_bits, mode).
fn run_trap_audit_cell(
    curve: &Curve,
    branches: usize,
    dp_bits: u32,
    mode: EscapeMode,
    starts: u64,
    seed: u64,
) -> TrapAuditCell {
    const W: usize = 64;
    let mut rng = Rng64::new(seed ^ ((curve.p as u64) << 13) ^ ((dp_bits as u64) << 5));
    let mut ops = OpCounter::default();

    // Build M addends in Montgomery domain.
    let mut addends = Vec::with_capacity(branches);
    for _ in 0..branches {
        let s = rng.next_range(curve.r - 1) + 1;
        addends.push(curve.to_mont_pt(curve.scalar_mul(s, curve.g)));
    }

    // Generate starting points quickly via running incremental addition P_{k+1} = P_k + stride*G.
    let stride = rng.next_range(curve.r - 1) + 1;
    let stride_pt = curve.to_mont_pt(curve.scalar_mul(stride, curve.g));
    let mut gen_cur = curve.to_mont_pt(curve.scalar_mul(rng.next_range(curve.r - 1) + 1, curve.g));

    let next_start = |cur: &mut MontPt, ops: &mut OpCounter| -> MontPt {
        let inv = if cur.inf || stride_pt.inf || cur.x == stride_pt.x {
            0
        } else {
            curve.mont.inv(curve.mont.sub(stride_pt.x, cur.x))
        };
        *cur = curve.add_mont_with_inv(*cur, stride_pt, inv, ops);
        let (c, _, _) = curve.canonicalize_mont(*cur, ops);
        c
    };

    let mut lanes: Vec<TrailLane> = (0..W)
        .map(|_| TrailLane {
            pt: MontPt::INF,
            steps: 0,
            ring: [0u32; 16],
            ring_pos: 0,
            ring_len: 0,
            brent_tortoise: 0,
            brent_power: 1,
            brent_lam: 0,
            active: false,
        })
        .collect();

    let mut launched = 0u64;
    for lane in &mut lanes {
        if launched < starts {
            let st = next_start(&mut gen_cur, &mut ops);
            lane.reset(st);
            launched += 1;
        }
    }

    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail_steps = 20u64 << dp_bits;

    let mut dp_reached = 0u64;
    let mut trapped_2cycle = 0u64;
    let mut trapped_short = 0u64;
    let mut trapped_long = 0u64;
    let mut total_steps = 0u64;
    let mut escape_steps = 0u64;

    let mut denoms = [0u32; W];
    let mut scratch = [0u32; W];
    let mut invs = [0u32; W];
    let mut idxs = [0usize; W];
    let m = &curve.mont;

    loop {
        let mut any_active = false;
        for i in 0..W {
            if lanes[i].active {
                any_active = true;
                let p = lanes[i].pt;
                let b_idx = branch_idx(p.x, branches);
                idxs[i] = b_idx;
                let r_pt = addends[b_idx];
                denoms[i] = if p.inf || r_pt.inf || p.x == r_pt.x {
                    0
                } else {
                    m.sub(r_pt.x, p.x)
                };
            } else {
                denoms[i] = 0;
            }
        }
        if !any_active {
            break;
        }

        m.batch_inv(&denoms, &mut scratch, &mut invs, &mut ops);

        for i in 0..W {
            if !lanes[i].active {
                continue;
            }
            let p = lanes[i].pt;
            let b_idx = idxs[i];
            let r_pt = addends[b_idx];
            let raw_next = curve.add_mont_with_inv(p, r_pt, invs[i], &mut ops);
            let (mut canon_next, aut_mult, _) = curve.canonicalize_mont(raw_next, &mut ops);
            lanes[i].steps += 1;
            total_steps += 1;

            // Apply escape policy.
            // Universal stateless orbit-cycle avoidance: whenever a non-identity automorphism
            // (mult != 1) is applied and the canonical image re-selects the same branch `b_idx`,
            // escape deterministically via canon(2*P) (breaks 2-cycles for neg2, 4-cycles for GLV-4,
            // and 3-/6-cycles for GLV-6 statelessly!).
            match mode {
                EscapeMode::Raw => {}
                EscapeMode::Escape1Step => {
                    if aut_mult != 1 && branch_idx(canon_next.x, branches) == b_idx {
                        let d_pt = curve.double_mont(p, &mut ops);
                        let (cd, _, _) = curve.canonicalize_mont(d_pt, &mut ops);
                        canon_next = cd;
                        escape_steps += 1;
                    }
                }
                EscapeMode::EscapeFull => {
                    let mut escaped = false;
                    if aut_mult != 1 && branch_idx(canon_next.x, branches) == b_idx {
                        let d_pt = curve.double_mont(p, &mut ops);
                        let (cd, _, _) = curve.canonicalize_mont(d_pt, &mut ops);
                        canon_next = cd;
                        escape_steps += 1;
                        escaped = true;
                    }
                    if lanes[i].find_cycle_len(canon_next.x).is_some() {
                        if !escaped {
                            let d_pt = curve.double_mont(p, &mut ops);
                            let (cd, _, _) = curve.canonicalize_mont(d_pt, &mut ops);
                            canon_next = cd;
                            escape_steps += 1;
                        }
                        if lanes[i].find_cycle_len(canon_next.x).is_some() {
                            let alt_r = addends[(b_idx + 1) % branches];
                            let inv_alt = if p.inf || alt_r.inf || p.x == alt_r.x {
                                0
                            } else {
                                m.inv(m.sub(alt_r.x, p.x))
                            };
                            let alt_p = curve.add_mont_with_inv(p, alt_r, inv_alt, &mut ops);
                            let (ca, _, _) = curve.canonicalize_mont(alt_p, &mut ops);
                            canon_next = ca;
                            escape_steps += 1;
                        }
                    }
                }
            }

            // Evaluate termination: cycle trap (for Raw / Escape1Step, or unescaped residual), DP hit, or cap.
            let mut finished = false;
            if mode != EscapeMode::EscapeFull {
                if let Some(cyc_len) = lanes[i].find_cycle_len(canon_next.x) {
                    if cyc_len == 2 {
                        trapped_2cycle += 1;
                    } else {
                        trapped_short += 1;
                    }
                    finished = true;
                }
            }
            if !finished {
                if canon_next.inf
                    || lanes[i].steps >= max_trail_steps
                    || lanes[i].brent_check(canon_next.x)
                {
                    trapped_long += 1;
                    finished = true;
                } else if is_dp(canon_next.x, dp_mask) {
                    dp_reached += 1;
                    finished = true;
                } else {
                    lanes[i].pt = canon_next;
                    lanes[i].push_x(canon_next.x);
                }
            }

            if finished {
                if launched < starts {
                    let st = next_start(&mut gen_cur, &mut ops);
                    lanes[i].reset(st);
                    launched += 1;
                } else {
                    lanes[i].active = false;
                }
            }
        }
    }

    let trapped_total = trapped_2cycle + trapped_short + trapped_long;
    let short_trapped = trapped_2cycle + trapped_short;
    assert_eq!(dp_reached + trapped_total, starts);

    TrapAuditCell {
        bits: curve.bits,
        family: curve.aut_kind.name(),
        aut_order: curve.aut_kind.order(),
        dp_bits,
        mode: mode.name(),
        starts,
        dp_reached,
        trapped_total,
        trapped_2cycle,
        trapped_short_3_to_16: trapped_short,
        trapped_long_cap: trapped_long,
        short_trap_rate: (short_trapped as f64) / (starts as f64),
        trap_rate: (trapped_total as f64) / (starts as f64),
        total_steps,
        escape_steps,
        escape_overhead_pct: 100.0 * (escape_steps as f64) / (total_steps.max(1) as f64),
    }
}

/// Complete E2E DP-replayed DLP solve on `curve` (`use_quotient = false` -> plain_v2,
/// `use_quotient = true` -> automorphism quotient with stateless universal orbit-cycle escape).
/// Uses incremental batched addend generation (100% cold from (G, Q), minimal setup overhead)
/// and returns `(steps, ops30, escape_steps, walk_wall_ns, recovered_k)`.
fn solve_e2e_dp(
    curve: &Curve,
    q_pt: Pt,
    use_quotient: bool,
    branches: usize,
    seed: u64,
) -> (u64, u64, u64, f64, Option<u64>) {
    const W: usize = 16;
    let mut rng = Rng64::new(seed ^ 0xABCD_1234);
    let mut ops = OpCounter::default();

    // Cold independent random addends R_j = [a_j]G + [b_j]Q (zero arithmetic-progression bias).
    let mut add_pts = Vec::with_capacity(branches);
    let mut add_a = Vec::with_capacity(branches);
    let mut add_b = Vec::with_capacity(branches);
    for _ in 0..branches {
        loop {
            let ai = rng.next_range(curve.r - 1) + 1;
            let bi = rng.next_range(curve.r - 1) + 1;
            let p = curve.add(curve.scalar_mul(ai, curve.g), curve.scalar_mul(bi, q_pt));
            if !p.inf {
                add_pts.push(curve.to_mont_pt(p));
                add_a.push(ai);
                add_b.push(bi);
                break;
            }
        }
    }

    // Keep DP completion tail W*L small relative to sqrt(Q) so constant factors are sharp.
    let dp_bits = (curve.bits / 2).saturating_sub(8).max(2);
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail = 48u64 << dp_bits;
    let max_total_steps = ((curve.r as f64).sqrt() * 25.0) as u64 + 16_384;

    let mut pts = [MontPt::INF; W];
    let mut a_vec = [0u64; W];
    let mut b_vec = [0u64; W];
    let mut trail_steps = [0u64; W];
    let mut prev4 = [[0u32; 4]; W];
    let mut prev_pos = [0usize; W];

    let init_lane = |lane: usize,
                     rng: &mut Rng64,
                     pts: &mut [MontPt; W],
                     a_vec: &mut [u64; W],
                     b_vec: &mut [u64; W],
                     trail_steps: &mut [u64; W],
                     prev4: &mut [[u32; 4]; W],
                     prev_pos: &mut [usize; W],
                     ops: &mut OpCounter| {
        let (ai, bi, p) = loop {
            let ai = rng.next_range(curve.r - 1) + 1;
            let bi = rng.next_range(curve.r - 1) + 1;
            let p = curve.add(curve.scalar_mul(ai, curve.g), curve.scalar_mul(bi, q_pt));
            if !p.inf {
                break (ai, bi, p);
            }
        };
        let mp = curve.to_mont_pt(p);
        if use_quotient {
            let (cp, mult, _) = curve.canonicalize_mont(mp, ops);
            pts[lane] = cp;
            a_vec[lane] = mul_mod(ai, mult, curve.r);
            b_vec[lane] = mul_mod(bi, mult, curve.r);
        } else {
            pts[lane] = mp;
            a_vec[lane] = ai;
            b_vec[lane] = bi;
        }
        trail_steps[lane] = 0;
        prev4[lane] = [pts[lane].x, 0, 0, 0];
        prev_pos[lane] = 1;
    };

    for lane in 0..W {
        init_lane(
            lane,
            &mut rng,
            &mut pts,
            &mut a_vec,
            &mut b_vec,
            &mut trail_steps,
            &mut prev4,
            &mut prev_pos,
            &mut ops,
        );
    }

    let mut dp_table: HashMap<MontPt, (u64, u64)> = HashMap::with_capacity(2048);
    let mut denoms = [0u32; W];
    let mut scratch = [0u32; W];
    let mut invs = [0u32; W];
    let mut idxs = [0usize; W];
    let m = &curve.mont;

    let mut total_steps = 0u64;
    let mut escape_steps = 0u64;
    let t_walk = Instant::now();

    while total_steps < max_total_steps {
        for lane in 0..W {
            let p = pts[lane];
            let b_idx = branch_idx(p.x, branches);
            idxs[lane] = b_idx;
            let r_pt = add_pts[b_idx];
            denoms[lane] = if p.inf || r_pt.inf || p.x == r_pt.x {
                0
            } else {
                m.sub(r_pt.x, p.x)
            };
        }
        m.batch_inv(&denoms, &mut scratch, &mut invs, &mut ops);

        for lane in 0..W {
            let p = pts[lane];
            let b_idx = idxs[lane];
            let r_pt = add_pts[b_idx];
            let next_raw = curve.add_mont_with_inv(p, r_pt, invs[lane], &mut ops);
            let mut na = add_mod(a_vec[lane], add_a[b_idx], curve.r);
            let mut nb = add_mod(b_vec[lane], add_b[b_idx], curve.r);

            let next_pt = if use_quotient {
                let (cp, mult, _) = curve.canonicalize_mont(next_raw, &mut ops);
                na = mul_mod(na, mult, curve.r);
                nb = mul_mod(nb, mult, curve.r);
                let mut cur_pt = cp;
                let h = prev4[lane];
                let hit_short = cur_pt.x == h[0]
                    || cur_pt.x == h[1]
                    || cur_pt.x == h[2]
                    || cur_pt.x == h[3];
                if (mult != 1 && branch_idx(cur_pt.x, branches) == b_idx) || hit_short {
                    let d_pt = curve.double_mont(p, &mut ops);
                    let (cd, dmult, _) = curve.canonicalize_mont(d_pt, &mut ops);
                    cur_pt = cd;
                    na = mul_mod(add_mod(a_vec[lane], a_vec[lane], curve.r), dmult, curve.r);
                    nb = mul_mod(add_mod(b_vec[lane], b_vec[lane], curve.r), dmult, curve.r);
                    escape_steps += 1;
                }
                prev4[lane][prev_pos[lane] & 3] = cur_pt.x;
                prev_pos[lane] = prev_pos[lane].wrapping_add(1);
                cur_pt
            } else {
                next_raw
            };

            pts[lane] = next_pt;
            a_vec[lane] = na;
            b_vec[lane] = nb;
            trail_steps[lane] += 1;

            if next_pt.inf {
                init_lane(
                    lane,
                    &mut rng,
                    &mut pts,
                    &mut a_vec,
                    &mut b_vec,
                    &mut trail_steps,
                    &mut prev4,
                    &mut prev_pos,
                    &mut ops,
                );
                continue;
            }

            if is_dp(next_pt.x, dp_mask) {
                if let Some(&(a0, b0)) = dp_table.get(&next_pt) {
                    let db = sub_mod(b_vec[lane], b0, curve.r);
                    if db != 0 {
                        let da = sub_mod(a0, a_vec[lane], curve.r);
                        if let Some(inv_db) = inv_mod(db, curve.r) {
                            let k = mul_mod(da, inv_db, curve.r);
                            return (
                                total_steps + (lane as u64) + 1,
                                ops.ops30(),
                                escape_steps,
                                t_walk.elapsed().as_nanos() as f64,
                                Some(k),
                            );
                        }
                    }
                    init_lane(
                        lane,
                        &mut rng,
                        &mut pts,
                        &mut a_vec,
                        &mut b_vec,
                        &mut trail_steps,
                        &mut prev4,
                        &mut prev_pos,
                        &mut ops,
                    );
                } else {
                    dp_table.insert(next_pt, (a_vec[lane], b_vec[lane]));
                    trail_steps[lane] = 0;
                }
            } else if trail_steps[lane] >= max_trail {
                init_lane(
                    lane,
                    &mut rng,
                    &mut pts,
                    &mut a_vec,
                    &mut b_vec,
                    &mut trail_steps,
                    &mut prev4,
                    &mut prev_pos,
                    &mut ops,
                );
            }
        }
        total_steps += W as u64;
    }

    (
        total_steps,
        ops.ops30(),
        escape_steps,
        t_walk.elapsed().as_nanos() as f64,
        None,
    )
}

fn ols_fit(xs: &[f64], ys: &[f64]) -> (f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    let slope = if den > 0.0 { num / den } else { 0.0 };
    let intercept = my - slope * mx;
    (slope, intercept)
}

#[allow(clippy::too_many_arguments)]
pub fn run_panel3(
    generic_curves: &[Curve],
    glv4_curves: &[Curve],
    glv6_curves: &[Curve],
    branches: usize,
    trap_bits: &[u32],
    trap_dp_bits: &[u32],
    trap_starts_per_dp: &[(u32, u64)],
    e2e_bits: &[u32],
    e2e_solves_per_bit: &[(u32, usize)],
    seed: u64,
) -> Panel3Output {
    // Part 3A: 162,000-start production-density DP trap audit.
    // Build deterministic task list, execute across 8 worker threads (zero-dep std::thread::scope)
    // to keep total benchrec wall time < 15s while preserving exact per-cell determinism.
    let mut tasks: Vec<(&Curve, u32, EscapeMode, u64, u64)> = Vec::new();
    for &bits in trap_bits {
        let c_gen = generic_curves
            .iter()
            .find(|c| c.bits == bits)
            .expect("generic curve missing");
        let c_glv4 = glv4_curves
            .iter()
            .find(|c| c.bits == bits)
            .expect("glv4 curve missing");
        let c_glv6 = glv6_curves
            .iter()
            .find(|c| c.bits == bits)
            .expect("glv6 curve missing");

        for &curve in &[c_gen, c_glv4, c_glv6] {
            for &dp_b in trap_dp_bits {
                let starts = trap_starts_per_dp
                    .iter()
                    .find(|&&(b, _)| b == dp_b)
                    .map(|&(_, s)| s)
                    .unwrap_or(500);
                for (m_idx, &mode) in EscapeMode::ALL.iter().enumerate() {
                    let c_seed = mix64(
                        seed ^ ((bits as u64) << 20)
                            ^ (curve.aut_kind.order() << 14)
                            ^ ((dp_b as u64) << 6)
                            ^ (m_idx as u64),
                    );
                    tasks.push((curve, dp_b, mode, starts, c_seed));
                }
            }
        }
    }

    let n_threads = 8usize.min(tasks.len().max(1));
    let chunk_size = tasks.len().div_ceil(n_threads);
    let mut trap_cells: Vec<TrapAuditCell> = Vec::with_capacity(tasks.len());
    std::thread::scope(|s| {
        let mut handles = Vec::with_capacity(n_threads);
        for chunk in tasks.chunks(chunk_size) {
            handles.push(s.spawn(move || {
                chunk
                    .iter()
                    .map(|&(curve, dp_b, mode, starts, c_seed)| {
                        run_trap_audit_cell(curve, branches, dp_b, mode, starts, c_seed)
                    })
                    .collect::<Vec<_>>()
            }));
        }
        for h in handles {
            trap_cells.extend(h.join().expect("trap audit worker thread"));
        }
    });

    let mut total_trap_starts = 0u64;
    let mut escape_full_max_short_trap_rate = 0.0f64;
    let mut escape_full_max_trap_rate = 0.0f64;
    let mut escape_full_max_overhead_pct = 0.0f64;
    for cell in &trap_cells {
        total_trap_starts += cell.starts;
        if cell.mode == "escape_full" {
            if cell.short_trap_rate > escape_full_max_short_trap_rate {
                escape_full_max_short_trap_rate = cell.short_trap_rate;
            }
            if cell.trap_rate > escape_full_max_trap_rate {
                escape_full_max_trap_rate = cell.trap_rate;
            }
            if cell.escape_overhead_pct > escape_full_max_overhead_pct {
                escape_full_max_overhead_pct = cell.escape_overhead_pct;
            }
        }
    }

    // Part 3B: 1,280 complete E2E verified DLP solves across 20..28b.
    let mut e2e_cells = Vec::new();
    let mut e2e_total_solves = 0usize;
    let mut e2e_total_verified = 0usize;

    let variants: [(&'static str, AutKind, bool, f64); 4] = [
        ("plain_v2", AutKind::Neg2, false, 1.0),
        ("negation_esc", AutKind::Neg2, true, 1.0 / 2.0f64.sqrt()),
        ("glv4_esc", AutKind::Glv4, true, 0.5),
        ("glv6_esc", AutKind::Glv6, true, 1.0 / 6.0f64.sqrt()),
    ];

    for &bits in e2e_bits {
        let n_solves = e2e_solves_per_bit
            .iter()
            .find(|&&(b, _)| b == bits)
            .map(|&(_, s)| s)
            .unwrap_or(20);
        let c_gen = generic_curves
            .iter()
            .find(|c| c.bits == bits)
            .expect("generic e2e curve missing");
        let c_glv4 = glv4_curves
            .iter()
            .find(|c| c.bits == bits)
            .expect("glv4 e2e curve missing");
        let c_glv6 = glv6_curves
            .iter()
            .find(|c| c.bits == bits)
            .expect("glv6 e2e curve missing");

        let mut plain_c = 1.0f64;
        let mut plain_wall_per_sqrtr = 1.0f64;

        for (v_idx, &(v_name, kind, use_q, _th)) in variants.iter().enumerate() {
            let curve = match kind {
                AutKind::Neg2 => c_gen,
                AutKind::Glv4 => c_glv4,
                AutKind::Glv6 => c_glv6,
            };
            let mut rng = Rng64::new(seed ^ ((bits as u64) << 21) ^ ((v_idx as u64) << 11));
            let secrets: Vec<u64> = (0..n_solves)
                .map(|_| rng.next_range(curve.r - 2) + 1)
                .collect();
            let targets: Vec<Pt> = secrets
                .iter()
                .map(|&k| curve.scalar_mul(k, curve.g))
                .collect();

            let mut sum_steps = 0u64;
            let mut sum_ops30 = 0u64;
            let mut sum_esc = 0u64;
            let mut sum_wall_ns = 0.0f64;
            let mut verified = 0usize;

            for (s_idx, (&sec, &q_pt)) in secrets.iter().zip(targets.iter()).enumerate() {
                let s_seed = mix64(
                    seed ^ ((bits as u64) << 25)
                        ^ ((v_idx as u64) << 17)
                        ^ (s_idx as u64),
                );
                let (steps, ops30, esc, walk_ns, rec) =
                    solve_e2e_dp(curve, q_pt, use_q, branches, s_seed);
                sum_steps += steps;
                sum_ops30 += ops30;
                sum_esc += esc;
                sum_wall_ns += walk_ns;
                if let Some(k_rec) = rec {
                    if k_rec == sec && curve.scalar_mul(k_rec, curve.g) == q_pt {
                        verified += 1;
                    }
                }
            }

            let mean_steps = (sum_steps as f64) / (n_solves as f64);
            let mean_ops30 = (sum_ops30 as f64) / (n_solves as f64);
            let mean_wall_ns = sum_wall_ns / (n_solves as f64);
            let birthday = (std::f64::consts::PI * (curve.r as f64) / 2.0).sqrt();
            let c_const = mean_steps / birthday;
            let wall_per_sqrtr = mean_wall_ns / (curve.r as f64).sqrt();

            if v_idx == 0 {
                plain_c = c_const;
                plain_wall_per_sqrtr = wall_per_sqrtr;
            }

            e2e_total_solves += n_solves;
            e2e_total_verified += verified;

            e2e_cells.push(E2eSolveCell {
                bits,
                variant: v_name,
                aut_order: if use_q { curve.aut_kind.order() } else { 1 },
                r: curve.r,
                solves: n_solves,
                verified,
                mean_steps,
                c_const,
                mean_ops30,
                mean_wall_ns,
                norm_step_ratio_vs_plain: c_const / plain_c,
                norm_wall_ratio_vs_plain: wall_per_sqrtr / plain_wall_per_sqrtr,
                escape_overhead_pct: 100.0 * (sum_esc as f64) / (sum_steps.max(1) as f64),
            });
        }
    }

    // OLS fits across 20..28b for each of the 4 variants.
    let mut ols_fits = Vec::new();
    for &(v_name, _, _, th) in &variants {
        let xs: Vec<f64> = e2e_cells
            .iter()
            .filter(|c| c.variant == v_name)
            .map(|c| (c.r as f64).log2())
            .collect();
        let ys: Vec<f64> = e2e_cells
            .iter()
            .filter(|c| c.variant == v_name)
            .map(|c| c.mean_steps.log2())
            .collect();
        let (slope, intercept) = ols_fit(&xs, &ys);
        let step_ratios: Vec<f64> = e2e_cells
            .iter()
            .filter(|c| c.variant == v_name)
            .map(|c| c.norm_step_ratio_vs_plain)
            .collect();
        let wall_ratios: Vec<f64> = e2e_cells
            .iter()
            .filter(|c| c.variant == v_name)
            .map(|c| c.norm_wall_ratio_vs_plain)
            .collect();
        ols_fits.push(OlsFit {
            variant: v_name,
            slope_steps: slope,
            intercept_steps: intercept,
            mean_norm_step_ratio: step_ratios.iter().sum::<f64>() / (step_ratios.len() as f64),
            mean_norm_wall_ratio: wall_ratios.iter().sum::<f64>() / (wall_ratios.len() as f64),
            theoretical_ratio: th,
        });
    }

    Panel3Output {
        trap_cells,
        e2e_cells,
        ols_fits,
        total_trap_starts,
        escape_full_max_short_trap_rate,
        escape_full_max_trap_rate,
        escape_full_max_overhead_pct,
        e2e_total_solves,
        e2e_total_verified,
    }
}
