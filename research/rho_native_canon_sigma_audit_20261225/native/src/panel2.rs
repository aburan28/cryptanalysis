//! Panel 2: Toy-to-Medium Koblitz E2E DP-replayed ECDLP solves across `n in {23, 29, 37, 43}`
//! comparing all 6 Koblitz iteration functions (`LEAD-RHO-ecc2k130-iteration-function`).

use std::collections::HashMap;
use std::f64::consts::PI;
use std::time::Instant;

use crate::f2_131::mix_rot_inv_key;
use crate::f2_small::{mod_inv_u64, KoblitzSmall, PtSmall};
use crate::panel1::Panel1Report;
use crate::rng::SplitMix64;

const BATCH_W: usize = 64;

#[derive(Clone, Debug)]
pub struct RungSpec {
    pub n: usize,
    pub curve_a: u64,
    pub irred_poly: u64,
    pub normal_gen: u64,
    pub subgroup_order: u64,
    pub gen_x: u64,
    pub gen_y: u64,
    pub frob_eigenvalue: u64,
    pub solves_per_kernel: usize,
    pub dp_bits_quotient: u32,
    pub dp_bits_plain: u32,
}

#[derive(Clone, Copy, Debug)]
pub enum SmallKernel {
    PlainUnquotiented,
    DesignCPerStepCanon,
    BaileySigmaDpOnly,
    RotInvariantPolyKey,
    ClassSignedSigma,
    V3TableWalkDpOnly,
}

impl SmallKernel {
    pub const ALL: [SmallKernel; 6] = [
        SmallKernel::PlainUnquotiented,
        SmallKernel::DesignCPerStepCanon,
        SmallKernel::BaileySigmaDpOnly,
        SmallKernel::RotInvariantPolyKey,
        SmallKernel::ClassSignedSigma,
        SmallKernel::V3TableWalkDpOnly,
    ];

    pub fn name(self) -> &'static str {
        match self {
            SmallKernel::PlainUnquotiented => "plain_unquotiented_koblitz",
            SmallKernel::DesignCPerStepCanon => "design_c_perstep_canon",
            SmallKernel::BaileySigmaDpOnly => "bailey_sigma_dp_only",
            SmallKernel::RotInvariantPolyKey => "rot_invariant_poly_key",
            SmallKernel::ClassSignedSigma => "class_signed_sigma",
            SmallKernel::V3TableWalkDpOnly => "v3_table_walk_dp_only",
        }
    }

    pub fn is_quotiented(self) -> bool {
        !matches!(self, SmallKernel::PlainUnquotiented)
    }

    pub fn num_branches(self) -> usize {
        match self {
            SmallKernel::PlainUnquotiented => 32,
            SmallKernel::DesignCPerStepCanon => 32,
            SmallKernel::BaileySigmaDpOnly => 8,
            SmallKernel::RotInvariantPolyKey => 32,
            SmallKernel::ClassSignedSigma => 16,
            SmallKernel::V3TableWalkDpOnly => 8,
        }
    }
}

#[derive(Clone, Debug)]
pub struct KernelRungResult {
    pub kernel: &'static str,
    pub n: usize,
    pub subgroup_order: u64,
    pub solves_verified: usize,
    pub solves_total: usize,
    pub mean_steps: f64,
    pub median_steps: f64,
    pub ideal_floor_steps: f64,
    pub walk_constant_c: f64,
    pub speedup_vs_plain: f64,
    pub theoretical_sqrt_2n: f64,
    pub branch_entropy_norm: f64,
    pub num_branches: usize,
}

#[derive(Clone, Debug)]
pub struct ProjectedEcc2k130Rank {
    pub kernel: &'static str,
    pub ecc2k130_ns_per_step: f64,
    pub n43_walk_constant_c: f64,
    pub orbit_sqrt_factor: f64,
    pub projected_rel_ns_per_solve: f64,
    pub rank: usize,
}

#[derive(Clone, Debug)]
pub struct Panel2Report {
    pub rows: Vec<KernelRungResult>,
    pub projected_ecc2k130_ranking: Vec<ProjectedEcc2k130Rank>,
    pub total_solves_verified: usize,
    pub total_solves: usize,
    pub exact_solve_rate: f64,
    pub wall_ms: u64,
}

#[inline]
fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

#[inline]
fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a as u128 + b as u128;
    if s >= m as u128 {
        (s - m as u128) as u64
    } else {
        s as u64
    }
}

#[inline]
fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn neg_mod(a: u64, m: u64) -> u64 {
    if a == 0 {
        0
    } else {
        m - a
    }
}

fn solve_cell(
    curve: &KoblitzSmall,
    spec: &RungSpec,
    kind: SmallKernel,
    targets: &[(u64, PtSmall)],
    walk_seed: u64,
    table_seed: u64,
) -> KernelRungResult {
    let r = curve.order;
    let n = curve.f.n;
    let m_solves = targets.len();
    assert_eq!(m_solves, BATCH_W);

    let mut trng = SplitMix64::new(table_seed ^ (n as u64 * 0x9e37));
    let mut t_a = [0u64; 32];
    let mut t_b = [0u64; 32];
    for i in 0..32 {
        t_a[i] = 1 + trng.next_range(r - 1);
        t_b[i] = 1 + trng.next_range(r - 1);
    }

    let mut per_solve_tab32: Vec<[PtSmall; 32]> = Vec::new();
    let mut per_solve_v3_tab: Vec<Vec<[PtSmall; 8]>> = Vec::new();
    if matches!(
        kind,
        SmallKernel::PlainUnquotiented | SmallKernel::DesignCPerStepCanon
    ) {
        per_solve_tab32.reserve(m_solves);
        for &(_, q_pt) in targets {
            let mut arr = [PtSmall::INF; 32];
            for h in 0..32 {
                let p1 = curve.scalar_mul(curve.gen, t_a[h]);
                let p2 = curve.scalar_mul(q_pt, t_b[h]);
                arr[h] = curve.add(p1, p2);
            }
            per_solve_tab32.push(arr);
        }
    } else if matches!(kind, SmallKernel::V3TableWalkDpOnly) {
        per_solve_v3_tab.reserve(m_solves);
        for &(_, q_pt) in targets {
            let mut base8 = [PtSmall::INF; 8];
            for h in 0..8 {
                let p1 = curve.scalar_mul(curve.gen, t_a[h]);
                let p2 = curve.scalar_mul(q_pt, t_b[h]);
                base8[h] = curve.add(p1, p2);
            }
            let mut k_rows = vec![[PtSmall::INF; 8]; n];
            for h in 0..8 {
                let mut cur = base8[h];
                for row in &mut k_rows {
                    row[h] = cur;
                    cur = curve.frob_pt(cur, 1);
                }
            }
            per_solve_v3_tab.push(k_rows);
        }
    }

    let dp_bits = if kind.is_quotiented() {
        spec.dp_bits_quotient
    } else {
        spec.dp_bits_plain
    };
    let dp_mask = (1u64 << dp_bits) - 1;
    let max_trail_len = 24u64 * (1u64 << dp_bits);

    let mut wrng = SplitMix64::new(walk_seed ^ (n as u64 * 0x10007) ^ (kind as u64 * 0x55555));
    let mut cur_pt = [PtSmall::INF; BATCH_W];
    let mut cur_x_nb = [0u64; BATCH_W];
    let mut cur_a = [0u64; BATCH_W];
    let mut cur_b = [0u64; BATCH_W];
    let mut trail_len = [0u64; BATCH_W];
    let mut total_steps = [0u64; BATCH_W];
    let mut verified = [false; BATCH_W];
    let mut prev_tag = [(usize::MAX, usize::MAX, 2u8); BATCH_W];

    let mut dp_tables: Vec<HashMap<u64, (u64, u64)>> =
        (0..BATCH_W).map(|_| HashMap::with_capacity(256)).collect();
    let mut branch_hist = vec![0u64; kind.num_branches()];

    let reseed_lane = |i: usize,
                       wrng: &mut SplitMix64,
                       cur_pt: &mut [PtSmall; BATCH_W],
                       cur_x_nb: &mut [u64; BATCH_W],
                       cur_a: &mut [u64; BATCH_W],
                       cur_b: &mut [u64; BATCH_W],
                       trail_len: &mut [u64; BATCH_W],
                       prev_tag: &mut [(usize, usize, u8); BATCH_W]| {
        let a0 = 1 + wrng.next_range(r - 1);
        let b0 = 1 + wrng.next_range(r - 1);
        let p = curve.add(curve.scalar_mul(curve.gen, a0), curve.scalar_mul(targets[i].1, b0));
        cur_pt[i] = p;
        cur_x_nb[i] = if p.inf { 0 } else { curve.f.p2n(p.x) };
        cur_a[i] = a0;
        cur_b[i] = b0;
        trail_len[i] = 0;
        prev_tag[i] = (usize::MAX, usize::MAX, 2);
    };

    for i in 0..BATCH_W {
        reseed_lane(
            i,
            &mut wrng,
            &mut cur_pt,
            &mut cur_x_nb,
            &mut cur_a,
            &mut cur_b,
            &mut trail_len,
            &mut prev_tag,
        );
    }

    let mut active_lanes: Vec<usize> = (0..BATCH_W).collect();
    let mut addends = [PtSmall::INF; BATCH_W];
    let mut step_da = [0u64; BATCH_W];
    let mut step_db = [0u64; BATCH_W];
    let mut step_mult = [1u64; BATCH_W];
    let mut dx_buf = [0u64; BATCH_W];
    let mut prefix_buf = [0u64; BATCH_W];

    while !active_lanes.is_empty() {
        let alen = active_lanes.len();
        for (slot, &i) in active_lanes.iter().enumerate() {
            if cur_pt[i].inf {
                reseed_lane(
                    i,
                    &mut wrng,
                    &mut cur_pt,
                    &mut cur_x_nb,
                    &mut cur_a,
                    &mut cur_b,
                    &mut trail_len,
                    &mut prev_tag,
                );
            }
            let p = cur_pt[i];
            let x_nb = cur_x_nb[i];
            match kind {
                SmallKernel::PlainUnquotiented => {
                    let h = ((p.x ^ (p.x >> 11) ^ (p.x >> 23)) & 31) as usize;
                    branch_hist[h] += 1;
                    addends[i] = per_solve_tab32[i][h];
                    step_da[i] = t_a[h];
                    step_db[i] = t_b[h];
                }
                SmallKernel::DesignCPerStepCanon => {
                    let (cp, rot_j, neg_flip) = curve.canon_orbit(p);
                    let mut a = mul_mod(cur_a[i], curve.lam_pow[rot_j], r);
                    let mut b = mul_mod(cur_b[i], curve.lam_pow[rot_j], r);
                    if neg_flip {
                        a = neg_mod(a, r);
                        b = neg_mod(b, r);
                    }
                    cur_pt[i] = cp;
                    cur_a[i] = a;
                    cur_b[i] = b;
                    let mut h = ((cp.x ^ (cp.x >> 11) ^ (cp.x >> 23)) & 31) as usize;
                    let (ph, _, _) = prev_tag[i];
                    if neg_flip && rot_j == 0 && h == ph {
                        h = (h + 1) & 31;
                    }
                    prev_tag[i] = (h, rot_j, neg_flip as u8);
                    branch_hist[h] += 1;
                    addends[i] = per_solve_tab32[i][h];
                    step_da[i] = t_a[h];
                    step_db[i] = t_b[h];
                }
                SmallKernel::BaileySigmaDpOnly => {
                    let hw = x_nb.count_ones() as usize;
                    let br = (hw >> 1) & 7;
                    branch_hist[br] += 1;
                    let j = 3 + br;
                    addends[i] = curve.frob_pt(p, j);
                    step_mult[i] = add_mod(1, curve.lam_pow[j], r);
                }
                SmallKernel::RotInvariantPolyKey => {
                    let (hw, a1, a2, a3) = curve.f.autocorr_key(x_nb);
                    let h = (mix_rot_inv_key(hw, a1, a2, a3) & 31) as usize;
                    branch_hist[h] += 1;
                    let j = 1 + (h & 15);
                    let eps = (h >> 4) & 1;
                    let fp = curve.frob_pt(p, j);
                    if eps == 1 {
                        addends[i] = fp.neg();
                        step_mult[i] = sub_mod(1, curve.lam_pow[j], r);
                    } else {
                        addends[i] = fp;
                        step_mult[i] = add_mod(1, curve.lam_pow[j], r);
                    }
                }
                SmallKernel::ClassSignedSigma => {
                    // Non-degenerate lag-1 autocorrelation sign bit (since HW & 1 is constant Tr(x) on 2E).
                    let hw = x_nb.count_ones() as usize;
                    let a1 = (x_nb & curve.f.rotl(x_nb, 1)).count_ones() as usize;
                    let j_br = (hw >> 1) & 7;
                    let eps = a1 & 1;
                    let br = (eps << 3) | j_br;
                    branch_hist[br] += 1;
                    let j = 3 + j_br;
                    let fp = curve.frob_pt(p, j);
                    if eps == 1 {
                        addends[i] = fp.neg();
                        step_mult[i] = sub_mod(1, curve.lam_pow[j], r);
                    } else {
                        addends[i] = fp;
                        step_mult[i] = add_mod(1, curve.lam_pow[j], r);
                    }
                }
                SmallKernel::V3TableWalkDpOnly => {
                    let (k, pivot, hw) = curve.f.v3_phase_and_pivot(x_nb);
                    let mut h = ((hw >> 1) & 7) as usize;
                    let eps = curve.f.p2n_single_bit(p.y, pivot);
                    let (ph, pk, pe) = prev_tag[i];
                    if h == ph && k == pk && eps != pe {
                        h = (h + 1) & 7;
                    }
                    prev_tag[i] = (h, k, eps);
                    branch_hist[h] += 1;
                    let base = per_solve_v3_tab[i][k][h];
                    let lk = curve.lam_pow[k];
                    let da = mul_mod(t_a[h], lk, r);
                    let db = mul_mod(t_b[h], lk, r);
                    if eps == 1 {
                        addends[i] = base.neg();
                        step_da[i] = neg_mod(da, r);
                        step_db[i] = neg_mod(db, r);
                    } else {
                        addends[i] = base;
                        step_da[i] = da;
                        step_db[i] = db;
                    }
                }
            }
            dx_buf[slot] = if cur_pt[i].x == addends[i].x {
                0
            } else {
                cur_pt[i].x ^ addends[i].x
            };
        }

        // Compact Montgomery simultaneous inversion only over active lanes!
        curve
            .f
            .batch_inv_slice(&mut dx_buf[..alen], &mut prefix_buf[..alen]);

        let mut write_idx = 0usize;
        for slot in 0..alen {
            let i = active_lanes[slot];
            let p = cur_pt[i];
            let q = addends[i];
            let inv = dx_buf[slot];
            let next_pt = if inv != 0 {
                let lam = curve.f.mul(p.y ^ q.y, inv);
                let x3 = curve.f.sqr(lam) ^ lam ^ p.x ^ q.x ^ curve.a;
                let y3 = curve.f.mul(lam, p.x ^ x3) ^ x3 ^ p.y;
                PtSmall::new(x3, y3)
            } else {
                curve.add(p, q)
            };
            cur_pt[i] = next_pt;
            match kind {
                SmallKernel::PlainUnquotiented
                | SmallKernel::DesignCPerStepCanon
                | SmallKernel::V3TableWalkDpOnly => {
                    cur_a[i] = add_mod(cur_a[i], step_da[i], r);
                    cur_b[i] = add_mod(cur_b[i], step_db[i], r);
                }
                SmallKernel::BaileySigmaDpOnly
                | SmallKernel::RotInvariantPolyKey
                | SmallKernel::ClassSignedSigma => {
                    cur_a[i] = mul_mod(cur_a[i], step_mult[i], r);
                    cur_b[i] = mul_mod(cur_b[i], step_mult[i], r);
                }
            }
            total_steps[i] += 1;
            trail_len[i] += 1;

            if next_pt.inf {
                reseed_lane(
                    i,
                    &mut wrng,
                    &mut cur_pt,
                    &mut cur_x_nb,
                    &mut cur_a,
                    &mut cur_b,
                    &mut trail_len,
                    &mut prev_tag,
                );
                active_lanes[write_idx] = i;
                write_idx += 1;
                continue;
            }

            let x_nb = if kind.is_quotiented() {
                let v = curve.f.p2n(next_pt.x);
                cur_x_nb[i] = v;
                v
            } else {
                0
            };

            let is_dp = if kind.is_quotiented() {
                let (hw, a1, a2, a3) = curve.f.autocorr_key(x_nb);
                (mix_rot_inv_key(hw, a1, a2, a3) & dp_mask) == 0
            } else {
                let mut z = next_pt.x;
                z = (z ^ (z >> 17)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
                ((z ^ (z >> 29)) & dp_mask) == 0
            };

            let mut done = false;
            if is_dp {
                let (dp_key, ca, cb) = if kind.is_quotiented() {
                    let (cp, rot_j, neg_flip) = curve.canon_orbit(next_pt);
                    let mut a = mul_mod(cur_a[i], curve.lam_pow[rot_j], r);
                    let mut b = mul_mod(cur_b[i], curve.lam_pow[rot_j], r);
                    if neg_flip {
                        a = neg_mod(a, r);
                        b = neg_mod(b, r);
                    }
                    (cp.x, a, b)
                } else {
                    (next_pt.x ^ (next_pt.y << 48), cur_a[i], cur_b[i])
                };

                if let Some(&(a1, b1)) = dp_tables[i].get(&dp_key) {
                    let db = sub_mod(b1, cb, r);
                    if db != 0 {
                        if let Some(inv_db) = mod_inv_u64(db, r) {
                            let da = sub_mod(ca, a1, r);
                            let k_rec = mul_mod(da, inv_db, r);
                            if curve.scalar_mul(curve.gen, k_rec) == targets[i].1
                                && k_rec == targets[i].0
                            {
                                verified[i] = true;
                                done = true;
                            }
                        }
                    }
                } else {
                    dp_tables[i].insert(dp_key, (ca, cb));
                }
                if !done {
                    reseed_lane(
                        i,
                        &mut wrng,
                        &mut cur_pt,
                        &mut cur_x_nb,
                        &mut cur_a,
                        &mut cur_b,
                        &mut trail_len,
                        &mut prev_tag,
                    );
                }
            } else if trail_len[i] >= max_trail_len {
                reseed_lane(
                    i,
                    &mut wrng,
                    &mut cur_pt,
                    &mut cur_x_nb,
                    &mut cur_a,
                    &mut cur_b,
                    &mut trail_len,
                    &mut prev_tag,
                );
            }

            if !done {
                active_lanes[write_idx] = i;
                write_idx += 1;
            }
        }
        active_lanes.truncate(write_idx);
    }

    let solves_verified = verified.iter().filter(|&&v| v).count();
    let mut step_vec: Vec<f64> = total_steps.iter().map(|&s| s as f64).collect();
    let mean_steps = step_vec.iter().sum::<f64>() / m_solves as f64;
    step_vec.sort_by(|a, b| a.total_cmp(b));
    let median_steps = 0.5 * (step_vec[m_solves / 2 - 1] + step_vec[m_solves / 2]);

    let ideal_floor_steps = if kind.is_quotiented() {
        (PI * r as f64 / (4.0 * n as f64)).sqrt()
    } else {
        (PI * r as f64 / 2.0).sqrt()
    };
    let walk_constant_c = mean_steps / ideal_floor_steps;

    let hist_total: f64 = branch_hist.iter().sum::<u64>() as f64;
    let mut h_shannon = 0.0;
    for &c in &branch_hist {
        if c > 0 {
            let p = c as f64 / hist_total;
            h_shannon -= p * p.log2();
        }
    }
    let branch_entropy_norm = h_shannon / (kind.num_branches() as f64).log2();

    KernelRungResult {
        kernel: kind.name(),
        n,
        subgroup_order: r,
        solves_verified,
        solves_total: m_solves,
        mean_steps,
        median_steps,
        ideal_floor_steps,
        walk_constant_c,
        speedup_vs_plain: 1.0,
        theoretical_sqrt_2n: (2.0 * n as f64).sqrt(),
        branch_entropy_norm,
        num_branches: kind.num_branches(),
    }
}

pub fn run_panel2(
    rungs: &[RungSpec],
    target_scalar_seed: u64,
    walk_start_seed: u64,
    table_seed: u64,
    p1: &Panel1Report,
) -> Panel2Report {
    let t0 = Instant::now();
    let mut rows = Vec::new();
    let mut total_verified = 0usize;
    let mut total_solves = 0usize;

    let mut trng = SplitMix64::new(target_scalar_seed);
    let mut n43_walk_c: HashMap<&'static str, f64> = HashMap::new();

    for spec in rungs {
        let curve = KoblitzSmall::new(
            spec.n,
            spec.curve_a,
            spec.irred_poly,
            spec.normal_gen,
            spec.subgroup_order,
            spec.gen_x,
            spec.gen_y,
            spec.frob_eigenvalue,
        );
        let mut targets = Vec::with_capacity(spec.solves_per_kernel);
        for _ in 0..spec.solves_per_kernel {
            let k = 1 + trng.next_range(spec.subgroup_order - 1);
            let q = curve.scalar_mul(curve.gen, k);
            targets.push((k, q));
        }

        let mut plain_mean = 0.0;
        let rung_start_idx = rows.len();
        for &kind in &SmallKernel::ALL {
            let res = solve_cell(&curve, spec, kind, &targets, walk_start_seed, table_seed);
            if matches!(kind, SmallKernel::PlainUnquotiented) {
                plain_mean = res.mean_steps;
            }
            total_verified += res.solves_verified;
            total_solves += res.solves_total;
            rows.push(res);
        }
        for row in &mut rows[rung_start_idx..] {
            row.speedup_vs_plain = plain_mean / row.mean_steps;
            if spec.n == 43 {
                n43_walk_c.insert(row.kernel, row.walk_constant_c);
            }
        }
    }

    let mut ranking: Vec<ProjectedEcc2k130Rank> = p1
        .kernels
        .iter()
        .map(|krow| {
            let c43 = *n43_walk_c.get(krow.name).unwrap_or(&1.0);
            let orbit_sqrt = if krow.name == "plain_unquotiented_koblitz" {
                1.0
            } else {
                262.0f64.sqrt()
            };
            let rel_cost = krow.ns_per_step * c43 / orbit_sqrt;
            ProjectedEcc2k130Rank {
                kernel: krow.name,
                ecc2k130_ns_per_step: krow.ns_per_step,
                n43_walk_constant_c: c43,
                orbit_sqrt_factor: orbit_sqrt,
                projected_rel_ns_per_solve: rel_cost,
                rank: 0,
            }
        })
        .collect();
    ranking.sort_by(|a, b| {
        a.projected_rel_ns_per_solve
            .total_cmp(&b.projected_rel_ns_per_solve)
    });
    for (idx, r) in ranking.iter_mut().enumerate() {
        r.rank = idx + 1;
    }

    Panel2Report {
        rows,
        projected_ecc2k130_ranking: ranking,
        total_solves_verified: total_verified,
        total_solves,
        exact_solve_rate: total_verified as f64 / total_solves as f64,
        wall_ms: t0.elapsed().as_millis() as u64,
    }
}
