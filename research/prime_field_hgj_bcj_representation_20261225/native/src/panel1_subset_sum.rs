#![forbid(unsafe_code)]

use crate::prng::SplitMix64;
use crate::stats::{ols_log2, OlsFit};
use std::time::Instant;

#[derive(Clone, Debug)]
pub struct SubsetSumInstance {
    pub b: u32,
    pub weights: Vec<u64>,
    pub target: u64,
}

#[derive(Clone, Debug)]
pub struct SolverRun {
    pub verified: bool,
    pub ops: u64,
    pub trials: u32,
    pub wall_us: f64,
}

#[derive(Clone, Debug)]
pub struct BitSummary {
    pub b: u32,
    pub instances: usize,
    pub mitm_verified: usize,
    pub hgj_verified: usize,
    pub bcj_verified: usize,
    pub mitm_mean_ops: f64,
    pub hgj_mean_ops: f64,
    pub bcj_mean_ops: f64,
    pub mitm_mean_us: f64,
    pub hgj_mean_us: f64,
    pub bcj_mean_us: f64,
    pub hgj_mean_trials: f64,
    pub bcj_mean_trials: f64,
    pub ratio_mitm_over_hgj: f64,
    pub ratio_mitm_over_bcj: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Report {
    pub by_bit: Vec<BitSummary>,
    pub mitm_ols: OlsFit,
    pub hgj_ols: OlsFit,
    pub bcj_ols: OlsFit,
    pub total_instances: usize,
    pub total_mitm_verified: usize,
    pub total_hgj_verified: usize,
    pub total_bcj_verified: usize,
}

pub fn generate_instance(b: u32, rng: &mut SplitMix64) -> SubsetSumInstance {
    assert!(b.is_multiple_of(4) && (16..=28).contains(&b));
    let mask = (1u64 << b) - 1;
    let mut weights = Vec::with_capacity(b as usize);
    for _ in 0..b {
        weights.push(rng.next_u64() & mask);
    }
    let mut idx: Vec<usize> = (0..b as usize).collect();
    rng.shuffle(&mut idx);
    let mut target = 0u64;
    for &pos in idx.iter().take((b / 2) as usize) {
        target = target.wrapping_add(weights[pos]) & mask;
    }
    SubsetSumInstance { b, weights, target }
}

pub fn verify_solution(inst: &SubsetSumInstance, sol_mask: u32) -> bool {
    if sol_mask.count_ones() != inst.b / 2 {
        return false;
    }
    let mod_mask = (1u64 << inst.b) - 1;
    let mut sum = 0u64;
    for i in 0..inst.b as usize {
        if (sol_mask >> i) & 1 == 1 {
            sum = sum.wrapping_add(inst.weights[i]) & mod_mask;
        }
    }
    sum == inst.target
}

type PosEntry = (u64, u32);
type SignedEntry = (u64, u32, u32);
type PosBucketTable = Vec<Vec<PosEntry>>;

/// Plain O(2^{0.50 b}) Meet-in-the-Middle solver over Z / 2^b Z.
/// Counts 1 op per left subset built & inserted + 1 op per right subset built & probed.
pub fn solve_mitm(inst: &SubsetSumInstance) -> SolverRun {
    let t0 = Instant::now();
    let b = inst.b as usize;
    let half = b / 2;
    let mod_mask = (1u64 << b) - 1;
    let left_n = 1usize << half;

    let cap = (left_n * 2).next_power_of_two();
    let cap_mask = cap - 1;
    let mut table_key = vec![u64::MAX; cap];
    let mut table_val = vec![0u32; cap];
    let mut ops = 0u64;

    for mask_l in 0..left_n {
        let mut s = 0u64;
        for i in 0..half {
            if (mask_l >> i) & 1 == 1 {
                s = s.wrapping_add(inst.weights[i]) & mod_mask;
            }
        }
        let mut slot =
            ((s.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> (64 - cap.trailing_zeros())) as usize;
        while table_key[slot] != u64::MAX {
            slot = (slot + 1) & cap_mask;
        }
        table_key[slot] = s;
        table_val[slot] = mask_l as u32;
        ops += 1;
    }

    let mut found = None;
    for mask_r in 0..left_n {
        let mut s = 0u64;
        for i in 0..half {
            if (mask_r >> i) & 1 == 1 {
                s = s.wrapping_add(inst.weights[half + i]) & mod_mask;
            }
        }
        ops += 1;
        let need = inst.target.wrapping_sub(s) & mod_mask;
        let mut slot =
            ((need.wrapping_mul(0x9e37_79b9_7f4a_7c15)) >> (64 - cap.trailing_zeros())) as usize;
        while table_key[slot] != u64::MAX {
            if table_key[slot] == need {
                let full_mask = table_val[slot] | ((mask_r as u32) << half);
                if verify_solution(inst, full_mask) {
                    found = Some(full_mask);
                    break;
                }
            }
            slot = (slot + 1) & cap_mask;
        }
        if found.is_some() {
            break;
        }
    }

    SolverRun {
        verified: found.is_some(),
        ops,
        trials: 1,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

struct EnumCtx<'a> {
    indices: &'a [usize],
    weights: &'a [u64],
    mod_mask: u64,
    out: Vec<(u64, u32)>,
}

impl<'a> EnumCtx<'a> {
    fn rec(&mut self, start: usize, rem: usize, cur_sum: u64, cur_mask: u32) {
        if rem == 0 {
            self.out.push((cur_sum, cur_mask));
            return;
        }
        let n = self.indices.len();
        if start + rem > n {
            return;
        }
        for i in start..=(n - rem) {
            let orig = self.indices[i];
            self.rec(
                i + 1,
                rem - 1,
                cur_sum.wrapping_add(self.weights[orig]) & self.mod_mask,
                cur_mask | (1u32 << orig),
            );
        }
    }
}

fn enum_weight_pos(
    indices: &[usize],
    weights: &[u64],
    w: usize,
    mod_mask: u64,
    ops: &mut u64,
) -> Vec<(u64, u32)> {
    let mut ctx = EnumCtx {
        indices,
        weights,
        mod_mask,
        out: Vec::new(),
    };
    if w <= indices.len() {
        ctx.rec(0, w, 0, 0);
    }
    *ops += ctx.out.len() as u64;
    ctx.out
}

fn bucket_pos_mod(list: &[(u64, u32)], m: u32) -> Vec<Vec<(u64, u32)>> {
    let n_bkt = 1usize << m;
    let rmask = (n_bkt as u64) - 1;
    let mut buckets: Vec<Vec<(u64, u32)>> = vec![Vec::new(); n_bkt];
    for &item in list {
        buckets[(item.0 & rmask) as usize].push(item);
    }
    buckets
}

fn join_bucketed_pos(
    left_buckets: &[Vec<(u64, u32)>],
    right: &[(u64, u32)],
    m: u32,
    target_mod: u64,
    mod_mask: u64,
    out: &mut Vec<(u64, u32)>,
    ops: &mut u64,
) {
    let rmask = (1u64 << m) - 1;
    for &(sr, mr) in right {
        let need = target_mod.wrapping_sub(sr) & rmask;
        for &(sl, ml) in &left_buckets[need as usize] {
            *ops += 1;
            if (ml & mr) == 0 {
                out.push((sl.wrapping_add(sr) & mod_mask, ml | mr));
            }
        }
    }
}

/// 2-Level Howgrave-Graham-Joux (`HGJ`, Eurocrypt 2010, `{0, 1}`) representation solver mod `2^b`.
/// Splits weight `b/2 -> b/4 + b/4` across central half-weight splits `w_L in {w_lo..=w_hi}`
/// (covering ~75-95% of random instances on permutation 1 without requiring exact k_L = b/4!)
/// and projects intermediate lists modulo `2^m` (`M ~ R = C(b/2, b/4)`).
pub fn solve_hgj_01(
    inst: &SubsetSumInstance,
    rng: &mut SplitMix64,
    max_trials: u32,
) -> SolverRun {
    let t0 = Instant::now();
    let b = inst.b;
    let half = (b / 2) as usize;
    let quarter = (b / 4) as usize;
    let mod_mask = (1u64 << b) - 1;

    // Central half-weight window w_L in w_lo..=w_hi and projection bits m (2^m ~ R = C(b/2, b/4)).
    let (w_lo, w_hi, m): (usize, usize, u32) = match b {
        16 => (1, 3, 5),  // R = 70,   M = 32
        20 => (2, 3, 7),  // R = 252,  M = 128
        24 => (2, 4, 9),  // R = 924,  M = 512
        28 => (3, 4, 11), // R = 3432, M = 2048
        _ => panic!("unsupported bit-length {b} for HGJ"),
    };
    let m_mask = (1u64 << m) - 1;
    let mut ops = 0u64;
    let mut perm: Vec<usize> = (0..b as usize).collect();

    for trial in 1..=max_trials {
        if trial > 1 {
            rng.shuffle(&mut perm);
        }
        let left_idx = &perm[..half];
        let right_idx = &perm[half..];

        // Build base lists once per permutation for weights w_lo..=w_hi on both halves.
        let mut bl_bkts: Vec<(usize, PosBucketTable)> = Vec::new();
        let mut br_lists: Vec<(usize, Vec<PosEntry>)> = Vec::new();
        for w in w_lo..=w_hi {
            let bl = enum_weight_pos(left_idx, &inst.weights, w, mod_mask, &mut ops);
            bl_bkts.push((w, bucket_pos_mod(&bl, m)));
            let br = enum_weight_pos(right_idx, &inst.weights, w, mod_mask, &mut ops);
            br_lists.push((w, br));
        }

        // Try up to 3 independent projection residues c mod 2^m reusing the bucketed base lists.
        for _c_try in 0..3 {
            let c = rng.next_u64() & m_mask;
            let c_comp = inst.target.wrapping_sub(c) & m_mask;

            let mut l1 = Vec::new();
            let mut l2 = Vec::new();
            for (wl, bkt_l) in &bl_bkts {
                let wr = quarter - wl;
                if let Some((_, br)) = br_lists.iter().find(|(w, _)| *w == wr) {
                    join_bucketed_pos(bkt_l, br, m, c, mod_mask, &mut l1, &mut ops);
                    join_bucketed_pos(bkt_l, br, m, c_comp, mod_mask, &mut l2, &mut ops);
                }
            }
            if l1.is_empty() || l2.is_empty() {
                continue;
            }

            let cap = (l1.len() * 2 + 8).next_power_of_two();
            let cap_mask = cap - 1;
            let mut h_key = vec![u64::MAX; cap];
            let mut h_val = vec![0u32; cap];
            for &(s, msk) in &l1 {
                let mut slot = ((s.wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    >> (64 - cap.trailing_zeros())) as usize;
                while h_key[slot] != u64::MAX {
                    slot = (slot + 1) & cap_mask;
                }
                h_key[slot] = s;
                h_val[slot] = msk;
                ops += 1;
            }
            for &(s2, msk2) in &l2 {
                ops += 1;
                let need = inst.target.wrapping_sub(s2) & mod_mask;
                let mut slot = ((need.wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    >> (64 - cap.trailing_zeros())) as usize;
                while h_key[slot] != u64::MAX {
                    if h_key[slot] == need {
                        let msk1 = h_val[slot];
                        if (msk1 & msk2) == 0 {
                            let full = msk1 | msk2;
                            if verify_solution(inst, full) {
                                return SolverRun {
                                    verified: true,
                                    ops,
                                    trials: trial,
                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                };
                            }
                        }
                    }
                    slot = (slot + 1) & cap_mask;
                }
            }
        }
    }

    SolverRun {
        verified: false,
        ops,
        trials: max_trials,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

/// 2-Level Becker-Coron-Joux (`BCJ`, Eurocrypt 2011, `{-1, 0, +1}`) signed-digit solver mod `2^b`.
/// Extends 2-level HGJ (`b/2 -> b/4 + b/4`) with signed `{-1, 0, +1}` canceling `(+1, -1)`
/// overlap digits on candidate coordinates in `I_L`, multiplying the representation count and
/// enabling a strictly larger intermediate projection modulus `2^{m_bcj} > 2^{m_hgj}`.
pub fn solve_bcj_signed(
    inst: &SubsetSumInstance,
    rng: &mut SplitMix64,
    max_trials: u32,
) -> SolverRun {
    let t0 = Instant::now();
    let b = inst.b;
    let half = (b / 2) as usize;
    let quarter = (b / 4) as usize;
    let mod_mask = (1u64 << b) - 1;

    // Strictly larger projection modulus m_bcj > m_hgj enabled by signed (+1, -1) overlaps:
    //   b=16: m_hgj=5  -> m_bcj=6  (M=64)
    //   b=20: m_hgj=7  -> m_bcj=8  (M=256)
    //   b=24: m_hgj=9  -> m_bcj=10 (M=1024)
    //   b=28: m_hgj=11 -> m_bcj=12 (M=4096)
    let (w_lo, w_hi, m): (usize, usize, u32) = match b {
        16 => (1, 3, 6),
        20 => (2, 3, 8),
        24 => (2, 4, 10),
        28 => (3, 4, 12),
        _ => panic!("unsupported bit-length {b} for BCJ"),
    };
    let m_mask = (1u64 << m) - 1;
    let mut ops = 0u64;
    let mut perm: Vec<usize> = (0..b as usize).collect();

    for trial in 1..=max_trials {
        if trial > 1 {
            rng.shuffle(&mut perm);
        }
        let left_idx = &perm[..half];
        let right_idx = &perm[half..];
        // Pick 3 candidate overlap coordinates in I_L (87.5% chance >= 1 is a zero bit of x*,
        // giving ~1.5x..3x extra signed (+1, -1) overlap representations over pure {0, 1} HGJ
        // and enabling a strictly larger projection modulus m_bcj = m_hgj + 1).
        let cand_overlap = &left_idx[..3];

        let mut bl_bkts: Vec<(usize, PosBucketTable)> = Vec::new();
        let mut br_lists: Vec<(usize, Vec<PosEntry>)> = Vec::new();
        for w in w_lo..=w_hi {
            let bl = enum_weight_pos(left_idx, &inst.weights, w, mod_mask, &mut ops);
            bl_bkts.push((w, bucket_pos_mod(&bl, m)));
            let br = enum_weight_pos(right_idx, &inst.weights, w, mod_mask, &mut ops);
            br_lists.push((w, br));
        }

        for _c_try in 0..3 {
            let c = rng.next_u64() & m_mask;
            let c_comp = inst.target.wrapping_sub(c) & m_mask;

            // x^(1) = x_pos1 + e_j (pure +1 with extra +1 at j in cand_overlap)
            // x^(2) = x_pos2 - e_j (signed {-1, 0, +1} with -1 at j in cand_overlap)
            let mut x1: Vec<SignedEntry> = Vec::new();
            let mut x2: Vec<SignedEntry> = Vec::new();

            for &(wl, ref bkt_l) in &bl_bkts {
                let wr = quarter - wl;
                let Some((_, br)) = br_lists.iter().find(|(w, _)| *w == wr) else {
                    continue;
                };
                for &(sr, mr) in br {
                    for &j in cand_overlap {
                        let bit_j = 1u32 << j;
                        let wj = inst.weights[j];

                        // x^(1): need sl + sr + wj == c (mod 2^m) => sl == c - sr - wj (mod 2^m)
                        let need1 = c.wrapping_sub(sr).wrapping_sub(wj) & m_mask;
                        for &(sl, ml) in &bkt_l[need1 as usize] {
                            ops += 1;
                            if (ml & bit_j) == 0 && (ml & mr) == 0 {
                                x1.push((
                                    sl.wrapping_add(sr).wrapping_add(wj) & mod_mask,
                                    ml | mr | bit_j,
                                    0u32,
                                ));
                            }
                        }

                        // x^(2): need sl + sr - wj == c_comp (mod 2^m) => sl == c_comp - sr + wj (mod 2^m)
                        let need2 = c_comp.wrapping_sub(sr).wrapping_add(wj) & m_mask;
                        for &(sl, ml) in &bkt_l[need2 as usize] {
                            ops += 1;
                            if (ml & bit_j) == 0 && (ml & mr) == 0 {
                                x2.push((
                                    sl.wrapping_add(sr).wrapping_sub(wj) & mod_mask,
                                    ml | mr,
                                    bit_j,
                                ));
                            }
                        }
                    }
                }
            }
            if x1.is_empty() || x2.is_empty() {
                continue;
            }

            // Final merge mod 2^b with exact bitwise {-1, 0, +1} cancellation check:
            let cap = (x1.len() * 2 + 8).next_power_of_two();
            let cap_mask = cap - 1;
            let mut h_key = vec![u64::MAX; cap];
            let mut h_pos = vec![0u32; cap];
            let mut h_neg = vec![0u32; cap];
            for &(s, p1, n1) in &x1 {
                let mut slot = ((s.wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    >> (64 - cap.trailing_zeros())) as usize;
                while h_key[slot] != u64::MAX {
                    slot = (slot + 1) & cap_mask;
                }
                h_key[slot] = s;
                h_pos[slot] = p1;
                h_neg[slot] = n1;
                ops += 1;
            }
            for &(s2, p2, n2) in &x2 {
                ops += 1;
                let need = inst.target.wrapping_sub(s2) & mod_mask;
                let mut slot = ((need.wrapping_mul(0x9e37_79b9_7f4a_7c15))
                    >> (64 - cap.trailing_zeros())) as usize;
                while h_key[slot] != u64::MAX {
                    if h_key[slot] == need {
                        let p1 = h_pos[slot];
                        let n1 = h_neg[slot];
                        if (p1 & p2) == 0
                            && (n1 & n2) == 0
                            && (n1 & p2) == n1
                            && (n2 & p1) == n2
                            && n2 != 0
                        {
                            let full = (p1 | p2) & !(n1 | n2);
                            if verify_solution(inst, full) {
                                return SolverRun {
                                    verified: true,
                                    ops,
                                    trials: trial,
                                    wall_us: t0.elapsed().as_secs_f64() * 1e6,
                                };
                            }
                        }
                    }
                    slot = (slot + 1) & cap_mask;
                }
            }
        }
    }

    SolverRun {
        verified: false,
        ops,
        trials: max_trials,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
    }
}

pub fn run_panel1(
    seed_inst: u64,
    seed_hgj: u64,
    seed_bcj: u64,
    instances_per_bit: usize,
    max_trials: u32,
) -> Panel1Report {
    let mut rng_inst = SplitMix64::new(seed_inst);
    let mut rng_hgj = SplitMix64::new(seed_hgj);
    let mut rng_bcj = SplitMix64::new(seed_bcj);

    let bit_lengths = [16u32, 20, 24, 28];
    let mut by_bit = Vec::new();
    let mut xs = Vec::new();
    let mut mitm_ys = Vec::new();
    let mut hgj_ys = Vec::new();
    let mut bcj_ys = Vec::new();

    let mut total_instances = 0usize;
    let mut total_mitm_verified = 0usize;
    let mut total_hgj_verified = 0usize;
    let mut total_bcj_verified = 0usize;

    for &b in &bit_lengths {
        let mut mitm_ver = 0usize;
        let mut hgj_ver = 0usize;
        let mut bcj_ver = 0usize;
        let mut mitm_ops_sum = 0.0;
        let mut hgj_ops_sum = 0.0;
        let mut bcj_ops_sum = 0.0;
        let mut mitm_us_sum = 0.0;
        let mut hgj_us_sum = 0.0;
        let mut bcj_us_sum = 0.0;
        let mut hgj_trials_sum = 0.0;
        let mut bcj_trials_sum = 0.0;

        for _ in 0..instances_per_bit {
            let inst = generate_instance(b, &mut rng_inst);
            let r_mitm = solve_mitm(&inst);
            let r_hgj = solve_hgj_01(&inst, &mut rng_hgj, max_trials);
            let r_bcj = solve_bcj_signed(&inst, &mut rng_bcj, max_trials);

            if r_mitm.verified {
                mitm_ver += 1;
            }
            if r_hgj.verified {
                hgj_ver += 1;
            }
            if r_bcj.verified {
                bcj_ver += 1;
            }
            mitm_ops_sum += r_mitm.ops as f64;
            hgj_ops_sum += r_hgj.ops as f64;
            bcj_ops_sum += r_bcj.ops as f64;
            mitm_us_sum += r_mitm.wall_us;
            hgj_us_sum += r_hgj.wall_us;
            bcj_us_sum += r_bcj.wall_us;
            hgj_trials_sum += r_hgj.trials as f64;
            bcj_trials_sum += r_bcj.trials as f64;
        }

        let nf = instances_per_bit as f64;
        let mitm_mean_ops = mitm_ops_sum / nf;
        let hgj_mean_ops = hgj_ops_sum / nf;
        let bcj_mean_ops = bcj_ops_sum / nf;

        xs.push(b as f64);
        mitm_ys.push(mitm_mean_ops.log2());
        hgj_ys.push(hgj_mean_ops.log2());
        bcj_ys.push(bcj_mean_ops.log2());

        total_instances += instances_per_bit;
        total_mitm_verified += mitm_ver;
        total_hgj_verified += hgj_ver;
        total_bcj_verified += bcj_ver;

        by_bit.push(BitSummary {
            b,
            instances: instances_per_bit,
            mitm_verified: mitm_ver,
            hgj_verified: hgj_ver,
            bcj_verified: bcj_ver,
            mitm_mean_ops,
            hgj_mean_ops,
            bcj_mean_ops,
            mitm_mean_us: mitm_us_sum / nf,
            hgj_mean_us: hgj_us_sum / nf,
            bcj_mean_us: bcj_us_sum / nf,
            hgj_mean_trials: hgj_trials_sum / nf,
            bcj_mean_trials: bcj_trials_sum / nf,
            ratio_mitm_over_hgj: mitm_mean_ops / hgj_mean_ops,
            ratio_mitm_over_bcj: mitm_mean_ops / bcj_mean_ops,
        });
    }

    Panel1Report {
        by_bit,
        mitm_ols: ols_log2(&xs, &mitm_ys),
        hgj_ols: ols_log2(&xs, &hgj_ys),
        bcj_ols: ols_log2(&xs, &bcj_ys),
        total_instances,
        total_mitm_verified,
        total_hgj_verified,
        total_bcj_verified,
    }
}
