#![forbid(unsafe_code)]

//! Smooth hyperelliptic curves y^2 + h(x) y = f(x) over F_2 (deg h <= g+1, deg f <= 2g+2):
//! - Exact gcd smoothness over F_2_bar (finite places + infinity)
//! - Ultra-fast bit-packed exhaustive enumeration for g = 4..7
//! - High-throughput exact early-exit screener & full un-pruned L_C(T) builder for g = 10..14

use crate::gf2k::{pdeg, pderiv, pgcd, pmul, preverse, Field2k, FieldTower, SplitMix64};
use crate::weil::{lpoly_from_counts, poly_divides};

/// Exact smoothness criterion over F_2_bar for y^2 + h(x) y = f(x) of genus g.
#[inline]
pub fn is_smooth_hyper(h: u64, f: u64, g: usize) -> bool {
    if h == 0 {
        return false;
    }
    let hp = pderiv(h);
    let fp = pderiv(f);
    let c = pmul(fp, fp) ^ pmul(pmul(hp, hp), f);
    if pgcd(h, c) != 1 {
        return false;
    }
    let hr = preverse(h, g + 1);
    if (hr & 1) != 0 {
        return true;
    }
    let fr = preverse(f, 2 * g + 2);
    let hrp = pderiv(hr);
    let frp = pderiv(fr);
    let cr = pmul(frp, frp) ^ pmul(pmul(hrp, hrp), fr);
    (cr & 1) == 1
}

/// Bit positions spanning a complement of V_h = {e^2 + h*e : deg e <= g+1} in deg <= 2g+2.
pub fn complement_reps(h: u64, g: usize) -> Vec<usize> {
    let nf = 2 * g + 3;
    let mut piv_pos: Vec<usize> = Vec::with_capacity(g + 2);
    let mut piv_row: Vec<u64> = Vec::with_capacity(g + 2);

    for i in 0..=(g + 1) {
        let mut r = (1u64 << (2 * i)) ^ (h << i);
        // Reduce against existing pivots
        for k in 0..piv_pos.len() {
            if ((r >> piv_pos[k]) & 1) != 0 {
                r ^= piv_row[k];
            }
        }
        if r != 0 {
            let p = pdeg(r) as usize;
            // Back-reduce existing pivots
            for row in &mut piv_row {
                if ((*row >> p) & 1) != 0 {
                    *row ^= r;
                }
            }
            piv_pos.push(p);
            piv_row.push(r);
        }
    }
    assert_eq!(piv_pos.len(), g + 1, "rank of V_h must equal g+1");
    let mut is_piv = vec![false; nf];
    for p in piv_pos {
        if p < nf {
            is_piv[p] = true;
        }
    }
    (0..nf).filter(|&i| !is_piv[i]).collect()
}

/// Count (ramified, split, inert) places of exact degree d for hyperelliptic curve (h, f).
#[inline]
pub fn hyper_degree_d_stats(h: u64, f: u64, field: &Field2k) -> (i64, i64, i64) {
    let mut ram = 0i64;
    let mut split = 0i64;
    let mut inert = 0i64;
    for pl in &field.places {
        let hx = Field2k::eval_poly_pows(h, &pl.pows);
        if hx == 0 {
            ram += 1;
        } else {
            let fx = Field2k::eval_poly_pows(f, &pl.pows);
            let val = field.mul(fx, field.inv_sq[hx as usize]);
            if field.trace[val as usize] == 0 {
                split += 1;
            } else {
                inert += 1;
            }
        }
    }
    (ram, split, inert)
}

/// Infinity contribution to #C(F_{2^k}) for hyperelliptic curve (h, f) of genus g.
#[inline]
pub fn hyper_inf_contrib(h: u64, f: u64, g: usize, k: usize) -> i64 {
    let h_top = (h >> (g + 1)) & 1;
    if h_top == 0 {
        1
    } else {
        let f_top = (f >> (2 * g + 2)) & 1;
        if f_top == 0 || k.is_multiple_of(2) {
            2
        } else {
            0
        }
    }
}

/// Full exact point counts #C(F_{2^k}) for k = 1..=g using Frobenius-orbit places.
pub fn count_hyper_full(h: u64, f: u64, g: usize, tower: &FieldTower) -> Vec<i64> {
    let mut ram = [0i64; 16];
    let mut split = [0i64; 16];
    let mut inert = [0i64; 16];
    for d in 1..=g {
        let (r, s, i) = hyper_degree_d_stats(h, f, tower.get(d));
        ram[d] = r;
        split[d] = s;
        inert[d] = i;
    }
    let mut counts = vec![0i64; g];
    for (idx, slot) in counts.iter_mut().enumerate() {
        let k = idx + 1;
        let mut nk = hyper_inf_contrib(h, f, g, k);
        for d in 1..=k {
            if k.is_multiple_of(d) {
                let m = k / d;
                let contrib = ram[d] + 2 * split[d] + if m.is_multiple_of(2) { 2 * inert[d] } else { 0 };
                nk += (d as i64) * contrib;
            }
        }
        *slot = nk;
    }
    counts
}

/// Early-exit point count matcher against exact target counts `target[0..g]`.
/// Returns `Ok(())` iff N_k(C) == target[k-1] for ALL k = 1..=g;
/// otherwise returns `Err(failed_k)` at the first mismatching k (1-indexed).
#[inline]
pub fn match_hyper_early_exit(
    h: u64,
    f: u64,
    g: usize,
    target: &[i64],
    tower: &FieldTower,
) -> Result<(), usize> {
    let mut ram = [0i64; 16];
    let mut split = [0i64; 16];
    let mut inert = [0i64; 16];
    for k in 1..=g {
        let (r, s, i) = hyper_degree_d_stats(h, f, tower.get(k));
        ram[k] = r;
        split[k] = s;
        inert[k] = i;
        let mut nk = hyper_inf_contrib(h, f, g, k);
        for d in 1..=k {
            if k.is_multiple_of(d) {
                let m = k / d;
                let contrib = ram[d] + 2 * split[d] + if m.is_multiple_of(2) { 2 * inert[d] } else { 0 };
                nk += (d as i64) * contrib;
            }
        }
        if nk != target[k - 1] {
            return Err(k);
        }
    }
    Ok(())
}

/// Direct brute-force point count over all x in F_{2^k} (for unit test cross-checks!).
#[cfg(test)]
pub fn count_hyper_bruteforce(h: u64, f: u64, g: usize, field: &Field2k) -> i64 {
    let mut cnt = hyper_inf_contrib(h, f, g, field.d);
    for x in 0..field.q {
        let hx = field.eval_poly(h, x as u16);
        if hx == 0 {
            cnt += 1;
        } else {
            let fx = field.eval_poly(f, x as u16);
            let val = field.mul(fx, field.inv_sq[hx as usize]);
            if field.trace[val as usize] == 0 {
                cnt += 2;
            }
        }
    }
    cnt
}

/// Sample one uniform random smooth hyperelliptic curve (h, f) of genus g.
#[inline]
pub fn sample_smooth_hyper(g: usize, rng: &mut SplitMix64) -> (u64, u64) {
    let h_mask = (1u64 << (g + 2)) - 1;
    let f_mask = (1u64 << (2 * g + 3)) - 1;
    for _ in 0..10_000 {
        let r = rng.next_u64();
        let h = r & h_mask;
        if h == 0 {
            continue;
        }
        let f = (r >> (g + 2)) & f_mask;
        if is_smooth_hyper(h, f, g) {
            return (h, f);
        }
    }
    panic!("sample_smooth_hyper exceeded bounded draw cap at g={g}");
}

/// Result of exhaustive hyperelliptic enumeration at genus g (g <= 7).
#[derive(Clone, Debug)]
pub struct ExhaustiveHyperResult {
    pub g: usize,
    pub total_models: u64,
    pub smooth_models: u64,
    pub invalid_lpoly_count: u64,
    pub hits_a5_e0: u64,
    pub hits_a5_e1: u64,
    pub hits_a7_e0: u64,
    pub hits_a7_e1: u64,
    pub hits_w7_e0: u64,
    pub hits_w7_e1: u64,
    pub sample_witness_a7_e0: Option<(u64, u64)>,
    pub sample_witness_a7_e1: Option<(u64, u64)>,
}

/// Exact bit-packed exhaustive hyperelliptic enumeration for g in 4..=7.
/// Every degree d <= 7 has I_2(d) <= 18 <= 64, so trace vectors pack into single u64 masks!
pub fn exhaustive_hyper_enum(
    g: usize,
    tower: &FieldTower,
    targets_a5: &[Vec<i128>; 2],
    targets_a7: &[Vec<i128>; 2],
    targets_w7: &[Vec<i128>; 2],
) -> ExhaustiveHyperResult {
    assert!((4..=7).contains(&g), "exhaustive_hyper_enum expects g in 4..=7");
    let nf = 2 * g + 3;
    let weight = 1u64 << (g + 1);
    let h_max = 1u64 << (g + 2);
    let total_models = (h_max - 1) * (1u64 << (2 * g + 3));

    let mut smooth_reps = 0u64;
    let mut invalid_lpoly_count = 0u64;
    let mut hits_a5_e0 = 0u64;
    let mut hits_a5_e1 = 0u64;
    let mut hits_a7_e0 = 0u64;
    let mut hits_a7_e1 = 0u64;
    let mut hits_w7_e0 = 0u64;
    let mut hits_w7_e1 = 0u64;
    let mut sample_witness_a7_e0 = None;
    let mut sample_witness_a7_e1 = None;

    for h in 1..h_max {
        let free = complement_reps(h, g);
        let nfree = free.len();
        // Precompute bit-packed masks per degree d = 1..=g for this h
        let mut ram_mask = [0u64; 8];
        let mut valid_mask = [0u64; 8];
        let mut basis_trace = [[0u64; 18]; 8]; // basis_trace[d][j_idx] for free bit j_idx

        for d in 1..=g {
            let fld = tower.get(d);
            let npl = fld.places.len();
            assert!(npl <= 64);
            let all_bits = if npl == 64 { u64::MAX } else { (1u64 << npl) - 1 };
            let mut rmask = 0u64;
            for (pi, pl) in fld.places.iter().enumerate() {
                let hx = Field2k::eval_poly_pows(h, &pl.pows);
                if hx == 0 {
                    rmask |= 1u64 << pi;
                } else {
                    let inv2 = fld.inv_sq[hx as usize];
                    for (j_idx, &bit_pos) in free.iter().enumerate() {
                        let val = fld.mul(pl.pows[bit_pos], inv2);
                        if fld.trace[val as usize] != 0 {
                            basis_trace[d][j_idx] |= 1u64 << pi;
                        }
                    }
                }
            }
            ram_mask[d] = rmask;
            valid_mask[d] = all_bits & !rmask;
        }

        let ram_cnt: [i64; 8] = core::array::from_fn(|d| ram_mask[d].count_ones() as i64);
        let h_top = (h >> (g + 1)) & 1;

        for m in 0..(1usize << nfree) {
            let mut f = 0u64;
            for (j_idx, &bit_pos) in free.iter().enumerate() {
                if ((m >> j_idx) & 1) != 0 {
                    f |= 1u64 << bit_pos;
                }
            }
            if !is_smooth_hyper(h, f, g) {
                continue;
            }
            smooth_reps += 1;

            let mut split_cnt = [0i64; 8];
            let mut inert_cnt = [0i64; 8];
            for d in 1..=g {
                let mut tmask = 0u64;
                let mut mm = m;
                while mm != 0 {
                    let j_idx = mm.trailing_zeros() as usize;
                    tmask ^= basis_trace[d][j_idx];
                    mm &= mm - 1;
                }
                let in_m = tmask & valid_mask[d];
                let sp_m = (!tmask) & valid_mask[d];
                inert_cnt[d] = in_m.count_ones() as i64;
                split_cnt[d] = sp_m.count_ones() as i64;
            }

            let f_top = (f >> (nf - 1)) & 1;
            let mut counts = [0i64; 8];
            for k in 1..=g {
                let mut nk = if h_top == 0 {
                    1
                } else if f_top == 0 || k.is_multiple_of(2) {
                    2
                } else {
                    0
                };
                for d in 1..=k {
                    if k.is_multiple_of(d) {
                        let mult = k / d;
                        let contrib = ram_cnt[d]
                            + 2 * split_cnt[d]
                            + if mult.is_multiple_of(2) { 2 * inert_cnt[d] } else { 0 };
                        nk += (d as i64) * contrib;
                    }
                }
                counts[k - 1] = nk;
            }

            let Some(lpoly) = lpoly_from_counts(&counts[..g]) else {
                invalid_lpoly_count += 1;
                continue;
            };
            if g >= 4 {
                if poly_divides(&targets_a5[0], &lpoly) {
                    hits_a5_e0 += weight;
                }
                if poly_divides(&targets_a5[1], &lpoly) {
                    hits_a5_e1 += weight;
                }
            }
            if g >= 6 {
                if poly_divides(&targets_a7[0], &lpoly) {
                    hits_a7_e0 += weight;
                    if sample_witness_a7_e0.is_none() {
                        sample_witness_a7_e0 = Some((h, f));
                    }
                }
                if poly_divides(&targets_a7[1], &lpoly) {
                    hits_a7_e1 += weight;
                    if sample_witness_a7_e1.is_none() {
                        sample_witness_a7_e1 = Some((h, f));
                    }
                }
            }
            if g >= 7 {
                if poly_divides(&targets_w7[0], &lpoly) {
                    hits_w7_e0 += weight;
                }
                if poly_divides(&targets_w7[1], &lpoly) {
                    hits_w7_e1 += weight;
                }
            }
        }
    }

    ExhaustiveHyperResult {
        g,
        total_models,
        smooth_models: smooth_reps * weight,
        invalid_lpoly_count,
        hits_a5_e0,
        hits_a5_e1,
        hits_a7_e0,
        hits_a7_e1,
        hits_w7_e0,
        hits_w7_e1,
        sample_witness_a7_e0,
        sample_witness_a7_e1,
    }
}
