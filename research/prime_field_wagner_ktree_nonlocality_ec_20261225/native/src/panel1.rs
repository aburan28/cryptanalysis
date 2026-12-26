#![forbid(unsafe_code)]

use crate::ec::{centered_abs, mod_add};
use crate::prng::{first_prime_in_bit_range, ols_slope_intercept_r2, SplitMix64};
use std::collections::HashMap;

#[derive(Clone, Debug)]
pub struct WagnerRow {
    pub bits: u32,
    pub p: u64,
    pub list_size_4xor: u64,
    pub ops_4xor: f64,
    pub ok_4xor: bool,
    pub list_size_8xor: u64,
    pub ops_8xor: f64,
    pub ok_8xor: bool,
    pub list_size_4modp: u64,
    pub ops_4modp: f64,
    pub ok_4modp: bool,
    pub list_size_2xor: u64,
    pub ops_2xor: f64,
    pub ok_2xor: bool,
    pub list_size_2modp: u64,
    pub ops_2modp: f64,
    pub ok_2modp: bool,
    pub ratio_list_2xor_over_8xor: f64,
    pub ratio_ops_2xor_over_8xor: f64,
    pub ratio_list_2modp_over_4modp: f64,
    pub ratio_ops_2modp_over_4modp: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub rows: Vec<WagnerRow>,
    pub total_bits: usize,
    pub verified_4xor: usize,
    pub verified_8xor: usize,
    pub verified_4modp: usize,
    pub verified_2xor: usize,
    pub verified_2modp: usize,
    pub ols_4xor: f64,
    pub r2_4xor: f64,
    pub ols_8xor: f64,
    pub r2_8xor: f64,
    pub ols_4modp: f64,
    pub r2_4modp: f64,
    pub ols_4modp_12_24: f64,
    pub ols_2xor: f64,
    pub r2_2xor: f64,
    pub ols_2modp: f64,
    pub r2_2modp: f64,
    pub ratio_24b_list_8xor: f64,
    pub ratio_27b_list_8xor: f64,
    pub ratio_24b_ops_8xor: f64,
    pub ratio_27b_ops_8xor: f64,
}

/// Exact 2-list birthday solver for F_2^b XOR: x_0 ^ x_1 == 0.
/// Returns (ops, list_size, verified).
pub fn solve_birthday_2list_xor(bits: u32, seed: u64) -> (u64, u64, bool) {
    let mask = (1u64 << bits) - 1;
    let l = (1.85 * 2.0_f64.powf(bits as f64 / 2.0)).ceil() as usize;
    let mut ops = 0u64;
    for attempt in 0u64..16 {
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        let mut tab: HashMap<u64, u64> = HashMap::with_capacity(l);
        for _ in 0..l {
            let v = rng.next_u64() & mask;
            tab.insert(v, v);
            ops += 1;
        }
        for _ in 0..l {
            let v = rng.next_u64() & mask;
            ops += 1;
            if let Some(&u) = tab.get(&v) {
                if (u ^ v) == 0 {
                    return (ops, l as u64, true);
                }
            }
        }
    }
    (ops, l as u64, false)
}

/// Exact 2-list birthday solver for Z/pZ modular addition: (x_0 + x_1) % p == 0.
pub fn solve_birthday_2list_modp(p: u64, seed: u64) -> (u64, u64, bool) {
    let l = (1.85 * (p as f64).sqrt()).ceil() as usize;
    let mut ops = 0u64;
    for attempt in 0u64..16 {
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0x9e37_79b9_7f4a_7c15)));
        let mut tab: HashMap<u64, u64> = HashMap::with_capacity(l);
        for _ in 0..l {
            let v = rng.next_range(p);
            tab.insert(v, v);
            ops += 1;
        }
        for _ in 0..l {
            let v = rng.next_range(p);
            ops += 1;
            let need = if v == 0 { 0 } else { p - v };
            if let Some(&u) = tab.get(&need) {
                if mod_add(u, v, p) == 0 {
                    return (ops, l as u64, true);
                }
            }
        }
    }
    (ops, l as u64, false)
}

/// Exact Wagner 4-Tree solver for F_2^b XOR: x_0 ^ x_1 ^ x_2 ^ x_3 == 0 in O(2^{b/3}).
pub fn solve_wagner_4tree_xor(bits: u32, seed: u64) -> (u64, u64, bool) {
    let full_mask = (1u64 << bits) - 1;
    let l1_bits = bits / 3;
    let l1_mask = (1u64 << l1_bits) - 1;
    let l = ((1.9 * 2.0_f64.powf(bits as f64 / 3.0)).ceil() as usize).max(16);
    let cap = 2 * l;
    let mut ops = 0u64;

    for attempt in 0u64..32 {
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0x517c_c1b7_2722_0a95)));
        let mut lists = Vec::with_capacity(4);
        for _ in 0..4 {
            let mut lst = Vec::with_capacity(l);
            for _ in 0..l {
                lst.push(rng.next_u64() & full_mask);
            }
            ops += l as u64;
            lists.push(lst);
        }

        // Level 1a: L0 ^ L1 with low l1_bits == 0
        let mut l01: Vec<(u64, u64, u64)> = Vec::with_capacity(cap);
        {
            let mut buckets: HashMap<u64, Vec<u64>> = HashMap::with_capacity(l);
            for &x0 in &lists[0] {
                buckets.entry(x0 & l1_mask).or_default().push(x0);
                ops += 1;
            }
            'outer01: for &x1 in &lists[1] {
                ops += 1;
                if let Some(xs) = buckets.get(&(x1 & l1_mask)) {
                    for &x0 in xs {
                        let s = x0 ^ x1;
                        debug_assert_eq!(s & l1_mask, 0);
                        l01.push((s, x0, x1));
                        ops += 1;
                        if l01.len() >= cap {
                            break 'outer01;
                        }
                    }
                }
            }
        }

        // Level 1b: L2 ^ L3 with low l1_bits == 0
        let mut l23: Vec<(u64, u64, u64)> = Vec::with_capacity(cap);
        {
            let mut buckets: HashMap<u64, Vec<u64>> = HashMap::with_capacity(l);
            for &x2 in &lists[2] {
                buckets.entry(x2 & l1_mask).or_default().push(x2);
                ops += 1;
            }
            'outer23: for &x3 in &lists[3] {
                ops += 1;
                if let Some(xs) = buckets.get(&(x3 & l1_mask)) {
                    for &x2 in xs {
                        let s = x2 ^ x3;
                        debug_assert_eq!(s & l1_mask, 0);
                        l23.push((s, x2, x3));
                        ops += 1;
                        if l23.len() >= cap {
                            break 'outer23;
                        }
                    }
                }
            }
        }

        // Level 2: match L01 and L23 on full bits
        let mut tab: HashMap<u64, (u64, u64)> = HashMap::with_capacity(l01.len());
        for &(s, x0, x1) in &l01 {
            tab.insert(s, (x0, x1));
            ops += 1;
        }
        for &(s, x2, x3) in &l23 {
            ops += 1;
            if let Some(&(x0, x1)) = tab.get(&s) {
                if (x0 ^ x1 ^ x2 ^ x3) == 0 {
                    return (ops, l as u64, true);
                }
            }
        }
    }
    (ops, l as u64, false)
}

/// Exact Wagner 8-Tree solver for F_2^b XOR: x_0 ^ ... ^ x_7 == 0 in O(2^{b/4}).
pub fn solve_wagner_8tree_xor(bits: u32, seed: u64) -> (u64, u64, bool) {
    let full_mask = (1u64 << bits) - 1;
    let l1_bits = bits / 4;
    let l2_bits = bits / 4;
    let l1_mask = (1u64 << l1_bits) - 1;
    let l2_mask = ((1u64 << (l1_bits + l2_bits)) - 1) ^ l1_mask;
    let l = ((1.45 * 2.0_f64.powf(bits as f64 / 4.0)).ceil() as usize).max(12);
    let cap = (2 * l).max(24);
    let mut ops = 0u64;

    for attempt in 0u64..48 {
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0x94d0_49bb_1331_11eb)));
        let mut leaf = Vec::with_capacity(8);
        for _ in 0..8 {
            let mut lst = Vec::with_capacity(l);
            for _ in 0..l {
                lst.push(rng.next_u64() & full_mask);
            }
            ops += l as u64;
            leaf.push(lst);
        }

        // Level 1: 4 merges cancelling l1_bits
        let mut lv1: Vec<Vec<(u64, [u64; 2])>> = Vec::with_capacity(4);
        for pair in 0..4 {
            let mut buckets: HashMap<u64, Vec<u64>> = HashMap::with_capacity(l);
            for &xa in &leaf[2 * pair] {
                buckets.entry(xa & l1_mask).or_default().push(xa);
                ops += 1;
            }
            let mut out = Vec::with_capacity(cap);
            'l1: for &xb in &leaf[2 * pair + 1] {
                ops += 1;
                if let Some(xs) = buckets.get(&(xb & l1_mask)) {
                    for &xa in xs {
                        let s = xa ^ xb;
                        debug_assert_eq!(s & l1_mask, 0);
                        out.push((s, [xa, xb]));
                        ops += 1;
                        if out.len() >= cap {
                            break 'l1;
                        }
                    }
                }
            }
            lv1.push(out);
        }

        // Level 2: 2 merges cancelling next l2_bits (preserving l1_bits == 0)
        let mut lv2: Vec<Vec<(u64, [u64; 4])>> = Vec::with_capacity(2);
        for pair in 0..2 {
            let mut buckets: HashMap<u64, Vec<(u64, [u64; 2])>> = HashMap::with_capacity(lv1[2 * pair].len());
            for &(sa, ab) in &lv1[2 * pair] {
                buckets.entry(sa & l2_mask).or_default().push((sa, ab));
                ops += 1;
            }
            let mut out = Vec::with_capacity(cap);
            'l2: for &(sb, cd) in &lv1[2 * pair + 1] {
                ops += 1;
                if let Some(xs) = buckets.get(&(sb & l2_mask)) {
                    for &(sa, ab) in xs {
                        let s = sa ^ sb;
                        debug_assert_eq!(s & (l1_mask | l2_mask), 0);
                        out.push((s, [ab[0], ab[1], cd[0], cd[1]]));
                        ops += 1;
                        if out.len() >= cap {
                            break 'l2;
                        }
                    }
                }
            }
            lv2.push(out);
        }

        // Level 3: exact full match on remaining bits
        let mut tab: HashMap<u64, [u64; 4]> = HashMap::with_capacity(lv2[0].len());
        for &(s, q) in &lv2[0] {
            tab.insert(s, q);
            ops += 1;
        }
        for &(s, r) in &lv2[1] {
            ops += 1;
            if let Some(&q) = tab.get(&s) {
                let total = q[0] ^ q[1] ^ q[2] ^ q[3] ^ r[0] ^ r[1] ^ r[2] ^ r[3];
                if total == 0 {
                    return (ops, l as u64, true);
                }
            }
        }
    }
    (ops, l as u64, false)
}

/// Generic Wagner 4-Tree modular addition solver on 4 given lists of (value_mod_p, payload_idx).
/// Returns (ops, list_of_matching_4tuples_of_indices) where (v0 + v1 + v2 + v3) % p == 0.
pub fn wagner_4tree_modp_lists(
    p: u64,
    lists: &[Vec<u64>; 4],
    cap_per_level: usize,
    max_hits: usize,
) -> (u64, Vec<[usize; 4]>) {
    let mut ops = 0u64;
    let m_buckets = ((p as f64).cbrt().round() as u64).max(4);
    let width = (p / m_buckets).max(1);
    let num_buckets = p.div_ceil(width);

    let merge_pair = |a: &[u64], b: &[u64], ops: &mut u64| -> Vec<(u64, usize, usize)> {
        let mut buckets: HashMap<u64, Vec<usize>> = HashMap::with_capacity(a.len());
        for (i, &va) in a.iter().enumerate() {
            buckets.entry(va / width).or_default().push(i);
            *ops += 1;
        }
        let mut out = Vec::with_capacity(cap_per_level);
        'outer: for (j, &vb) in b.iter().enumerate() {
            let neg = if vb == 0 { 0 } else { p - vb };
            let target_b = neg / width;
            *ops += 1;
            for delta in [num_buckets - 1, 0, 1] {
                let bk = (target_b + delta) % num_buckets;
                if let Some(idxs) = buckets.get(&bk) {
                    for &i in idxs {
                        let s = mod_add(a[i], vb, p);
                        *ops += 1;
                        if centered_abs(s, p) < width {
                            out.push((s, i, j));
                            if out.len() >= cap_per_level {
                                break 'outer;
                            }
                        }
                    }
                }
            }
        }
        out
    };

    let l01 = merge_pair(&lists[0], &lists[1], &mut ops);
    let l23 = merge_pair(&lists[2], &lists[3], &mut ops);

    let mut tab: HashMap<u64, Vec<(usize, usize)>> = HashMap::with_capacity(l01.len());
    for &(s, i0, i1) in &l01 {
        tab.entry(s).or_default().push((i0, i1));
        ops += 1;
    }

    let mut hits = Vec::new();
    'l2: for &(s23, i2, i3) in &l23 {
        let need = if s23 == 0 { 0 } else { p - s23 };
        ops += 1;
        if let Some(pairs) = tab.get(&need) {
            for &(i0, i1) in pairs {
                let check = mod_add(
                    mod_add(lists[0][i0], lists[1][i1], p),
                    mod_add(lists[2][i2], lists[3][i3], p),
                    p,
                );
                if check == 0 {
                    hits.push([i0, i1, i2, i3]);
                    if hits.len() >= max_hits {
                        break 'l2;
                    }
                }
            }
        }
    }

    (ops, hits)
}

/// Exact Wagner 4-Tree solver for Z/pZ modular addition: (x_0 + x_1 + x_2 + x_3) % p == 0.
pub fn solve_wagner_4tree_modp(p: u64, seed: u64) -> (u64, u64, bool) {
    let l = ((1.75 * (p as f64).cbrt()).ceil() as usize).max(14);
    let cap = 2 * l;
    let mut total_ops = 0u64;

    for attempt in 0u64..32 {
        let mut rng = SplitMix64::new(seed ^ (attempt.wrapping_mul(0xbf58_476d_1ce4_e5b9)));
        let mut lists = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        for lst in &mut lists {
            lst.reserve(l);
            for _ in 0..l {
                lst.push(rng.next_range(p));
            }
            total_ops += l as u64;
        }
        let (ops, hits) = wagner_4tree_modp_lists(p, &lists, cap, 1);
        total_ops += ops;
        if let Some(idx) = hits.first() {
            let s = mod_add(
                mod_add(lists[0][idx[0]], lists[1][idx[1]], p),
                mod_add(lists[2][idx[2]], lists[3][idx[3]], p),
                p,
            );
            if s == 0 {
                return (total_ops, l as u64, true);
            }
        }
    }
    (total_ops, l as u64, false)
}

pub fn run_panel1(
    bits_schedule: &[u32],
    replicates: usize,
    seed_4xor: u64,
    seed_8xor: u64,
    seed_4modp: u64,
    seed_2list: u64,
) -> Panel1Result {
    let mut rows = Vec::with_capacity(bits_schedule.len());
    let mut xs_all = Vec::new();
    let mut xs_sub24 = Vec::new();
    let mut y_4xor = Vec::new();
    let mut y_8xor = Vec::new();
    let mut y_4modp = Vec::new();
    let mut y_4modp_sub24 = Vec::new();
    let mut y_2xor = Vec::new();
    let mut y_2modp = Vec::new();

    for (bi, &b) in bits_schedule.iter().enumerate() {
        let p = first_prime_in_bit_range(b);
        let mut sum_4xor = 0.0;
        let mut sum_8xor = 0.0;
        let mut sum_4modp = 0.0;
        let mut sum_2xor = 0.0;
        let mut sum_2modp = 0.0;
        let mut ok_4xor = true;
        let mut ok_8xor = true;
        let mut ok_4modp = true;
        let mut ok_2xor = true;
        let mut ok_2modp = true;
        let mut l_4xor = 0u64;
        let mut l_8xor = 0u64;
        let mut l_4modp = 0u64;
        let mut l_2xor = 0u64;
        let mut l_2modp = 0u64;

        for r in 0..replicates {
            let tag = ((bi as u64) << 8) ^ (r as u64);
            let (ops, l, ok) = solve_wagner_4tree_xor(b, seed_4xor ^ tag.wrapping_mul(17));
            sum_4xor += ops as f64;
            l_4xor = l;
            ok_4xor &= ok;

            let (ops, l, ok) = solve_wagner_8tree_xor(b, seed_8xor ^ tag.wrapping_mul(31));
            sum_8xor += ops as f64;
            l_8xor = l;
            ok_8xor &= ok;

            let (ops, l, ok) = solve_wagner_4tree_modp(p, seed_4modp ^ tag.wrapping_mul(47));
            sum_4modp += ops as f64;
            l_4modp = l;
            ok_4modp &= ok;

            let (ops, l, ok) = solve_birthday_2list_xor(b, seed_2list ^ tag.wrapping_mul(61));
            sum_2xor += ops as f64;
            l_2xor = l;
            ok_2xor &= ok;

            let (ops, l, ok) = solve_birthday_2list_modp(p, seed_2list ^ tag.wrapping_mul(79) ^ 0x1234_5678);
            sum_2modp += ops as f64;
            l_2modp = l;
            ok_2modp &= ok;
        }

        let rf = replicates as f64;
        let ops_4xor = sum_4xor / rf;
        let ops_8xor = sum_8xor / rf;
        let ops_4modp = sum_4modp / rf;
        let ops_2xor = sum_2xor / rf;
        let ops_2modp = sum_2modp / rf;

        xs_all.push(b as f64);
        y_4xor.push(ops_4xor.log2());
        y_8xor.push(ops_8xor.log2());
        y_4modp.push(ops_4modp.log2());
        y_2xor.push(ops_2xor.log2());
        y_2modp.push(ops_2modp.log2());
        if b <= 24 {
            xs_sub24.push(b as f64);
            y_4modp_sub24.push(ops_4modp.log2());
        }

        rows.push(WagnerRow {
            bits: b,
            p,
            list_size_4xor: l_4xor,
            ops_4xor,
            ok_4xor,
            list_size_8xor: l_8xor,
            ops_8xor,
            ok_8xor,
            list_size_4modp: l_4modp,
            ops_4modp,
            ok_4modp,
            list_size_2xor: l_2xor,
            ops_2xor,
            ok_2xor,
            list_size_2modp: l_2modp,
            ops_2modp,
            ok_2modp,
            ratio_list_2xor_over_8xor: (l_2xor as f64) / (l_8xor as f64),
            ratio_ops_2xor_over_8xor: ops_2xor / ops_8xor,
            ratio_list_2modp_over_4modp: (l_2modp as f64) / (l_4modp as f64),
            ratio_ops_2modp_over_4modp: ops_2modp / ops_4modp,
        });
    }

    let (ols_4xor, _, r2_4xor) = ols_slope_intercept_r2(&xs_all, &y_4xor);
    let (ols_8xor, _, r2_8xor) = ols_slope_intercept_r2(&xs_all, &y_8xor);
    let (ols_4modp, _, r2_4modp) = ols_slope_intercept_r2(&xs_all, &y_4modp);
    let (ols_4modp_12_24, _, _) = ols_slope_intercept_r2(&xs_sub24, &y_4modp_sub24);
    let (ols_2xor, _, r2_2xor) = ols_slope_intercept_r2(&xs_all, &y_2xor);
    let (ols_2modp, _, r2_2modp) = ols_slope_intercept_r2(&xs_all, &y_2modp);

    let r24 = rows.iter().find(|r| r.bits == 24);
    let r27 = rows.iter().find(|r| r.bits == 27);

    Panel1Result {
        verified_4xor: rows.iter().filter(|r| r.ok_4xor).count(),
        verified_8xor: rows.iter().filter(|r| r.ok_8xor).count(),
        verified_4modp: rows.iter().filter(|r| r.ok_4modp).count(),
        verified_2xor: rows.iter().filter(|r| r.ok_2xor).count(),
        verified_2modp: rows.iter().filter(|r| r.ok_2modp).count(),
        total_bits: rows.len(),
        ols_4xor,
        r2_4xor,
        ols_8xor,
        r2_8xor,
        ols_4modp,
        r2_4modp,
        ols_4modp_12_24,
        ols_2xor,
        r2_2xor,
        ols_2modp,
        r2_2modp,
        ratio_24b_list_8xor: r24.map_or(0.0, |r| r.ratio_list_2xor_over_8xor),
        ratio_27b_list_8xor: r27.map_or(0.0, |r| r.ratio_list_2xor_over_8xor),
        ratio_24b_ops_8xor: r24.map_or(0.0, |r| r.ratio_ops_2xor_over_8xor),
        ratio_27b_ops_8xor: r27.map_or(0.0, |r| r.ratio_ops_2xor_over_8xor),
        rows,
    }
}
