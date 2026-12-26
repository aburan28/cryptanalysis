#![forbid(unsafe_code)]

use std::collections::BTreeSet;

use crate::ec::gcd_u64;

#[derive(Clone, Debug, PartialEq)]
pub struct RamProfile {
    pub degree: u64,
    pub group: String,
    /// Multiplicity vector m_i in 1..d (canonicalized).
    pub mults: Vec<u64>,
    /// Ramification indices e_i = d / gcd(d, m_i).
    pub ram_indices: Vec<u64>,
    pub num_branch: usize,
    pub two_g_minus_2: u64,
    pub genus: u64,
    pub e_ic: f64,
}

fn canonicalize_cyclic(d: u64, mults: &[u64]) -> Vec<u64> {
    let mut best: Option<Vec<u64>> = None;
    for u in 1..d {
        if gcd_u64(u, d) != 1 {
            continue;
        }
        let mut scaled: Vec<u64> = mults.iter().map(|&m| (u * m) % d).collect();
        scaled.sort();
        if best.as_ref().is_none_or(|b| scaled < *b) {
            best = Some(scaled);
        }
    }
    best.unwrap()
}

fn enumerate_cyclic_rec(
    d: u64,
    max_two_g_minus_2: u64,
    min_m: u64,
    cur_sum_mod: u64,
    cur_rh: u64,
    cur: &mut Vec<u64>,
    out: &mut BTreeSet<Vec<u64>>,
) {
    if cur_sum_mod == 0 && !cur.is_empty() {
        let mut g = d;
        for &m in cur.iter() {
            g = gcd_u64(g, m);
        }
        if g == 1 {
            out.insert(canonicalize_cyclic(d, cur));
        }
    }
    for m in min_m..d {
        let e = d / gcd_u64(d, m);
        let contrib = d - d / e;
        if cur_rh + contrib > max_two_g_minus_2 {
            continue;
        }
        cur.push(m);
        enumerate_cyclic_rec(
            d,
            max_two_g_minus_2,
            m,
            (cur_sum_mod + m) % d,
            cur_rh + contrib,
            cur,
            out,
        );
        cur.pop();
    }
}

pub fn enumerate_cyclic_profiles(d: u64, max_genus: u64) -> Vec<RamProfile> {
    let max_rh = 2 * max_genus - 2;
    let mut raw: BTreeSet<Vec<u64>> = BTreeSet::new();
    let mut cur = Vec::new();
    enumerate_cyclic_rec(d, max_rh, 1, 0, 0, &mut cur, &mut raw);

    let mut profiles: Vec<RamProfile> = raw
        .into_iter()
        .map(|mults| {
            let mut ram_indices: Vec<u64> = mults.iter().map(|&m| d / gcd_u64(d, m)).collect();
            ram_indices.sort();
            let two_g_minus_2: u64 = ram_indices.iter().map(|&e| d - d / e).sum();
            assert!(two_g_minus_2.is_multiple_of(2));
            let genus = 1 + two_g_minus_2 / 2;
            let e_ic = 2.0 - 2.0 / (genus as f64);
            RamProfile {
                degree: d,
                group: format!("Z/{d}Z"),
                num_branch: mults.len(),
                mults,
                ram_indices,
                two_g_minus_2,
                genus,
                e_ic,
            }
        })
        .collect();
    profiles.sort_by_key(|p| (p.genus, p.num_branch, p.mults.clone()));
    profiles
}

/// Enumerate biquadratic (Z/2 x Z/2, degree 4) tame covers of an elliptic curve.
/// Each branch point has ramification index 2 and contributes 2 to 2g - 2.
/// A connected Z/2 x Z/2 cover is determined by two distinct nonzero divisors
/// D1, D2 mod 2 with even sizes s1 = a + c, s2 = b + c (c = overlap), s1, s2 >= 2,
/// and total branch points r = a + b + c.
pub fn enumerate_biquadratic_profiles(max_genus: u64) -> Vec<RamProfile> {
    let max_r = (2 * max_genus - 2) / 2;
    let mut seen = BTreeSet::new();
    let mut profiles = Vec::new();
    for r in 2..=max_r {
        // Need a, b, c >= 0 with a + b + c = r, a + c even >= 2, b + c even >= 2,
        // and distinct supports (so not both a=0 and b=0).
        for c in 0..=r {
            for a in 0..=(r - c) {
                let b = r - c - a;
                if a == 0 && b == 0 {
                    continue;
                }
                let s1 = a + c;
                let s2 = b + c;
                if s1 >= 2 && s2 >= 2 && s1 % 2 == 0 && s2 % 2 == 0 {
                    let mut sig = vec![s1.min(s2), s1.max(s2), c];
                    sig.push(r);
                    if seen.insert(sig) {
                        let two_g_minus_2 = 2 * r;
                        let genus = 1 + r;
                        let e_ic = 2.0 - 2.0 / (genus as f64);
                        profiles.push(RamProfile {
                            degree: 4,
                            group: "Z/2ZxZ/2Z".to_string(),
                            mults: vec![s1, s2, c],
                            ram_indices: vec![2; r as usize],
                            num_branch: r as usize,
                            two_g_minus_2,
                            genus,
                            e_ic,
                        });
                    }
                }
            }
        }
    }
    profiles.sort_by_key(|p| (p.genus, p.num_branch, p.mults.clone()));
    profiles
}
