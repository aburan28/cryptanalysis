//! Panel 1: Exact `F_2[x]/(x^n - 1)` cyclic-module factorization, Frobenius-orbit
//! branch-configuration enumeration (`n in {3, 5, 7, 11}`, all 2-torsion & `T != 0` types),
//! and characteristic-2 `N = 7*l` (`l in {1, 2, 3}`) positive control.

use std::collections::{BTreeMap, BTreeSet};

#[inline]
pub fn deg_f2(a: u64) -> u32 {
    if a == 0 {
        0
    } else {
        63 - a.leading_zeros()
    }
}

#[inline]
pub fn pmul_f2(mut a: u64, mut b: u64) -> u64 {
    let mut r = 0u64;
    while b != 0 {
        if b & 1 == 1 {
            r ^= a;
        }
        a <<= 1;
        b >>= 1;
    }
    r
}

#[inline]
pub fn pmod_f2(mut a: u64, b: u64) -> u64 {
    debug_assert!(b != 0);
    let db = deg_f2(b);
    while a != 0 && deg_f2(a) >= db {
        a ^= b << (deg_f2(a) - db);
    }
    a
}

#[inline]
pub fn pdiv_f2(mut a: u64, b: u64) -> u64 {
    let mut q = 0u64;
    let db = deg_f2(b);
    while a != 0 && deg_f2(a) >= db {
        let s = deg_f2(a) - db;
        q |= 1u64 << s;
        a ^= b << s;
    }
    debug_assert_eq!(a, 0);
    q
}

#[inline]
pub fn pgcd_f2(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = pmod_f2(a, b);
        a = b;
        b = r;
    }
    a
}

#[inline]
pub fn plcm_f2(a: u64, b: u64) -> u64 {
    pdiv_f2(pmul_f2(a, b), pgcd_f2(a, b))
}

#[inline]
pub fn gcd_u32(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

/// Multiplicative order of 2 modulo odd `n >= 3`.
pub fn ord2_mod(n: u32) -> u32 {
    let mut k = 1u32;
    let mut cur = 2 % n;
    while cur != 1 {
        cur = (cur * 2) % n;
        k += 1;
    }
    k
}

/// Exact Riemann-Hurwitz genus of a `(Z/2)^m` cover of `P^1` branched over `r` points (`m >= 2`).
#[inline]
pub const fn ghs_genus(m: u32, r: u32) -> u64 {
    (1u64 << (m - 2)) * (r as u64 - 4) + 1
}

/// Irreducibility of `f` over `F_2` via Rabin test.
pub fn is_irreducible_f2(f: u64) -> bool {
    let n = deg_f2(f);
    if n == 0 {
        return false;
    }
    if n == 1 {
        return true;
    }
    let mulmod = |a: u64, b: u64| pmod_f2(pmul_f2(a, b), f);
    let xpow2k = |k: u32| -> u64 {
        let mut x = 0b10u64;
        for _ in 0..k {
            x = mulmod(x, x);
        }
        x
    };
    if xpow2k(n) != 0b10 {
        return false;
    }
    for p in 2..=n {
        if n.is_multiple_of(p)
            && (2..p).all(|d| !p.is_multiple_of(d))
            && deg_f2(pgcd_f2(f, xpow2k(n / p) ^ 0b10)) > 0
        {
            return false;
        }
    }
    true
}

/// Complete irreducible factorization of `x^n - 1` over `F_2` (for odd `n <= 15`).
pub fn factor_xn_sub_1_f2(n: u32) -> Vec<u64> {
    let mut rem = (1u64 << n) | 1;
    let mut factors = Vec::new();
    for d in 1..=n {
        let lo = 1u64 << d;
        let hi = 1u64 << (d + 1);
        for cand in lo..hi {
            if cand & 1 == 0 {
                continue;
            }
            if is_irreducible_f2(cand) {
                while pmod_f2(rem, cand) == 0 {
                    factors.push(cand);
                    rem = pdiv_f2(rem, cand);
                }
            }
        }
    }
    assert_eq!(rem, 1);
    factors
}

#[derive(Clone, Debug)]
pub struct TypeSpectrum {
    pub branch_type: &'static str,
    pub degrees: Vec<u32>,
    pub m_r_pairs: Vec<(u32, u32)>,
    pub genera: Vec<u64>,
    pub m_values: Vec<u32>,
    pub floor: u64,
    pub floor_m_r: Vec<(u32, u32)>,
}

#[derive(Clone, Debug)]
pub struct PrimeNSpectrum {
    pub n: u32,
    pub ord2_n: u32,
    pub factors_f2: Vec<u64>,
    pub divisor_degrees: Vec<u32>,
    pub types: Vec<TypeSpectrum>,
    pub non_x_line_split_t_floor: u64,
    pub non_x_line_z2_t_floor: u64,
}

/// Exhaustively enumerate all canonical `(m, r)` pairs for a given prime `n` and `K`-degree
/// branch tuple `degrees` (`(1,1,1,1)`, `(1,1,2)`, `(1,3)`, `(2,2)`, or `(4)`).
pub fn enumerate_type_spectrum(
    n: u32,
    branch_type: &'static str,
    degrees: &[u32],
) -> TypeSpectrum {
    let xn1 = (1u64 << n) | 1;
    let k = degrees.len();
    let mut pairs: BTreeSet<(u32, u32)> = BTreeSet::new();

    // Recursive enumeration over canonical orbit labels (-1 = short orbit, 0..k = free orbit id)
    #[allow(clippy::too_many_arguments)]
    fn rec_labels(
        idx: usize,
        k: usize,
        n: u32,
        xn1: u64,
        degrees: &[u32],
        labels: &mut Vec<i32>,
        next_free: i32,
        out: &mut BTreeSet<(u32, u32)>,
    ) {
        if idx == k {
            // Check same-orbit degree match
            let mut orbit_deg: BTreeMap<i32, u32> = BTreeMap::new();
            let mut members: BTreeMap<i32, Vec<usize>> = BTreeMap::new();
            for (i, &lab) in labels.iter().enumerate() {
                if lab >= 0 {
                    if let Some(&d0) = orbit_deg.get(&lab) {
                        if d0 != degrees[i] {
                            return;
                        }
                    } else {
                        orbit_deg.insert(lab, degrees[i]);
                    }
                    members.entry(lab).or_default().push(i);
                }
            }
            // Assign distinct positions in Z/n within each free orbit (first member fixed at 0 by shift symmetry)
            let free_orbits: Vec<(i32, u32, usize)> = orbit_deg
                .iter()
                .map(|(&lab, &d)| (lab, d, members[&lab].len()))
                .collect();

            let mut base_h = 1u64;
            let mut base_r = 0u32;
            for (i, &lab) in labels.iter().enumerate() {
                if lab < 0 {
                    base_h = plcm_f2(base_h, 0b11);
                    base_r += degrees[i];
                }
            }

            fn rec_orbits(
                oi: usize,
                free_orbits: &[(i32, u32, usize)],
                n: u32,
                xn1: u64,
                cur_h: u64,
                cur_r: u32,
                out: &mut BTreeSet<(u32, u32)>,
            ) {
                if oi == free_orbits.len() {
                    out.insert((deg_f2(cur_h), cur_r));
                    return;
                }
                let (_lab, deg_o, cnt) = free_orbits[oi];
                let next_r = cur_r + n * deg_o;
                // Choose `cnt` distinct positions in `0..n` with first position = 0 (cyclic symmetry)
                let mut pos = vec![0u32; cnt];
                #[allow(clippy::too_many_arguments)]
                fn choose_pos(
                    pi: usize,
                    start: u32,
                    n: u32,
                    cnt: usize,
                    pos: &mut Vec<u32>,
                    xn1: u64,
                    cur_h: u64,
                    next_r: u32,
                    oi: usize,
                    free_orbits: &[(i32, u32, usize)],
                    out: &mut BTreeSet<(u32, u32)>,
                ) {
                    if pi == cnt {
                        let mut s = 0u64;
                        for &e in pos.iter() {
                            s ^= 1u64 << e;
                        }
                        let h_o = pdiv_f2(xn1, pgcd_f2(s, xn1));
                        let next_h = plcm_f2(cur_h, h_o);
                        rec_orbits(oi + 1, free_orbits, n, xn1, next_h, next_r, out);
                        return;
                    }
                    for p in start..n {
                        pos[pi] = p;
                        choose_pos(
                            pi + 1,
                            p + 1,
                            n,
                            cnt,
                            pos,
                            xn1,
                            cur_h,
                            next_r,
                            oi,
                            free_orbits,
                            out,
                        );
                    }
                }
                pos[0] = 0;
                choose_pos(
                    1,
                    1,
                    n,
                    cnt,
                    &mut pos,
                    xn1,
                    cur_h,
                    next_r,
                    oi,
                    free_orbits,
                    out,
                );
            }

            rec_orbits(0, &free_orbits, n, xn1, base_h, base_r, out);
            return;
        }

        // Option -1: short orbit (exists iff gcd(deg, n) == 1)
        if gcd_u32(degrees[idx], n) == 1 {
            labels.push(-1);
            rec_labels(idx + 1, k, n, xn1, degrees, labels, next_free, out);
            labels.pop();
        }
        // Existing free orbits 0..next_free
        for lab in 0..next_free {
            labels.push(lab);
            rec_labels(idx + 1, k, n, xn1, degrees, labels, next_free, out);
            labels.pop();
        }
        // New free orbit `next_free`
        labels.push(next_free);
        rec_labels(idx + 1, k, n, xn1, degrees, labels, next_free + 1, out);
        labels.pop();
    }

    let mut labels = Vec::with_capacity(k);
    rec_labels(0, k, n, xn1, degrees, &mut labels, 0, &mut pairs);

    let m_r_pairs: Vec<(u32, u32)> = pairs.into_iter().collect();
    let mut genera_set: BTreeSet<u64> = BTreeSet::new();
    let mut m_set: BTreeSet<u32> = BTreeSet::new();
    for &(m, r) in &m_r_pairs {
        m_set.insert(m);
        if m >= 2 {
            genera_set.insert(ghs_genus(m, r));
        }
    }
    let genera: Vec<u64> = genera_set.into_iter().collect();
    let floor = *genera.first().expect("at least one m >= 2 configuration");
    let floor_m_r: Vec<(u32, u32)> = m_r_pairs
        .iter()
        .copied()
        .filter(|&(m, r)| m >= 2 && ghs_genus(m, r) == floor)
        .collect();

    TypeSpectrum {
        branch_type,
        degrees: degrees.to_vec(),
        m_r_pairs,
        genera,
        m_values: m_set.into_iter().collect(),
        floor,
        floor_m_r,
    }
}

pub fn compute_prime_n_spectrum(n: u32) -> PrimeNSpectrum {
    let factors_f2 = factor_xn_sub_1_f2(n);
    // All divisor degrees from subsets of irreducible factors
    let mut degs: BTreeSet<u32> = BTreeSet::new();
    let nf = factors_f2.len();
    for mask in 0u32..(1u32 << nf) {
        let mut d = 0u32;
        for (i, &f) in factors_f2.iter().enumerate() {
            if (mask >> i) & 1 == 1 {
                d += deg_f2(f);
            }
        }
        degs.insert(d);
    }

    let t_split = enumerate_type_spectrum(n, "split_x", &[1, 1, 1, 1]);
    let t_z2 = enumerate_type_spectrum(n, "Z2_x", &[1, 1, 2]);
    let t_odd = enumerate_type_spectrum(n, "odd_x", &[1, 3]);
    let t_split_t = enumerate_type_spectrum(n, "split_T_nonzero", &[2, 2]);
    let t_z2_t = enumerate_type_spectrum(n, "Z2_T_nonzero", &[4]);
    let non_x_line_split_t_floor = t_split_t.floor;
    let non_x_line_z2_t_floor = t_z2_t.floor;

    PrimeNSpectrum {
        n,
        ord2_n: ord2_mod(n),
        factors_f2,
        divisor_degrees: degs.into_iter().collect(),
        types: vec![t_split, t_z2, t_odd, t_split_t, t_z2_t],
        non_x_line_split_t_floor,
        non_x_line_z2_t_floor,
    }
}

/// Characteristic-2 `N = 7*l` classical GHS magic-number positive control.
#[derive(Clone, Debug)]
pub struct Char2ControlRow {
    pub l: u32,
    pub degree_n: u32,
    pub q: u64,
    pub modulus_bits: u64,
    pub elements_checked: u64,
    pub hist: BTreeMap<u32, u64>,
    pub predicted: BTreeMap<u32, u64>,
    pub matches_prediction: bool,
    pub ord_lcm_mismatches: u64,
}

fn find_f2_modulus(n: u32) -> u64 {
    for k in 1..n {
        let cand = (1u64 << n) | (1u64 << k) | 1;
        if is_irreducible_f2(cand) {
            return cand;
        }
    }
    for a in 3..n {
        for b in 2..a {
            for c in 1..b {
                let cand = (1u64 << n) | (1u64 << a) | (1u64 << b) | (1u64 << c) | 1;
                if is_irreducible_f2(cand) {
                    return cand;
                }
            }
        }
    }
    panic!("no irreducible F_2 polynomial of degree {n}");
}

pub fn run_char2_control(l: u32) -> Char2ControlRow {
    let n = 7 * l;
    let q = 1u64 << l;
    let modulus = find_f2_modulus(n);

    // Precompute byte lookup tables for F_2-linear Frobenius sigma(x) = x^(2^l) mod f
    let nbytes = n.div_ceil(8) as usize;
    let mut tables = vec![[0u32; 256]; nbytes];
    for (k, tab) in tables.iter_mut().enumerate() {
        for (v, slot) in tab.iter_mut().enumerate() {
            let x = (v as u64) << (8 * k);
            if x < (1u64 << n) {
                let mut cur = x;
                for _ in 0..l {
                    cur = pmod_f2(pmul_f2(cur, cur), modulus);
                }
                *slot = cur as u32;
            }
        }
    }
    let sigma = |mut a: u32| -> u32 {
        let mut r = 0u32;
        let mut k = 0usize;
        while a != 0 {
            r ^= tables[k][(a & 0xFF) as usize];
            a >>= 8;
            k += 1;
        }
        r
    };

    // Divisors of x^7 - 1 over F_2 sorted by degree
    let divs: [u64; 8] = [
        0b1,        // 1 (deg 0)
        0b11,       // x+1 (deg 1)
        0b1011,     // f1 (deg 3)
        0b1101,     // f2 (deg 3)
        0b11101,    // (x+1)*f1 (deg 4)
        0b10111,    // (x+1)*f2 (deg 4)
        0b1111111,  // f1*f2 (deg 6)
        0b10000001, // x^7+1 (deg 7)
    ];

    let const_bit = 1u32 << n;
    let mut hist: BTreeMap<u32, u64> = BTreeMap::new();
    let mut mismatches = 0u64;

    for b in 1u32..(1u32 << n) {
        let mut orb = [0u32; 7];
        orb[0] = b;
        for i in 1..7 {
            orb[i] = sigma(orb[i - 1]);
        }
        debug_assert_eq!(sigma(orb[6]), b);

        // Compute F_2-span dimension of {(1, orb[i])} via XOR Gaussian elimination
        let mut basis = [0u32; 8];
        let mut dim = 0usize;
        for &v in &orb {
            let mut w = v | const_bit;
            for &e in &basis[..dim] {
                let x = w ^ e;
                if x < w {
                    w = x;
                }
            }
            if w != 0 {
                basis[dim] = w;
                dim += 1;
            }
        }
        let m = dim as u32;
        *hist.entry(m).or_insert(0) += 1;

        // Find minimal annihilator Ord_b | (x^7 - 1)
        let mut ordb = 0u64;
        for &d in &divs {
            let mut acc = 0u32;
            for i in 0..8 {
                if (d >> i) & 1 == 1 {
                    acc ^= orb[i % 7];
                }
            }
            if acc == 0 {
                ordb = d;
                break;
            }
        }
        debug_assert!(ordb != 0);
        if deg_f2(plcm_f2(ordb, 0b11)) != m {
            mismatches += 1;
        }
    }

    let mut predicted = BTreeMap::new();
    predicted.insert(1, q - 1);
    predicted.insert(4, 2 * q.pow(4) - 2 * q);
    predicted.insert(7, q.pow(7) - 2 * q.pow(4) + q);

    Char2ControlRow {
        l,
        degree_n: n,
        q,
        modulus_bits: modulus,
        elements_checked: (1u64 << n) - 1,
        matches_prediction: hist == predicted && mismatches == 0,
        hist,
        predicted,
        ord_lcm_mismatches: mismatches,
    }
}
