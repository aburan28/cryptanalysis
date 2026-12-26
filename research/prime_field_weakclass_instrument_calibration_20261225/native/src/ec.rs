#![forbid(unsafe_code)]

use crate::prng::{SeedManifest, SplitMix64};
use std::collections::BTreeSet;

/// Modular addition mod m (for m < 2^62).
#[inline]
pub fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

/// Modular subtraction mod m.
#[inline]
pub fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { m - b + a }
}

/// Modular multiplication mod m using u128 intermediate.
#[inline]
pub fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    (((a as u128) * (b as u128)) % (m as u128)) as u64
}

/// Modular exponentiation mod m.
pub fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let mut res = 1u64;
    base %= m;
    while exp > 0 {
        if exp & 1 == 1 {
            res = mod_mul(res, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    res
}

/// Extended GCD modular inverse mod m (returns None if gcd(a, m) != 1).
pub fn mod_inv(a: u64, m: u64) -> Option<u64> {
    let a = a % m;
    if a == 0 {
        return None;
    }
    let (mut t, mut new_t) = (0i128, 1i128);
    let (mut r, mut new_r) = (m as i128, a as i128);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

/// Deterministic Miller-Rabin primality test exact for all u64.
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for &a in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

/// Tonelli-Shanks square root modulo odd prime p.
pub fn mod_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Precomputed Legendre symbol table over F_p in O(p).
pub fn legendre_table(p: u64) -> Vec<i8> {
    let pu = p as usize;
    let mut tbl = vec![-1i8; pu];
    tbl[0] = 0;
    for x in 1..=(pu / 2) {
        let sq = ((x as u64 * x as u64) % p) as usize;
        tbl[sq] = 1;
    }
    tbl
}

/// Exact O(p) point count #E(F_p) for y^2 = x^3 + a x + b using precomputed Legendre table.
pub fn count_points_exact(p: u64, a: u64, b: u64, leg: &[i8]) -> u64 {
    let mut acc: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = (x * x) % p;
        let x3 = (x2 * x) % p;
        let rhs = (x3 + a * x + b) % p;
        acc += leg[rhs as usize] as i64;
    }
    acc as u64
}

/// Exact j-invariant of y^2 = x^3 + a x + b mod p (returns None if singular).
pub fn j_invariant(p: u64, a: u64, b: u64) -> Option<u64> {
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let term1 = mod_mul(4, a3, p);
    let term2 = mod_mul(27, b2, p);
    let delta = mod_add(term1, term2, p);
    let inv = mod_inv(delta, p)?;
    let num = mod_mul(1728 % p, term1, p);
    Some(mod_mul(num, inv, p))
}

/// Multiplicative order of p mod n up to `cap` (returns None if gcd(p, n) != 1 or order > cap).
pub fn embedding_degree_bounded(p: u64, n: u64, cap: u32) -> Option<u32> {
    let base = p % n;
    if base == 0 {
        return None;
    }
    let mut cur = 1u64;
    for k in 1..=cap {
        cur = mod_mul(cur, base, n);
        if cur == 1 {
            return Some(k);
        }
    }
    None
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CurveClass {
    ClassAAnomalous,
    ClassBMntSmallK,
    ClassCJ0Cm,
    ClassDGeneric,
    ClassDAaNull,
}

impl CurveClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            CurveClass::ClassAAnomalous => "ClassA_Anomalous",
            CurveClass::ClassBMntSmallK => "ClassB_MNT_SmallK",
            CurveClass::ClassCJ0Cm => "ClassC_J0_CM",
            CurveClass::ClassDGeneric => "ClassD_Generic_Ref",
            CurveClass::ClassDAaNull => "ClassD_AA_Null",
        }
    }
}

#[derive(Clone, Debug)]
pub struct CurveInstance {
    pub class: CurveClass,
    pub index_in_class: usize,
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n: u64,
    pub trace: i64,
    pub j_inv: u64,
    pub embedding_k: Option<u32>,
    pub gen: EcPoint,
    /// Primitive cube root of unity beta in F_p^* for Class C (j=0, p == 1 mod 3).
    pub beta_fp: Option<u64>,
    /// Eigenvalue lambda mod N of phi(x, y) = (beta*x, y) on Class C.
    pub lambda_fn: Option<u64>,
}

impl CurveInstance {
    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let p = self.p;
        match (p1, p2) {
            (EcPoint::Infinity, q) | (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return EcPoint::Infinity;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, p), p), self.a, p);
                    let den = mod_add(y1, y1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("odd prime 2y != 0"), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    let lam = mod_mul(num, mod_inv(den, p).expect("x1 != x2"), p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    /// Build exact table of x([k]G) for k in 0..N (index 0 = u64::MAX for Infinity).
    pub fn build_x_table(&self) -> Vec<u64> {
        let n = self.n as usize;
        let mut xs = vec![u64::MAX; n];
        let mut cur = self.gen;
        for slot in xs.iter_mut().skip(1) {
            match cur {
                EcPoint::Affine(x, _) => *slot = x,
                EcPoint::Infinity => panic!("generator order mismatch before N"),
            }
            cur = self.add(cur, self.gen);
        }
        assert_eq!(cur, EcPoint::Infinity, "order verification failed");
        xs
    }
}

/// Sample a deterministic non-infinity generator point on a prime-order curve.
fn find_generator(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> EcPoint {
    loop {
        let x = 1 + rng.gen_range(p - 1);
        let rhs = mod_add(
            mod_add(mod_mul(mod_mul(x, x, p), x, p), mod_mul(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            continue;
        }
        if let Some(y) = mod_sqrt(rhs, p) {
            if y != 0 {
                return EcPoint::Affine(x, y);
            }
        }
    }
}

/// Fast curve point test: checks whether `[target_n] P == Infinity` for random point P.
fn quick_order_matches(p: u64, a: u64, b: u64, target_n: u64, rng: &mut SplitMix64) -> bool {
    let pt = find_generator(p, a, b, rng);
    let tmp = CurveInstance {
        class: CurveClass::ClassDGeneric,
        index_in_class: 0,
        bits: 64 - p.leading_zeros(),
        p,
        a,
        b,
        n: target_n,
        trace: (p as i64) + 1 - (target_n as i64),
        j_inv: 0,
        embedding_k: None,
        gen: pt,
        beta_fp: None,
        lambda_fn: None,
    };
    tmp.mul(pt, target_n) == EcPoint::Infinity
}

fn find_random_prime_in_bits(bits: u32, mod3_eq1: bool, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let span = lo;
    loop {
        let cand = (lo + rng.gen_range(span)) | 1;
        if mod3_eq1 && cand % 3 != 1 {
            continue;
        }
        if is_prime(cand) {
            return cand;
        }
    }
}

/// Generate a curve of exact prime order `target_n` over `p` with `j != 0, 1728` and distinct `(p, j)`.
#[allow(clippy::too_many_arguments)]
fn find_curve_for_p_and_n(
    class: CurveClass,
    index_in_class: usize,
    bits: u32,
    p: u64,
    target_n: u64,
    embedding_k: Option<u32>,
    used_pj: &mut BTreeSet<(u64, u64)>,
    rng: &mut SplitMix64,
) -> CurveInstance {
    let leg = legendre_table(p);
    loop {
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let Some(j) = j_invariant(p, a, b) else {
            continue;
        };
        if j == 0 || j == 1728 % p || used_pj.contains(&(p, j)) {
            continue;
        }
        if !quick_order_matches(p, a, b, target_n, rng) {
            continue;
        }
        let exact_n = count_points_exact(p, a, b, &leg);
        if exact_n != target_n {
            continue;
        }
        used_pj.insert((p, j));
        let gen = find_generator(p, a, b, rng);
        return CurveInstance {
            class,
            index_in_class,
            bits,
            p,
            a,
            b,
            n: exact_n,
            trace: (p as i64) + 1 - (exact_n as i64),
            j_inv: j,
            embedding_k,
            gen,
            beta_fp: None,
            lambda_fn: None,
        };
    }
}

/// Enumerate all strictly prime-order (p, N, t) pairs in 12..16b with exact embedding degree k in {3, 4, 6}.
fn enumerate_mnt_pairs() -> [Vec<(u32, u64, u64, u32)>; 3] {
    let ks = [3u32, 4, 6];
    let mut out = [Vec::new(), Vec::new(), Vec::new()];
    for (idx, &k) in ks.iter().enumerate() {
        let mut seen = BTreeSet::new();
        for c in 1i64..=4 {
            for t in -600i64..=600 {
                let num = match k {
                    3 => t * t - t + 1,
                    4 => t * t - 2 * t + 2,
                    6 => t * t - 3 * t + 3,
                    _ => unreachable!(),
                };
                if num <= 0 || num % c != 0 {
                    continue;
                }
                let n = (num / c) as u64;
                let p_i64 = (n as i64) + t - 1;
                if p_i64 <= 2048 || p_i64 >= 65536 {
                    continue;
                }
                let p = p_i64 as u64;
                if (t * t) as u64 >= 4 * p {
                    continue;
                }
                if is_prime(p) && is_prime(n) && embedding_degree_bounded(p, n, 6) == Some(k) {
                    let bits = 64 - p.leading_zeros();
                    if (12..=16).contains(&bits) && seen.insert((p, n)) {
                        out[idx].push((bits, p, n, k));
                    }
                }
            }
        }
        out[idx].sort();
    }
    out
}

/// Generate all 240 strictly prime-order curves (48 each for Classes A, B, C, D, and D_AA).
pub fn generate_all_curves(manifest: &SeedManifest) -> Vec<CurveInstance> {
    let mut all = Vec::with_capacity(manifest.curves_per_class * 5);
    let mut used_pj: BTreeSet<(u64, u64)> = BTreeSet::new();

    // -------------------------------------------------------------------------
    // Class A: 48 strictly prime-order anomalous curves (#E(F_p) = p, t = 1)
    // -------------------------------------------------------------------------
    {
        let mut rng = manifest.rng("class_a_anomalous_gen");
        let mut used_p = BTreeSet::new();
        let mut idx = 0usize;
        for &(bits, count) in &manifest.bit_schedule {
            for _ in 0..count {
                let p = loop {
                    let cand = find_random_prime_in_bits(bits, false, &mut rng);
                    if used_p.insert(cand) {
                        break cand;
                    }
                };
                let c = find_curve_for_p_and_n(
                    CurveClass::ClassAAnomalous,
                    idx,
                    bits,
                    p,
                    p,
                    None,
                    &mut used_pj,
                    &mut rng,
                );
                assert_eq!(c.n, c.p);
                assert_eq!(c.trace, 1);
                all.push(c);
                idx += 1;
            }
        }
    }

    // -------------------------------------------------------------------------
    // Class B: 48 strictly prime-order MNT / small-k curves (16 each k=3,4,6)
    // matching exact bit schedule [8, 10, 10, 10, 10] across 12..16b.
    // -------------------------------------------------------------------------
    {
        let mut rng = manifest.rng("class_b_mnt_k346_gen");
        let mnt_by_k = enumerate_mnt_pairs();
        // Exact per-bit quotas for (k=3, k=4, k=6) summing to [8,10,10,10,10] and [16,16,16].
        let quotas: [(u32, [usize; 3]); 5] = [
            (12, [4, 2, 2]),
            (13, [4, 3, 3]),
            (14, [2, 4, 4]),
            (15, [4, 3, 3]),
            (16, [2, 4, 4]),
        ];
        let mut idx = 0usize;
        for (bits, k_counts) in quotas {
            for (ki, &need) in k_counts.iter().enumerate() {
                let mut pool: Vec<(u64, u64, u32)> = mnt_by_k[ki]
                    .iter()
                    .filter(|&&(b, _, _, _)| b == bits)
                    .map(|&(_, p, n, k)| (p, n, k))
                    .collect();
                assert!(!pool.is_empty(), "empty MNT pool for b={} k_idx={}", bits, ki);
                rng.shuffle(&mut pool);
                for slot in 0..need {
                    let (p, n, k) = pool[slot % pool.len()];
                    let c = find_curve_for_p_and_n(
                        CurveClass::ClassBMntSmallK,
                        idx,
                        bits,
                        p,
                        n,
                        Some(k),
                        &mut used_pj,
                        &mut rng,
                    );
                    assert_eq!(c.embedding_k, Some(k));
                    assert!(is_prime(c.n));
                    all.push(c);
                    idx += 1;
                }
            }
        }
    }

    // -------------------------------------------------------------------------
    // Class C: 48 strictly prime-order j=0 CM curves (y^2 = x^3 + b, p == 1 mod 3, k > 20)
    // -------------------------------------------------------------------------
    {
        let mut rng = manifest.rng("class_c_j0_cm_gen");
        let mut used_p = BTreeSet::new();
        let mut idx = 0usize;
        for &(bits, count) in &manifest.bit_schedule {
            for _ in 0..count {
                let curve = loop {
                    let p = find_random_prime_in_bits(bits, true, &mut rng);
                    if used_p.contains(&p) {
                        continue;
                    }
                    let leg = legendre_table(p);
                    let mut found_curve = None;
                    for b in 1..=24u64 {
                        let b_mod = b % p;
                        if b_mod == 0 {
                            continue;
                        }
                        let n = count_points_exact(p, 0, b_mod, &leg);
                        if n == p || !is_prime(n) || n % 3 != 1 {
                            continue;
                        }
                        if embedding_degree_bounded(p, n, 20).is_some() {
                            continue;
                        }
                        // Primitive cube root of unity beta in F_p^*
                        let mut beta = 0u64;
                        for g in 2..p {
                            let cand = mod_pow(g, (p - 1) / 3, p);
                            if cand != 1 {
                                beta = cand;
                                break;
                            }
                        }
                        let gen = find_generator(p, 0, b_mod, &mut rng);
                        let EcPoint::Affine(gx, gy) = gen else {
                            unreachable!()
                        };
                        let phi_g = EcPoint::Affine(mod_mul(beta, gx, p), gy);
                        // Find eigenvalue lambda in Z/NZ of phi(G) = [lambda]G (lambda^2 + lambda + 1 == 0 mod N)
                        let mut lam = 0u64;
                        for g in 2..n {
                            let cand = mod_pow(g, (n - 1) / 3, n);
                            if cand != 1 {
                                lam = cand;
                                break;
                            }
                        }
                        let mut c = CurveInstance {
                            class: CurveClass::ClassCJ0Cm,
                            index_in_class: idx,
                            bits,
                            p,
                            a: 0,
                            b: b_mod,
                            n,
                            trace: (p as i64) + 1 - (n as i64),
                            j_inv: 0,
                            embedding_k: None,
                            gen,
                            beta_fp: Some(beta),
                            lambda_fn: Some(lam),
                        };
                        if c.mul(gen, lam) != phi_g {
                            let lam2 = mod_mul(lam, lam, n);
                            assert_eq!(c.mul(gen, lam2), phi_g, "lambda mismatch for j=0 CM");
                            c.lambda_fn = Some(lam2);
                        }
                        found_curve = Some(c);
                        break;
                    }
                    if let Some(c) = found_curve {
                        used_p.insert(p);
                        break c;
                    }
                };
                all.push(curve);
                idx += 1;
            }
        }
    }

    // -------------------------------------------------------------------------
    // Class D (Generic Reference) & Class D_AA (A/A Null Calibration): 48 each
    // -------------------------------------------------------------------------
    for (class, stream_name) in [
        (CurveClass::ClassDGeneric, "class_d_generic_ref_gen"),
        (CurveClass::ClassDAaNull, "class_d_aa_null_gen"),
    ] {
        let mut rng = manifest.rng(stream_name);
        let mut used_p = BTreeSet::new();
        let mut idx = 0usize;
        for &(bits, count) in &manifest.bit_schedule {
            for _ in 0..count {
                let curve = loop {
                    let p = find_random_prime_in_bits(bits, false, &mut rng);
                    if used_p.contains(&p) {
                        continue;
                    }
                    let leg = legendre_table(p);
                    let mut found = None;
                    for _ in 0..32 {
                        let a = 1 + rng.gen_range(p - 1);
                        let b = 1 + rng.gen_range(p - 1);
                        let Some(j) = j_invariant(p, a, b) else {
                            continue;
                        };
                        if j == 0 || j == 1728 % p || used_pj.contains(&(p, j)) {
                            continue;
                        }
                        let n = count_points_exact(p, a, b, &leg);
                        if n == p || !is_prime(n) {
                            continue;
                        }
                        if embedding_degree_bounded(p, n, 20).is_some() {
                            continue;
                        }
                        used_pj.insert((p, j));
                        let gen = find_generator(p, a, b, &mut rng);
                        found = Some(CurveInstance {
                            class,
                            index_in_class: idx,
                            bits,
                            p,
                            a,
                            b,
                            n,
                            trace: (p as i64) + 1 - (n as i64),
                            j_inv: j,
                            embedding_k: None,
                            gen,
                            beta_fp: None,
                            lambda_fn: None,
                        });
                        break;
                    }
                    if let Some(c) = found {
                        used_p.insert(p);
                        break c;
                    }
                };
                all.push(curve);
                idx += 1;
            }
        }
    }

    all
}
