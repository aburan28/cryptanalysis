#![forbid(unsafe_code)]
//! Wave 8A — Cross-Math L1 + Mythos M1 (`L1-M1-QUENCHED-SIDON-20261221`)
//! Exact all-target decomposition multiplicity census N_m(Q), quenched cumulants
//! kappa_1..kappa_4, TV(N_m, Poisson(lambda)), degree-d polynomial/Legendre
//! coordinate tilt predictor G_hat, and Bose-Chowla/greedy Sidon B_m yield ceiling.

use std::env;
use std::fs;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122101;
const PRIMES: [u64; 3] = [4099, 16411, 65537];
const CURVES_PER_PRIME: usize = 2;

// Radix-2 NTT prime: 998244353 = 119 * 2^23 + 1, primitive root g = 3.
const NTT_MOD: u64 = 998_244_353;
const NTT_ROOT: u64 = 3;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum BaseKind {
    XInterval,
    KummerDickson,
    SidonBm,
    RandomNegClosed,
}

impl BaseKind {
    const ALL: [BaseKind; 4] = [
        BaseKind::XInterval,
        BaseKind::KummerDickson,
        BaseKind::SidonBm,
        BaseKind::RandomNegClosed,
    ];

    fn name(self) -> &'static str {
        match self {
            BaseKind::XInterval => "x_interval",
            BaseKind::KummerDickson => "kummer_dickson",
            BaseKind::SidonBm => "sidon_bm",
            BaseKind::RandomNegClosed => "random_negclosed",
        }
    }

    fn is_coordinate_base(self) -> bool {
        matches!(self, BaseKind::XInterval | BaseKind::KummerDickson)
    }
}

#[derive(Clone)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
}

#[inline]
fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m {
        s - m
    } else {
        s
    }
}

#[inline]
fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        a + m - b
    }
}

#[inline]
fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

fn mod_pow(mut base: u64, mut exp: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    base %= m;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = mod_mul(acc, base, m);
        }
        base = mod_mul(base, base, m);
        exp >>= 1;
    }
    acc
}

fn mod_inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    mod_pow(a, p - 2, p)
}

fn legendre_symbol(a: u64, p: u64) -> i64 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let t = mod_pow(a, (p - 1) / 2, p);
    if t == 1 {
        1
    } else {
        -1
    }
}

/// Tonelli-Shanks modular square root returning the canonical root `1 <= y <= (p-1)/2`
/// when `a` is a non-zero quadratic residue modulo odd prime `p`, or `Some(0)` if `a == 0`.
fn mod_sqrt_canonical(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if legendre_symbol(a, p) != 1 {
        return None;
    }
    let y = if p % 4 == 3 {
        mod_pow(a, (p + 1) / 4, p)
    } else {
        let mut q = p - 1;
        let mut s = 0u32;
        while q.is_multiple_of(2) {
            q /= 2;
            s += 1;
        }
        let mut z = 2u64;
        while legendre_symbol(z, p) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = mod_pow(z, q, p);
        let mut t = mod_pow(a, q, p);
        let mut r = mod_pow(a, q.div_ceil(2), p);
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
        r
    };
    let canon = if y <= (p - 1) / 2 { y } else { p - y };
    debug_assert_eq!(mod_mul(canon, canon, p), a);
    Some(canon)
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn floor_sqrt(n: u64) -> usize {
    let mut x = (n as f64).sqrt() as u64;
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    x as usize
}

fn floor_cbrt(n: u64) -> usize {
    let mut x = (n as f64).cbrt() as u64;
    while (x + 1).saturating_mul(x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    while x.saturating_mul(x).saturating_mul(x) > n {
        x -= 1;
    }
    x as usize
}

fn binom(n: usize, m: usize) -> u64 {
    match m {
        2 => {
            if n < 2 {
                0
            } else {
                (n as u64) * ((n - 1) as u64) / 2
            }
        }
        3 => {
            if n < 3 {
                0
            } else {
                (n as u64) * ((n - 1) as u64) * ((n - 2) as u64) / 6
            }
        }
        _ => panic!("unsupported arity m={m}"),
    }
}

/// Affine point addition on `y^2 = x^3 + 3x + b` over `F_p`.
fn ec_add(p1: Option<(u64, u64)>, p2: Option<(u64, u64)>, p: u64) -> Option<(u64, u64)> {
    let (x1, y1) = match p1 {
        Some(pt) => pt,
        None => return p2,
    };
    let (x2, y2) = match p2 {
        Some(pt) => pt,
        None => return Some((x1, y1)),
    };
    if x1 == x2 {
        if mod_add(y1, y2, p) == 0 {
            return None;
        }
        // Tangent slope: (3 x1^2 + 3) / (2 y1)
        let x1_sq = mod_mul(x1, x1, p);
        let num = mod_add(mod_mul(3 % p, x1_sq, p), 3 % p, p);
        let den = mod_inv(mod_add(y1, y1, p), p);
        let lam = mod_mul(num, den, p);
        let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
        Some((x3, y3))
    } else {
        let num = mod_sub(y2, y1, p);
        let den = mod_inv(mod_sub(x2, x1, p), p);
        let lam = mod_mul(num, den, p);
        let x3 = mod_sub(mod_mul(lam, lam, p), mod_add(x1, x2, p), p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
        Some((x3, y3))
    }
}

#[derive(Clone)]
struct CurveInstance {
    p: u64,
    curve_idx: usize,
    b: u64,
    r: usize,
    gen: (u64, u64),
    /// `points_by_log[k] = [k]G` for `0 <= k < r` (`points_by_log[0] = None`).
    points_by_log: Vec<Option<(u64, u64)>>,
    /// For each `x in 0..p`, `Some((canon_y, log_of_canon_y))` when `x` is on `E(F_p)`.
    abscissa_table: Vec<Option<(u64, usize)>>,
    /// Sorted curve abscissae `x_0 < x_1 < ... < x_{(r-1)/2 - 1}` with `(x, log_pos, log_neg)`.
    sorted_abscissae: Vec<(u64, usize, usize)>,
}

fn curve_rhs(x: u64, b: u64, p: u64) -> u64 {
    let x2 = mod_mul(x, x, p);
    let x3 = mod_mul(x2, x, p);
    let ax = mod_mul(3 % p, x, p);
    mod_add(mod_add(x3, ax, p), b % p, p)
}

fn select_curves(p: u64, want: usize) -> Vec<CurveInstance> {
    let mut out = Vec::with_capacity(want);
    for b in 1..p {
        // Nonsingular check: 4 * 3^3 + 27 * b^2 != 0 mod p (and b != 0 => j != 1728, a = 3 => j != 0).
        let disc_term = mod_add(108 % p, mod_mul(27 % p, mod_mul(b, b, p), p), p);
        if disc_term == 0 {
            continue;
        }
        let mut count = 1u64; // point at infinity
        let mut first_gen: Option<(u64, u64)> = None;
        for x in 0..p {
            let rhs = curve_rhs(x, b, p);
            let leg = legendre_symbol(rhs, p);
            if leg == 1 {
                count += 2;
                if first_gen.is_none() {
                    let y = mod_sqrt_canonical(rhs, p).expect("QR must have root");
                    first_gen = Some((x, y));
                }
            } else if leg == 0 {
                count += 1;
            }
        }
        if count == p || !is_prime(count) {
            continue;
        }
        let r = count as usize;
        let gen = first_gen.expect("prime-order curve r >= 5 has affine point");
        let mut points_by_log = Vec::with_capacity(r);
        let mut abscissa_table: Vec<Option<(u64, usize)>> = vec![None; p as usize];
        let mut cur: Option<(u64, u64)> = None;
        for k in 0..r {
            points_by_log.push(cur);
            if let Some((x, y)) = cur {
                debug_assert_eq!(mod_mul(y, y, p), curve_rhs(x, b, p));
                if y <= (p - 1) / 2 {
                    abscissa_table[x as usize] = Some((y, k));
                }
            }
            cur = ec_add(cur, Some(gen), p);
        }
        assert!(cur.is_none(), "[r]G must equal O");

        let mut sorted_abscissae = Vec::with_capacity((r - 1) / 2);
        for x in 0..p {
            if let Some((_y, k_pos)) = abscissa_table[x as usize] {
                let k_neg = r - k_pos;
                sorted_abscissae.push((x, k_pos, k_neg));
            }
        }
        assert_eq!(sorted_abscissae.len(), (r - 1) / 2);

        let curve_idx = out.len();
        out.push(CurveInstance {
            p,
            curve_idx,
            b,
            r,
            gen,
            points_by_log,
            abscissa_table,
            sorted_abscissae,
        });
        if out.len() == want {
            break;
        }
    }
    assert_eq!(out.len(), want, "failed to find {want} prime-order curves at p={p}");
    out
}

fn prime_factors_unique(mut n: u64) -> Vec<u64> {
    let mut factors = Vec::new();
    let mut d = 2u64;
    while d * d <= n {
        if n.is_multiple_of(d) {
            factors.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        factors.push(n);
    }
    factors
}

/// Multiply two elements in `F_q[t] / (t^2 + c1 t + c0)`.
fn fq2_mul(a: [u64; 2], b: [u64; 2], c0: u64, c1: u64, q: u64) -> [u64; 2] {
    let p0 = (a[0] * b[0]) % q;
    let p1 = (a[0] * b[1] + a[1] * b[0]) % q;
    let p2 = (a[1] * b[1]) % q;
    // t^2 = -c1 t - c0
    let r0 = (p0 + q - (p2 * c0) % q) % q;
    let r1 = (p1 + q - (p2 * c1) % q) % q;
    [r0, r1]
}

fn fq2_pow(mut base: [u64; 2], mut exp: u64, c0: u64, c1: u64, q: u64) -> [u64; 2] {
    let mut acc = [1u64, 0u64];
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fq2_mul(acc, base, c0, c1, q);
        }
        base = fq2_mul(base, base, c0, c1, q);
        exp >>= 1;
    }
    acc
}

/// Multiply two elements in `F_q[t] / (t^3 + c2 t^2 + c1 t + c0)`.
fn fq3_mul(a: [u64; 3], b: [u64; 3], c0: u64, c1: u64, c2: u64, q: u64) -> [u64; 3] {
    let mut prod = [0u64; 5];
    for i in 0..3 {
        for j in 0..3 {
            prod[i + j] = (prod[i + j] + a[i] * b[j]) % q;
        }
    }
    // Reduce prod[4] t^4 and prod[3] t^3 via t^3 = -c2 t^2 - c1 t - c0.
    for deg in (3..=4).rev() {
        let lead = prod[deg];
        if lead != 0 {
            prod[deg - 1] = (prod[deg - 1] + q - (lead * c2) % q) % q;
            prod[deg - 2] = (prod[deg - 2] + q - (lead * c1) % q) % q;
            prod[deg - 3] = (prod[deg - 3] + q - (lead * c0) % q) % q;
        }
    }
    [prod[0], prod[1], prod[2]]
}

fn fq3_pow(mut base: [u64; 3], mut exp: u64, c0: u64, c1: u64, c2: u64, q: u64) -> [u64; 3] {
    let mut acc = [1u64, 0u64, 0u64];
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fq3_mul(acc, base, c0, c1, c2, q);
        }
        base = fq3_mul(base, base, c0, c1, c2, q);
        exp >>= 1;
    }
    acc
}

/// Construct Bose-Chowla `B_2` set `D_2(q) = {1 <= a <= q^2 - 1 : theta^a - theta in F_q}`.
fn bose_chowla_b2(q: u64) -> Vec<usize> {
    let ord = q * q - 1;
    let pfs = prime_factors_unique(ord);
    let theta = [0u64, 1u64];
    for c1 in 0..q {
        for c0 in 1..q {
            if fq2_pow(theta, ord, c0, c1, q) != [1, 0] {
                continue;
            }
            if pfs
                .iter()
                .all(|&pf| fq2_pow(theta, ord / pf, c0, c1, q) != [1, 0])
            {
                let mut set = Vec::with_capacity(q as usize);
                let mut cur = [1u64, 0u64];
                for a in 1..=ord {
                    cur = fq2_mul(cur, theta, c0, c1, q);
                    if cur[1] == 1 {
                        set.push(a as usize);
                    }
                }
                set.sort_unstable();
                assert_eq!(set.len(), q as usize);
                return set;
            }
        }
    }
    panic!("no primitive quadratic polynomial found for q={q}");
}

/// Construct Bose-Chowla `B_3` set `D_3(q) = {1 <= a <= q^3 - 1 : theta^a - theta in F_q}`.
fn bose_chowla_b3(q: u64) -> Vec<usize> {
    let ord = q * q * q - 1;
    let pfs = prime_factors_unique(ord);
    let theta = [0u64, 1u64, 0u64];
    for c2 in 0..q {
        for c1 in 0..q {
            for c0 in 1..q {
                if fq3_pow(theta, ord, c0, c1, c2, q) != [1, 0, 0] {
                    continue;
                }
                if pfs
                    .iter()
                    .all(|&pf| fq3_pow(theta, ord / pf, c0, c1, c2, q) != [1, 0, 0])
                {
                    let mut set = Vec::with_capacity(q as usize);
                    let mut cur = [1u64, 0u64, 0u64];
                    for a in 1..=ord {
                        cur = fq3_mul(cur, theta, c0, c1, c2, q);
                        if cur[1] == 1 && cur[2] == 0 {
                            set.push(a as usize);
                        }
                    }
                    set.sort_unstable();
                    assert_eq!(set.len(), q as usize);
                    return set;
                }
            }
        }
    }
    panic!("no primitive cubic polynomial found for q={q}");
}

/// Build Bose-Chowla + deterministic greedy collision-free Sidon `B_m` set in `(Z/rZ) \ {0}`
/// capped at budget `b_cap`.
fn build_sidon_bm_logs(r: usize, m: usize, b_cap: usize) -> Vec<usize> {
    assert!(m == 2 || m == 3);
    // Find largest prime q <= b_cap with m * (q^m - 1) < r.
    let mut best_q: Option<u64> = None;
    for cand_q in (2..=(b_cap as u64)).rev() {
        if !is_prime(cand_q) {
            continue;
        }
        let qm_minus_1 = if m == 2 {
            cand_q.saturating_mul(cand_q).saturating_sub(1)
        } else {
            cand_q
                .saturating_mul(cand_q)
                .saturating_mul(cand_q)
                .saturating_sub(1)
        };
        if (m as u64).saturating_mul(qm_minus_1) < (r as u64) {
            best_q = Some(cand_q);
            break;
        }
    }

    let mut logs: Vec<usize> = match best_q {
        Some(q) if m == 2 => bose_chowla_b2(q),
        Some(q) => bose_chowla_b3(q),
        None => Vec::new(),
    };
    let mut in_set = vec![false; r];
    for &a in &logs {
        assert!(a > 0 && a < r && !in_set[a]);
        in_set[a] = true;
    }

    if m == 2 {
        let mut used_sums = vec![false; r];
        for i in 0..logs.len() {
            for j in (i + 1)..logs.len() {
                let s = (logs[i] + logs[j]) % r;
                assert!(!used_sums[s], "Bose-Chowla B2 seed had collision");
                used_sums[s] = true;
            }
        }
        for cand in 1..r {
            if logs.len() >= b_cap {
                break;
            }
            if in_set[cand] {
                continue;
            }
            let mut ok = true;
            for &u in &logs {
                let s = (cand + u) % r;
                if used_sums[s] {
                    ok = false;
                    break;
                }
            }
            if ok {
                for &u in &logs {
                    used_sums[(cand + u) % r] = true;
                }
                in_set[cand] = true;
                logs.push(cand);
            }
        }
    } else {
        let mut used_sums3 = vec![false; r];
        let mut pair_sums: Vec<usize> = Vec::new();
        for i in 0..logs.len() {
            for j in (i + 1)..logs.len() {
                pair_sums.push((logs[i] + logs[j]) % r);
                for k in (j + 1)..logs.len() {
                    let s = (logs[i] + logs[j] + logs[k]) % r;
                    assert!(!used_sums3[s], "Bose-Chowla B3 seed had collision");
                    used_sums3[s] = true;
                }
            }
        }
        let mut stamp = vec![0u32; r];
        let mut cur_stamp = 0u32;
        for cand in 1..r {
            if logs.len() >= b_cap {
                break;
            }
            if in_set[cand] {
                continue;
            }
            cur_stamp = cur_stamp.wrapping_add(1);
            let mut ok = true;
            for &ps in &pair_sums {
                let s = (cand + ps) % r;
                if used_sums3[s] || stamp[s] == cur_stamp {
                    ok = false;
                    break;
                }
                stamp[s] = cur_stamp;
            }
            if ok {
                for &ps in &pair_sums {
                    used_sums3[(cand + ps) % r] = true;
                }
                for &u in &logs {
                    pair_sums.push((cand + u) % r);
                }
                in_set[cand] = true;
                logs.push(cand);
            }
        }
    }

    logs.sort_unstable();
    logs
}

fn build_factor_base_logs(
    curve: &CurveInstance,
    kind: BaseKind,
    m: usize,
    b_budget: usize,
    extra_seed_salt: u64,
) -> Vec<usize> {
    match kind {
        BaseKind::XInterval => {
            let mut logs = Vec::with_capacity(b_budget);
            for &( _x, k_pos, _k_neg) in curve.sorted_abscissae.iter().take(b_budget) {
                logs.push(k_pos);
            }
            assert_eq!(logs.len(), b_budget);
            logs.sort_unstable();
            logs
        }
        BaseKind::KummerDickson => {
            let mut logs = Vec::with_capacity(b_budget);
            let mut used_x = vec![false; curve.p as usize];
            for u in 0..=((curve.p - 1) / 2) {
                if logs.len() >= b_budget {
                    break;
                }
                let x = mod_sub(mod_mul(u, u, curve.p), 2 % curve.p, curve.p);
                if used_x[x as usize] {
                    continue;
                }
                used_x[x as usize] = true;
                if let Some((y, k_pos)) = curve.abscissa_table[x as usize] {
                    if y != 0 {
                        logs.push(k_pos);
                    }
                }
            }
            assert_eq!(
                logs.len(),
                b_budget,
                "kummer_dickson underfilled at p={}",
                curve.p
            );
            logs.sort_unstable();
            logs
        }
        BaseKind::SidonBm => build_sidon_bm_logs(curve.r, m, b_budget),
        BaseKind::RandomNegClosed => {
            let pairs_needed = b_budget / 2;
            let total_pairs = (curve.r - 1) / 2;
            assert!(pairs_needed <= total_pairs);
            let mut pool: Vec<usize> = (1..=total_pairs).collect();
            let seed = ROOT_SEED
                ^ curve.p.wrapping_mul(0x9e37_79b9_7f4a_7c15)
                ^ (curve.curve_idx as u64).wrapping_mul(0xbf58_476d_1ce4_e5b9)
                ^ (m as u64).wrapping_mul(0x94d0_49bb_1331_11eb)
                ^ extra_seed_salt;
            let mut rng = SplitMix64::new(seed);
            for i in 0..pairs_needed {
                let rem = total_pairs - i;
                let j = i + ((rng.next_u64() as usize) % rem);
                pool.swap(i, j);
            }
            let mut logs = Vec::with_capacity(2 * pairs_needed);
            for &a in pool.iter().take(pairs_needed) {
                logs.push(a);
                logs.push(curve.r - a);
            }
            logs.sort_unstable();
            logs
        }
    }
}

/// Iterative radix-2 Cooley-Tukey NTT modulo `NTT_MOD = 998244353`.
fn ntt(a: &mut [u64], invert: bool) {
    let n = a.len();
    debug_assert!(n.is_power_of_two());
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while (j & bit) != 0 {
            j ^= bit;
            bit >>= 1;
        }
        j ^= bit;
        if i < j {
            a.swap(i, j);
        }
    }

    let mut len = 2usize;
    while len <= n {
        let half = len / 2;
        let exp = (NTT_MOD - 1) / (len as u64);
        let mut wlen = mod_pow(NTT_ROOT, exp, NTT_MOD);
        if invert {
            wlen = mod_inv(wlen, NTT_MOD);
        }
        for i in (0..n).step_by(len) {
            let mut w = 1u64;
            for k in 0..half {
                let u = a[i + k];
                let v = mod_mul(a[i + k + half], w, NTT_MOD);
                a[i + k] = mod_add(u, v, NTT_MOD);
                a[i + k + half] = mod_sub(u, v, NTT_MOD);
                w = mod_mul(w, wlen, NTT_MOD);
            }
        }
        len <<= 1;
    }

    if invert {
        let n_inv = mod_inv(n as u64, NTT_MOD);
        for x in a.iter_mut() {
            *x = mod_mul(*x, n_inv, NTT_MOD);
        }
    }
}

/// Exact integer cyclic convolution modulo `X^r - 1` via linear NTT + cyclic folding.
fn cyclic_conv_exact(a: &[u64], b: &[u64], r: usize) -> Vec<u64> {
    assert_eq!(a.len(), r);
    assert_eq!(b.len(), r);
    let n_fft = (2 * r).next_power_of_two();
    let mut fa = vec![0u64; n_fft];
    let mut fb = vec![0u64; n_fft];
    for i in 0..r {
        debug_assert!(a[i] < NTT_MOD);
        debug_assert!(b[i] < NTT_MOD);
        fa[i] = a[i];
        fb[i] = b[i];
    }
    ntt(&mut fa, false);
    ntt(&mut fb, false);
    for i in 0..n_fft {
        fa[i] = mod_mul(fa[i], fb[i], NTT_MOD);
    }
    ntt(&mut fa, true);
    let mut out = vec![0u64; r];
    for (idx, &val) in fa.iter().take(2 * r - 1).enumerate() {
        out[idx % r] += val;
    }
    out
}

/// Exact all-target unordered `m`-subset census `N_m(Q)` via cyclic NTT + Newton identities.
fn census_ntt(logs: &[usize], r: usize, m: usize) -> Vec<u64> {
    let mut a1 = vec![0u64; r];
    let mut a2 = vec![0u64; r];
    for &v in logs {
        assert!(v < r && a1[v] == 0, "factor base must be a set of distinct points");
        a1[v] = 1;
        a2[(2 * v) % r] += 1;
    }
    let c11 = cyclic_conv_exact(&a1, &a1, r);
    if m == 2 {
        let mut n2 = vec![0u64; r];
        for q in 0..r {
            assert!(c11[q] >= a2[q] && (c11[q] - a2[q]).is_multiple_of(2));
            n2[q] = (c11[q] - a2[q]) / 2;
        }
        let total: u64 = n2.iter().sum();
        assert_eq!(total, binom(logs.len(), 2));
        n2
    } else if m == 3 {
        let mut a3 = vec![0u64; r];
        for &v in logs {
            a3[(3 * v) % r] += 1;
        }
        let c111 = cyclic_conv_exact(&c11, &a1, r);
        let c12 = cyclic_conv_exact(&a1, &a2, r);
        let mut n3 = vec![0u64; r];
        for q in 0..r {
            let pos = c111[q] + 2 * a3[q];
            let neg = 3 * c12[q];
            assert!(pos >= neg && (pos - neg).is_multiple_of(6));
            n3[q] = (pos - neg) / 6;
        }
        let total: u64 = n3.iter().sum();
        assert_eq!(total, binom(logs.len(), 3));
        n3
    } else {
        panic!("unsupported arity m={m}");
    }
}

/// Naive `O(C(|V|, m))` unordered subset-sum enumeration for cross-checking.
fn census_bruteforce(logs: &[usize], r: usize, m: usize) -> Vec<u64> {
    let mut out = vec![0u64; r];
    let n = logs.len();
    if m == 2 {
        for i in 0..n {
            for j in (i + 1)..n {
                out[(logs[i] + logs[j]) % r] += 1;
            }
        }
    } else if m == 3 {
        for i in 0..n {
            for j in (i + 1)..n {
                let s2 = logs[i] + logs[j];
                for &lk in logs.iter().skip(j + 1) {
                    out[(s2 + lk) % r] += 1;
                }
            }
        }
    } else {
        panic!("unsupported arity m={m}");
    }
    out
}

/// Solve small dense symmetric positive-definite linear system `A x = b` via Gaussian elimination.
fn solve_linear_system(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        let mut best = a[col][col].abs();
        for (row, a_row) in a.iter().enumerate().skip(col + 1) {
            if a_row[col].abs() > best {
                best = a_row[col].abs();
                piv = row;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let diag = a[col][col];
        assert!(diag.abs() > 1e-13, "singular design matrix");
        for entry in a[col].iter_mut().take(n).skip(col) {
            *entry /= diag;
        }
        b[col] /= diag;
        let piv_row = a[col].clone();
        let piv_b = b[col];
        for (row, a_row) in a.iter_mut().enumerate().take(n) {
            if row == col {
                continue;
            }
            let factor = a_row[col];
            if factor != 0.0 {
                for (entry, &piv_val) in a_row.iter_mut().zip(piv_row.iter()).take(n).skip(col) {
                    *entry -= factor * piv_val;
                }
                b[row] -= factor * piv_b;
            }
        }
    }
    b
}

/// Coordinate feature vector `Phi_d(x)` combining Legendre polynomials on `[-1, 1]`
/// and multiplicative Legendre characters `(z / p)` for degree `d in {1, 2, 3}`.
fn coord_features(x: u64, p: u64, d: usize) -> Vec<f64> {
    let u = 2.0 * (x as f64) / ((p - 1) as f64) - 1.0;
    let p1 = u;
    let p2 = 0.5 * (3.0 * u * u - 1.0);
    let p3 = 0.5 * (5.0 * u * u * u - 3.0 * u);
    let chi1 = legendre_symbol(x, p) as f64;
    let x2_plus_3 = mod_add(mod_mul(x, x, p), 3 % p, p);
    let chi2 = legendre_symbol(x2_plus_3, p) as f64;
    match d {
        1 => vec![1.0, p1, chi1],
        2 => vec![1.0, p1, p2, chi1, chi2],
        3 => vec![1.0, p1, p2, p3, chi1, chi2, u * chi1],
        _ => panic!("unsupported degree d={d}"),
    }
}

#[derive(Clone, Copy, Debug)]
struct TiltFitResult {
    g_hat: [f64; 3],
    g_hat_gibbs: [f64; 3],
    max_g_hat: f64,
}

/// Fit degree-`d` (`d = 1, 2, 3`) polynomial/Legendre filters on even-indexed curve abscissae
/// (`E_train`) and evaluate held-out tilt gain `G_hat` on odd-indexed curve abscissae (`E_test`).
fn evaluate_heldout_coordinate_tilt(
    curve: &CurveInstance,
    hit_indicator_by_log: &[bool],
) -> TiltFitResult {
    let mut train_pts: Vec<(u64, f64)> = Vec::with_capacity(curve.r / 2);
    let mut test_pts: Vec<(u64, f64)> = Vec::with_capacity(curve.r / 2);
    for (idx, &(x, k_pos, k_neg)) in curve.sorted_abscissae.iter().enumerate() {
        let y_pos = if hit_indicator_by_log[k_pos] { 1.0 } else { 0.0 };
        let y_neg = if hit_indicator_by_log[k_neg] { 1.0 } else { 0.0 };
        if idx % 2 == 0 {
            train_pts.push((x, y_pos));
            train_pts.push((x, y_neg));
        } else {
            test_pts.push((x, y_pos));
            test_pts.push((x, y_neg));
        }
    }
    let n_train = train_pts.len() as f64;
    let n_test = test_pts.len() as f64;
    let y_train_mean = train_pts.iter().map(|&(_, y)| y).sum::<f64>() / n_train;
    let y_test_mean = test_pts.iter().map(|&(_, y)| y).sum::<f64>() / n_test;

    let mut g_hat = [1.0f64; 3];
    let mut g_hat_gibbs = [1.0f64; 3];
    for d in 1..=3 {
        let k_dim = coord_features(0, curve.p, d).len();
        let mut gram = vec![vec![0.0f64; k_dim]; k_dim];
        let mut rhs = vec![0.0f64; k_dim];
        for &(x, y) in &train_pts {
            let phi = coord_features(x, curve.p, d);
            for i in 0..k_dim {
                rhs[i] += phi[i] * y;
                for j in 0..k_dim {
                    gram[i][j] += phi[i] * phi[j];
                }
            }
        }
        for i in 0..k_dim {
            rhs[i] /= n_train;
            for g_ij in gram[i].iter_mut().take(k_dim) {
                *g_ij /= n_train;
            }
            if i > 0 {
                gram[i][i] += 1e-6;
            }
        }
        let beta = solve_linear_system(gram, rhs);

        let mut sum_w = 0.0f64;
        let mut sum_wy = 0.0f64;
        let mut sum_wg = 0.0f64;
        let mut sum_wgy = 0.0f64;
        let denom_var = (y_train_mean * (1.0 - y_train_mean)).max(1e-6);

        for &(x, y) in &test_pts {
            let phi = coord_features(x, curve.p, d);
            let s_hat: f64 = beta.iter().zip(phi.iter()).map(|(b, f)| b * f).sum();
            let w = s_hat.max(0.0);
            sum_w += w;
            sum_wy += w * y;

            let eta = ((s_hat - y_train_mean) / denom_var).clamp(-3.0, 3.0);
            let wg = eta.exp();
            sum_wg += wg;
            sum_wgy += wg * y;
        }

        if y_test_mean > 0.0 {
            let tilted_lin = if sum_w > 1e-12 {
                sum_wy / sum_w
            } else {
                y_test_mean
            };
            g_hat[d - 1] = tilted_lin / y_test_mean;
            g_hat_gibbs[d - 1] = (sum_wgy / sum_wg) / y_test_mean;
        }
    }

    let max_g_hat = g_hat[0].max(g_hat[1]).max(g_hat[2]);
    TiltFitResult {
        g_hat,
        g_hat_gibbs,
        max_g_hat,
    }
}

#[derive(Clone, Debug)]
struct CellMetrics {
    p: u64,
    curve_idx: usize,
    b_coeff: u64,
    r: usize,
    m: usize,
    base: BaseKind,
    b_budget: usize,
    v_size: usize,
    total_subsets: u64,
    support_size: u64,
    collisions: u64,
    max_multiplicity: u64,
    sum_sq_counts: u128,
    cs_support_lower_bound: f64,
    sidon_ceiling_holds: bool,
    cs_bound_holds: bool,
    bruteforce_verified: bool,
    lambda: f64,
    yield_emp: f64,
    yield_poisson: f64,
    yield_over_poisson: f64,
    sidon_ceiling_over_poisson: f64,
    kappa1: f64,
    kappa2: f64,
    kappa3: f64,
    kappa4: f64,
    fano_ratio: f64,
    tv_poisson: f64,
    tilt: TiltFitResult,
}

fn analyze_cell(
    curve: &CurveInstance,
    m: usize,
    base: BaseKind,
    verify_bruteforce: bool,
    extra_seed_salt: u64,
) -> CellMetrics {
    let b_budget = if m == 2 {
        floor_sqrt(curve.r as u64)
    } else {
        floor_cbrt(curve.r as u64)
    };
    let logs = build_factor_base_logs(curve, base, m, b_budget, extra_seed_salt);
    let v_size = logs.len();
    let counts = census_ntt(&logs, curve.r, m);

    let mut bruteforce_verified = false;
    if verify_bruteforce {
        let bf = census_bruteforce(&logs, curve.r, m);
        assert_eq!(
            counts, bf,
            "NTT census mismatch vs brute force at p={} curve={} m={} base={}",
            curve.p,
            curve.curve_idx,
            m,
            base.name()
        );
        bruteforce_verified = true;
    }

    let r_f = curve.r as f64;
    let total_subsets = binom(v_size, m);
    let sum_counts: u64 = counts.iter().sum();
    assert_eq!(sum_counts, total_subsets);

    let mut support_size = 0u64;
    let mut max_multiplicity = 0u64;
    let mut sum_sq_counts = 0u128;
    for &c in &counts {
        if c > 0 {
            support_size += 1;
        }
        if c > max_multiplicity {
            max_multiplicity = c;
        }
        sum_sq_counts += (c as u128) * (c as u128);
    }
    let collisions = total_subsets - support_size;

    let sidon_ceiling_holds = support_size <= (curve.r as u64).min(total_subsets);
    let cs_bound_holds =
        (total_subsets as u128) * (total_subsets as u128) <= (support_size as u128) * sum_sq_counts;
    assert!(sidon_ceiling_holds, "Sidon support bound violated");
    assert!(cs_bound_holds, "Cauchy-Schwarz second-moment bound violated");

    let cs_support_lower_bound = if sum_sq_counts > 0 {
        ((total_subsets as f64) * (total_subsets as f64)) / (sum_sq_counts as f64)
    } else {
        0.0
    };

    let lambda = (total_subsets as f64) / r_f;
    let yield_emp = (support_size as f64) / r_f;
    let yield_poisson = 1.0 - (-lambda).exp();
    let yield_over_poisson = yield_emp / yield_poisson;
    let sidon_ceiling_over_poisson = lambda.min(1.0) / yield_poisson;

    // Exact quenched central moments & cumulants kappa_1..kappa_4 over all r targets.
    let mu = lambda;
    let mut mu2 = 0.0f64;
    let mut mu3 = 0.0f64;
    let mut mu4 = 0.0f64;
    let mut hist = vec![0u64; (max_multiplicity as usize) + 1];
    for &c in &counts {
        hist[c as usize] += 1;
        let d = (c as f64) - mu;
        let d2 = d * d;
        mu2 += d2;
        mu3 += d2 * d;
        mu4 += d2 * d2;
    }
    mu2 /= r_f;
    mu3 /= r_f;
    mu4 /= r_f;
    let kappa1 = mu;
    let kappa2 = mu2;
    let kappa3 = mu3;
    let kappa4 = mu4 - 3.0 * mu2 * mu2;
    let fano_ratio = if kappa1 > 0.0 { kappa2 / kappa1 } else { 0.0 };

    // Total variation distance TV(N_m, Poisson(lambda)).
    let mut poi_k = (-lambda).exp();
    let mut poi_mass_covered = 0.0f64;
    let mut l1_diff = 0.0f64;
    for (k, &hk) in hist.iter().enumerate() {
        if k > 0 {
            poi_k *= lambda / (k as f64);
        }
        let emp_p = (hk as f64) / r_f;
        l1_diff += (emp_p - poi_k).abs();
        poi_mass_covered += poi_k;
    }
    let poi_tail = (1.0 - poi_mass_covered).max(0.0);
    l1_diff += poi_tail;
    let tv_poisson = 0.5 * l1_diff;

    let hit_indicator: Vec<bool> = counts.iter().map(|&c| c >= 1).collect();
    let tilt = evaluate_heldout_coordinate_tilt(curve, &hit_indicator);

    CellMetrics {
        p: curve.p,
        curve_idx: curve.curve_idx,
        b_coeff: curve.b,
        r: curve.r,
        m,
        base,
        b_budget,
        v_size,
        total_subsets,
        support_size,
        collisions,
        max_multiplicity,
        sum_sq_counts,
        cs_support_lower_bound,
        sidon_ceiling_holds,
        cs_bound_holds,
        bruteforce_verified,
        lambda,
        yield_emp,
        yield_poisson,
        yield_over_poisson,
        sidon_ceiling_over_poisson,
        kappa1,
        kappa2,
        kappa3,
        kappa4,
        fano_ratio,
        tv_poisson,
        tilt,
    }
}

fn planted_x_oracle_tilt(curve: &CurveInstance) -> TiltFitResult {
    let mut planted = vec![false; curve.r];
    for (pl_k, pt) in planted.iter_mut().zip(curve.points_by_log.iter()).skip(1) {
        let (x, _y) = pt.expect("k >= 1 is affine");
        if x < curve.p / 4 {
            *pl_k = true;
        }
    }
    evaluate_heldout_coordinate_tilt(curve, &planted)
}

fn run_otto_arm(arm_name: &str) {
    let seed: u64 = env::var("OTTO_SEED")
        .expect("OTTO_SEED must be set")
        .parse()
        .expect("OTTO_SEED must be an integer");
    let metrics_path = env::var("OTTO_METRICS").expect("OTTO_METRICS must be set");

    // Map seed 1..=6 (or 101..=106 for A/A) to one of the 6 frozen curve instances.
    let cell_idx = if seed >= 101 {
        ((seed - 101) as usize) % (PRIMES.len() * CURVES_PER_PRIME)
    } else {
        ((seed.saturating_sub(1)) as usize) % (PRIMES.len() * CURVES_PER_PRIME)
    };
    let p = PRIMES[cell_idx / CURVES_PER_PRIME];
    let c_idx = cell_idx % CURVES_PER_PRIME;
    let curves = select_curves(p, CURVES_PER_PRIME);
    let curve = &curves[c_idx];

    let to_ppm = |v: f64| -> i64 { (v * 1_000_000.0).round() as i64 };

    let json = match arm_name {
        "planted_x_oracle" => {
            let tilt = planted_x_oracle_tilt(curve);
            let tilt_excess = (tilt.max_g_hat - 1.0).max(0.0);
            format!(
                "{{\"abs_poisson_yield_gap_ppm\":0,\"tilt_excess_ppm\":{},\"max_g_hat_ppm\":{}}}\n",
                to_ppm(tilt_excess),
                to_ppm(tilt.max_g_hat)
            )
        }
        _ => {
            let (base, m) = match arm_name {
                "sidon_bm_m2" => (BaseKind::SidonBm, 2),
                "x_interval_m2" => (BaseKind::XInterval, 2),
                "kummer_dickson_m2" => (BaseKind::KummerDickson, 2),
                "random_negclosed_m2" => (BaseKind::RandomNegClosed, 2),
                "x_interval_m3" => (BaseKind::XInterval, 3),
                "kummer_dickson_m3" => (BaseKind::KummerDickson, 3),
                "random_negclosed_m3" => (BaseKind::RandomNegClosed, 3),
                "sidon_bm_m3" => (BaseKind::SidonBm, 3),
                other => panic!("unknown --otto-arm {other}"),
            };
            let salt = if seed >= 101 && base == BaseKind::RandomNegClosed {
                seed.wrapping_mul(0xd1b5_4a32_d192_ed03)
            } else {
                0
            };
            let cm = analyze_cell(curve, m, base, p == 4099, salt);
            let abs_gap = (cm.yield_over_poisson - 1.0).abs();
            let tilt_excess = (cm.tilt.max_g_hat - 1.0).max(0.0);
            format!(
                "{{\"abs_poisson_yield_gap_ppm\":{},\"tilt_excess_ppm\":{},\"max_g_hat_ppm\":{},\"tv_poisson_ppm\":{},\"collisions\":{}}}\n",
                to_ppm(abs_gap),
                to_ppm(tilt_excess),
                to_ppm(cm.tilt.max_g_hat),
                to_ppm(cm.tv_poisson),
                cm.collisions
            )
        }
    };

    fs::write(&metrics_path, &json).expect("failed to write OTTO_METRICS");
    print!("{json}");
}

fn run_full_study(out_path: &str) {
    let t0 = Instant::now();
    let mut all_curves = Vec::new();
    for &p in &PRIMES {
        let cs = select_curves(p, CURVES_PER_PRIME);
        all_curves.extend(cs);
    }

    let mut cells = Vec::with_capacity(48);
    let mut planted_controls = Vec::with_capacity(all_curves.len());

    for curve in &all_curves {
        let planted = planted_x_oracle_tilt(curve);
        planted_controls.push((curve.p, curve.curve_idx, curve.r, planted));
        for &m in &[2usize, 3usize] {
            for &base in &BaseKind::ALL {
                let verify_bf = curve.p == 4099;
                let cm = analyze_cell(curve, m, base, verify_bf, 0);
                cells.push(cm);
            }
        }
    }

    let wall_s = t0.elapsed().as_secs_f64();

    // Aggregate P1, P2, P3, and Falsifier checks.
    let e_over_e_minus_1 = std::f64::consts::E / (std::f64::consts::E - 1.0);
    let all_sidon_ceiling_ok = cells
        .iter()
        .all(|c| c.sidon_ceiling_holds && c.cs_bound_holds && c.yield_over_poisson <= c.sidon_ceiling_over_poisson + 1e-12 && c.sidon_ceiling_over_poisson <= e_over_e_minus_1 + 1e-12);

    let coord_cells: Vec<&CellMetrics> = cells
        .iter()
        .filter(|c| c.base.is_coordinate_base())
        .collect();
    let max_coord_poisson_rel_dev = coord_cells
        .iter()
        .map(|c| (c.yield_over_poisson - 1.0).abs())
        .fold(0.0f64, f64::max);
    let p1_holds = all_sidon_ceiling_ok && max_coord_poisson_rel_dev <= 0.04;

    let max_tv_m3_all = cells
        .iter()
        .filter(|c| c.m == 3)
        .map(|c| c.tv_poisson)
        .fold(0.0f64, f64::max);
    let max_tv_m3_coord = coord_cells
        .iter()
        .filter(|c| c.m == 3)
        .map(|c| c.tv_poisson)
        .fold(0.0f64, f64::max);
    let coord_fano_min = coord_cells
        .iter()
        .map(|c| c.fano_ratio)
        .fold(f64::INFINITY, f64::min);
    let coord_fano_max = coord_cells
        .iter()
        .map(|c| c.fano_ratio)
        .fold(0.0f64, f64::max);
    let max_g_hat_non_oracle = cells
        .iter()
        .filter(|c| c.base != BaseKind::SidonBm)
        .map(|c| c.tilt.max_g_hat)
        .fold(0.0f64, f64::max);
    let max_g_hat_coord = coord_cells
        .iter()
        .map(|c| c.tilt.max_g_hat)
        .fold(0.0f64, f64::max);
    let max_g_hat_all = cells
        .iter()
        .map(|c| c.tilt.max_g_hat)
        .fold(0.0f64, f64::max);
    let p2_holds = max_tv_m3_all <= 0.04
        && (0.90..=1.10).contains(&coord_fano_min)
        && (0.90..=1.10).contains(&coord_fano_max)
        && max_g_hat_non_oracle < 1.10;

    let sidon_m2_cells: Vec<&CellMetrics> = cells
        .iter()
        .filter(|c| c.base == BaseKind::SidonBm && c.m == 2)
        .collect();
    let sidon_m2_zero_collisions = sidon_m2_cells
        .iter()
        .all(|c| c.collisions == 0 && c.max_multiplicity == 1 && c.support_size == c.total_subsets);
    let sidon_m3_zero_collisions = cells
        .iter()
        .filter(|c| c.base == BaseKind::SidonBm && c.m == 3)
        .all(|c| c.collisions == 0 && c.max_multiplicity == 1 && c.support_size == c.total_subsets);
    let sidon_m2_min_ratio = sidon_m2_cells
        .iter()
        .map(|c| c.yield_over_poisson)
        .fold(f64::INFINITY, f64::min);
    let bruteforce_verified_count = cells.iter().filter(|c| c.bruteforce_verified).count();
    let p3_holds =
        sidon_m2_zero_collisions && sidon_m2_min_ratio > 1.10 && bruteforce_verified_count == 16;

    // Falsifier check: any coordinate base with yield_over_poisson >= 1.20, OR G_hat >= 1.50 on >= 2 primes.
    let coord_yield_breakthrough = coord_cells.iter().any(|c| c.yield_over_poisson >= 1.20);
    let mut primes_with_tilt_150 = Vec::new();
    for &p in &PRIMES {
        if coord_cells
            .iter()
            .any(|c| c.p == p && c.tilt.max_g_hat >= 1.50)
        {
            primes_with_tilt_150.push(p);
        }
    }
    let falsifier_fired = coord_yield_breakthrough || primes_with_tilt_150.len() >= 2;
    let min_planted_oracle_g = planted_controls
        .iter()
        .map(|x| x.3.max_g_hat)
        .fold(f64::INFINITY, f64::min);

    // Build deterministic JSON summary.
    let mut j = String::with_capacity(65536);
    j.push_str("{\n");
    j.push_str("  \"schema\": \"l1m1-quenched-sidon-results/v1\",\n");
    j.push_str("  \"study_id\": \"L1-M1-QUENCHED-SIDON-20261221\",\n");
    j.push_str(&format!("  \"root_seed\": {ROOT_SEED},\n"));
    j.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));
    j.push_str(&format!("  \"total_cells\": {},\n", cells.len()));
    j.push_str(&format!(
        "  \"bruteforce_verified_cells\": {bruteforce_verified_count},\n"
    ));
    j.push_str("  \"summary\": {\n");
    j.push_str(&format!("    \"e_over_e_minus_1\": {:.6},\n", e_over_e_minus_1));
    j.push_str(&format!("    \"all_sidon_ceiling_ok\": {all_sidon_ceiling_ok},\n"));
    j.push_str(&format!(
        "    \"max_coord_poisson_rel_dev\": {:.6},\n",
        max_coord_poisson_rel_dev
    ));
    j.push_str(&format!("    \"max_tv_m3_coord\": {:.6},\n", max_tv_m3_coord));
    j.push_str(&format!("    \"max_tv_m3_all\": {:.6},\n", max_tv_m3_all));
    j.push_str(&format!("    \"coord_fano_min\": {:.6},\n", coord_fano_min));
    j.push_str(&format!("    \"coord_fano_max\": {:.6},\n", coord_fano_max));
    j.push_str(&format!("    \"max_g_hat_coord\": {:.6},\n", max_g_hat_coord));
    j.push_str(&format!(
        "    \"max_g_hat_non_oracle\": {:.6},\n",
        max_g_hat_non_oracle
    ));
    j.push_str(&format!("    \"max_g_hat_all\": {:.6},\n", max_g_hat_all));
    j.push_str(&format!(
        "    \"sidon_m2_zero_collisions\": {sidon_m2_zero_collisions},\n"
    ));
    j.push_str(&format!(
        "    \"sidon_m3_zero_collisions\": {sidon_m3_zero_collisions},\n"
    ));
    j.push_str(&format!(
        "    \"sidon_m2_min_yield_over_poisson\": {:.6},\n",
        sidon_m2_min_ratio
    ));
    j.push_str(&format!(
        "    \"min_planted_x_oracle_g_hat\": {:.6},\n",
        min_planted_oracle_g
    ));
    j.push_str(&format!("    \"p1_holds\": {p1_holds},\n"));
    j.push_str(&format!("    \"p2_holds\": {p2_holds},\n"));
    j.push_str(&format!("    \"p3_holds\": {p3_holds},\n"));
    j.push_str(&format!("    \"falsifier_fired\": {falsifier_fired}\n"));
    j.push_str("  },\n");

    j.push_str("  \"curves\": [\n");
    for (idx, c) in all_curves.iter().enumerate() {
        let (_, _, _, ref pl) = planted_controls[idx];
        let comma = if idx + 1 == all_curves.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"p\": {}, \"curve_idx\": {}, \"b\": {}, \"r\": {}, \"gen_x\": {}, \"gen_y\": {}, \"planted_x_oracle_g_hat_d123\": [{:.6}, {:.6}, {:.6}]}}{comma}\n",
            c.p,
            c.curve_idx,
            c.b,
            c.r,
            c.gen.0,
            c.gen.1,
            pl.g_hat[0],
            pl.g_hat[1],
            pl.g_hat[2]
        ));
    }
    j.push_str("  ],\n");

    j.push_str("  \"cells\": [\n");
    for (idx, c) in cells.iter().enumerate() {
        let comma = if idx + 1 == cells.len() { "" } else { "," };
        j.push_str(&format!(
            "    {{\"p\": {}, \"curve_idx\": {}, \"b\": {}, \"r\": {}, \"m\": {}, \"base\": \"{}\", \"b_budget\": {}, \"v_size\": {}, \"total_subsets\": {}, \"support_size\": {}, \"collisions\": {}, \"max_multiplicity\": {}, \"sum_sq_counts\": {}, \"cs_support_lower_bound\": {:.6}, \"sidon_ceiling_holds\": {}, \"cs_bound_holds\": {}, \"bruteforce_verified\": {}, \"lambda\": {:.6}, \"yield_emp\": {:.6}, \"yield_poisson\": {:.6}, \"yield_over_poisson\": {:.6}, \"sidon_ceiling_over_poisson\": {:.6}, \"kappa1\": {:.6}, \"kappa2\": {:.6}, \"kappa3\": {:.6}, \"kappa4\": {:.6}, \"fano_ratio\": {:.6}, \"tv_poisson\": {:.6}, \"g_hat_d123\": [{:.6}, {:.6}, {:.6}], \"g_hat_gibbs_d123\": [{:.6}, {:.6}, {:.6}], \"max_g_hat\": {:.6}}}{comma}\n",
            c.p,
            c.curve_idx,
            c.b_coeff,
            c.r,
            c.m,
            c.base.name(),
            c.b_budget,
            c.v_size,
            c.total_subsets,
            c.support_size,
            c.collisions,
            c.max_multiplicity,
            c.sum_sq_counts,
            c.cs_support_lower_bound,
            c.sidon_ceiling_holds,
            c.cs_bound_holds,
            c.bruteforce_verified,
            c.lambda,
            c.yield_emp,
            c.yield_poisson,
            c.yield_over_poisson,
            c.sidon_ceiling_over_poisson,
            c.kappa1,
            c.kappa2,
            c.kappa3,
            c.kappa4,
            c.fano_ratio,
            c.tv_poisson,
            c.tilt.g_hat[0],
            c.tilt.g_hat[1],
            c.tilt.g_hat[2],
            c.tilt.g_hat_gibbs[0],
            c.tilt.g_hat_gibbs[1],
            c.tilt.g_hat_gibbs[2],
            c.tilt.max_g_hat
        ));
    }
    j.push_str("  ]\n}\n");

    fs::write(out_path, &j).expect("failed to write output JSON");
    println!(
        "L1-M1-QUENCHED-SIDON complete in {:.3}s: cells={} bf_verified={} P1={} P2={} P3={} falsifier={} max_coord_dev={:.4} max_tv_m3={:.4} max_g_hat_coord={:.4}",
        wall_s,
        cells.len(),
        bruteforce_verified_count,
        p1_holds,
        p2_holds,
        p3_holds,
        falsifier_fired,
        max_coord_poisson_rel_dev,
        max_tv_m3_all,
        max_g_hat_coord
    );
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut i = 1usize;
    let mut out_path: Option<String> = None;
    let mut otto_arm: Option<String> = None;
    while i < args.len() {
        match args[i].as_str() {
            "--out" => {
                i += 1;
                out_path = Some(args.get(i).expect("--out requires path").clone());
            }
            "--otto-arm" => {
                i += 1;
                otto_arm = Some(args.get(i).expect("--otto-arm requires name").clone());
            }
            other => panic!("unknown argument: {other}"),
        }
        i += 1;
    }

    if let Some(arm) = otto_arm {
        run_otto_arm(&arm);
    } else {
        let out = out_path.unwrap_or_else(|| "results-summary.json".to_string());
        run_full_study(&out);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn prime_order_curves_and_group_law_valid() {
        for &p in &[1009u64, 4099u64] {
            let curves = select_curves(p, 2);
            assert_eq!(curves.len(), 2);
            assert_ne!(curves[0].b, curves[1].b);
            for c in &curves {
                assert!(is_prime(c.r as u64));
                assert_ne!(c.r as u64, p);
                // Check [a]G + [b]G == [(a+b)%r]G on samples.
                for &(a, b) in &[(1usize, 2usize), (17, 43), (c.r - 1, 1), (123, c.r - 123)] {
                    let lhs = ec_add(c.points_by_log[a], c.points_by_log[b], p);
                    let rhs = c.points_by_log[(a + b) % c.r];
                    assert_eq!(lhs, rhs);
                }
            }
        }
    }

    #[test]
    fn ntt_newton_census_matches_bruteforce_m2_and_m3() {
        let curves = select_curves(1009, 1);
        let c = &curves[0];
        for &m in &[2usize, 3usize] {
            let b_budget = if m == 2 {
                floor_sqrt(c.r as u64)
            } else {
                floor_cbrt(c.r as u64)
            };
            for &kind in &BaseKind::ALL {
                let logs = build_factor_base_logs(c, kind, m, b_budget, 0);
                let ntt_counts = census_ntt(&logs, c.r, m);
                let bf_counts = census_bruteforce(&logs, c.r, m);
                assert_eq!(ntt_counts, bf_counts, "mismatch for m={m} kind={kind:?}");
            }
        }
    }

    #[test]
    fn bose_chowla_greedy_sidon_has_zero_collisions() {
        let curves = select_curves(4099, 2);
        for c in &curves {
            for &m in &[2usize, 3usize] {
                let cm = analyze_cell(c, m, BaseKind::SidonBm, true, 0);
                assert_eq!(cm.collisions, 0);
                assert_eq!(cm.max_multiplicity, 1);
                assert_eq!(cm.support_size, cm.total_subsets);
                assert!(
                    (cm.yield_over_poisson - cm.sidon_ceiling_over_poisson).abs() < 1e-12,
                    "Sidon base must saturate lambda / (1 - exp(-lambda)) exactly"
                );
            }
        }
    }

    #[test]
    fn heldout_coordinate_tilt_detects_planted_signal_and_null_noise() {
        let curves = select_curves(4099, 1);
        let c = &curves[0];
        let planted = planted_x_oracle_tilt(c);
        assert!(
            planted.g_hat[2] > 2.0,
            "planted x < p/4 control must exceed G_hat > 2.0, got {}",
            planted.g_hat[2]
        );
        let cm = analyze_cell(c, 3, BaseKind::XInterval, true, 0);
        assert!(
            cm.tilt.max_g_hat < 1.10,
            "x_interval m=3 tilt must remain near 1.0, got {}",
            cm.tilt.max_g_hat
        );
    }
}
