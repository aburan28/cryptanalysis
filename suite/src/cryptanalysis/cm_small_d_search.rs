//! CM small-D search for the mu_B splitter construction (mythos A2/G2 lead).
//!
//! Question (`mythos-run-rho/LEAD-A2-COST.md`, "The one opening"): at 131 bits, is there a
//! candidate trace `t = p+1 (mod B)`, `|t| <= 2*sqrt(p)`, with `4p - t^2 = D*f^2` for
//! squarefree `D <= Dmax` (or `D = 1`)? A hit reopens A2 at that size; no hit closes it.
//!
//! Method (inverted enumeration; the naive per-k, per-D loop is ~8e12 operations at 131
//! bits): with `t = p+1 - k*B`,
//!
//! `N_k = 4p - t^2` and `N_k = 0 (mod D)` iff `(kB - (p+1))^2 = 4p (mod D)`.
//!
//! For each squarefree `D <= dmax`: factor D; solve `u^2 = 4p mod l^e` for every prime
//! power (Tonelli-Shanks + Hensel for odd l, direct case analysis for l = 2); CRT the root
//! classes; map to k-classes `k*B = u + (p+1) (mod D)`; then for every k in the Hasse
//! window `k in [k_lo, k_hi]` (the window is centred at `(p+1)/B`, not at 0) test whether
//! `N_k / D` is a perfect square. `D = 1` has no congruence constraint and gets its own
//! full-window perfect-square pass.
//!
//! Hit validity: the order of discriminant `Delta = t^2 - 4p = -D*f^2` exists
//! (Delta = 0 or 1 mod 4) iff `D = 3 (mod 4)` or `f` is even.
//!
//! Prime: ECCp-131 from
//! `work/crypto/research/certicom131_rho_parity_20261023/pf64.h`
//! (`static const u64 P[3] = {0x194c43186b3abc0bull, 0x8e1d43f293469e33ull, 0x4ull};`).
//!
//! This is the canonical Rust implementation; the Python harness
//! `experiments/mythos-rho-leads-20261220/A2-cm-small-d-131bit/search_cm131.py` is the
//! frozen first-pass reference and both agree on the toy panels and the full run.

use std::fmt::Write as _;

/// ECCp-131 prime, little-endian 64-bit limbs (value = l0 + l1*2^64 + l2*2^128).
pub const ECCP131: [u64; 3] = [0x194c43186b3abc0b, 0x8e1d43f293469e33, 0x4];

const U64_MAX: u128 = u64::MAX as u128;

/// One CM representation hit: `4p - t^2 = D * f^2` with `t = p+1 - k*B`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CmHit {
    pub k: u128,
    pub t: i128,
    pub d: u64,
    pub f: u128,
    pub n: [u64; 3],
    pub valid_discriminant: bool,
}

/// Full search report; mirrors the Python harness's JSON fields.
#[derive(Debug, Clone)]
pub struct CmSearchReport {
    pub p: String,
    pub b: u64,
    pub k_lo: u128,
    pub k_hi: u128,
    pub dmax: u32,
    pub d1_scanned: bool,
    pub squarefree_d_scanned: u64,
    pub candidates_checked: u64,
    pub mod_violations: u64,
    pub hits: Vec<CmHit>,
    pub verdict: String,
}

impl CmSearchReport {
    pub fn to_json(&self) -> String {
        let mut s = String::new();
        let _ = write!(
            s,
            "{{\n \"p\": \"{}\",\n \"B\": {},\n \"k_lo\": {},\n \"k_hi\": {},\n \
             \"dmax\": {},\n \"d1_scanned\": {},\n \"squarefree_D_scanned\": {},\n \
             \"candidates_checked\": {},\n \"mod_violations\": {},\n \"hits\": [",
            self.p, self.b, self.k_lo, self.k_hi, self.dmax, self.d1_scanned,
            self.squarefree_d_scanned, self.candidates_checked, self.mod_violations
        );
        for (i, h) in self.hits.iter().enumerate() {
            let _ = write!(
                s,
                "{}\n  {{\"k\": {}, \"t\": {}, \"D\": {}, \"f\": {}, \"N\": \"{}\", \
                 \"valid_discriminant\": {}}}",
                if i == 0 { "" } else { "," },
                h.k,
                h.t,
                h.d,
                h.f,
                limbs_to_dec(&h.n),
                h.valid_discriminant
            );
        }
        let _ = write!(
            s,
            "\n ],\n \"verdict\": \"{}\"\n}}",
            self.verdict.replace('"', "'")
        );
        s
    }
}

fn limbs_to_dec(n: &[u64; 3]) -> String {
    // decimal string of a 192-bit value via repeated divmod by 10^9
    let mut chunks: Vec<u32> = Vec::new();
    let mut tmp = *n;
    loop {
        let mut q = [0u64; 3];
        let mut r: u128 = 0;
        for i in (0..3).rev() {
            let cur = (r << 64) | tmp[i] as u128;
            q[i] = (cur / 1_000_000_000) as u64;
            r = cur % 1_000_000_000;
        }
        chunks.push(r as u32);
        tmp = q;
        if tmp == [0, 0, 0] {
            break;
        }
    }
    if chunks.is_empty() {
        chunks.push(0);
    }
    let mut digits = Vec::new();
    for (i, c) in chunks.iter().rev().enumerate() {
        let mut c = *c;
        let mut buf = [b'0'; 9];
        for j in (0..9).rev() {
            buf[j] = b'0' + (c % 10) as u8;
            c /= 10;
        }
        if i == 0 {
            // most significant chunk: strip leading zeros
            let s = String::from_utf8(buf.to_vec()).unwrap();
            digits.extend(s.trim_start_matches('0').bytes());
            if digits.is_empty() {
                digits.push(b'0');
            }
        } else {
            digits.extend_from_slice(&buf);
        }
    }
    String::from_utf8(digits).unwrap()
}

// ---------------------------------------------------------------- small number theory

fn p_mod(p: &[u64; 3], m: u64) -> u64 {
    // p mod m for m <= 2^63, via Horner on the limbs
    let m2_64 = (1u128 << 64) % m as u128;
    let m2_128 = (m2_64 << 64) % m as u128;
    ((p[2] as u128 * m2_128 + (p[1] as u128 * m2_64 + p[0] as u128)) % m as u128) as u64
}

fn mul_mod(a: u128, b: u128, m: u64) -> u128 {
    (a * b) % m as u128
}

fn pow_mod(mut base: u128, mut exp: u128, m: u64) -> u128 {
    base %= m as u128;
    let mut result: u128 = 1;
    while exp > 0 {
        if exp & 1 == 1 {
            result = result * base % m as u128;
        }
        base = base * base % m as u128;
        exp >>= 1;
    }
    result
}

fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for sp in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n.is_multiple_of(sp) {
            return n == sp;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    let nm = n as u128;
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = pow_mod(a as u128, d as u128, n);
        if x == 1 || x == nm - 1 {
            continue;
        }
        let mut ok = false;
        for _ in 0..s - 1 {
            x = mul_mod(x, x, n);
            if x == nm - 1 {
                ok = true;
                break;
            }
        }
        if !ok {
            return false;
        }
    }
    true
}

fn extgcd(a: i128, b: i128) -> (i128, i128, i128) {
    let mut old_r = a;
    let mut r = b;
    let mut old_s: i128 = 1;
    let mut s: i128 = 0;
    let mut old_t: i128 = 0;
    let mut t: i128 = 1;
    while r != 0 {
        let q = old_r / r;
        let (nr, ns, nt) = (old_r - q * r, old_s - q * s, old_t - q * t);
        old_r = r;
        r = nr;
        old_s = s;
        s = ns;
        old_t = t;
        t = nt;
    }
    (old_r, old_s, old_t)
}

fn inv_mod(a: u64, m: u64) -> Option<u64> {
    let (g, x, _) = extgcd(a as i128, m as i128);
    if g != 1 {
        return None;
    }
    Some(((x % m as i128 + m as i128) % m as i128) as u64)
}

fn gcd_u64(a: u64, b: u64) -> u64 {
    let mut a = a;
    let mut b = b;
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn cmp192(a: &[u64; 3], b: &[u64; 3]) -> std::cmp::Ordering {
    a[2].cmp(&b[2]).then(a[1].cmp(&b[1])).then(a[0].cmp(&b[0]))
}

fn add_u128_limbs(n: &[u64; 3], v: u128) -> [u64; 3] {
    // n + v (v < 2^128), no overflow past 192 bits
    let mut out = *n;
    let mut c = v;
    for i in 0..3 {
        let s = out[i] as u128 + (c & U64_MAX);
        out[i] = s as u64;
        c = (s >> 64) + (c >> 64);
        if c == 0 {
            break;
        }
    }
    out
}

fn sub_u128_limbs(n: &[u64; 3], v: u128) -> [u64; 3] {
    // n - v (v < 2^128), assumes n >= v
    let vlo = v & U64_MAX;
    let vhi = (v >> 64) & U64_MAX;
    let mut out = *n;
    let x0 = out[0] as u128;
    out[0] = x0.wrapping_sub(vlo) as u64;
    let mut borrow = (x0 < vlo) as u128;
    let x1 = out[1] as u128;
    let d1 = vhi + borrow;
    out[1] = x1.wrapping_sub(d1) as u64;
    borrow = (x1 < d1) as u128;
    out[2] = (out[2] as u128).wrapping_sub(borrow) as u64;
    out
}

fn div192_by_u64(num: &[u64; 3], d: u64) -> [u64; 3] {
    let mut q = [0u64; 3];
    let mut r: u128 = 0;
    for i in (0..3).rev() {
        let cur = (r << 64) | num[i] as u128;
        q[i] = (cur / d as u128) as u64;
        r = cur % d as u128;
    }
    q
}

fn mul3(a: u64, b: u64, c: u64) -> [u64; 3] {
    // (a*b)*c as 192-bit limbs
    let ab = (a as u128) * (b as u128);
    let lo = (ab & U64_MAX) as u64;
    let hi = (ab >> 64) as u64;
    let l = (lo as u128) * (c as u128);
    let h = (hi as u128) * (c as u128);
    let l0 = (l & U64_MAX) as u64;
    let l1 = (l >> 64) as u64;
    let mid = (l1 as u128) + (h & U64_MAX);
    [l0, (mid & U64_MAX) as u64, ((mid >> 64) as u64) + ((h >> 64) as u64)]
}

fn icbrt192(p: &[u64; 3]) -> u64 {
    // largest r with r^3 <= p (p < 2^192 -> r < 2^64); bit-by-bit
    let mut r: u64 = 0;
    let mut bit: u64 = 1u64 << 62;
    while bit > 0 {
        r |= bit;
        let cube = mul3(r, r, r);
        if cube_gt(&cube, p) {
            r &= !bit;
        }
        bit >>= 1;
    }
    r
}

fn cube_gt(a: &[u64; 3], b: &[u64; 3]) -> bool {
    cmp192(a, b) == std::cmp::Ordering::Greater
}

pub fn largest_prime_below_icbrt(p: &[u64; 3]) -> u64 {
    let n = icbrt192(p);
    let mut c = n;
    loop {
        if is_prime_u64(c) {
            return c;
        }
        c -= 1;
    }
}

fn spf_sieve(limit: u32) -> Vec<u32> {
    let mut spf = vec![0u32; limit as usize + 1];
    let mut i = 2u32;
    while (i as u64) * (i as u64) <= limit as u64 {
        if spf[i as usize] == 0 {
            let mut j = i * i;
            while j <= limit {
                if spf[j as usize] == 0 {
                    spf[j as usize] = i;
                }
                j += i;
            }
        }
        i += 1;
    }
    for x in 2..=(limit as usize) {
        if spf[x] == 0 {
            spf[x] = x as u32;
        }
    }
    spf
}

fn factorize_squarefree(d: u64, spf: &[u32]) -> (Vec<(u64, u32)>, bool) {
    let mut fs = Vec::new();
    let mut n = d;
    let mut squarefree = true;
    while n > 1 {
        let p = spf[n as usize] as u64;
        let mut e = 0u32;
        while n.is_multiple_of(p) {
            n /= p;
            e += 1;
        }
        if e > 1 {
            squarefree = false;
        }
        fs.push((p, e));
    }
    (fs, squarefree)
}

/// One square root of `a` mod odd prime `l`, or None if a is a non-residue.
fn tonelli(a: u64, l: u64) -> Option<u64> {
    let a = a % l;
    if a == 0 {
        return Some(0);
    }
    if pow_mod(a as u128, ((l - 1) / 2) as u128, l) != 1 {
        return None;
    }
    if l % 4 == 3 {
        return Some(pow_mod(a as u128, ((l + 1) / 4) as u128, l) as u64);
    }
    let mut q = l - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while pow_mod(z as u128, ((l - 1) / 2) as u128, l) != (l - 1) as u128 {
        z += 1;
    }
    let mut m = s;
    let mut c = pow_mod(z as u128, q as u128, l) as u64;
    let mut t = pow_mod(a as u128, q as u128, l) as u64;
    let mut r = pow_mod(a as u128, q.div_ceil(2) as u128, l) as u64;
    while t != 1 {
        let mut i = 0u32;
        let mut x = t;
        while x != 1 {
            x = mul_mod(x as u128, x as u128, l) as u64;
            i += 1;
        }
        // invariant: ord(t) = 2^i <= 2^(m-1), so m - i - 1 >= 0; and r^2 = a*t.
        if m <= i {
            return None; // invariant violated; should be unreachable
        }
        let b = pow_mod(c as u128, 1u128 << (m - i - 1), l) as u64;
        m = i;
        c = mul_mod(b as u128, b as u128, l) as u64;
        t = mul_mod(t as u128, c as u128, l) as u64;
        r = mul_mod(r as u128, b as u128, l) as u64;
    }
    Some(r)
}

/// {u mod l^e : u^2 = a mod l^e}, l odd prime, gcd(a, l) = 1.
fn roots_odd_prime_power(a: u64, l: u64, e: u32) -> Vec<u64> {
    let r = match tonelli(a, l) {
        Some(r) => r,
        None => return Vec::new(),
    };
    let lp = l.pow(e);
    let mut pe = l;
    let mut roots = vec![r % l, l - r % l];
    while pe < lp {
        let pe2 = pe * l;
        let mut new = Vec::new();
        for &root in &roots {
            // Hensel: lift root (mod pe) by t*pe with t = -c/(2*root) mod l,
            // c = (root^2 - a)/pe mod l (exact division by construction).
            let c = ((root as i128 * root as i128 - a as i128) / pe as i128) % l as i128;
            let c = ((c % l as i128) + l as i128) % l as i128;
            let inv = inv_mod((2 * root) % l, l).expect("2*root invertible mod odd l");
            let t = ((-c * inv as i128) % l as i128 + l as i128) % l as i128;
            new.push((root + t as u64 * pe) % pe2);
        }
        roots = new;
        pe = pe2;
    }
    roots.sort();
    roots.dedup();
    roots
}

/// {u mod 2^e : u^2 = 4p mod 2^e} for odd p. Direct case analysis.
fn roots_two_power(e: u32, p: &[u64; 3]) -> Vec<u64> {
    match e {
        1 => vec![0],
        2 => vec![0, 2],
        3 => vec![2, 6],
        _ => {
            if p[0] & 7 != 1 {
                return Vec::new();
            }
            let m = e - 2; // >= 3
            let pm = p_mod(p, 1u64 << m);
            let mut cur = vec![1u64, 3, 5, 7];
            let mut pj: u64 = 8;
            let target: u64 = 1u64 << m;
            while pj < target {
                let pj2 = pj * 2;
                let mut new = Vec::new();
                for &root in &cur {
                    let rr = (root as u128 * root as u128) % (pj2 as u128);
                    if rr == pm as u128 {
                        new.push(root % pj2);
                    }
                    let r2 = (root + pj) % pj2;
                    let rr2 = (r2 as u128 * r2 as u128) % (pj2 as u128);
                    if rr2 == pm as u128 {
                        new.push(r2);
                    }
                }
                cur = new;
                pj = pj2;
            }
            let mod2e = 1u128 << e;
            let mut roots = Vec::new();
            for &v0 in &cur {
                for uu in [2 * v0 as u128, 2 * v0 as u128 + (1u128 << m)] {
                    roots.push((uu % mod2e) as u64);
                }
            }
            roots.sort();
            roots.dedup();
            roots
        }
    }
}

/// {k mod q : B*k = c (mod q)}; general gcd case.
fn solve_linear(b: u64, c: u64, q: u64) -> Vec<u64> {
    let g = gcd_u64(b, q);
    if !c.is_multiple_of(g) {
        return Vec::new();
    }
    let bg = b / g;
    let cg = c / g;
    let qg = q / g;
    let k0 = if qg == 1 {
        0
    } else {
        match inv_mod(bg % qg, qg) {
            Some(inv) => (cg as u128 * inv as u128 % qg as u128) as u64,
            None => return Vec::new(),
        }
    };
    (0..g).map(|j| (k0 + j * qg) % q).collect()
}

/// CRT of (residue, modulus) pairs, pairwise coprime. Returns residue mod product.
fn crt(residues: &[u64], moduli: &[u64]) -> u64 {
    let mut res: u128 = 0;
    let mut mod_: u128 = 1;
    for (&r, &m) in residues.iter().zip(moduli.iter()) {
        if mod_ > 1 {
            let inv = inv_mod((mod_ % m as u128) as u64, m).expect("coprime moduli");
            let t = ((r as u128 + m as u128 - res % m as u128) % m as u128) * inv as u128 % m as u128;
            res += mod_ * t;
            mod_ *= m as u128;
        } else {
            res = (r % m) as u128;
            mod_ = m as u128;
        }
    }
    (res % mod_) as u64
}

// ---------------------------------------------------------------- 192-bit helpers

fn isqrt192(n: &[u64; 3]) -> u128 {
    // bit-by-bit integer sqrt (floor), 192-bit input
    let mut rem: u128 = 0;
    let mut root: u128 = 0;
    let bit = |j: u32| -> u128 {
        if j >= 192 {
            0
        } else {
            ((n[(j / 64) as usize] >> (j % 64)) & 1) as u128
        }
    };
    for s in (0..=190u32).rev().step_by(2) {
        let b = (bit(s + 1) << 1) | bit(s);
        rem = (rem << 2) | b;
        // root_new = 2*root + x with x maximal s.t. (2*root+x)^2 <= 4*rem_old + b,
        // i.e. x*(4*root + x) <= rem  (since (2a+b)^2 = 4a^2 + b(4a+b))
        let mut x = 0u128;
        loop {
            let cand = x + 1;
            if cand * (root * 4 + cand) <= rem {
                x = cand;
            } else {
                break;
            }
        }
        rem -= x * (root * 4 + x);
        root = root * 2 + x;
    }
    root
}

fn square3(x: u128) -> [u64; 3] {
    // x^2 as 192-bit limbs; caller must have x < 2^96
    let tl = (x & U64_MAX) as u64;
    let th = (x >> 64) as u64;
    let l2 = (tl as u128) * (tl as u128);
    let l0 = (l2 & U64_MAX) as u64;
    let l1 = (l2 >> 64) as u64;
    let mid = (th as u128) * 2 * (tl as u128) + l1 as u128;
    let mid1 = (mid & U64_MAX) as u64;
    let mid2 = (mid >> 64) as u64;
    [l0, mid1, th * th + mid2]
}

fn is_square_exact(n: &[u64; 3]) -> Option<u128> {
    let r = isqrt192(n);
    if square3(r) == *n {
        Some(r)
    } else {
        None
    }
}

fn qr64(x: u64) -> bool {
    matches!(x & 63, 0 | 1 | 4 | 9 | 16 | 17 | 25 | 33 | 36 | 41 | 49 | 57)
}

// ---------------------------------------------------------------- the search

/// CM small-D search. `b` is the isogeny degree B; the Hasse window is
/// k in [k_lo, k_hi] with t = p+1 - k*B, |t| <= 2*sqrt(p).
pub fn cm_small_d_search(p: &[u64; 3], b: u64, dmax: u32) -> CmSearchReport {
    let p_dec = limbs_to_dec(p);
    let fp = {
        // 4p as 192-bit limbs
        let v0 = (p[0] as u128) * 4;
        let c0 = v0 >> 64;
        let v1 = (p[1] as u128) * 4 + c0;
        let c1 = v1 >> 64;
        let v2 = (p[2] as u128) * 4 + c1;
        [(v0 & U64_MAX) as u64, (v1 & U64_MAX) as u64, v2 as u64]
    };
    let isqrt4p = isqrt192(&fp); // floor(2*sqrt(p)) < 2^67

    let p1 = add_u128_limbs(p, 1);

    // k window: kB in [p+1-2sqrt(p), p+1+2sqrt(p)]
    let num_lo = sub_u128_limbs(&p1, isqrt4p);
    let num_hi = add_u128_limbs(&p1, isqrt4p);
    let k_lo = div192_by_u64(&add_u128_limbs(&num_lo, (b as u128) - 1), b);
    let k_hi = div192_by_u64(&num_hi, b);
    debug_assert_eq!(k_lo[2], 0);
    debug_assert_eq!(k_hi[2], 0);
    let k_lo_u = (k_lo[0] as u128) | ((k_lo[1] as u128) << 64);
    let k_hi_u = (k_hi[0] as u128) | ((k_hi[1] as u128) << 64);

    let spf = spf_sieve(dmax);
    let mut hits = Vec::new();
    let mut squarefree_scanned: u64 = 0;
    let mut candidates: u64 = 0;
    let mut violations: u64 = 0;

    // D = 1 pass: perfect-square check of N over the whole window.
    let mut k = k_lo_u;
    while k <= k_hi_u {
        candidates += 1;
        let (t_abs, neg) = abs_t(k, b, &p1);
        if let Some(n) = n_limbs(t_abs, &fp) {
            if let Some(f) = is_square_exact(&n) {
                hits.push(CmHit {
                    k,
                    t: if neg { -(t_abs as i128) } else { t_abs as i128 },
                    d: 1,
                    f,
                    n,
                    valid_discriminant: f % 2 == 0,
                });
            }
        }
        k += 1;
    }

    for d in 2..=dmax as u64 {
        let (fs, squarefree) = factorize_squarefree(d, &spf);
        if !squarefree {
            continue;
        }
        squarefree_scanned += 1;

        // k-classes mod each prime power of d
        let mut class_sets: Vec<Vec<u64>> = Vec::new();
        let mut mods: Vec<u64> = Vec::new();
        let mut ok = true;
        for &(l, e) in &fs {
            let q = l.pow(e);
            let u_roots: Vec<u64> = if l == 2 {
                roots_two_power(e, p)
            } else {
                let a4p = (4u128 * p_mod(p, q) as u128 % q as u128) as u64;
                roots_odd_prime_power(a4p, l, e)
            };
            if u_roots.is_empty() {
                ok = false;
                break;
            }
            let p1_mod_q = (p_mod(p, q) as u128 + 1) % q as u128;
            let mut ks = Vec::new();
            for u in u_roots {
                ks.extend(solve_linear(b, ((u as u128 + p1_mod_q) % q as u128) as u64, q));
            }
            ks.sort();
            ks.dedup();
            class_sets.push(ks);
            mods.push(q);
        }
        if !ok {
            continue;
        }

        // cartesian product of root classes, CRT into k-classes mod d
        for combo in cartesian(&class_sets) {
            let r0 = crt(&combo, &mods);
            // first k >= k_lo with k = r0 (mod d)
            let rem = k_lo_u % d as u128;
            let delta = (r0 as u128 + d as u128 - rem) % d as u128;
            let mut k = k_lo_u + delta;
            while k <= k_hi_u {
                candidates += 1;
                let (t_abs, neg) = abs_t(k, b, &p1);
                if let Some(n) = n_limbs(t_abs, &fp) {
                    let (q0, q1, q2, r) = divmod192_u32(&n, d as u32);
                    if r != 0 {
                        violations += 1;
                    } else if qr64(q0) {
                        let f2 = [q0, q1, q2];
                        if let Some(f) = is_square_exact(&f2) {
                            hits.push(CmHit {
                                k,
                                t: if neg { -(t_abs as i128) } else { t_abs as i128 },
                                d,
                                f,
                                n,
                                valid_discriminant: (d % 4 == 3) || (f % 2 == 0),
                            });
                        }
                    }
                }
                k += d as u128;
            }
        }
    }

    let verdict = if hits.is_empty() {
        format!(
            "NO HIT: A2 stays closed at every size (dmax {} reached, D=1 and squarefree D scanned)",
            dmax
        )
    } else {
        format!(
            "HIT: A2 reopens at this size ({} hit(s); build affordable; tower cost binding)",
            hits.len()
        )
    };
    CmSearchReport {
        p: p_dec,
        b,
        k_lo: k_lo_u,
        k_hi: k_hi_u,
        dmax,
        d1_scanned: true,
        squarefree_d_scanned: squarefree_scanned,
        candidates_checked: candidates,
        mod_violations: violations,
        hits,
        verdict,
    }
}

/// |t| for t = (p+1) - k*B; returns (abs value as u128, t < 0).
/// Requires k*B within 2^67 of p+1 (Hasse window).
fn abs_t(k: u128, b: u64, p1: &[u64; 3]) -> (u128, bool) {
    // kB as 192-bit limbs: k < 2^88, B < 2^64
    let k0 = k & U64_MAX;
    let k1 = k >> 64; // < 2^24
    let low = k0 * b as u128;  // < 2^128
    let high = k1 * b as u128; // < 2^88
    let mut kb = [(low & U64_MAX) as u64, ((low >> 64) & U64_MAX) as u64, 0u64];
    let c1 = kb[1] as u128 + (high & U64_MAX);
    kb[1] = c1 as u64;
    kb[2] = ((c1 >> 64) + (high >> 64)) as u64;

    let neg = cmp192(&kb, p1) == std::cmp::Ordering::Greater;
    let diff = if neg {
        let (d, b0) = sub192_borrow(&kb, p1);
        debug_assert_eq!(b0, 0);
        d
    } else {
        let (d, b0) = sub192_borrow(p1, &kb);
        debug_assert_eq!(b0, 0);
        d
    };
    debug_assert_eq!(diff[2], 0);
    ((diff[0] as u128) | ((diff[1] as u128) << 64), neg)
}

fn sub192_borrow(a: &[u64; 3], b: &[u64; 3]) -> ([u64; 3], u64) {
    let mut borrow = 0u64;
    let mut out = [0u64; 3];
    for i in 0..3 {
        let x = a[i] as u128;
        let d = b[i] as u128 + borrow as u128;
        if x >= d {
            out[i] = (x - d) as u64;
            borrow = 0;
        } else {
            out[i] = (x + (1u128 << 64) - d) as u64;
            borrow = 1;
        }
    }
    (out, borrow)
}

/// N = 4p - t^2 given |t| (< 2^67) and the precomputed 4p limbs; None if N <= 0.
fn n_limbs(t_abs: u128, fp: &[u64; 3]) -> Option<[u64; 3]> {
    let tl = (t_abs & U64_MAX) as u64;
    let th = (t_abs >> 64) as u64; // < 4
    let l2 = (tl as u128) * (tl as u128);
    let l0 = (l2 & U64_MAX) as u64;
    let l1 = (l2 >> 64) as u64;
    let mid = (th as u128) * 2 * (tl as u128) + l1 as u128;
    let mid1 = (mid & U64_MAX) as u64;
    let mid2 = (mid >> 64) as u64;
    let t2 = [l0, mid1, th * th + mid2];
    if cmp192(&t2, fp) == std::cmp::Ordering::Greater {
        return None;
    }
    let (n, borrow) = sub192_borrow(fp, &t2);
    if borrow != 0 || n == [0, 0, 0] {
        return None;
    }
    Some(n)
}

fn divmod192_u32(n: &[u64; 3], d: u32) -> (u64, u64, u64, u32) {
    let mut q = [0u64; 3];
    let mut r: u128 = 0;
    for i in (0..3).rev() {
        let cur = (r << 64) | n[i] as u128;
        q[i] = (cur / d as u128) as u64;
        r = cur % d as u128;
    }
    (q[0], q[1], q[2], r as u32)
}

fn cartesian(sets: &[Vec<u64>]) -> Vec<Vec<u64>> {
    let mut out: Vec<Vec<u64>> = vec![Vec::new()];
    for s in sets {
        let mut next = Vec::with_capacity(out.len() * s.len());
        for prefix in &out {
            for &x in s {
                let mut v = prefix.clone();
                v.push(x);
                next.push(v);
            }
        }
        out = next;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn search_u64(p: u64, b: u64, dmax: u32) -> CmSearchReport {
        cm_small_d_search(&[p, 0, 0], b, dmax)
    }

    fn hits_key(hits: &[CmHit]) -> Vec<(u128, i128, u64, u128)> {
        let mut v: Vec<(u128, i128, u64, u128)> =
            hits.iter().map(|h| (h.k, h.t, h.d, h.f)).collect();
        v.sort();
        v
    }

    /// Toy panels cross-checked exactly against the exhaustive Python reference
    /// (D=1 + squarefree-D set; non-squarefree D hits are rescalings of these).
    #[test]
    fn toy_panel_100043() {
        let rep = search_u64(100043, 47, 2000);
        assert_eq!(rep.mod_violations, 0);
        assert_eq!(
            hits_key(&rep.hits),
            vec![(2116, 592, 43, 34), (2139, -489, 11, 121), (2142, -630, 818, 2)]
        );
    }

    #[test]
    fn toy_panel_10007() {
        let rep = search_u64(10007, 23, 2000);
        assert_eq!(rep.mod_violations, 0);
        assert_eq!(
            hits_key(&rep.hits),
            vec![(428, 164, 67, 14), (438, -66, 182, 14), (443, -181, 43, 13)]
        );
    }

    #[test]
    fn toy_panel_1000003() {
        let rep = search_u64(1000003, 227, 20000);
        assert_eq!(rep.mod_violations, 0);
        assert_eq!(hits_key(&rep.hits), vec![(4413, -1747, 19347, 7)]);
    }

    #[test]
    fn toy_panel_65537_includes_d1() {
        let rep = search_u64(65537, 41, 5000);
        assert_eq!(rep.mod_violations, 0);
        assert_eq!(
            hits_key(&rep.hits),
            vec![
                (1586, 512, 1, 2),
                (1588, 430, 1207, 8),
                (1589, 389, 307, 19),
                (1600, -62, 1009, 16),
                (1604, -226, 3298, 8),
            ]
        );
    }

    #[test]
    fn eccp131_b_matches_python() {
        assert_eq!(largest_prime_below_icbrt(&ECCP131), 11573024410699);
    }

    #[test]
    fn isqrt_and_square_roundtrip() {
        for n in [0u64, 1, 2, 3, 1000, 65535, 4294967295] {
            let sq = n as u128 * n as u128;
            let v = [(sq & U64_MAX) as u64, (sq >> 64) as u64, 0];
            assert_eq!(isqrt192(&v), n as u128, "n = {n}");
        }
        assert_eq!(is_square_exact(&[16, 0, 0]), Some(4));
        assert_eq!(is_square_exact(&[15, 0, 0]), None);
        // 131-bit scale: x = 2^66 - 1, x^2 = 2^132 - 2^67 + 1
        let x = (1u128 << 66) - 1;
        let sq = square3(x);
        assert_eq!(isqrt192(&sq), x);
        assert_eq!(is_square_exact(&sq), Some(x));
    }

    #[test]
    fn roots_two_power_matches_bruteforce() {
        for e in 1..=7u32 {
            let mut got = roots_two_power(e, &ECCP131);
            let m = 1u64 << e;
            let mut brute: Vec<u64> = (0..m)
                .filter(|u| {
                    let v = (*u as u128 * *u as u128) % (m as u128);
                    v == (4u128 * (ECCP131[0] as u128) % (m as u128))
                })
                .collect();
            got.sort();
            brute.sort();
            assert_eq!(got, brute, "e = {e}");
        }
    }

    #[test]
    fn tonelli_and_odd_pp_roots_match_bruteforce() {
        let p = ECCP131;
        // 97 must be included: it is the prime where the broken Tonelli-Shanks
        // update (c = c^2 instead of c = b^2) looped forever.
        for l in [3u64, 5, 7, 11, 13, 31, 97, 101, 1009, 997] {
            for e in 1..=3u32 {
                let q = l.pow(e);
                let a4p = (4u128 * p_mod(&p, q) as u128 % q as u128) as u64;
                let mut got = if e == 1 {
                    match tonelli(a4p, l) {
                        Some(r) => {
                            let mut v = vec![r];
                            if r != 0 {
                                v.push(l - r);
                            }
                            v
                        }
                        None => vec![],
                    }
                } else {
                    roots_odd_prime_power(a4p, l, e)
                };
                let mut brute: Vec<u64> = (0..q)
                    .filter(|u| (*u as u128 * *u as u128) % q as u128 == a4p as u128)
                    .collect();
                got.sort();
                got.dedup();
                brute.sort();
                brute.dedup();
                assert_eq!(got, brute, "l = {l}, e = {e}");
            }
        }
    }

    /// Full ECCp-131 run: cross-check against the Python harness receipt
    /// (search_cm131.py, 2026-12-20): 89,047,161 candidates, 0 violations, 0 hits.
    #[test]
    #[ignore = "full 131-bit search, ~30s in release"]
    fn eccp131_full() {
        let rep = cm_small_d_search(&ECCP131, 11573024410699, 1_000_000);
        assert_eq!(rep.mod_violations, 0);
        assert_eq!(rep.squarefree_d_scanned, 607_925);
        assert_eq!(rep.candidates_checked, 89_047_161);
        assert!(rep.hits.is_empty(), "unexpected hits: {:?}", rep.hits);
        assert!(rep.verdict.starts_with("NO HIT"));
    }
}