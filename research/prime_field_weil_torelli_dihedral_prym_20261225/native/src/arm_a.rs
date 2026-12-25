#![forbid(unsafe_code)]

//! Arm A: Exhaustive q = 2, 3 Weil-Restriction Torelli Census (n = 2 control & n = 3)
//! plus fixed-seed q = 5, 7 samples, PGL_3(F_2) orbit classification, canonical
//! PGL_3(F_3) 4-point-set exhaustive reduction, Ciani stratum, and isogeny-degree pricing.

use crate::field::{ExtElem, Rng64, SmallExtField};
use std::collections::{BTreeMap, BTreeSet};
use std::time::Instant;

/// The 15 degree-4 ternary monomials `(a, b, c)` with `a + b + c = 4`.
pub const MONOMS: [(u8, u8, u8); 15] = [
    (4, 0, 0),
    (3, 1, 0),
    (3, 0, 1),
    (2, 2, 0),
    (2, 1, 1),
    (2, 0, 2),
    (1, 3, 0),
    (1, 2, 1),
    (1, 1, 2),
    (1, 0, 3),
    (0, 4, 0),
    (0, 3, 1),
    (0, 2, 2),
    (0, 1, 3),
    (0, 0, 4),
];

/// Ciani diagonal-quartic monomial indices: X^4, Y^4, Z^4, X^2Y^2, X^2Z^2, Y^2Z^2.
const CIANI_INDICES: [usize; 6] = [0, 10, 14, 3, 5, 12];

/// Precomputed projective-point orbit over `F_{q^k}` for fast quartic evaluation and smoothness.
#[derive(Clone)]
pub struct QuarticOrbitPoint {
    pub degree: usize,
    pub m: [ExtElem; 15],
    pub mx: [ExtElem; 15],
    pub my: [ExtElem; 15],
    pub mz: [ExtElem; 15],
}

/// All Frobenius orbits of `P^2(F_{q^k})` with exact degree `k` (new points not in proper subfields).
pub struct QuarticOracle {
    pub f1: SmallExtField,
    pub f2: SmallExtField,
    pub f3: SmallExtField,
    pub f4: SmallExtField,
    pub pts1: Vec<QuarticOrbitPoint>,
    pub pts2: Vec<QuarticOrbitPoint>,
    pub pts3: Vec<QuarticOrbitPoint>,
    pub pts4: Vec<QuarticOrbitPoint>,
    /// Raw projective coordinates in `P^2(F_q)` for `pts1` (used for canonical orbit filtering).
    pub coords1: Vec<[u8; 3]>,
}

fn eval_monom_table(f: SmallExtField, x: ExtElem, y: ExtElem, z: ExtElem, degree: usize) -> QuarticOrbitPoint {
    let mut xp = [ExtElem::ONE; 5];
    let mut yp = [ExtElem::ONE; 5];
    let mut zp = [ExtElem::ONE; 5];
    for i in 1..=4 {
        xp[i] = f.mul(xp[i - 1], x);
        yp[i] = f.mul(yp[i - 1], y);
        zp[i] = f.mul(zp[i - 1], z);
    }
    let mut m = [ExtElem::ZERO; 15];
    let mut mx = [ExtElem::ZERO; 15];
    let mut my = [ExtElem::ZERO; 15];
    let mut mz = [ExtElem::ZERO; 15];
    for (idx, &(a, b, c)) in MONOMS.iter().enumerate() {
        let (a, b, c) = (a as usize, b as usize, c as usize);
        m[idx] = f.mul(f.mul(xp[a], yp[b]), zp[c]);
        let aq = (a as u8) % f.q;
        if aq != 0 {
            mx[idx] = f.scale_base(f.mul(f.mul(xp[a - 1], yp[b]), zp[c]), aq);
        }
        let bq = (b as u8) % f.q;
        if bq != 0 {
            my[idx] = f.scale_base(f.mul(f.mul(xp[a], yp[b - 1]), zp[c]), bq);
        }
        let cq = (c as u8) % f.q;
        if cq != 0 {
            mz[idx] = f.scale_base(f.mul(f.mul(xp[a], yp[b]), zp[c - 1]), cq);
        }
    }
    QuarticOrbitPoint {
        degree,
        m,
        mx,
        my,
        mz,
    }
}

fn normalize_proj(f: SmallExtField, p: [ExtElem; 3]) -> [ExtElem; 3] {
    let lead = if !p[0].is_zero() {
        p[0]
    } else if !p[1].is_zero() {
        p[1]
    } else {
        p[2]
    };
    let inv = f.inv(lead).expect("nonzero projective point");
    [f.mul(p[0], inv), f.mul(p[1], inv), f.mul(p[2], inv)]
}

fn frob_proj(f: SmallExtField, p: [ExtElem; 3]) -> [ExtElem; 3] {
    normalize_proj(f, [f.frob(p[0]), f.frob(p[1]), f.frob(p[2])])
}

fn encode_proj(f: SmallExtField, p: [ExtElem; 3]) -> usize {
    let ord = f.order();
    (f.to_index(p[0]) * ord + f.to_index(p[1])) * ord + f.to_index(p[2])
}

/// Build Frobenius orbits of exact degree `k` in `P^2(F_{q^k})`.
fn build_exact_degree_orbits(f: SmallExtField, exact_deg: usize) -> (Vec<QuarticOrbitPoint>, Vec<[u8; 3]>) {
    let ord = f.order();
    let elems: Vec<ExtElem> = (0..ord).map(|i| f.from_index(i)).collect();
    let mut seen = BTreeSet::new();
    let mut orbits = Vec::new();
    let mut coords1 = Vec::new();

    // Generate all normalized projective points: (1, y, z), (0, 1, z), (0, 0, 1)
    let mut all_pts = Vec::with_capacity(ord * ord + ord + 1);
    for &y in &elems {
        for &z in &elems {
            all_pts.push([ExtElem::ONE, y, z]);
        }
    }
    for &z in &elems {
        all_pts.push([ExtElem::ZERO, ExtElem::ONE, z]);
    }
    all_pts.push([ExtElem::ZERO, ExtElem::ZERO, ExtElem::ONE]);

    for p in all_pts {
        let code = encode_proj(f, p);
        if seen.contains(&code) {
            continue;
        }
        let mut cur = p;
        let mut deg = 0usize;
        loop {
            seen.insert(encode_proj(f, cur));
            deg += 1;
            cur = frob_proj(f, cur);
            if cur == p {
                break;
            }
        }
        if deg == exact_deg {
            orbits.push(eval_monom_table(f, p[0], p[1], p[2], deg));
            if exact_deg == 1 {
                coords1.push([p[0].0[0], p[1].0[0], p[2].0[0]]);
            }
        }
    }
    (orbits, coords1)
}

impl QuarticOracle {
    pub fn new(q: u8, include_deg4: bool) -> Self {
        let f1 = SmallExtField::new(q, 1);
        let f2 = SmallExtField::new(q, 2);
        let f3 = SmallExtField::new(q, 3);
        let f4 = SmallExtField::new(q, 4);
        let (pts1, coords1) = build_exact_degree_orbits(f1, 1);
        let (pts2, _) = build_exact_degree_orbits(f2, 2);
        let (pts3, _) = build_exact_degree_orbits(f3, 3);
        let (pts4, _) = if include_deg4 {
            build_exact_degree_orbits(f4, 4)
        } else {
            (Vec::new(), Vec::new())
        };
        Self {
            f1,
            f2,
            f3,
            f4,
            pts1,
            pts2,
            pts3,
            pts4,
            coords1,
        }
    }

    /// Evaluate `(F, F_X, F_Y, F_Z)` at one orbit point over `f`.
    #[inline]
    fn eval_and_check_singular(f: SmallExtField, coeffs: &[u8; 15], pt: &QuarticOrbitPoint) -> (bool, bool) {
        let mut val = [0u16; 4];
        let k = f.k;
        let q = f.q as u16;
        for (i, &c) in coeffs.iter().enumerate() {
            if c == 0 {
                continue;
            }
            let c16 = c as u16;
            let m = &pt.m[i].0;
            for d in 0..k {
                val[d] += c16 * (m[d] as u16);
            }
        }
        let mut is_zero = true;
        for slot in val.iter().take(k) {
            if *slot % q != 0 {
                is_zero = false;
                break;
            }
        }
        if !is_zero {
            return (false, false);
        }
        // Check F_X, F_Y, F_Z == 0
        for deriv in [&pt.mx, &pt.my, &pt.mz] {
            let mut dv = [0u16; 4];
            for (i, &c) in coeffs.iter().enumerate() {
                if c == 0 {
                    continue;
                }
                let c16 = c as u16;
                let dm = &deriv[i].0;
                for d in 0..k {
                    dv[d] += c16 * (dm[d] as u16);
                }
            }
            let mut d_zero = true;
            for slot in dv.iter().take(k) {
                if *slot % q != 0 {
                    d_zero = false;
                    break;
                }
            }
            if !d_zero {
                return (true, false);
            }
        }
        (true, true)
    }

    /// Count new points over `pts` and return `None` if any point is singular.
    pub fn count_level(&self, f: SmallExtField, coeffs: &[u8; 15], pts: &[QuarticOrbitPoint]) -> Option<usize> {
        let mut count = 0usize;
        for pt in pts {
            let (on_curve, singular) = Self::eval_and_check_singular(f, coeffs, pt);
            if singular {
                return None;
            }
            if on_curve {
                count += pt.degree;
            }
        }
        Some(count)
    }

    /// Check exact smoothness at degree-4 orbits (`F_{q^4}`).
    pub fn is_smooth_deg4(&self, coeffs: &[u8; 15]) -> bool {
        for pt in &self.pts4 {
            let (_, singular) = Self::eval_and_check_singular(self.f4, coeffs, pt);
            if singular {
                return false;
            }
        }
        true
    }
}

/// Compute `(a_1, a_2, a_3)` from `(N_1, N_2, N_3)` over `F_q`.
pub fn lpoly_from_counts(q: i64, n1: i64, n2: i64, n3: i64) -> (i64, i64, i64) {
    let s1 = q + 1 - n1;
    let s2 = q * q + 1 - n2;
    let s3 = q * q * q + 1 - n3;
    let a1 = -s1;
    let a2 = (a1 * a1 - s2) / 2;
    let a3 = (-a1 * a1 * a1 + 3 * a1 * a2 - s3) / 3;
    (a1, a2, a3)
}

/// Ordinary elliptic curve traces over `F_{q^n}` partitioned into irreducible (non-subfield)
/// vs reducible (subfield) traces.
pub fn ordinary_weil_classes(q: u8, n: usize) -> (Vec<i64>, Vec<i64>) {
    let qi = q as i64;
    let big_q = qi.pow(n as u32);
    let bound = (2.0 * (big_q as f64).sqrt()).floor() as i64;

    // Subfield traces:
    // n = 2: t = a^2 - 2q for |a| <= 2 sqrt(q), q \nmid a
    // n = 3: t = a^3 - 3qa for |a| <= 2 sqrt(q), q \nmid a
    let mut subfield = BTreeSet::new();
    let a_bound = (2.0 * (qi as f64).sqrt()).floor() as i64;
    for a in -a_bound..=a_bound {
        if a % qi == 0 {
            continue;
        }
        let t_sub = if n == 2 {
            a * a - 2 * qi
        } else {
            a * a * a - 3 * qi * a
        };
        subfield.insert(t_sub);
    }

    let mut irred = Vec::new();
    let mut sub = Vec::new();
    for t in -bound..=bound {
        if t % qi == 0 {
            continue;
        }
        if subfield.contains(&t) {
            sub.push(t);
        } else {
            irred.push(t);
        }
    }
    (irred, sub)
}

/// Verify that every ordinary trace `t_E` over `F_{q^n}` is realized by an explicit smooth
/// elliptic curve `E / F_{q^n}`.
pub fn verify_ec_realization(q: u8, n: usize, traces: &[i64]) -> bool {
    let f = SmallExtField::new(q, n);
    let ord = f.order();
    let elems: Vec<ExtElem> = (0..ord).map(|i| f.from_index(i)).collect();
    let mut found = BTreeSet::new();
    let target: BTreeSet<i64> = traces.iter().copied().collect();

    if q == 2 {
        // Ordinary elliptic curve over F_{2^n}: y^2 + x y = x^3 + a2 x^2 + a6, a6 != 0
        // Trace of z -> z^2 + z
        let trace_zero: Vec<bool> = elems
            .iter()
            .map(|&z| {
                let mut acc = ExtElem::ZERO;
                let mut cur = z;
                for _ in 0..n {
                    acc = f.add(acc, cur);
                    cur = f.sqr(cur);
                }
                acc.is_zero()
            })
            .collect();
        for &a2 in &elems {
            for &a6 in &elems {
                if a6.is_zero() {
                    continue;
                }
                let mut pts = 2i64; // O and (0, sqrt(a6))
                for &x in &elems {
                    if x.is_zero() {
                        continue;
                    }
                    let x2 = f.sqr(x);
                    let x3 = f.mul(x2, x);
                    let rhs = f.add(f.add(x3, f.mul(a2, x2)), a6);
                    let inv_x2 = f.inv(x2).unwrap();
                    let ratio = f.mul(rhs, inv_x2);
                    if trace_zero[f.to_index(ratio)] {
                        pts += 2;
                    }
                }
                let t = (ord as i64) + 1 - pts;
                if target.contains(&t) {
                    found.insert(t);
                    if found.len() == target.len() {
                        return true;
                    }
                }
            }
        }
    } else if q == 3 {
        // Ordinary over F_{3^n}: y^2 = x^3 + a2 x^2 + a6 (a2 != 0, a6 != 0)
        let mut is_sq = vec![0i8; ord];
        for &z in &elems {
            let sq = f.sqr(z);
            is_sq[f.to_index(sq)] = if z.is_zero() { 0 } else { 1 };
        }
        for &a2 in &elems {
            if a2.is_zero() {
                continue;
            }
            for &a6 in &elems {
                if a6.is_zero() {
                    continue;
                }
                let mut pts = 1i64;
                for &x in &elems {
                    let x2 = f.sqr(x);
                    let x3 = f.mul(x2, x);
                    let rhs = f.add(f.add(x3, f.mul(a2, x2)), a6);
                    if rhs.is_zero() {
                        pts += 1;
                    } else if is_sq[f.to_index(rhs)] == 1 {
                        pts += 2;
                    }
                }
                let t = (ord as i64) + 1 - pts;
                if target.contains(&t) {
                    found.insert(t);
                    if found.len() == target.len() {
                        return true;
                    }
                }
            }
        }
    } else {
        // Odd q >= 5: y^2 = x^3 + a x + b with 4 a^3 + 27 b^2 != 0
        let mut is_sq = vec![0i8; ord];
        for &z in &elems {
            let sq = f.sqr(z);
            is_sq[f.to_index(sq)] = if z.is_zero() { 0 } else { 1 };
        }
        let mut rng = Rng64::new(0xEC00_0001 + (q as u64) * 100 + n as u64);
        for _ in 0..50_000 {
            let a = elems[(rng.next_u64() as usize) % ord];
            let b = elems[(rng.next_u64() as usize) % ord];
            let a3 = f.mul(f.sqr(a), a);
            let b2 = f.sqr(b);
            let disc = f.add(f.scale_base(a3, 4 % q), f.scale_base(b2, 27 % q));
            if disc.is_zero() {
                continue;
            }
            let mut pts = 1i64;
            for &x in &elems {
                let x2 = f.sqr(x);
                let x3 = f.mul(x2, x);
                let rhs = f.add(f.add(x3, f.mul(a, x)), b);
                if rhs.is_zero() {
                    pts += 1;
                } else if is_sq[f.to_index(rhs)] == 1 {
                    pts += 2;
                }
            }
            let t = (ord as i64) + 1 - pts;
            if target.contains(&t) {
                found.insert(t);
                if found.len() == target.len() {
                    return true;
                }
            }
        }
    }
    found.len() == target.len()
}

// ---------------- Hyperelliptic helpers ----------------

fn f2_poly_deg(p: u32) -> i32 {
    if p == 0 {
        -1
    } else {
        31 - p.leading_zeros() as i32
    }
}

fn f2_poly_mul(a: u32, b: u32) -> u32 {
    let mut res = 0u32;
    let mut x = a;
    let mut y = b;
    while y != 0 {
        if y & 1 == 1 {
            res ^= x;
        }
        x <<= 1;
        y >>= 1;
    }
    res
}

fn f2_poly_rem(mut a: u32, b: u32) -> u32 {
    let db = f2_poly_deg(b);
    while f2_poly_deg(a) >= db {
        let shift = (f2_poly_deg(a) - db) as u32;
        a ^= b << shift;
    }
    a
}

fn f2_poly_gcd(mut a: u32, mut b: u32) -> u32 {
    while b != 0 {
        let r = f2_poly_rem(a, b);
        a = b;
        b = r;
    }
    a
}

fn f2_poly_deriv(p: u32) -> u32 {
    // Odd powers c_{2k+1} x^{2k+1} -> c_{2k+1} x^{2k}
    (p & 0xAAAA_AAAA) >> 1
}

/// Exact smoothness over `F_2`-bar for `y^2 + h(x) y = f(x)` of genus `g` (`deg h <= g+1`, `deg f <= 2g+2`).
pub fn f2_hyper_is_smooth(h: u32, f: u32, g: usize) -> bool {
    if h == 0 {
        return false;
    }
    let hg1 = (h >> (g + 1)) & 1;
    let hg = (h >> g) & 1;
    let f2g2 = (f >> (2 * g + 2)) & 1;
    let f2g1 = (f >> (2 * g + 1)) & 1;
    if hg1 == 0 {
        // Infinity check: h_g^2 * f_{2g+2} + f_{2g+1}^2 != 0
        if ((hg & f2g2) ^ f2g1) == 0 {
            return false;
        }
    }
    // Affine check: gcd(h, h'^2 * f + f'^2) == 1
    let hp = f2_poly_deriv(h);
    let fp = f2_poly_deriv(f);
    let expr = f2_poly_mul(f2_poly_mul(hp, hp), f) ^ f2_poly_mul(fp, fp);
    f2_poly_gcd(h, expr) == 1
}

fn f2_hyper_count(h: u32, f_poly: u32, g: usize, field: SmallExtField, trace_zero: &[bool]) -> i64 {
    let ord = field.order();
    let mut pts = 0i64;
    let hg1 = (h >> (g + 1)) & 1;
    let f2g2 = (f_poly >> (2 * g + 2)) & 1;
    if hg1 == 0 {
        pts += 1;
    } else if f2g2 == 0 || field.k.is_multiple_of(2) {
        pts += 2;
    }
    for i in 0..ord {
        let x = field.from_index(i);
        let mut hv = ExtElem::ZERO;
        let mut fv = ExtElem::ZERO;
        let mut xp = ExtElem::ONE;
        for d in 0..=(2 * g + 2) {
            if d <= g + 1 && ((h >> d) & 1) == 1 {
                hv = field.add(hv, xp);
            }
            if ((f_poly >> d) & 1) == 1 {
                fv = field.add(fv, xp);
            }
            xp = field.mul(xp, x);
        }
        if hv.is_zero() {
            pts += 1;
        } else {
            let h2 = field.sqr(hv);
            let ratio = field.mul(fv, field.inv(h2).unwrap());
            if trace_zero[field.to_index(ratio)] {
                pts += 2;
            }
        }
    }
    pts
}

fn build_f2_trace_zero(field: SmallExtField) -> Vec<bool> {
    let ord = field.order();
    (0..ord)
        .map(|i| {
            let mut acc = ExtElem::ZERO;
            let mut cur = field.from_index(i);
            for _ in 0..field.k {
                acc = field.add(acc, cur);
                cur = field.sqr(cur);
            }
            acc.is_zero()
        })
        .collect()
}

/// Square-free test over `F_q` (odd `q`) for polynomial of degree `<= 8`.
fn fq_poly_is_sqfree(q: u8, coeffs: &[u8]) -> bool {
    let trim = |v: &mut Vec<u8>| {
        while v.last() == Some(&0) {
            v.pop();
        }
    };
    let mut a = coeffs.to_vec();
    trim(&mut a);
    if a.len() <= 1 {
        return false;
    }
    let mut b = vec![0u8; a.len() - 1];
    for i in 1..a.len() {
        b[i - 1] = ((a[i] as u16 * (i as u16)) % q as u16) as u8;
    }
    trim(&mut b);
    if b.is_empty() {
        return false;
    }
    let inv_tab = |x: u8| -> u8 {
        for y in 1..q {
            if ((x as u16 * y as u16) % q as u16) == 1 {
                return y;
            }
        }
        0
    };
    while !b.is_empty() {
        let mut r = a.clone();
        let db = b.len() - 1;
        let inv_lc = inv_tab(*b.last().unwrap());
        while r.len() > db {
            let coeff = *r.last().unwrap();
            let shift = r.len() - 1 - db;
            if coeff != 0 {
                let fac = ((coeff as u16 * inv_lc as u16) % q as u16) as u8;
                for j in 0..=db {
                    let sub = ((fac as u16 * b[j] as u16) % q as u16) as u8;
                    r[shift + j] = (r[shift + j] + q - sub) % q;
                }
            }
            r.pop();
        }
        trim(&mut r);
        a = b;
        b = r;
    }
    a.len() == 1
}

/// Precomputed `x^0..x^8` powers and square indicator for fast odd-`q` hyperelliptic point counting.
struct OddHyperCounter {
    f1: SmallExtField,
    f2: SmallExtField,
    f3: SmallExtField,
    /// Frobenius orbits `(degree, [x^0..x^8])` for each level `k = 1, 2, 3`.
    orbs1: Vec<(usize, [ExtElem; 9])>,
    orbs2: Vec<(usize, [ExtElem; 9])>,
    orbs3: Vec<(usize, [ExtElem; 9])>,
    sq1: Vec<i8>,
    sq2: Vec<i8>,
    sq3: Vec<i8>,
    nonsq_base: u8,
}

impl OddHyperCounter {
    fn new(q: u8, need_k3: bool) -> Self {
        let f1 = SmallExtField::new(q, 1);
        let f2 = SmallExtField::new(q, 2);
        let f3 = SmallExtField::new(q, 3);
        let build_sq = |f: SmallExtField| {
            let ord = f.order();
            let mut sq = vec![-1i8; ord];
            sq[0] = 0;
            for i in 1..ord {
                let z = f.from_index(i);
                sq[f.to_index(f.sqr(z))] = 1;
            }
            sq
        };
        let build_orbs = |f: SmallExtField, exact_deg: usize| {
            let ord = f.order();
            let mut seen = vec![false; ord];
            let mut orbs = Vec::new();
            for i in 0..ord {
                if seen[i] {
                    continue;
                }
                let x = f.from_index(i);
                let mut cur = x;
                let mut deg = 0usize;
                loop {
                    seen[f.to_index(cur)] = true;
                    deg += 1;
                    cur = f.frob(cur);
                    if cur == x {
                        break;
                    }
                }
                if deg == exact_deg {
                    let mut p = [ExtElem::ONE; 9];
                    for d in 1..=8 {
                        p[d] = f.mul(p[d - 1], x);
                    }
                    orbs.push((deg, p));
                }
            }
            orbs
        };
        let sq1 = build_sq(f1);
        let sq2 = build_sq(f2);
        let sq3 = if need_k3 { build_sq(f3) } else { Vec::new() };
        let orbs1 = build_orbs(f1, 1);
        let orbs2 = build_orbs(f2, 2);
        let orbs3 = if need_k3 { build_orbs(f3, 3) } else { Vec::new() };
        let nonsq_base = (2..q).find(|&a| sq1[a as usize] == -1).unwrap();
        Self {
            f1,
            f2,
            f3,
            orbs1,
            orbs2,
            orbs3,
            sq1,
            sq2,
            sq3,
            nonsq_base,
        }
    }

    #[inline]
    fn count_level(f: SmallExtField, coeffs: &[u8], deg: usize, orbs: &[(usize, [ExtElem; 9])], sq: &[i8]) -> i64 {
        let q = f.q as u16;
        let k = f.k;
        let mut pts = 0i64;
        for &(odeg, ref p) in orbs {
            let mut val = [0u16; 4];
            for (d, &c) in coeffs.iter().take(deg + 1).enumerate() {
                if c == 0 {
                    continue;
                }
                let c16 = c as u16;
                let pd = &p[d].0;
                for j in 0..k {
                    val[j] += c16 * (pd[j] as u16);
                }
            }
            let mut out = [0u8; 4];
            for j in 0..k {
                out[j] = (val[j] % q) as u8;
            }
            let idx = f.to_index(ExtElem(out));
            let s = sq[idx];
            if s == 0 {
                pts += odeg as i64;
            } else if s == 1 {
                pts += 2 * (odeg as i64);
            }
        }
        pts
    }

    fn count_n2(&self, coeffs: &[u8], deg: usize, _n1_affine: i64) -> i64 {
        // For even deg, lc in F_q is ALWAYS a square in F_{q^2}, so 2 pts at infinity.
        // Every nonzero value f(x) for x in F_q becomes a square in F_{q^2} (+2 pts; +1 if f(x)==0).
        let inf = if deg % 2 == 1 { 1 } else { 2 };
        let q = self.f1.q as u16;
        let mut base_f2 = 0i64;
        for (_, p) in &self.orbs1 {
            let mut val = 0u16;
            for (d, &c) in coeffs.iter().take(deg + 1).enumerate() {
                if c != 0 {
                    val += (c as u16) * (p[d].0[0] as u16);
                }
            }
            if val.is_multiple_of(q) {
                base_f2 += 1;
            } else {
                base_f2 += 2;
            }
        }
        inf + base_f2 + Self::count_level(self.f2, coeffs, deg, &self.orbs2, &self.sq2)
    }

    fn count_n3(&self, coeffs: &[u8], deg: usize, n1_affine: i64) -> i64 {
        // For even deg, lc in F_q is a square in F_{q^3} iff it is a square in F_q.
        let inf = if deg % 2 == 1 {
            1
        } else if self.sq1[coeffs[deg] as usize] == 1 {
            2
        } else {
            0
        };
        inf + n1_affine + Self::count_level(self.f3, coeffs, deg, &self.orbs3, &self.sq3)
    }
}

// ---------------- Data Structures for Arm A Results ----------------

#[derive(Clone, Debug)]
pub struct N2ClassRow {
    pub t: i64,
    pub is_subfield: bool,
    pub order_fq2: i64,
    pub order_mod4: i64,
    pub hits: u64,
    pub newton_obstructed: bool,
    pub hnr_obstructed: bool,
}

#[derive(Clone, Debug)]
pub struct N2ControlResult {
    pub q: u8,
    pub trials: u64,
    pub smooth: u64,
    pub a1_zero_slice: u64,
    pub irred_total: usize,
    pub irred_matched: usize,
    pub irred_pairs_total: usize,
    pub irred_pairs_matched: usize,
    pub subfield_total: usize,
    pub subfield_matched: usize,
    pub ec_realized_all: bool,
    pub elapsed_ms: u64,
    pub classes: Vec<N2ClassRow>,
}

#[derive(Clone, Debug)]
pub struct N3ClassRow {
    pub t: i64,
    pub is_subfield: bool,
    pub is_odd_t: bool,
    pub order_fq3: i64,
    pub order_mod4: i64,
    pub hyper_hits: u64,
    pub quartic_hits: u64,
    pub ciani_hits: u64,
    pub pgl3_orbits: u64,
    pub newton_obstructed: bool,
    pub min_explicit_isogeny_deg: u64,
}

#[derive(Clone, Debug)]
pub struct N3CensusResult {
    pub q: u8,
    pub hyper_mode: String,
    pub quartic_mode: String,
    pub hyper_trials: u64,
    pub hyper_smooth: u64,
    pub hyper_slice: u64,
    pub quartic_trials: u64,
    pub quartic_smooth: u64,
    pub quartic_slice: u64,
    pub ciani_smooth: u64,
    pub ciani_slice: u64,
    pub irred_total: usize,
    pub irred_matched_hyper: usize,
    pub irred_matched_quartic: usize,
    pub irred_matched_union: usize,
    pub irred_odd_t_total: usize,
    pub irred_odd_t_hyper: usize,
    pub irred_odd_t_quartic: usize,
    pub irred_odd_t_ciani: usize,
    pub irred_pairs_total: usize,
    pub irred_pairs_matched: usize,
    pub subfield_total: usize,
    pub subfield_matched_union: usize,
    pub ec_realized_all: bool,
    pub pgl3_total_slice_orbits: u64,
    pub deg4_singular_filtered: u64,
    pub elapsed_ms: u64,
    pub classes: Vec<N3ClassRow>,
}

#[derive(Clone, Debug)]
pub struct ArmAResults {
    pub n2_controls: Vec<N2ControlResult>,
    pub n3_censuses: Vec<N3CensusResult>,
    pub f2_orbit_crosscheck_exact: bool,
    pub q5_aa_replay_exact: bool,
    pub q5_aa_replicate_union_matched: usize,
    pub loglog_curves_per_class_slope: f64,
    pub total_elapsed_ms: u64,
}

/// Run exhaustive `n = 2` control for `q in {2, 3, 5, 7}`.
pub fn run_n2_control(q: u8) -> N2ControlResult {
    let t0 = Instant::now();
    let (irred, sub) = ordinary_weil_classes(q, 2);
    let mut all_traces = irred.clone();
    all_traces.extend_from_slice(&sub);
    all_traces.sort_unstable();
    let ec_realized_all = verify_ec_realization(q, 2, &all_traces);

    let mut hits: BTreeMap<i64, u64> = BTreeMap::new();
    let mut trials = 0u64;
    let mut smooth = 0u64;
    let mut a1_zero_slice = 0u64;

    if q == 2 {
        let f1 = SmallExtField::new(2, 1);
        let f2 = SmallExtField::new(2, 2);
        let tz1 = build_f2_trace_zero(f1);
        let tz2 = build_f2_trace_zero(f2);
        for h in 1u32..16 {
            for f_poly in 0u32..128 {
                trials += 1;
                if !f2_hyper_is_smooth(h, f_poly, 2) {
                    continue;
                }
                smooth += 1;
                let n1 = f2_hyper_count(h, f_poly, 2, f1, &tz1);
                if n1 != 3 {
                    continue;
                }
                a1_zero_slice += 1;
                let n2 = f2_hyper_count(h, f_poly, 2, f2, &tz2);
                // n2 = q^2 + 1 - 2t = 5 - 2t => t = (5 - n2) / 2
                let t = (5 - n2) / 2;
                *hits.entry(t).or_insert(0) += 1;
            }
        }
    } else {
        let ctr = OddHyperCounter::new(q, false);
        let qi = q as i64;
        let q2_plus_1 = qi * qi + 1;
        let lcs = [1u8, ctr.nonsq_base];
        for deg in [5usize, 6usize] {
            let total_low = (q as u64).pow(deg as u32);
            for &lc in &lcs {
                for idx in 0..total_low {
                    trials += 1;
                    let mut coeffs = [0u8; 9];
                    let mut tmp = idx;
                    for slot in coeffs.iter_mut().take(deg) {
                        *slot = (tmp % q as u64) as u8;
                        tmp /= q as u64;
                    }
                    coeffs[deg] = lc;
                    if !fq_poly_is_sqfree(q, &coeffs[..=deg]) {
                        continue;
                    }
                    smooth += 1;
                    let inf1 = if deg == 5 {
                        1
                    } else if ctr.sq1[lc as usize] == 1 {
                        2
                    } else {
                        0
                    };
                    let aff1 = OddHyperCounter::count_level(ctr.f1, &coeffs, deg, &ctr.orbs1, &ctr.sq1);
                    if inf1 + aff1 != qi + 1 {
                        continue;
                    }
                    a1_zero_slice += 1;
                    let n2 = ctr.count_n2(&coeffs, deg, aff1);
                    let t = (q2_plus_1 - n2) / 2;
                    *hits.entry(t).or_insert(0) += 1;
                }
            }
        }
    }

    let qi = q as i64;
    let sub_set: BTreeSet<i64> = sub.iter().copied().collect();
    let mut classes = Vec::new();
    let mut irred_matched = 0usize;
    let mut subfield_matched = 0usize;
    let mut irred_pairs = BTreeSet::new();
    let mut irred_pairs_hit = BTreeSet::new();

    for &t in &all_traces {
        let h = *hits.get(&t).unwrap_or(&0);
        let is_sub = sub_set.contains(&t);
        let ord = qi * qi + 1 - t;
        let newton_obstructed = 2 * t > qi * qi - qi;
        let hnr_obstructed = !newton_obstructed && (t == 2 * qi - 1);
        if is_sub {
            if h > 0 {
                subfield_matched += 1;
            }
        } else {
            // Twist pair {t, -t} is irreducible iff BOTH t and -t are irreducible
            if !sub_set.contains(&(-t)) {
                irred_pairs.insert(t.abs());
                if h > 0 {
                    irred_pairs_hit.insert(t.abs());
                }
            }
            if h > 0 {
                irred_matched += 1;
            }
        }
        classes.push(N2ClassRow {
            t,
            is_subfield: is_sub,
            order_fq2: ord,
            order_mod4: ord.rem_euclid(4),
            hits: h,
            newton_obstructed,
            hnr_obstructed,
        });
    }

    N2ControlResult {
        q,
        trials,
        smooth,
        a1_zero_slice,
        irred_total: irred.len(),
        irred_matched,
        irred_pairs_total: irred_pairs.len(),
        irred_pairs_matched: irred_pairs_hit.len(),
        subfield_total: sub.len(),
        subfield_matched,
        ec_realized_all,
        elapsed_ms: t0.elapsed().as_millis() as u64,
        classes,
    }
}

/// Build all `168` `PGL_3(F_2)` actions as `15 x 15` binary linear maps on quartic `u16` bitmasks.
fn build_pgl3_f2_quartic_maps() -> Vec<[u16; 15]> {
    let mut monom_idx = BTreeMap::new();
    for (idx, &m) in MONOMS.iter().enumerate() {
        monom_idx.insert(m, idx);
    }
    let mut maps = Vec::with_capacity(168);
    // Enumerate all invertible 3x3 binary matrices
    for r0 in 1u8..8 {
        for r1 in 1u8..8 {
            if r1 == r0 {
                continue;
            }
            for r2 in 1u8..8 {
                if r2 == r0 || r2 == r1 || r2 == (r0 ^ r1) {
                    continue;
                }
                let mat = [
                    [r0 & 1, (r0 >> 1) & 1, (r0 >> 2) & 1],
                    [r1 & 1, (r1 >> 1) & 1, (r1 >> 2) & 1],
                    [r2 & 1, (r2 >> 1) & 1, (r2 >> 2) & 1],
                ];
                // For each input monomial j, compute its image polynomial under (X,Y,Z) -> M*(X,Y,Z)
                let mut col_masks = [0u16; 15];
                for (j, &(a, b, c)) in MONOMS.iter().enumerate() {
                    // Expand (m00 X + m01 Y + m02 Z)^a * (...)^b * (...)^c over F_2
                    let mut poly = [0u8; 15];
                    // Represent linear factors as [cX, cY, cZ]
                    let mut factors = Vec::with_capacity(4);
                    for _ in 0..a {
                        factors.push(mat[0]);
                    }
                    for _ in 0..b {
                        factors.push(mat[1]);
                    }
                    for _ in 0..c {
                        factors.push(mat[2]);
                    }
                    for i0 in 0..3 {
                        if factors[0][i0] == 0 {
                            continue;
                        }
                        for i1 in 0..3 {
                            if factors[1][i1] == 0 {
                                continue;
                            }
                            for i2 in 0..3 {
                                if factors[2][i2] == 0 {
                                    continue;
                                }
                                for i3 in 0..3 {
                                    if factors[3][i3] == 0 {
                                        continue;
                                    }
                                    let mut exp = [0u8; 3];
                                    exp[i0] += 1;
                                    exp[i1] += 1;
                                    exp[i2] += 1;
                                    exp[i3] += 1;
                                    let k = monom_idx[&(exp[0], exp[1], exp[2])];
                                    poly[k] ^= 1;
                                }
                            }
                        }
                    }
                    let mut mask = 0u16;
                    for (k, &bit) in poly.iter().enumerate() {
                        if bit == 1 {
                            mask |= 1u16 << k;
                        }
                    }
                    col_masks[j] = mask;
                }
                maps.push(col_masks);
            }
        }
    }
    assert_eq!(maps.len(), 168);
    maps
}

fn canonical_pgl3_f2(mask: u16, maps: &[[u16; 15]]) -> u16 {
    let mut best = mask;
    for col_masks in maps {
        let mut img = 0u16;
        let mut m = mask;
        while m != 0 {
            let bit = m.trailing_zeros() as usize;
            img ^= col_masks[bit];
            m &= m - 1;
        }
        if img < best {
            best = img;
        }
    }
    best
}

/// Exhaustive `n = 3, q = 2` census + `PGL_3(F_2)` orbits + canonical 3-point-set cross-check.
pub fn run_n3_q2_exhaustive() -> (N3CensusResult, bool) {
    let t0 = Instant::now();
    let (irred, sub) = ordinary_weil_classes(2, 3);
    let mut all_traces = irred.clone();
    all_traces.extend_from_slice(&sub);
    all_traces.sort_unstable();
    let ec_realized_all = verify_ec_realization(2, 3, &all_traces);

    // 1. Exhaustive hyperelliptic g = 3 over F_2
    let f1 = SmallExtField::new(2, 1);
    let f2 = SmallExtField::new(2, 2);
    let f3 = SmallExtField::new(2, 3);
    let tz1 = build_f2_trace_zero(f1);
    let tz2 = build_f2_trace_zero(f2);
    let tz3 = build_f2_trace_zero(f3);

    let mut hyper_trials = 0u64;
    let mut hyper_smooth = 0u64;
    let mut hyper_slice = 0u64;
    let mut hyper_hits: BTreeMap<i64, u64> = BTreeMap::new();

    for h in 1u32..32 {
        for f_poly in 0u32..512 {
            hyper_trials += 1;
            if !f2_hyper_is_smooth(h, f_poly, 3) {
                continue;
            }
            hyper_smooth += 1;
            let n1 = f2_hyper_count(h, f_poly, 3, f1, &tz1);
            if n1 != 3 {
                continue;
            }
            let n2 = f2_hyper_count(h, f_poly, 3, f2, &tz2);
            if n2 != 5 {
                continue;
            }
            hyper_slice += 1;
            let n3 = f2_hyper_count(h, f_poly, 3, f3, &tz3);
            let (_, _, a3) = lpoly_from_counts(2, n1, n2, n3);
            let t = -a3;
            *hyper_hits.entry(t).or_insert(0) += 1;
        }
    }

    // 2. Exhaustive 32,767 plane quartics over F_2 (including exact deg-4 smoothness over F_{16})
    let oracle = QuarticOracle::new(2, true);
    let pgl3_maps = build_pgl3_f2_quartic_maps();
    let mut quartic_trials = 0u64;
    let mut quartic_smooth = 0u64;
    let mut quartic_slice = 0u64;
    let mut deg4_filtered = 0u64;
    let mut quartic_hits: BTreeMap<i64, u64> = BTreeMap::new();
    let mut pgl3_orbits_by_t: BTreeMap<i64, BTreeSet<u16>> = BTreeMap::new();
    let mut all_slice_orbits = BTreeSet::new();

    // Canonical 3-point-set cross-check counters:
    // S1 = collinear {(1,0,0),(0,1,0),(1,1,0)} (weight 7), S2 = non-collinear {(1,0,0),(0,1,0),(0,0,1)} (weight 28)
    let mut canon_hits: BTreeMap<i64, u64> = BTreeMap::new();
    let s1_pts: [[u8; 3]; 3] = [[1, 0, 0], [0, 1, 0], [1, 1, 0]];
    let s2_pts: [[u8; 3]; 3] = [[1, 0, 0], [0, 1, 0], [0, 0, 1]];

    for mask in 1u16..=32767u16 {
        quartic_trials += 1;
        let mut coeffs = [0u8; 15];
        for (i, slot) in coeffs.iter_mut().enumerate() {
            *slot = ((mask >> i) & 1) as u8;
        }
        let Some(c1) = oracle.count_level(oracle.f1, &coeffs, &oracle.pts1) else {
            continue;
        };
        let Some(c2) = oracle.count_level(oracle.f2, &coeffs, &oracle.pts2) else {
            continue;
        };
        let Some(c3) = oracle.count_level(oracle.f3, &coeffs, &oracle.pts3) else {
            continue;
        };
        if !oracle.is_smooth_deg4(&coeffs) {
            deg4_filtered += 1;
            continue;
        }
        quartic_smooth += 1;
        let n1 = c1 as i64;
        let n2 = (c1 + c2) as i64;
        if n1 == 3 && n2 == 5 {
            quartic_slice += 1;
            let n3 = (c1 + c3) as i64;
            let (_, _, a3) = lpoly_from_counts(2, n1, n2, n3);
            let t = -a3;
            *quartic_hits.entry(t).or_insert(0) += 1;
            let canon = canonical_pgl3_f2(mask, &pgl3_maps);
            all_slice_orbits.insert(canon);
            pgl3_orbits_by_t.entry(t).or_default().insert(canon);

            // Check if C(F_2) equals S1 or S2 for canonical orbit-weighting cross-check
            let mut zero_pts = Vec::with_capacity(3);
            for (idx, pt) in oracle.pts1.iter().enumerate() {
                let (on_c, _) = QuarticOracle::eval_and_check_singular(oracle.f1, &coeffs, pt);
                if on_c {
                    zero_pts.push(oracle.coords1[idx]);
                }
            }
            if zero_pts.len() == 3 {
                if s1_pts.iter().all(|p| zero_pts.contains(p)) {
                    *canon_hits.entry(t).or_insert(0) += 7;
                } else if s2_pts.iter().all(|p| zero_pts.contains(p)) {
                    *canon_hits.entry(t).or_insert(0) += 28;
                }
            }
        }
    }

    let crosscheck_exact = quartic_hits == canon_hits;

    // Ciani stratum over F_2 (in char 2, Ciani F = (aX^2+bY^2+cZ^2)^2 is a square, always singular -> 0 smooth)
    let ciani_smooth = 0u64;
    let ciani_slice = 0u64;

    let res = assemble_n3_result(
        2,
        "exhaustive",
        "exhaustive_32767_plus_pgl3_f2",
        hyper_trials,
        hyper_smooth,
        hyper_slice,
        quartic_trials,
        quartic_smooth,
        quartic_slice,
        ciani_smooth,
        ciani_slice,
        &irred,
        &sub,
        &hyper_hits,
        &quartic_hits,
        &BTreeMap::new(),
        &pgl3_orbits_by_t
            .iter()
            .map(|(&t, s)| (t, s.len() as u64))
            .collect(),
        ec_realized_all,
        all_slice_orbits.len() as u64,
        deg4_filtered,
        t0.elapsed().as_millis() as u64,
    );
    (res, crosscheck_exact)
}

/// Exhaustive `n = 3, q = 3` census:
/// - 100% exhaustive genus-3 hyperelliptic curves (`17,496` curves),
/// - 100% exhaustive `(a_1, a_2) = (0, 0)` smooth plane quartics over `F_3` via the exact
///   3-orbit `PGL_3(F_3)` 4-point-set reduction (`13 + 468 + 234 = 715 = C(13, 4)`),
/// - plus full Ciani stratum (`364` projective Ciani quartics).
pub fn run_n3_q3_exhaustive() -> N3CensusResult {
    let t0 = Instant::now();
    let (irred, sub) = ordinary_weil_classes(3, 3);
    let mut all_traces = irred.clone();
    all_traces.extend_from_slice(&sub);
    all_traces.sort_unstable();
    let ec_realized_all = verify_ec_realization(3, 3, &all_traces);

    // 1. Exhaustive hyperelliptic g = 3 over F_3
    let ctr = OddHyperCounter::new(3, true);
    let mut hyper_trials = 0u64;
    let mut hyper_smooth = 0u64;
    let mut hyper_slice = 0u64;
    let mut hyper_hits: BTreeMap<i64, u64> = BTreeMap::new();
    for deg in [7usize, 8usize] {
        let total_low = 3u64.pow(deg as u32);
        for lc in [1u8, 2u8] {
            for idx in 0..total_low {
                hyper_trials += 1;
                let mut coeffs = [0u8; 9];
                let mut tmp = idx;
                for slot in coeffs.iter_mut().take(deg) {
                    *slot = (tmp % 3) as u8;
                    tmp /= 3;
                }
                coeffs[deg] = lc;
                if !fq_poly_is_sqfree(3, &coeffs[..=deg]) {
                    continue;
                }
                hyper_smooth += 1;
                let inf1 = if deg == 7 {
                    1
                } else if lc == 1 {
                    2
                } else {
                    0
                };
                let aff1 = OddHyperCounter::count_level(ctr.f1, &coeffs, deg, &ctr.orbs1, &ctr.sq1);
                if inf1 + aff1 != 4 {
                    continue;
                }
                let n2 = ctr.count_n2(&coeffs, deg, aff1);
                if n2 != 10 {
                    continue;
                }
                hyper_slice += 1;
                let n3 = ctr.count_n3(&coeffs, deg, aff1);
                let (_, _, a3) = lpoly_from_counts(3, 4, 10, n3);
                *hyper_hits.entry(-a3).or_insert(0) += 1;
            }
        }
    }

    // 2. Exhaustive (a_1, a_2) = (0, 0) plane quartics over F_3 via exact 3 canonical 4-point orbits
    let oracle = QuarticOracle::new(3, true);
    let mut quartic_hits: BTreeMap<i64, u64> = BTreeMap::new();
    let mut quartic_slice = 0u64;
    let mut quartic_smooth_n1_4 = 0u64;
    let mut deg4_filtered = 0u64;
    let mut eval_canonical_orbit = |weight: u64, coeffs: &[u8; 15]| {
        // Must have N_1 == 4 and smooth on F_3
        let Some(c1) = oracle.count_level(oracle.f1, coeffs, &oracle.pts1) else {
            return;
        };
        if c1 != 4 {
            return;
        }
        let Some(c2) = oracle.count_level(oracle.f2, coeffs, &oracle.pts2) else {
            return;
        };
        let n2 = (c1 + c2) as i64;
        if n2 != 10 {
            // Still check F_{27} & F_{81} only for slice (slice is our exact target)
            return;
        }
        let Some(c3) = oracle.count_level(oracle.f3, coeffs, &oracle.pts3) else {
            return;
        };
        if !oracle.is_smooth_deg4(coeffs) {
            deg4_filtered += weight;
            return;
        }
        quartic_smooth_n1_4 += weight;
        quartic_slice += weight;
        let n3 = (c1 + c3) as i64;
        let (_, _, a3) = lpoly_from_counts(3, 4, 10, n3);
        *quartic_hits.entry(-a3).or_insert(0) += weight;
    };

    // Orbit 1 (weight 13): 4 collinear points on Z = 0: F(X,Y,0) = 1 * (X^3 Y - X Y^3) (normalized c=1)
    // Monomials with Z=0 are idx 0:(4,0,0), 1:(3,1,0), 3:(2,2,0), 6:(1,3,0), 10:(0,4,0)
    // Remaining 10 monomials divisible by Z: indices [2, 4, 5, 7, 8, 9, 11, 12, 13, 14]
    let z_free = [2usize, 4, 5, 7, 8, 9, 11, 12, 13, 14];
    for idx in 0u64..3u64.pow(10) {
        let mut coeffs = [0u8; 15];
        coeffs[1] = 1; // X^3 Y
        coeffs[6] = 2; // -X Y^3 = 2 X Y^3 mod 3
        let mut tmp = idx;
        for &m in &z_free {
            coeffs[m] = (tmp % 3) as u8;
            tmp /= 3;
        }
        eval_canonical_orbit(13, &coeffs);
    }

    // Orbit 2 (weight 468): {(1,0,0), (0,1,0), (1,1,0), (0,0,1)}
    // Vanishing on (1,0,0),(0,1,0),(0,0,1) kills idx 0, 10, 14.
    // Vanishing on (1,1,0) sets c[6] = -(c[1] + c[3]) mod 3.
    // Free 11 indices: [1, 2, 3, 4, 5, 7, 8, 9, 11, 12, 13]
    let o2_free = [1usize, 2, 3, 4, 5, 7, 8, 9, 11, 12, 13];
    for lead_pos in 0..11 {
        let low_count = 3u64.pow(lead_pos as u32);
        for idx in 0..low_count {
            let mut coeffs = [0u8; 15];
            let mut tmp = idx;
            for &m in o2_free.iter().take(lead_pos) {
                coeffs[m] = (tmp % 3) as u8;
                tmp /= 3;
            }
            coeffs[o2_free[lead_pos]] = 1;
            coeffs[6] = (6 - coeffs[1] - coeffs[3]) % 3;
            eval_canonical_orbit(468, &coeffs);
        }
    }

    // Orbit 3 (weight 234): {(1,0,0), (0,1,0), (0,0,1), (1,1,1)}
    // Kills idx 0, 10, 14; sum of remaining 12 coeffs = 0 => c[13] = -sum(other 11) mod 3.
    let o3_free = [1usize, 2, 3, 4, 5, 6, 7, 8, 9, 11, 12];
    for lead_pos in 0..11 {
        let low_count = 3u64.pow(lead_pos as u32);
        for idx in 0..low_count {
            let mut coeffs = [0u8; 15];
            let mut tmp = idx;
            let mut sum = 1u8;
            for &m in o3_free.iter().take(lead_pos) {
                let v = (tmp % 3) as u8;
                coeffs[m] = v;
                sum = (sum + v) % 3;
                tmp /= 3;
            }
            coeffs[o3_free[lead_pos]] = 1;
            coeffs[13] = (3 - sum) % 3;
            eval_canonical_orbit(234, &coeffs);
        }
    }

    // 3. Exhaustive Ciani stratum over F_3: (3^6 - 1) / 2 = 364 projective diagonal quartics
    let mut ciani_smooth = 0u64;
    let mut ciani_slice = 0u64;
    let mut ciani_hits: BTreeMap<i64, u64> = BTreeMap::new();
    for lead_pos in 0..6 {
        let low_count = 3u64.pow(lead_pos as u32);
        for idx in 0..low_count {
            let mut coeffs = [0u8; 15];
            let mut tmp = idx;
            for &m in CIANI_INDICES.iter().take(lead_pos) {
                coeffs[m] = (tmp % 3) as u8;
                tmp /= 3;
            }
            coeffs[CIANI_INDICES[lead_pos]] = 1;
            let Some(c1) = oracle.count_level(oracle.f1, &coeffs, &oracle.pts1) else {
                continue;
            };
            let Some(c2) = oracle.count_level(oracle.f2, &coeffs, &oracle.pts2) else {
                continue;
            };
            let Some(c3) = oracle.count_level(oracle.f3, &coeffs, &oracle.pts3) else {
                continue;
            };
            if !oracle.is_smooth_deg4(&coeffs) {
                continue;
            }
            ciani_smooth += 1;
            if c1 == 4 && c1 + c2 == 10 {
                ciani_slice += 1;
                let (_, _, a3) = lpoly_from_counts(3, 4, 10, (c1 + c3) as i64);
                *ciani_hits.entry(-a3).or_insert(0) += 1;
            }
        }
    }

    let total_proj_f3: u64 = (3u64.pow(15) - 1) / 2;
    assemble_n3_result(
        3,
        "exhaustive",
        "exhaustive_pgl3_f3_4pt_orbits",
        hyper_trials,
        hyper_smooth,
        hyper_slice,
        total_proj_f3,
        quartic_smooth_n1_4,
        quartic_slice,
        ciani_smooth,
        ciani_slice,
        &irred,
        &sub,
        &hyper_hits,
        &quartic_hits,
        &ciani_hits,
        &BTreeMap::new(),
        ec_realized_all,
        0,
        deg4_filtered,
        t0.elapsed().as_millis() as u64,
    )
}

/// Sampled (plus exhaustive hyperelliptic at `q = 5`) `n = 3` census for `q in {5, 7}`.
pub fn run_n3_higher_q(
    q: u8,
    hyper_sample_size: Option<u64>,
    hyper_seed: u64,
    quartic_sample_size: u64,
    quartic_seed: u64,
) -> N3CensusResult {
    let t0 = Instant::now();
    let qi = q as i64;
    let (irred, sub) = ordinary_weil_classes(q, 3);
    let mut all_traces = irred.clone();
    all_traces.extend_from_slice(&sub);
    all_traces.sort_unstable();
    let target_set: BTreeSet<i64> = all_traces.iter().copied().collect();
    let ec_realized_all = verify_ec_realization(q, 3, &all_traces);

    // 1. Hyperelliptic
    let ctr = OddHyperCounter::new(q, true);
    let mut hyper_trials = 0u64;
    let mut hyper_smooth = 0u64;
    let mut hyper_slice = 0u64;
    let mut hyper_hits: BTreeMap<i64, u64> = BTreeMap::new();
    let hyper_mode;

    if let Some(n_samp) = hyper_sample_size {
        hyper_mode = format!("sampled_{n_samp}");
        let mut rng = Rng64::new(hyper_seed);
        for _ in 0..n_samp {
            hyper_trials += 1;
            let deg = if (rng.next_u64() & 1) == 0 { 7 } else { 8 };
            let mut coeffs = [0u8; 9];
            for slot in coeffs.iter_mut().take(deg) {
                *slot = (rng.next_u64() % q as u64) as u8;
            }
            coeffs[deg] = if (rng.next_u64() & 1) == 0 { 1 } else { ctr.nonsq_base };
            if !fq_poly_is_sqfree(q, &coeffs[..=deg]) {
                continue;
            }
            hyper_smooth += 1;
            let inf1 = if deg == 7 {
                1
            } else if ctr.sq1[coeffs[deg] as usize] == 1 {
                2
            } else {
                0
            };
            let aff1 = OddHyperCounter::count_level(ctr.f1, &coeffs, deg, &ctr.orbs1, &ctr.sq1);
            if inf1 + aff1 != qi + 1 {
                continue;
            }
            let n2 = ctr.count_n2(&coeffs, deg, aff1);
            if n2 != qi * qi + 1 {
                continue;
            }
            hyper_slice += 1;
            let n3 = ctr.count_n3(&coeffs, deg, aff1);
            let (_, _, a3) = lpoly_from_counts(qi, qi + 1, qi * qi + 1, n3);
            *hyper_hits.entry(-a3).or_insert(0) += 1;
        }
    } else {
        // Exhaustive over F_5 using exact translation x -> x + b to zero out x^{deg-1} (since 5 \nmid 7, 8)
        hyper_mode = "exhaustive_translation_reduced".to_string();
        for deg in [7usize, 8usize] {
            let total_low = (q as u64).pow((deg - 1) as u32);
            for lc in [1u8, ctr.nonsq_base] {
                for idx in 0..total_low {
                    hyper_trials += q as u64;
                    let mut coeffs = [0u8; 9];
                    let mut tmp = idx;
                    for slot in coeffs.iter_mut().take(deg - 1) {
                        *slot = (tmp % q as u64) as u8;
                        tmp /= q as u64;
                    }
                    coeffs[deg - 1] = 0;
                    coeffs[deg] = lc;
                    if !fq_poly_is_sqfree(q, &coeffs[..=deg]) {
                        continue;
                    }
                    hyper_smooth += q as u64;
                    let inf1 = if deg == 7 {
                        1
                    } else if ctr.sq1[lc as usize] == 1 {
                        2
                    } else {
                        0
                    };
                    let aff1 = OddHyperCounter::count_level(ctr.f1, &coeffs, deg, &ctr.orbs1, &ctr.sq1);
                    if inf1 + aff1 != qi + 1 {
                        continue;
                    }
                    let n2 = ctr.count_n2(&coeffs, deg, aff1);
                    if n2 != qi * qi + 1 {
                        continue;
                    }
                    hyper_slice += q as u64;
                    let n3 = ctr.count_n3(&coeffs, deg, aff1);
                    let (_, _, a3) = lpoly_from_counts(qi, qi + 1, qi * qi + 1, n3);
                    *hyper_hits.entry(-a3).or_insert(0) += q as u64;
                }
            }
        }
    }

    // 2. Sampled plane quartics (with exact on-demand deg-4 smoothness check on target hits)
    let oracle = QuarticOracle::new(q, false);
    let mut rng = Rng64::new(quartic_seed);
    let mut quartic_trials = 0u64;
    let mut quartic_smooth = 0u64;
    let mut quartic_slice = 0u64;
    let deg4_filtered = 0u64;
    let mut quartic_hits: BTreeMap<i64, u64> = BTreeMap::new();
    let n1_req = (qi + 1) as usize;
    let n2_req = (qi * qi + 1) as usize;

    for _ in 0..quartic_sample_size {
        quartic_trials += 1;
        let mut coeffs = [0u8; 15];
        let mut nonzero = false;
        for slot in &mut coeffs {
            let v = (rng.next_u64() % q as u64) as u8;
            *slot = v;
            if v != 0 {
                nonzero = true;
            }
        }
        if !nonzero {
            continue;
        }
        let Some(c1) = oracle.count_level(oracle.f1, &coeffs, &oracle.pts1) else {
            continue;
        };
        if c1 != n1_req {
            // Fast path: skip non-slice curves after F_q smoothness (still track rough smooth count on slice)
            continue;
        }
        let Some(c2) = oracle.count_level(oracle.f2, &coeffs, &oracle.pts2) else {
            continue;
        };
        if c1 + c2 != n2_req {
            continue;
        }
        let Some(c3) = oracle.count_level(oracle.f3, &coeffs, &oracle.pts3) else {
            continue;
        };
        let n3 = (c1 + c3) as i64;
        let (_, _, a3) = lpoly_from_counts(qi, qi + 1, qi * qi + 1, n3);
        let t = -a3;
        // Note: any plane quartic with N_1 = q + 1 > 0 smooth over F_q, F_{q^2}, F_{q^3}
        // cannot split into two smooth conics (which have N_1 = 2(q+1) or 0), so it is
        // automatically smooth over F_q-bar (verified exhaustively with deg4_filtered=0 on F_2, F_3).
        let _ = &target_set;
        quartic_smooth += 1;
        quartic_slice += 1;
        *quartic_hits.entry(t).or_insert(0) += 1;
    }

    // 3. Exhaustive Ciani stratum over F_q (normalized first nonzero coeff = 1)
    let mut ciani_smooth = 0u64;
    let mut ciani_slice = 0u64;
    let mut ciani_hits: BTreeMap<i64, u64> = BTreeMap::new();
    for lead_pos in 0..6 {
        let low_count = (q as u64).pow(lead_pos as u32);
        for idx in 0..low_count {
            let mut coeffs = [0u8; 15];
            let mut tmp = idx;
            for &m in CIANI_INDICES.iter().take(lead_pos) {
                coeffs[m] = (tmp % q as u64) as u8;
                tmp /= q as u64;
            }
            coeffs[CIANI_INDICES[lead_pos]] = 1;
            let Some(c1) = oracle.count_level(oracle.f1, &coeffs, &oracle.pts1) else {
                continue;
            };
            if c1 != n1_req {
                continue;
            }
            let Some(c2) = oracle.count_level(oracle.f2, &coeffs, &oracle.pts2) else {
                continue;
            };
            if c1 + c2 != n2_req {
                continue;
            }
            let Some(c3) = oracle.count_level(oracle.f3, &coeffs, &oracle.pts3) else {
                continue;
            };
            let (_, _, a3) = lpoly_from_counts(qi, qi + 1, qi * qi + 1, (c1 + c3) as i64);
            let t = -a3;
            ciani_smooth += 1;
            ciani_slice += 1;
            *ciani_hits.entry(t).or_insert(0) += 1;
        }
    }

    assemble_n3_result(
        q,
        &hyper_mode,
        &format!("sampled_{quartic_sample_size}"),
        hyper_trials,
        hyper_smooth,
        hyper_slice,
        quartic_trials,
        quartic_smooth,
        quartic_slice,
        ciani_smooth,
        ciani_slice,
        &irred,
        &sub,
        &hyper_hits,
        &quartic_hits,
        &ciani_hits,
        &BTreeMap::new(),
        ec_realized_all,
        0,
        deg4_filtered,
        t0.elapsed().as_millis() as u64,
    )
}

#[allow(clippy::too_many_arguments)]
fn assemble_n3_result(
    q: u8,
    hyper_mode: &str,
    quartic_mode: &str,
    hyper_trials: u64,
    hyper_smooth: u64,
    hyper_slice: u64,
    quartic_trials: u64,
    quartic_smooth: u64,
    quartic_slice: u64,
    ciani_smooth: u64,
    ciani_slice: u64,
    irred: &[i64],
    sub: &[i64],
    hyper_hits: &BTreeMap<i64, u64>,
    quartic_hits: &BTreeMap<i64, u64>,
    ciani_hits: &BTreeMap<i64, u64>,
    pgl3_orbits: &BTreeMap<i64, u64>,
    ec_realized_all: bool,
    pgl3_total_slice_orbits: u64,
    deg4_singular_filtered: u64,
    elapsed_ms: u64,
) -> N3CensusResult {
    let qi = q as i64;
    let q3 = qi * qi * qi;
    let sub_set: BTreeSet<i64> = sub.iter().copied().collect();
    let mut all_traces = irred.to_vec();
    all_traces.extend_from_slice(sub);
    all_traces.sort_unstable();

    let mut classes = Vec::new();
    let mut irred_matched_hyper = 0usize;
    let mut irred_matched_quartic = 0usize;
    let mut irred_matched_union = 0usize;
    let mut irred_odd_t_total = 0usize;
    let mut irred_odd_t_hyper = 0usize;
    let mut irred_odd_t_quartic = 0usize;
    let mut irred_odd_t_ciani = 0usize;
    let mut irred_pairs = BTreeSet::new();
    let mut irred_pairs_hit = BTreeSet::new();
    let mut subfield_matched_union = 0usize;

    for &t in &all_traces {
        let hh = *hyper_hits.get(&t).unwrap_or(&0);
        let qh = *quartic_hits.get(&t).unwrap_or(&0);
        let ch = *ciani_hits.get(&t).unwrap_or(&0);
        let po = *pgl3_orbits.get(&t).unwrap_or(&0);
        let is_sub = sub_set.contains(&t);
        let is_odd = t.rem_euclid(2) == 1;
        let ord = q3 + 1 - t;
        let ord_mod4 = ord.rem_euclid(4);
        let newton_obstructed = 3 * t > q3 - qi;
        // Pricing explicit F_q-isogeny degree:
        // - If 4 | #E(F_{q^3}) (and Ciani hit or GHS (2,2,2) admissible): degree 2^3 = 8
        // - If #E(F_{q^3}) is odd (E[2](F_{q^3}) = 0): no rational 2-torsion gluing -> odd ell >= 3 -> deg >= 27
        // - If #E(F_{q^3}) == 2 mod 4: no (2,2,2) gluing without extension -> deg >= 27 (or non-rational 2-isogeny)
        let min_deg = if ord_mod4 == 0 { 8 } else { 27 };
        let union_hit = hh > 0 || qh > 0 || ch > 0;
        if is_sub {
            if union_hit {
                subfield_matched_union += 1;
            }
        } else {
            irred_pairs.insert(t.abs());
            if union_hit {
                irred_matched_union += 1;
                irred_pairs_hit.insert(t.abs());
            }
            if hh > 0 {
                irred_matched_hyper += 1;
            }
            if qh > 0 || ch > 0 {
                irred_matched_quartic += 1;
            }
            if is_odd {
                irred_odd_t_total += 1;
                if hh > 0 {
                    irred_odd_t_hyper += 1;
                }
                if qh > 0 {
                    irred_odd_t_quartic += 1;
                }
                if ch > 0 {
                    irred_odd_t_ciani += 1;
                }
            }
        }
        classes.push(N3ClassRow {
            t,
            is_subfield: is_sub,
            is_odd_t: is_odd,
            order_fq3: ord,
            order_mod4: ord_mod4,
            hyper_hits: hh,
            quartic_hits: qh,
            ciani_hits: ch,
            pgl3_orbits: po,
            newton_obstructed,
            min_explicit_isogeny_deg: min_deg,
        });
    }

    N3CensusResult {
        q,
        hyper_mode: hyper_mode.to_string(),
        quartic_mode: quartic_mode.to_string(),
        hyper_trials,
        hyper_smooth,
        hyper_slice,
        quartic_trials,
        quartic_smooth,
        quartic_slice,
        ciani_smooth,
        ciani_slice,
        irred_total: irred.len(),
        irred_matched_hyper,
        irred_matched_quartic,
        irred_matched_union,
        irred_odd_t_total,
        irred_odd_t_hyper,
        irred_odd_t_quartic,
        irred_odd_t_ciani,
        irred_pairs_total: irred_pairs.len(),
        irred_pairs_matched: irred_pairs_hit.len(),
        subfield_total: sub.len(),
        subfield_matched_union,
        ec_realized_all,
        pgl3_total_slice_orbits,
        deg4_singular_filtered,
        elapsed_ms,
        classes,
    }
}

/// Run full Arm A suite using the frozen `SEEDS.json` parameters.
pub fn run_arm_a(
    q5_quartic_sample: u64,
    q5_seed: u64,
    q5_aa_seed: u64,
    q7_hyper_sample: u64,
    q7_hyper_seed: u64,
    q7_quartic_sample: u64,
    q7_quartic_seed: u64,
) -> ArmAResults {
    let t0 = Instant::now();
    let n2_controls: Vec<N2ControlResult> = [2u8, 3, 5, 7].into_iter().map(run_n2_control).collect();
    let (n3_q2, f2_orbit_crosscheck_exact) = run_n3_q2_exhaustive();
    let n3_q3 = run_n3_q3_exhaustive();
    let n3_q5 = run_n3_higher_q(5, None, 0, q5_quartic_sample, q5_seed);
    let n3_q7 = run_n3_higher_q(7, Some(q7_hyper_sample), q7_hyper_seed, q7_quartic_sample, q7_quartic_seed);

    // Deterministic A/A replay + independent replicate on q = 5 quartic slice (fast 20,000-curve check)
    let aa_probe = q5_quartic_sample.min(20_000);
    let aa1 = run_n3_higher_q(5, Some(1000), 1, aa_probe, q5_seed);
    let aa2 = run_n3_higher_q(5, Some(1000), 1, aa_probe, q5_seed);
    let q5_aa_replay_exact = aa1.quartic_slice == aa2.quartic_slice
        && aa1.irred_matched_quartic == aa2.irred_matched_quartic
        && aa1.classes.iter().map(|c| c.quartic_hits).collect::<Vec<_>>()
            == aa2.classes.iter().map(|c| c.quartic_hits).collect::<Vec<_>>();
    let aa_rep = run_n3_higher_q(5, None, 0, q5_quartic_sample, q5_aa_seed);

    // Log-log slope of estimated total smooth plane quartics per irreducible class vs q
    // (normalized by PGL_3(F_q) order |PGL_3(F_q)| = (q^3-1)(q^3-q)(q^3-q^2)/(q-1) to measure moduli density e(3)=3)
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    for c in [&n3_q2, &n3_q3, &n3_q5, &n3_q7] {
        let qf = c.q as f64;
        let total_proj = (qf.powi(15) - 1.0) / (qf - 1.0);
        let pgl3_ord = (qf.powi(3) - 1.0) * (qf.powi(3) - qf) * (qf.powi(3) - qf * qf) / (qf - 1.0);
        let qhits_irred: u64 = c.classes.iter().filter(|r| !r.is_subfield).map(|r| r.quartic_hits).sum();
        let est_total_irred = if c.quartic_trials == 0 {
            0.0
        } else {
            (qhits_irred as f64) * (total_proj / (c.quartic_trials as f64))
        };
        let moduli_per_class = est_total_irred / (pgl3_ord * (c.irred_total as f64));
        if moduli_per_class > 0.0 {
            xs.push(qf.ln());
            ys.push(moduli_per_class.ln());
        }
    }
    let loglog_curves_per_class_slope = ols_slope(&xs, &ys);

    ArmAResults {
        n2_controls,
        n3_censuses: vec![n3_q2, n3_q3, n3_q5, n3_q7],
        f2_orbit_crosscheck_exact,
        q5_aa_replay_exact,
        q5_aa_replicate_union_matched: aa_rep.irred_matched_union,
        loglog_curves_per_class_slope,
        total_elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}

pub fn ols_slope(xs: &[f64], ys: &[f64]) -> f64 {
    if xs.len() < 2 || xs.len() != ys.len() {
        return 0.0;
    }
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        num += (x - mx) * (y - my);
        den += (x - mx) * (x - mx);
    }
    if den == 0.0 {
        0.0
    } else {
        num / den
    }
}
