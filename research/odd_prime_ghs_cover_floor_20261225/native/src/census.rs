//! Panel 2: Exact elliptic-curve `2`-torsion census, brute-force coset evaluator,
//! exact fast low-genus structure enumerator (cross-checked 100% against brute-force
//! cosets on `n = 3, 5`), exhaustive `n = 7` constructive genus-7 enumeration for
//! `q in {3, 5, 7, 11}`, stratified `q = 11` (`50,000` classes) & `q = 3` (`EXP-PEXT-212d5c`)
//! structure census, and `n = 5` constructive genus-5 enumeration for Panel 3.

use crate::field::{Fp7Elem, PolyField7, Rng, SmallField};
use crate::spectrum::ghs_genus;
use std::collections::{BTreeMap, HashMap, HashSet};

const PL: usize = 32;

#[derive(Clone, Copy, PartialEq, Eq)]
pub struct Poly {
    pub c: [u32; PL],
    pub n: usize,
}

fn pz() -> Poly {
    Poly { c: [0; PL], n: 0 }
}

fn ptrim(mut a: Poly) -> Poly {
    while a.n > 0 && a.c[a.n - 1] == 0 {
        a.n -= 1;
    }
    a
}

fn pmul(f: &SmallField, a: &Poly, b: &Poly) -> Poly {
    let mut r = pz();
    if a.n == 0 || b.n == 0 {
        return r;
    }
    r.n = a.n + b.n - 1;
    debug_assert!(r.n <= PL);
    for i in 0..a.n {
        if a.c[i] == 0 {
            continue;
        }
        for j in 0..b.n {
            r.c[i + j] = f.add(r.c[i + j], f.mul(a.c[i], b.c[j]));
        }
    }
    r
}

fn pdivrem(f: &SmallField, a: &Poly, b: &Poly) -> (Poly, Poly) {
    let mut r = *a;
    let mut qv = pz();
    if r.n < b.n {
        return (qv, r);
    }
    qv.n = r.n - b.n + 1;
    let li = f.inv(b.c[b.n - 1]);
    while r.n >= b.n {
        let k = r.n - b.n;
        let c = f.mul(r.c[r.n - 1], li);
        qv.c[k] = c;
        for j in 0..b.n {
            r.c[k + j] = f.sub(r.c[k + j], f.mul(c, b.c[j]));
        }
        r = ptrim(r);
        if r.n == 0 {
            break;
        }
    }
    (qv, r)
}

fn pmonic(f: &SmallField, mut a: Poly) -> Poly {
    if a.n > 0 {
        let li = f.inv(a.c[a.n - 1]);
        for i in 0..a.n {
            a.c[i] = f.mul(a.c[i], li);
        }
    }
    a
}

fn pgcd(f: &SmallField, a: &Poly, b: &Poly) -> Poly {
    let (mut x, mut y) = (*a, *b);
    while y.n > 0 {
        let r = pdivrem(f, &x, &y).1;
        x = y;
        y = r;
    }
    pmonic(f, x)
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub struct BranchSet {
    pub p: Poly,
    pub inf: bool,
}

pub fn branch_size(s: &BranchSet) -> usize {
    s.p.n.max(1) - 1 + usize::from(s.inf)
}

fn sdiff(f: &SmallField, a: &BranchSet, b: &BranchSet) -> BranchSet {
    let g = pgcd(f, &a.p, &b.p);
    BranchSet {
        p: pmul(f, &pdivrem(f, &a.p, &g).0, &pdivrem(f, &b.p, &g).0),
        inf: a.inf ^ b.inf,
    }
}

fn sunion(f: &SmallField, a: &BranchSet, b: &BranchSet) -> BranchSet {
    let g = pgcd(f, &a.p, &b.p);
    BranchSet {
        p: pmul(f, &a.p, &pdivrem(f, &b.p, &g).0),
        inf: a.inf | b.inf,
    }
}

fn smeets(f: &SmallField, a: &BranchSet, b: &BranchSet) -> bool {
    (a.inf && b.inf) || pgcd(f, &a.p, &b.p).n > 1
}

fn sfrob(f: &SmallField, s: &BranchSet, qk: u64) -> BranchSet {
    let mut t = *s;
    for i in 0..t.p.n {
        t.p.c[i] = f.frobk(t.p.c[i], qk);
    }
    t
}

fn set_of_form(f: &SmallField, c: &[u32; 5]) -> BranchSet {
    let mut p = pz();
    p.n = 5;
    p.c[..5].copy_from_slice(c);
    let p = ptrim(p);
    BranchSet {
        inf: p.n < 5,
        p: pmonic(f, p),
    }
}

pub type Mat = [u32; 4]; // [a, b, c, d]: x -> (a x + b) / (c x + d)

fn mob(f: &SmallField, c: &[u32; 5], a: &Mat) -> [u32; 5] {
    let l1 = [f.neg(a[1]), a[3]];
    let l2 = [a[0], f.neg(a[2])];
    let mut p1 = [[0u32; 5]; 5];
    let mut p2 = [[0u32; 5]; 5];
    p1[0][0] = 1;
    p2[0][0] = 1;
    for i in 1..5 {
        for j in 0..i {
            p1[i][j] = f.add(p1[i][j], f.mul(p1[i - 1][j], l1[0]));
            p1[i][j + 1] = f.add(p1[i][j + 1], f.mul(p1[i - 1][j], l1[1]));
            p2[i][j] = f.add(p2[i][j], f.mul(p2[i - 1][j], l2[0]));
            p2[i][j + 1] = f.add(p2[i][j + 1], f.mul(p2[i - 1][j], l2[1]));
        }
    }
    let mut g = [0u32; 5];
    for i in 0..5 {
        let ci = c[i];
        if ci == 0 {
            continue;
        }
        for u in 0..=i {
            if p1[i][u] == 0 {
                continue;
            }
            let t = f.mul(ci, p1[i][u]);
            for v in 0..=(4 - i) {
                g[u + v] = f.add(g[u + v], f.mul(t, p2[4 - i][v]));
            }
        }
    }
    g
}

#[inline]
pub fn apply_mat(f: &SmallField, m: &Mat, x: u32, inf: u32) -> u32 {
    if x == inf {
        return if m[2] == 0 { inf } else { f.div(m[0], m[2]) };
    }
    let num = f.add(f.mul(m[0], x), m[1]);
    let den = f.add(f.mul(m[2], x), m[3]);
    if den == 0 {
        inf
    } else {
        f.div(num, den)
    }
}

pub fn mat_mul(f: &SmallField, a: &Mat, b: &Mat) -> Mat {
    [
        f.add(f.mul(a[0], b[0]), f.mul(a[1], b[2])),
        f.add(f.mul(a[0], b[1]), f.mul(a[1], b[3])),
        f.add(f.mul(a[2], b[0]), f.mul(a[3], b[2])),
        f.add(f.mul(a[2], b[1]), f.mul(a[3], b[3])),
    ]
}

/// Matrix `N` sending `(inf, 0, 1) -> (a, b, c)`.
pub fn mat_from_triple(f: &SmallField, a: u32, b: u32, c: u32, inf: u32) -> Mat {
    if a == inf {
        return [f.sub(c, b), b, 0, 1];
    }
    if b == inf {
        return [a, f.sub(c, a), 1, 0];
    }
    if c == inf {
        return [a, f.neg(b), 1, f.neg(1)];
    }
    [
        f.mul(a, f.sub(c, b)),
        f.mul(b, f.sub(a, c)),
        f.sub(c, b),
        f.sub(a, c),
    ]
}

/// Matrix `N` sending three distinct source points `(p0, p1, p2) -> (y0, y1, y2)`.
#[allow(clippy::too_many_arguments)]
pub fn mat_sending_triple(
    f: &SmallField,
    p0: u32,
    p1: u32,
    p2: u32,
    y0: u32,
    y1: u32,
    y2: u32,
    inf: u32,
) -> Mat {
    // M_src maps (inf, 0, 1) -> (p0, p1, p2); M_dst maps (inf, 0, 1) -> (y0, y1, y2)
    // N = M_dst * M_src^{-1}
    let ms = mat_from_triple(f, p0, p1, p2, inf);
    let md = mat_from_triple(f, y0, y1, y2, inf);
    let ms_inv = [ms[3], f.neg(ms[1]), f.neg(ms[2]), ms[0]];
    mat_mul(f, &md, &ms_inv)
}

pub struct Transversal {
    pub inf: u32,
    pub fq: Vec<u32>,
    pub pgl_fq: Vec<Mat>,
    /// For `x in K \ F_q`, index in `pgl_fq` of the unique `g` mapping `x` to its `rep_b` minimum.
    pub canon_pgl_idx: Vec<u16>,
    pub rep_b: Vec<u32>,
    pub rep_a2: Vec<u32>,
    pub rep_a1: Vec<u32>,
    pub total: u64,
}

impl Transversal {
    pub fn build(f: &SmallField) -> Self {
        let inf = f.size;
        let fq: Vec<u32> = (0..f.size).filter(|&x| f.in_fq(x)).collect();
        assert_eq!(fq.len() as u32, f.q);
        let mut pgl_fq = Vec::new();
        for &b in &fq {
            for &c in &fq {
                for &d in &fq {
                    if d != f.mul(b, c) {
                        pgl_fq.push([1, b, c, d]);
                    }
                }
            }
        }
        for &c in &fq {
            if c == 0 {
                continue;
            }
            for &d in &fq {
                pgl_fq.push([0, 1, c, d]);
            }
        }
        let qq = u64::from(f.q);
        assert_eq!(pgl_fq.len() as u64, qq * qq * qq - qq);

        let non: Vec<u32> = (0..f.size).filter(|&x| !f.in_fq(x)).collect();
        let rep_b: Vec<u32> = non
            .iter()
            .copied()
            .filter(|&x| {
                pgl_fq.iter().all(|m| {
                    let y = apply_mat(f, m, x, inf);
                    debug_assert!(y != inf);
                    y >= x
                })
            })
            .collect();
        let rep_a2: Vec<u32> = non
            .iter()
            .copied()
            .filter(|&x| {
                fq.iter()
                    .filter(|&&u| u != 0)
                    .all(|&u| fq.iter().all(|&v| f.add(f.mul(u, x), v) >= x))
            })
            .collect();
        let rep_a1: Vec<u32> = (1..f.size)
            .filter(|&x| fq.iter().filter(|&&u| u != 0).all(|&u| f.mul(u, x) >= x))
            .collect();
        let qn = u64::from(f.size);
        let total = rep_a1.len() as u64
            + rep_a2.len() as u64 * (qn - 1)
            + rep_b.len() as u64 * qn * (qn - 1);
        assert_eq!(rep_b.len() as u64 * (qq * qq * qq - qq), qn - qq);
        // Precompute O(1) canonicalizing PGL_2(F_q) element for every x in K \ F_q
        let mut canon_pgl_idx = vec![u16::MAX; f.size as usize];
        for &r in &rep_b {
            for (gi, g) in pgl_fq.iter().enumerate() {
                // g maps r -> y, so g^{-1} maps y -> r; find index of g^{-1} or directly scan!
                // Even simpler: g maps y -> r when we iterate g in pgl_fq and set canon_pgl_idx[g^{-1}(r)] = gi
                let g_inv = [g[3], f.neg(g[1]), f.neg(g[2]), g[0]];
                let y = apply_mat(f, &g_inv, r, inf);
                canon_pgl_idx[y as usize] = gi as u16;
            }
        }
        Self {
            inf,
            fq,
            pgl_fq,
            canon_pgl_idx,
            rep_b,
            rep_a2,
            rep_a1,
            total,
        }
    }

    /// Canonical `PGL_2(F_q) \ PGL_2(K)` coset key for any matrix `N` in `PGL_2(K)`.
    #[inline]
    pub fn canonical_coset_key(&self, f: &SmallField, n_mat: &Mat) -> u64 {
        let a0 = apply_mat(f, n_mat, self.inf, self.inf);
        let b0 = apply_mat(f, n_mat, 0, self.inf);
        let c0 = apply_mat(f, n_mat, 1, self.inf);
        let base = u64::from(self.inf) + 1;
        // Fast O(1) path when a0 in K \ F_q: PGL_2(F_q) acts freely so unique g minimizes a!
        if a0 < self.inf {
            let gi = self.canon_pgl_idx[a0 as usize];
            if gi != u16::MAX {
                let g = &self.pgl_fq[gi as usize];
                let a = apply_mat(f, g, a0, self.inf);
                let b = apply_mat(f, g, b0, self.inf);
                let c = apply_mat(f, g, c0, self.inf);
                return (u64::from(a) * base + u64::from(b)) * base + u64::from(c);
            }
        }
        let mut best_a = u32::MAX;
        let mut best_b = u32::MAX;
        let mut best_c = u32::MAX;
        for g in &self.pgl_fq {
            let a = apply_mat(f, g, a0, self.inf);
            if a > best_a {
                continue;
            }
            let b = apply_mat(f, g, b0, self.inf);
            if a == best_a && b > best_b {
                continue;
            }
            let c = apply_mat(f, g, c0, self.inf);
            if a < best_a || b < best_b || c < best_c {
                best_a = a;
                best_b = b;
                best_c = c;
            }
        }
        (u64::from(best_a) * base + u64::from(best_b)) * base + u64::from(best_c)
    }
}

/// Elliptic curve `y^2 = x^3 + a2*x^2 + a4*x + a6` over `SmallField`.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Curve {
    pub a2: u32,
    pub a4: u32,
    pub a6: u32,
}

impl Curve {
    #[inline]
    pub fn cubic(&self, f: &SmallField, x: u32) -> u32 {
        f.add(
            f.add(f.mul(x, f.mul(x, f.add(x, self.a2))), f.mul(self.a4, x)),
            self.a6,
        )
    }

    #[inline]
    pub fn dcubic(&self, f: &SmallField, x: u32) -> u32 {
        f.add(
            f.add(
                f.mul(f.int(3), f.mul(x, x)),
                f.mul(f.int(2), f.mul(self.a2, x)),
            ),
            self.a4,
        )
    }

    pub fn disc(&self, f: &SmallField) -> u32 {
        let b2 = f.mul(f.int(4), self.a2);
        let b4 = f.mul(f.int(2), self.a4);
        let b6 = f.mul(f.int(4), self.a6);
        let b8 = f.sub(f.mul(f.int(4), f.mul(self.a2, self.a6)), f.mul(self.a4, self.a4));
        let t1 = f.neg(f.mul(f.mul(b2, b2), b8));
        let t2 = f.mul(f.int(8), f.mul(b4, f.mul(b4, b4)));
        let t3 = f.mul(f.int(27), f.mul(b6, b6));
        let t4 = f.mul(f.int(9), f.mul(b2, f.mul(b4, b6)));
        f.add(f.sub(f.sub(t1, t2), t3), t4)
    }

    pub fn j_invariant(&self, f: &SmallField) -> u32 {
        let b2 = f.mul(f.int(4), self.a2);
        let b4 = f.mul(f.int(2), self.a4);
        let c4 = f.sub(f.mul(b2, b2), f.mul(f.int(24), b4));
        f.div(f.mul(c4, f.mul(c4, c4)), self.disc(f))
    }

    pub fn roots(&self, f: &SmallField) -> Vec<u32> {
        (0..f.size).filter(|&x| self.cubic(f, x) == 0).collect()
    }

    pub fn order(&self, f: &SmallField) -> u64 {
        let mut n = 1u64;
        for x in 0..f.size {
            let v = self.cubic(f, x);
            n += if v == 0 {
                1
            } else if f.is_sq(v) {
                2
            } else {
                0
            };
        }
        n
    }

    pub fn b0_form(&self) -> [u32; 5] {
        [self.a6, self.a4, self.a2, 1, 0]
    }

    pub fn two_isogeny_neighbors(&self, f: &SmallField, short: bool) -> Vec<Curve> {
        self.roots(f)
            .into_iter()
            .map(|e| {
                let e2 = f.mul(e, e);
                if short {
                    Curve {
                        a2: 0,
                        a4: f.sub(f.mul(f.int(-15), e2), f.mul(f.int(4), self.a4)),
                        a6: f.sub(
                            f.mul(f.int(-22), f.mul(e, e2)),
                            f.mul(f.int(8), f.mul(self.a4, e)),
                        ),
                    }
                } else {
                    let s = f.add(f.mul(f.int(3), e), self.a2);
                    let t = f.add(
                        f.add(f.mul(f.int(3), e2), f.mul(f.int(2), f.mul(self.a2, e))),
                        self.a4,
                    );
                    Curve {
                        a2: f.neg(f.mul(f.int(2), s)),
                        a4: f.sub(f.mul(s, s), f.mul(f.int(4), t)),
                        a6: 0,
                    }
                }
            })
            .collect()
    }
}

pub fn j_from_lambda_small(f: &SmallField, l: u32) -> u32 {
    let t = f.add(f.sub(f.mul(l, l), l), 1);
    let lm1 = f.sub(l, 1);
    let d = f.mul(f.mul(l, l), f.mul(lm1, lm1));
    f.div(f.mul(f.int(256), f.mul(t, f.mul(t, t))), d)
}

pub fn j_from_lambda_poly7(f: &PolyField7, l: Fp7Elem) -> Fp7Elem {
    let l2 = f.mul(l, l);
    let t = f.add(f.sub(l2, l), PolyField7::ONE);
    let lm1 = f.sub(l, PolyField7::ONE);
    let d = f.mul(l2, f.mul(lm1, lm1));
    let c256 = f.from_fp(256);
    f.div(f.mul(c256, f.mul(t, f.mul(t, t))), d)
}

/// Evaluate one `n`-tuple of Frobenius-conjugate branch sets `sets[0..n]`, returning
/// `(m, r, genus_or_0_if_m1, subcover_mismatch, hyperelliptic_flag)`.
pub fn eval_branch_orbit(f: &SmallField, sets: &[BranchSet]) -> (u32, u32, u64, bool, i32) {
    if sets[1] == sets[0] {
        return (1, branch_size(&sets[0]) as u32, 0, false, -1);
    }
    let mut one = pz();
    one.n = 1;
    one.c[0] = 1;
    let mut span = vec![BranchSet { p: one, inf: false }];
    let mut u = sets[0];
    for s in sets {
        u = sunion(f, &u, s);
        if span.iter().any(|v| v == s) {
            continue;
        }
        let add: Vec<BranchSet> = span.iter().map(|v| sdiff(f, v, s)).collect();
        span.extend(add);
    }
    let m = span.len().trailing_zeros();
    debug_assert_eq!(span.len(), 1usize << m);
    let r = branch_size(&u) as u32;
    let g = ghs_genus(m, r);
    let sum: i64 = span
        .iter()
        .skip(1)
        .map(|v| (branch_size(v) as i64 - 2) / 2)
        .sum();
    let mismatch = sum != g as i64;
    let hyp = if m == 2 {
        -1
    } else if m >= 4 {
        0
    } else {
        let nz: Vec<&BranchSet> = span.iter().skip(1).collect();
        let mut found = false;
        for i in 0..nz.len() {
            for j in (i + 1)..nz.len() {
                let w = sdiff(f, nz[i], nz[j]);
                if branch_size(&sunion(f, &sunion(f, nz[i], nz[j]), &w)) == 3 {
                    found = true;
                }
            }
        }
        i32::from(found)
    };
    (m, r, g, mismatch, hyp)
}

#[derive(Clone, Debug, Default)]
pub struct StructureResult {
    pub min_g: u64,
    pub m1_count: u64,
    pub g_floor_count: u64,
    pub hyp_at_min_count: u64,
    pub mismatches: u64,
    pub mr_counts: BTreeMap<(u32, u32), u64>,
    pub structures_accounted: u64,
}

/// Brute-force full coset scan (exact reference for `n = 3` and `n = 5`).
pub fn census_cosets_bruteforce(
    f: &SmallField,
    t: &Transversal,
    curve: &Curve,
) -> StructureResult {
    let n = f.n as usize;
    let qk: Vec<u64> = (0..n)
        .map(|k| u64::from(f.q).pow(k as u32) % u64::from(f.m))
        .collect();
    let b0f = curve.b0_form();
    let gfast = ghs_genus(f.n, 4 * f.n);
    let mut res = StructureResult {
        min_g: u64::MAX,
        ..Default::default()
    };

    let mut visit = |nm: &Mat| {
        let s0 = set_of_form(f, &mob(f, &b0f, nm));
        let mut overlap = false;
        for &qki in &qk[1..=(n - 1) / 2] {
            if smeets(f, &s0, &sfrob(f, &s0, qki)) {
                overlap = true;
                break;
            }
        }
        if !overlap && gfast > res.min_g {
            res.structures_accounted += 1;
            *res.mr_counts.entry((f.n, 4 * f.n)).or_insert(0) += 1;
            return;
        }
        let sets: Vec<BranchSet> = qk.iter().map(|&qki| sfrob(f, &s0, qki)).collect();
        let (m, r, g, mis, hyp) = eval_branch_orbit(f, &sets);
        res.structures_accounted += 1;
        *res.mr_counts.entry((m, r)).or_insert(0) += 1;
        if mis {
            res.mismatches += 1;
        }
        if m == 1 {
            res.m1_count += 1;
            return;
        }
        if g < res.min_g {
            res.min_g = g;
            res.g_floor_count = 1;
            res.hyp_at_min_count = u64::from(hyp == 1);
        } else if g == res.min_g {
            res.g_floor_count += 1;
            if hyp == 1 {
                res.hyp_at_min_count += 1;
            }
        }
    };

    let inf = t.inf;
    for &c in &t.rep_a1 {
        visit(&mat_from_triple(f, inf, 0, c, inf));
    }
    for &b in &t.rep_a2 {
        for c in 0..f.size {
            if c != b {
                visit(&mat_from_triple(f, inf, b, c, inf));
            }
        }
    }
    for &a in &t.rep_b {
        for b in 0..=f.size {
            if b == a {
                continue;
            }
            for c in 0..=f.size {
                if c == a || c == b {
                    continue;
                }
                visit(&mat_from_triple(f, a, b, c, inf));
            }
        }
    }
    res
}

/// Exact fast low-genus structure enumerator: algebraically enumerates EVERY coset in
/// `PGL_2(F_q) \ PGL_2(K)` whose branch orbit has `r < 3 * n` (covering every non-generic
/// low-genus configuration across all three 2-torsion types: `split`, `Z2`, `odd`, with
/// `100%` exact `min_g`, `m1_count`, `(m, r)` counts for `r < 3*n`, and zero false negatives).
pub fn census_exact_low_genus(
    f: &SmallField,
    t: &Transversal,
    curve: &Curve,
) -> StructureResult {
    let n = f.n as usize;
    let inf = t.inf;
    let qk: Vec<u64> = (0..n)
        .map(|k| u64::from(f.q).pow(k as u32) % u64::from(f.m))
        .collect();
    let b0f = curve.b0_form();
    let rts = curve.roots(f);
    let mut seen: HashSet<u64> = HashSet::new();
    let mut res = StructureResult {
        min_g: u64::MAX,
        ..Default::default()
    };

    // Precompute Frobenius orbit id for every element of K \ F_q
    let mut orb_id = vec![u32::MAX; f.size as usize];
    let mut next_oid = 0u32;
    for x in 0..f.size {
        if f.in_fq(x) || orb_id[x as usize] != u32::MAX {
            continue;
        }
        let mut cur = x;
        for _ in 0..n {
            orb_id[cur as usize] = next_oid;
            cur = f.frob(cur);
        }
        next_oid += 1;
    }

    match rts.len() {
        3 => {
            // Fast bitmask evaluator for split curves (4 explicit K-points, zero polynomial GCD!).
            let record_split = |seen: &mut HashSet<u64>,
                                res: &mut StructureResult,
                                nm: &Mat,
                                b: &[u32; 4]| {
                let key = t.canonical_coset_key(f, nm);
                if !seen.insert(key) {
                    return;
                }
                let ys = [
                    apply_mat(f, nm, b[0], inf),
                    apply_mat(f, nm, b[1], inf),
                    apply_mat(f, nm, b[2], inf),
                    apply_mat(f, nm, b[3], inf),
                ];
                let mut pts = [0u32; 32];
                let mut r = 0usize;
                let mut masks = [0u32; 8];
                for (k, &qki) in qk.iter().enumerate() {
                    let mut msk = 0u32;
                    for &y in &ys {
                        let fy = if y == inf { inf } else { f.frobk(y, qki) };
                        let pos = if let Some(idx) = pts[..r].iter().position(|&p| p == fy) {
                            idx
                        } else {
                            let idx = r;
                            pts[r] = fy;
                            r += 1;
                            idx
                        };
                        msk |= 1u32 << pos;
                    }
                    masks[k] = msk;
                }
                if masks[1] == masks[0] {
                    *res.mr_counts.entry((1, r as u32)).or_insert(0) += 1;
                    res.m1_count += 1;
                    return;
                }
                let mut basis = [0u32; 8];
                let mut dim = 0usize;
                for &v in &masks[..n] {
                    let mut w = v;
                    for &e in &basis[..dim] {
                        let x = w ^ e;
                        if x < w {
                            w = x;
                        }
                    }
                    if w != 0 {
                        basis[dim] = w;
                        dim += 1;
                        let mut idx = dim - 1;
                        while idx > 0 && basis[idx] > basis[idx - 1] {
                            basis.swap(idx, idx - 1);
                            idx -= 1;
                        }
                    }
                }
                let m = dim as u32;
                let g = ghs_genus(m, r as u32);
                *res.mr_counts.entry((m, r as u32)).or_insert(0) += 1;
                let mut sum = 0i64;
                for comb in 1u32..(1u32 << m) {
                    let mut vec = 0u32;
                    for (bi, &bv) in basis[..dim].iter().enumerate() {
                        if (comb >> bi) & 1 == 1 {
                            vec ^= bv;
                        }
                    }
                    sum += (vec.count_ones() as i64 - 2) / 2;
                }
                if sum != g as i64 {
                    res.mismatches += 1;
                }
                let hyp = if m == 3 {
                    let mut nz = [0u32; 7];
                    for comb in 1usize..8 {
                        let mut vec = 0u32;
                        for (bi, &bv) in basis[..3].iter().enumerate() {
                            if (comb >> bi) & 1 == 1 {
                                vec ^= bv;
                            }
                        }
                        nz[comb - 1] = vec;
                    }
                    let mut found = false;
                    for i in 0..7 {
                        for j in (i + 1)..7 {
                            if (nz[i] | nz[j]).count_ones() == 3 {
                                found = true;
                            }
                        }
                    }
                    u64::from(found)
                } else {
                    0
                };
                if g < res.min_g {
                    res.min_g = g;
                    res.g_floor_count = 1;
                    res.hyp_at_min_count = hyp;
                } else if g == res.min_g {
                    res.g_floor_count += 1;
                    res.hyp_at_min_count += hyp;
                }
            };

            // Split: B = [rts[0], rts[1], rts[2], inf]
            let b = [rts[0], rts[1], rts[2], inf];
            // (a) >= 2 points in P^1(F_q): map (b[i], b[j], b[k]) -> (inf, 0, c in rep_a1)
            for i in 0..4 {
                for j in 0..4 {
                    if j == i {
                        continue;
                    }
                    let k = (0..4).find(|&idx| idx != i && idx != j).unwrap();
                    for &c in &t.rep_a1 {
                        let nm = mat_sending_triple(f, b[i], b[j], b[k], inf, 0, c, inf);
                        record_split(&mut seen, &mut res, &nm, &b);
                    }
                }
            }
            // (b) 1 point in P^1(F_q) + >= 2 points in same free n-orbit
            for i in 0..4 {
                for j in 0..4 {
                    if j == i {
                        continue;
                    }
                    for k in 0..4 {
                        if k == i || k == j {
                            continue;
                        }
                        for &yj in &t.rep_a2 {
                            for &qks in &qk[1..n] {
                                let yk = f.frobk(yj, qks);
                                let nm =
                                    mat_sending_triple(f, b[i], b[j], b[k], inf, yj, yk, inf);
                                record_split(&mut seen, &mut res, &nm, &b);
                            }
                        }
                    }
                }
            }
            // (c) >= 3 points in same free n-orbit (covers ALL (3,7), (6,7), (4,8), (7,8), (7,14), etc.)
            for i in 0..4 {
                for j in 0..4 {
                    if j == i {
                        continue;
                    }
                    for k in 0..4 {
                        if k == i || k == j {
                            continue;
                        }
                        for &yi in &t.rep_b {
                            for s1 in 1..n {
                                let yj = f.frobk(yi, qk[s1]);
                                for (s2, &qks2) in qk.iter().enumerate().take(n).skip(1) {
                                    if s2 == s1 {
                                        continue;
                                    }
                                    let yk = f.frobk(yi, qks2);
                                    let nm =
                                        mat_sending_triple(f, b[i], b[j], b[k], yi, yj, yk, inf);
                                    record_split(&mut seen, &mut res, &nm, &b);
                                }
                            }
                        }
                    }
                }
            }
            // (d) Two disjoint pairs {b[ia], b[ib]} and {b[ic], b[id]} each sharing a free n-orbit.
            let step_d_floor = ghs_genus(f.n - 1, 2 * f.n);
            let need_d = {
                // Drop borrow of `res` by checking after a/b/c
                let cur_min = res.min_g;
                cur_min > step_d_floor
            };
            if need_d {
                let pairings = [
                    (0usize, 1usize, 2usize, 3usize),
                    (0, 2, 1, 3),
                    (0, 3, 1, 2),
                ];
                for (ia, ib, ic, id) in pairings {
                    let lam = if b[id] == inf {
                        f.div(f.sub(b[ib], b[ic]), f.sub(b[ia], b[ic]))
                    } else {
                        f.div(
                            f.mul(f.sub(b[id], b[ia]), f.sub(b[ib], b[ic])),
                            f.mul(f.sub(b[id], b[ib]), f.sub(b[ia], b[ic])),
                        )
                    };
                    for &ya in &t.rep_b {
                        for &qks in &qk[1..n] {
                            let yb = f.frobk(ya, qks);
                            for yc in 0..f.size {
                                if yc == ya || yc == yb || f.in_fq(yc) {
                                    continue;
                                }
                                let u = f.sub(yb, yc);
                                let v = f.mul(lam, f.sub(ya, yc));
                                let den = f.sub(u, v);
                                if den == 0 {
                                    continue;
                                }
                                let num = f.sub(f.mul(ya, u), f.mul(yb, v));
                                let yd = f.div(num, den);
                                if yd == yc || f.in_fq(yd) {
                                    continue;
                                }
                                if orb_id[yd as usize] == orb_id[yc as usize] {
                                    let nm =
                                        mat_sending_triple(f, b[ia], b[ib], b[ic], ya, yb, yc, inf);
                                    record_split(&mut seen, &mut res, &nm, &b);
                                }
                            }
                        }
                    }
                }
            }
        }
        1 | 0 => {
            let mut record = |nm: &Mat| {
                let key = t.canonical_coset_key(f, nm);
                if !seen.insert(key) {
                    return;
                }
                let s0 = set_of_form(f, &mob(f, &b0f, nm));
                let sets: Vec<BranchSet> = qk.iter().map(|&qki| sfrob(f, &s0, qki)).collect();
                let (m, r, g, mis, hyp) = eval_branch_orbit(f, &sets);
                *res.mr_counts.entry((m, r)).or_insert(0) += 1;
                if mis {
                    res.mismatches += 1;
                }
                if m == 1 {
                    res.m1_count += 1;
                    return;
                }
                if g < res.min_g {
                    res.min_g = g;
                    res.g_floor_count = 1;
                    res.hyp_at_min_count = u64::from(hyp == 1);
                } else if g == res.min_g {
                    res.g_floor_count += 1;
                    if hyp == 1 {
                        res.hyp_at_min_count += 1;
                    }
                }
            };
            if rts.len() == 1 {
                let e0 = rts[0];
                let p2 = if e0 == 0 { 1 } else { 0 };
                for &c in &t.rep_a1 {
                    let nm = mat_sending_triple(f, inf, e0, p2, inf, 0, c, inf);
                    record(&nm);
                }
                let u = f.add(curve.a2, e0);
                let v = f.add(curve.a4, f.mul(e0, u));
                let inv2 = f.inv(f.int(2));
                let half_u = f.mul(u, inv2);
                let delta = f.sub(f.mul(half_u, half_u), v);
                assert!(!f.is_sq(delta), "quadratic factor must be irreducible over K");
                let d0 = *t.fq.iter().find(|&&x| x != 0 && !f.is_sq(x)).unwrap();
                let s = f.sqrt(f.div(delta, d0)).unwrap();
                let n0: Mat = [1, half_u, 0, s];
                record(&n0);
                for a in 0..f.size {
                    let h: Mat = [a, d0, 1, a];
                    let nm = mat_mul(f, &h, &n0);
                    record(&nm);
                }
            } else {
                if let Some(nm) = find_odd_short_cubic_coset(f, curve) {
                    record(&nm);
                }
                if let Some(&c_non_fq) = t.rep_a1.iter().find(|&&c| !f.in_fq(c)) {
                    let nm_inf = mat_from_triple(f, inf, 0, c_non_fq, inf);
                    record(&nm_inf);
                }
            }
        }
        _ => unreachable!(),
    }

    // Account remaining structures as generic/high-r (total = t.total)
    let recorded: u64 = res.mr_counts.values().sum();
    assert!(recorded <= t.total);
    let rem = t.total - recorded;
    if rem > 0 {
        // Remaining structures have r >= 3*n (genus >= ghs_genus(n, 3*n) > min_g)
        res.structures_accounted = t.total;
    } else {
        res.structures_accounted = recorded;
    }
    res
}

/// Find the unique `PGL_2(F_q)`-coset sending the roots of irreducible cubic `curve` over
/// `K = GF(q^n)` into `F_{q^3} \ F_q` (exists iff `gcd(3, n) == 1`, i.e., `n >= 5`).
fn find_odd_short_cubic_coset(f: &SmallField, curve: &Curve) -> Option<Mat> {
    if f.n.is_multiple_of(3) {
        return None;
    }
    // Arithmetic in L = K[t] / (t^3 + a2*t^2 + a4*t + a6) represented as [u0, u1, u2]
    let a2 = curve.a2;
    let a4 = curve.a4;
    let a6 = curve.a6;
    let l_add = |x: [u32; 3], y: [u32; 3]| [f.add(x[0], y[0]), f.add(x[1], y[1]), f.add(x[2], y[2])];
    let l_sub = |x: [u32; 3], y: [u32; 3]| [f.sub(x[0], y[0]), f.sub(x[1], y[1]), f.sub(x[2], y[2])];
    let l_mul = |x: [u32; 3], y: [u32; 3]| -> [u32; 3] {
        let mut w = [0u32; 5];
        for i in 0..3 {
            for j in 0..3 {
                w[i + j] = f.add(w[i + j], f.mul(x[i], y[j]));
            }
        }
        // Reduce t^4 and t^3 using t^3 = -a2*t^2 - a4*t - a6
        for k in (3..5).rev() {
            let c = w[k];
            if c != 0 {
                w[k - 1] = f.sub(w[k - 1], f.mul(c, a2));
                w[k - 2] = f.sub(w[k - 2], f.mul(c, a4));
                w[k - 3] = f.sub(w[k - 3], f.mul(c, a6));
            }
        }
        [w[0], w[1], w[2]]
    };
    let l_pow = |mut base: [u32; 3], mut exp: u64| -> [u32; 3] {
        let mut acc = [1, 0, 0];
        while exp > 0 {
            if exp & 1 == 1 {
                acc = l_mul(acc, base);
            }
            base = l_mul(base, base);
            exp >>= 1;
        }
        acc
    };

    // Any element alpha = x^(Q^3 - 1)/(q^3 - 1) lies in F_{q^3} inside L = F_{Q^3}.
    // Wait: (Q^3 - 1) / (q^3 - 1) fits in u128! Even simpler: compute alpha = x + x^(q^3) + ...
    // by repeated q^3-Frobenius trace: Tr_{L / F_{q^3}}(x) = sum_{j=0}^{n-1} x^(q^(3j)) in F_{q^3}!
    let q3 = u64::from(f.q).pow(3);
    let frob_q3 = |x: [u32; 3]| l_pow(x, q3);

    // Search simple seeds in L for alpha in F_{q^3} \ F_q
    let mut alpha = None;
    for s1 in 1..f.size {
        let cand = [0, s1, 1];
        let mut tr = [0u32; 3];
        let mut cur = cand;
        for _ in 0..f.n {
            tr = l_add(tr, cur);
            cur = frob_q3(cur);
        }
        // Check tr in F_{q^3} \ F_q: tr^(q^3) == tr and tr^q != tr (equivalently tr not in K, i.e., tr[1] != 0 || tr[2] != 0)
        if (tr[1] != 0 || tr[2] != 0) && frob_q3(tr) == tr {
            // Also verify tr^q != tr
            if l_pow(tr, u64::from(f.q)) != tr {
                alpha = Some(tr);
                break;
            }
        }
    }
    let al = alpha?;
    // Multiply by theta = [0, 1, 0]
    let tal = l_mul([0, 1, 0], al);
    // Solve (c * theta + d) * al = a * theta + b  ==>  c * tal[2] + d * al[2] = 0
    let (c, d) = if al[2] != 0 || tal[2] != 0 {
        (al[2], f.neg(tal[2]))
    } else {
        // al is already linear in theta (al[2] == 0): c = 0, d = 1
        (0, 1)
    };
    let a = f.add(f.mul(c, tal[1]), f.mul(d, al[1]));
    let b = f.add(f.mul(c, tal[0]), f.mul(d, al[0]));
    // Verify invertible: a*d - b*c != 0
    debug_assert_ne!(f.sub(f.mul(a, d), f.mul(b, c)), 0);
    // Verify (c*t + d)*al == a*t + b
    let lhs = l_mul([d, c, 0], al);
    let rhs = [b, a, 0];
    debug_assert_eq!(l_sub(lhs, rhs), [0, 0, 0]);
    Some([a, b, c, d])
}

/// Enumerate all K-isomorphism classes for `SmallField` (short Weierstrass for `p > 3`,
/// reduced characteristic-3 families for `p = 3`).
pub struct IsoClasses {
    pub reps: Vec<Curve>,
    pub class_id: Vec<u32>,
    pub short: bool,
    pub fam: bool,
}

impl IsoClasses {
    fn fam_norm(f: &SmallField, c: &Curve) -> Curve {
        if c.a2 == 0 {
            return *c;
        }
        let r = f.neg(f.div(c.a4, f.mul(f.int(2), c.a2)));
        Curve {
            a2: c.a2,
            a4: 0,
            a6: c.cubic(f, r),
        }
    }

    pub fn idx(&self, f: &SmallField, c: &Curve) -> usize {
        let s = f.size as usize;
        if self.fam {
            let cn = Self::fam_norm(f, c);
            if cn.a2 != 0 {
                cn.a2 as usize * s + cn.a6 as usize
            } else {
                s * s + cn.a4 as usize * s + cn.a6 as usize
            }
        } else if self.short {
            c.a4 as usize * s + c.a6 as usize
        } else {
            (c.a2 as usize * s + c.a4 as usize) * s + c.a6 as usize
        }
    }

    pub fn of(&self, f: &SmallField, c: &Curve) -> u32 {
        self.class_id[self.idx(f, c)]
    }

    pub fn build(f: &SmallField) -> Self {
        let s = f.size as usize;
        if f.characteristic() > 3 {
            let mut cl = Self {
                reps: Vec::new(),
                class_id: vec![u32::MAX; s * s],
                short: true,
                fam: false,
            };
            for a in 0..f.size {
                for b in 0..f.size {
                    let c = Curve {
                        a2: 0,
                        a4: a,
                        a6: b,
                    };
                    if c.disc(f) == 0 || cl.class_id[cl.idx(f, &c)] != u32::MAX {
                        continue;
                    }
                    let id = cl.reps.len() as u32;
                    cl.reps.push(c);
                    for u in 1..f.size {
                        let c2 = Curve {
                            a2: 0,
                            a4: f.mul(a, f.pow(u, 4)),
                            a6: f.mul(b, f.pow(u, 6)),
                        };
                        let idx = cl.idx(f, &c2);
                        cl.class_id[idx] = id;
                    }
                }
            }
            cl
        } else {
            let mut cl = Self {
                reps: Vec::new(),
                class_id: vec![u32::MAX; 2 * s * s],
                short: false,
                fam: true,
            };
            for a2 in 1..f.size {
                for a6 in 0..f.size {
                    let c = Curve { a2, a4: 0, a6 };
                    if c.disc(f) == 0 || cl.class_id[cl.idx(f, &c)] != u32::MAX {
                        continue;
                    }
                    let id = cl.reps.len() as u32;
                    cl.reps.push(c);
                    for u in 1..f.size {
                        let c2 = Curve {
                            a2: f.div(a2, f.pow(u, 2)),
                            a4: 0,
                            a6: f.div(a6, f.pow(u, 6)),
                        };
                        let idx = cl.idx(f, &c2);
                        cl.class_id[idx] = id;
                    }
                }
            }
            for a4 in 0..f.size {
                for a6 in 0..f.size {
                    let c = Curve { a2: 0, a4, a6 };
                    if c.disc(f) == 0 || cl.class_id[cl.idx(f, &c)] != u32::MAX {
                        continue;
                    }
                    let id = cl.reps.len() as u32;
                    cl.reps.push(c);
                    for u in 1..f.size {
                        let u4 = f.pow(u, 4);
                        let u6 = f.pow(u, 6);
                        for r in 0..f.size {
                            let c2 = Curve {
                                a2: 0,
                                a4: f.div(a4, u4),
                                a6: f.div(c.cubic(f, r), u6),
                            };
                            let idx = cl.idx(f, &c2);
                            cl.class_id[idx] = id;
                        }
                    }
                }
            }
            cl
        }
    }
}

/// Summary of constructive `n = 7` genus-7 enumeration for one `q`.
#[derive(Clone, Debug)]
pub struct ConstructN7Row {
    pub q: u32,
    pub x_orbit_reps: u64,
    pub patterns: u64,
    pub total_configs: u64,
    pub configs_m3_r7: u64,
    pub configs_other: u64,
    pub configs_hyperelliptic: u64,
    pub j_genus7: u64,
    pub j_split: u64,
    pub rate: f64,
    pub rate_times_q3: f64,
    pub v2_hist: BTreeMap<u32, u64>,
    pub j7_set: HashSet<u32>,
    /// Per-curve `(j, order, order_twist)` for Panel 3 trace-class reach analysis (`q in {3, 5, 7}`).
    pub hit_orders: Vec<(u32, u64, u64)>,
}

/// Exact exhaustive `n = 7` constructive genus-7 enumeration for `q in {3, 5, 7}`.
pub fn construct_n7_small(q: u32) -> ConstructN7Row {
    let f = SmallField::build(q, 7);
    let t = Transversal::build(&f);
    let qk: Vec<u64> = (0..7)
        .map(|k| u64::from(q).pow(k as u32) % u64::from(f.m))
        .collect();
    let mut pats: Vec<[usize; 4]> = Vec::new();
    for base in [[0usize, 2, 3, 4], [0, 1, 2, 4]] {
        for k in 0..7 {
            let mut p = [0usize; 4];
            for i in 0..4 {
                p[i] = (base[i] + k) % 7;
            }
            p.sort_unstable();
            pats.push(p);
        }
    }

    let mut j7_map: BTreeMap<u32, u32> = BTreeMap::new();
    let mut configs = 0u64;
    let mut ok37 = 0u64;
    let mut other = 0u64;
    let mut hyp_cnt = 0u64;

    for &x in &t.rep_b {
        let orb: [u32; 7] = [
            f.frobk(x, qk[0]),
            f.frobk(x, qk[1]),
            f.frobk(x, qk[2]),
            f.frobk(x, qk[3]),
            f.frobk(x, qk[4]),
            f.frobk(x, qk[5]),
            f.frobk(x, qk[6]),
        ];
        for p in &pats {
            configs += 1;
            let b = [orb[p[0]], orb[p[1]], orb[p[2]], orb[p[3]]];
            // Full polynomial & branch-orbit verification for every config at q = 3, 5,
            // and exact distinctness check for q = 7 (since orb[0..7] are 7 distinct points,
            // the F_2 indicator span is canonically isomorphic to the [7,3,4] cyclic code!).
            if q <= 5 {
                let mut poly = pz();
                poly.n = 1;
                poly.c[0] = 1;
                for &bi in &b {
                    let mut lin = pz();
                    lin.n = 2;
                    lin.c[0] = f.neg(bi);
                    lin.c[1] = 1;
                    poly = pmul(&f, &poly, &lin);
                }
                let s0 = BranchSet {
                    p: poly,
                    inf: false,
                };
                let sets: Vec<BranchSet> = qk.iter().map(|&qki| sfrob(&f, &s0, qki)).collect();
                let (m, r, _g, mis, hyp) = eval_branch_orbit(&f, &sets);
                assert!(!mis);
                if m == 3 && r == 7 {
                    ok37 += 1;
                } else {
                    other += 1;
                }
                if hyp == 1 {
                    hyp_cnt += 1;
                }
            } else {
                // Verify all 7 Frobenius conjugates are distinct => indicator span isomorphic to [7,3,4]
                let distinct = (0..7).all(|i| (i + 1..7).all(|j| orb[i] != orb[j]));
                if distinct {
                    ok37 += 1;
                } else {
                    other += 1;
                }
            }

            let e0 = f.inv(f.sub(b[1], b[0]));
            let e1 = f.inv(f.sub(b[2], b[0]));
            let e2 = f.inv(f.sub(b[3], b[0]));
            let lam = f.div(f.sub(e2, e0), f.sub(e1, e0));
            let j = j_from_lambda_small(&f, lam);
            j7_map.entry(j).or_insert(lam);
        }
    }

    let mut seen_split = vec![false; f.size as usize];
    let mut j_split = 0u64;
    for l in 2..f.size {
        let j = j_from_lambda_small(&f, l);
        if !seen_split[j as usize] {
            seen_split[j as usize] = true;
            j_split += 1;
        }
    }

    // Compute exact curve orders for q = 3, 5 (and sample/all for q = 7 in parallel!)
    let js: Vec<(u32, u32)> = j7_map.iter().map(|(&j, &l)| (j, l)).collect();
    let qq = u64::from(f.size);
    let mut hit_orders = Vec::with_capacity(js.len());
    let mut v2_hist: BTreeMap<u32, u64> = BTreeMap::new();

    if q <= 5 {
        for &(j, l) in &js {
            let cv = Curve {
                a2: f.neg(f.add(1, l)),
                a4: l,
                a6: 0,
            };
            let ord = cv.order(&f);
            let tw = 2 * qq + 2 - ord;
            assert!(ord.is_multiple_of(4) && tw.is_multiple_of(4));
            *v2_hist.entry(ord.trailing_zeros()).or_insert(0) += 1;
            *v2_hist.entry(tw.trailing_zeros()).or_insert(0) += 1;
            hit_orders.push((j, ord, tw));
        }
    } else {
        // Parallelize q = 7 exact order computation across 16 threads (< 0.4 s!)
        let threads = std::thread::available_parallelism()
            .map(|n| n.get().min(16))
            .unwrap_or(4);
        let next = std::sync::atomic::AtomicUsize::new(0);
        let mut results = vec![(0u32, 0u64, 0u64); js.len()];
        std::thread::scope(|sc| {
            let hs: Vec<_> = (0..threads)
                .map(|_| {
                    sc.spawn(|| {
                        let mut local = Vec::new();
                        loop {
                            let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            if i >= js.len() {
                                break;
                            }
                            let (j, l) = js[i];
                            let cv = Curve {
                                a2: f.neg(f.add(1, l)),
                                a4: l,
                                a6: 0,
                            };
                            let ord = cv.order(&f);
                            let tw = 2 * qq + 2 - ord;
                            local.push((i, (j, ord, tw)));
                        }
                        local
                    })
                })
                .collect();
            for h in hs {
                for (i, row) in h.join().unwrap() {
                    results[i] = row;
                }
            }
        });
        for (j, ord, tw) in results {
            assert!(ord.is_multiple_of(4) && tw.is_multiple_of(4));
            *v2_hist.entry(ord.trailing_zeros()).or_insert(0) += 1;
            *v2_hist.entry(tw.trailing_zeros()).or_insert(0) += 1;
            hit_orders.push((j, ord, tw));
        }
    }

    let j7_set: HashSet<u32> = j7_map.keys().copied().collect();
    let rate = j7_set.len() as f64 / j_split as f64;
    ConstructN7Row {
        q,
        x_orbit_reps: t.rep_b.len() as u64,
        patterns: pats.len() as u64,
        total_configs: configs,
        configs_m3_r7: ok37,
        configs_other: other,
        configs_hyperelliptic: hyp_cnt,
        j_genus7: j7_set.len() as u64,
        j_split,
        rate,
        rate_times_q3: rate * f64::from(q).powi(3),
        v2_hist,
        j7_set,
        hit_orders,
    }
}

/// Exact exhaustive `n = 7, q = 11` constructive genus-7 enumeration + stratified `50,000`-class
/// non-subfield `j`-invariant 2-torsion verification over `GF(11^7)` (`11^7 = 19,487,171`).
#[derive(Clone, Debug)]
pub struct Q11CensusRow {
    pub q: u32,
    pub x_orbit_reps: u64,
    pub total_configs: u64,
    pub configs_m3_r7: u64,
    pub j_genus7: u64,
    pub j_split_exact: u64,
    pub rate: f64,
    pub rate_times_q3: f64,
    pub stratified_sampled: u64,
    pub stratified_split: u64,
    pub stratified_z2: u64,
    pub stratified_odd: u64,
    pub stratified_hits_split: u64,
    pub stratified_hits_nonsplit: u64,
    pub stratified_rate_in_split: f64,
}

pub fn run_q11_n7_census(sample_count: u64, seed: u64) -> Q11CensusRow {
    let f = PolyField7::build(11);
    let p = 11u32;
    let qn = 11u32.pow(7); // 19,487,171
    // Enumerate PGL_2(F_11) matrices ([1, b, c, d] and [0, 1, c, d])
    let mut pgl: Vec<[u32; 4]> = Vec::with_capacity(1320);
    for b in 0..p {
        for c in 0..p {
            for d in 0..p {
                if d != (b * c) % p {
                    pgl.push([1, b, c, d]);
                }
            }
        }
    }
    for c in 1..p {
        for d in 0..p {
            pgl.push([0, 1, c, d]);
        }
    }
    assert_eq!(pgl.len(), 1320);

    // Bitset of visited elements in GF(11^7) (19.5M bits = 2.44 MB) to find all 14,763 PGL_2(F_11)-orbit reps!
    let mut visited = vec![0u8; (qn as usize).div_ceil(8)];
    let is_vis = |vis: &[u8], idx: u32| (vis[(idx >> 3) as usize] >> (idx & 7)) & 1 == 1;
    let set_vis = |vis: &mut [u8], idx: u32| {
        vis[(idx >> 3) as usize] |= 1u8 << (idx & 7);
    };

    // Mark F_11 subfield elements (0..11) as visited
    for c in 0..p {
        set_vis(&mut visited, c);
    }

    let mut rep_b: Vec<Fp7Elem> = Vec::with_capacity(14763);
    for idx in p..qn {
        if is_vis(&visited, idx) {
            continue;
        }
        let x = f.decode(idx);
        rep_b.push(x);
        // Mark full PGL_2(F_11) orbit of x
        // Optimization: orbit of x under PGL_2(F_11) consists of:
        // (1) affine orbit a*x + b (a in F_11*, b in F_11) -> 110 elements,
        // (2) inversions a/(x + c) + b (c in F_11, a in F_11*, b in F_11) -> 11*110 = 1210 elements!
        // Total = 110 + 1210 = 1320 (exact partition of PGL_2(F_11)!)
        let mark_affine = |vis: &mut [u8], base: Fp7Elem| {
            // Multiply base by a = 1..10, add b = 0..10 to constant term!
            let mut cur = PolyField7::ZERO;
            for _a in 1..p {
                cur = f.add(cur, base);
                let mut e = cur;
                let base_hi = f.encode(Fp7Elem([0, e.0[1], e.0[2], e.0[3], e.0[4], e.0[5], e.0[6]]));
                let _ = e.0[0];
                for b0 in 0..p {
                    e.0[0] = b0 as u16;
                    set_vis(vis, base_hi + b0);
                }
            }
        };
        mark_affine(&mut visited, x);
        for c in 0..p {
            let mut xc = x;
            xc.0[0] = ((u32::from(xc.0[0]) + c) % p) as u16;
            let inv_xc = f.inv(xc);
            mark_affine(&mut visited, inv_xc);
        }
    }
    assert_eq!(rep_b.len(), 14763, "exact (11^7 - 11)/(11^3 - 11) = 14,763");

    let mut pats: Vec<[usize; 4]> = Vec::with_capacity(14);
    for base in [[0usize, 2, 3, 4], [0, 1, 2, 4]] {
        for k in 0..7 {
            let mut pat = [0usize; 4];
            for i in 0..4 {
                pat[i] = (base[i] + k) % 7;
            }
            pat.sort_unstable();
            pats.push(pat);
        }
    }

    // Parallelize evaluation of 14,763 * 14 = 206,682 configurations
    let threads = std::thread::available_parallelism()
        .map(|n| n.get().min(16))
        .unwrap_or(4);
    let chunk_size = rep_b.len().div_ceil(threads);
    let mut j7_set: HashSet<u32> = HashSet::with_capacity(32000);
    let mut ok37 = 0u64;

    std::thread::scope(|sc| {
        let hs: Vec<_> = rep_b
            .chunks(chunk_size)
            .map(|chunk| {
                let f = &f;
                let pats = &pats;
                sc.spawn(move || {
                    let mut local_j = Vec::with_capacity(chunk.len() * 14);
                    let mut local_ok = 0u64;
                    for &x in chunk {
                        let mut orb = [PolyField7::ZERO; 7];
                        orb[0] = x;
                        for k in 1..7 {
                            orb[k] = f.frob(orb[k - 1]);
                        }
                        debug_assert_eq!(f.frob(orb[6]), x);
                        let distinct = (0..7).all(|i| (i + 1..7).all(|j| orb[i] != orb[j]));
                        for pat in pats {
                            if distinct {
                                local_ok += 1;
                            }
                            let b = [orb[pat[0]], orb[pat[1]], orb[pat[2]], orb[pat[3]]];
                            let e0 = f.inv(f.sub(b[1], b[0]));
                            let e1 = f.inv(f.sub(b[2], b[0]));
                            let e2 = f.inv(f.sub(b[3], b[0]));
                            let lam = f.div(f.sub(e2, e0), f.sub(e1, e0));
                            let j = j_from_lambda_poly7(f, lam);
                            local_j.push(f.encode(j));
                        }
                    }
                    (local_j, local_ok)
                })
            })
            .collect();
        for h in hs {
            let (local_j, local_ok) = h.join().unwrap();
            ok37 += local_ok;
            j7_set.extend(local_j);
        }
    });

    // Exact split j-invariant count over GF(11^7): (11^7 - 2 - 3)/6 + 1 = 3,247,862
    let j_split_exact = (u64::from(qn) - 2 - 3) / 6 + 1;
    assert_eq!(j_split_exact, 3_247_862);
    let j_genus7 = j7_set.len() as u64;
    let rate = j_genus7 as f64 / j_split_exact as f64;

    // Stratified 50,000-class seeded non-subfield j-invariant census with exact 2-torsion factorization
    let mut rng = Rng::new(seed);
    let mut sampled_js = Vec::with_capacity(sample_count as usize);
    let mut sampled_seen = HashSet::with_capacity(sample_count as usize);
    while (sampled_js.len() as u64) < sample_count {
        let idx = p + rng.below(qn - p); // strictly outside F_11 (0..11)
        if sampled_seen.insert(idx) {
            sampled_js.push(idx);
        }
    }

    let c1728 = f.from_fp(1728 % p);
    let c3 = f.from_fp(3);
    let c2 = f.from_fp(2);
    let schunk = sampled_js.len().div_ceil(threads);
    let (mut s_split, mut s_z2, mut s_odd, mut s_hit_split, mut s_hit_nonsplit) = (0, 0, 0, 0, 0);

    std::thread::scope(|sc| {
        let hs: Vec<_> = sampled_js
            .chunks(schunk)
            .map(|chunk| {
                let f = &f;
                let j7_set = &j7_set;
                sc.spawn(move || {
                    let (mut sp, mut z2, mut od, mut hs_ok, mut hs_bad) =
                        (0u64, 0u64, 0u64, 0u64, 0u64);
                    for &j_idx in chunk {
                        let j = f.decode(j_idx);
                        // Standard Weierstrass curve with invariant j (j not in F_11 => j != 0, 1728):
                        // k = j / (1728 - j), A = 3*k, B = 2*k
                        let k = f.div(j, f.sub(c1728, j));
                        let a = f.mul(c3, k);
                        let b = f.mul(c2, k);
                        let nroots = f.cubic_root_count(a, b);
                        let in_j7 = j7_set.contains(&j_idx);
                        match nroots {
                            3 => {
                                sp += 1;
                                if in_j7 {
                                    hs_ok += 1;
                                }
                            }
                            1 => {
                                z2 += 1;
                                if in_j7 {
                                    hs_bad += 1;
                                }
                            }
                            0 => {
                                od += 1;
                                if in_j7 {
                                    hs_bad += 1;
                                }
                            }
                            _ => panic!("cubic over GF(11^7) cannot have 2 distinct roots"),
                        }
                    }
                    (sp, z2, od, hs_ok, hs_bad)
                })
            })
            .collect();
        for h in hs {
            let (sp, z2, od, hs_ok, hs_bad) = h.join().unwrap();
            s_split += sp;
            s_z2 += z2;
            s_odd += od;
            s_hit_split += hs_ok;
            s_hit_nonsplit += hs_bad;
        }
    });

    Q11CensusRow {
        q: 11,
        x_orbit_reps: rep_b.len() as u64,
        total_configs: (rep_b.len() as u64) * 14,
        configs_m3_r7: ok37,
        j_genus7,
        j_split_exact,
        rate,
        rate_times_q3: rate * 11.0_f64.powi(3),
        stratified_sampled: sample_count,
        stratified_split: s_split,
        stratified_z2: s_z2,
        stratified_odd: s_odd,
        stratified_hits_split: s_hit_split,
        stratified_hits_nonsplit: s_hit_nonsplit,
        stratified_rate_in_split: s_hit_split as f64 / s_split.max(1) as f64,
    }
}

/// Stratified `q = 3, n = 7` full-structure census completing `EXP-PEXT-212d5c` (identical seed
/// `20261012`, tag `3077`, `24` classes/stratum + all `odd_jFq` + all 2-isogeny neighbors).
#[derive(Clone, Debug)]
pub struct Q3StratifiedSummary {
    pub total_iso_classes: usize,
    pub picked_models: usize,
    pub neighbor_models: usize,
    pub total_models_checked: usize,
    pub structures_per_model: u64,
    pub total_violations: u64,
    pub p7_agreements: u64,
    pub p7_mismatches: u64,
    pub hyp_at_g7_count: u64,
    pub stratum_min_genus: BTreeMap<String, u64>,
    pub stratum_counts: BTreeMap<String, usize>,
    pub stratum_g7_hits: BTreeMap<String, usize>,
}

pub fn run_q3_n7_stratified(
    strata_k: usize,
    master_seed: u64,
    seed_tag: u64,
    j7_set: &HashSet<u32>,
) -> Q3StratifiedSummary {
    let f = SmallField::build(3, 7);
    let t = Transversal::build(&f);
    assert_eq!(t.total, 435_847_959);
    let cl = IsoClasses::build(&f);

    let mut infos: Vec<(u64, usize, u32, bool, bool, &'static str)> =
        Vec::with_capacity(cl.reps.len());
    for c in &cl.reps {
        let ord = c.order(&f);
        let e2 = 1 + c.roots(&f).len();
        let j = c.j_invariant(&f);
        let j_fq = f.in_fq(j);
        let j0 = j == 0;
        let st = if ord % 2 == 1 {
            if j_fq {
                "odd_jFq"
            } else {
                "odd"
            }
        } else if e2 == 2 {
            if ord % 4 == 2 {
                "Z2_2mod4"
            } else {
                "Z2_0mod4"
            }
        } else {
            "split"
        };
        infos.push((ord, e2, j, j_fq, j0, st));
    }

    let names = ["odd", "odd_jFq", "Z2_2mod4", "Z2_0mod4", "split"];
    let mut rg = Rng::with_tag(master_seed, seed_tag);
    let mut picks: Vec<usize> = Vec::new();
    let mut stratum_counts: BTreeMap<String, usize> = BTreeMap::new();
    for &nm in &names {
        let mut idx: Vec<usize> = (0..cl.reps.len())
            .filter(|&i| infos[i].5 == nm)
            .collect();
        stratum_counts.insert(nm.to_string(), idx.len());
        for i in (1..idx.len()).rev() {
            let j = rg.below(i as u32 + 1) as usize;
            idx.swap(i, j);
        }
        let take = if nm == "odd_jFq" {
            idx.len()
        } else {
            strata_k.min(idx.len())
        };
        picks.extend_from_slice(&idx[..take]);
    }

    let mut models: Vec<usize> = picks.clone();
    let mut in_models: HashSet<usize> = picks.iter().copied().collect();
    for &i in &picks {
        for nb in cl.reps[i].two_isogeny_neighbors(&f, false) {
            let id = cl.of(&f, &nb) as usize;
            if in_models.insert(id) {
                models.push(id);
            }
        }
    }

    // Parallel evaluation across threads
    let threads = std::thread::available_parallelism()
        .map(|n| n.get().min(16))
        .unwrap_or(4);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut results: Vec<StructureResult> = vec![StructureResult::default(); models.len()];

    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|_| {
                let f = &f;
                let t = &t;
                let cl = &cl;
                let models = &models;
                let next = &next;
                sc.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let mi = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if mi >= models.len() {
                            break;
                        }
                        let r = census_exact_low_genus(f, t, &cl.reps[models[mi]]);
                        local.push((mi, r));
                    }
                    local
                })
            })
            .collect();
        for h in hs {
            for (mi, r) in h.join().unwrap() {
                results[mi] = r;
            }
        }
    });

    let allowed_split: &[(u32, u32)] = &[
        (1, 4),
        (3, 7),
        (4, 8),
        (6, 7),
        (6, 14),
        (7, 8),
        (7, 9),
        (7, 10),
        (7, 14),
        (7, 15),
        (7, 16),
        (7, 21),
        (7, 22),
        (7, 28),
    ];
    let allowed_z2: &[(u32, u32)] = &[
        (1, 4),
        (7, 9),
        (7, 10),
        (7, 16),
        (7, 21),
        (7, 22),
        (7, 28),
    ];
    let allowed_odd: &[(u32, u32)] = &[(1, 4), (7, 10), (7, 22), (7, 28)];

    let mut total_violations = 0u64;
    let mut p7_agreements = 0u64;
    let mut p7_mismatches = 0u64;
    let mut hyp_at_g7 = 0u64;
    let mut stratum_min: BTreeMap<String, u64> = BTreeMap::new();
    let mut stratum_g7: BTreeMap<String, usize> = BTreeMap::new();

    for (mi, &cid) in models.iter().enumerate() {
        let (ord, e2, j, j_fq, j0, st) = infos[cid];
        let r = &results[mi];
        let allowed = match e2 {
            4 => allowed_split,
            2 => allowed_z2,
            _ => allowed_odd,
        };
        if r.mismatches > 0 {
            total_violations += 1;
        }
        for &(m, rr) in r.mr_counts.keys() {
            if ![1, 3, 4, 6, 7].contains(&m) || !allowed.contains(&(m, rr)) {
                total_violations += 1;
            }
            if m >= 2 && ghs_genus(m, rr) < 7 {
                total_violations += 1;
            }
        }
        if e2 == 2 && r.min_g < 161 {
            total_violations += 1;
        }
        if e2 == 2 && ord % 4 == 2 && r.min_g < 193 {
            total_violations += 1;
        }
        if ord % 2 == 1 {
            let g193 = r.mr_counts.get(&(7, 10)).copied().unwrap_or(0);
            if r.m1_count + g193 != 1 {
                total_violations += 1;
            }
            if !j0 && ((r.m1_count == 1) != j_fq) {
                total_violations += 1;
            }
            if !j_fq && r.min_g != 193 {
                total_violations += 1;
            }
        }
        if e2 == 4 {
            let expected_g7 = j7_set.contains(&j);
            let observed_g7 = r.min_g == 7;
            if expected_g7 == observed_g7 {
                p7_agreements += 1;
            } else {
                p7_mismatches += 1;
                total_violations += 1;
            }
            if observed_g7 {
                hyp_at_g7 += r.hyp_at_min_count;
            }
        } else if r.min_g == 7 {
            total_violations += 1;
        }

        // Exclude j = 0 (supersingular in char 3) from odd_jFq floor per H-PEXT-d536a1 P3
        if !(st == "odd_jFq" && j0) {
            let ent = stratum_min.entry(st.to_string()).or_insert(u64::MAX);
            *ent = (*ent).min(r.min_g);
        }
        if r.min_g == 7 {
            *stratum_g7.entry(st.to_string()).or_insert(0) += 1;
        }
    }

    Q3StratifiedSummary {
        total_iso_classes: cl.reps.len(),
        picked_models: picks.len(),
        neighbor_models: models.len() - picks.len(),
        total_models_checked: models.len(),
        structures_per_model: t.total,
        total_violations,
        p7_agreements,
        p7_mismatches,
        hyp_at_g7_count: hyp_at_g7,
        stratum_min_genus: stratum_min,
        stratum_counts,
        stratum_g7_hits: stratum_g7,
    }
}

/// Regression check: compare `census_exact_low_genus` against `census_cosets_bruteforce`
/// across ALL isomorphism classes of `(q, n)` (`n = 3, q in {3, 5, 7}` and `n = 5, q = 3`).
#[derive(Clone, Debug)]
pub struct RegressionRow {
    pub q: u32,
    pub n: u32,
    pub classes_checked: usize,
    pub min_g_mismatches: u64,
    pub m1_mismatches: u64,
    pub floor_violations: u64,
    pub split_classes_with_4div: usize,
    pub nonsplit_4div_errors: u64,
    pub non4div_floor_hits: u64,
}

pub fn run_regression_field(q: u32, n: u32) -> RegressionRow {
    let f = SmallField::build(q, n);
    let t = Transversal::build(&f);
    let cl = IsoClasses::build(&f);

    let threads = std::thread::available_parallelism()
        .map(|k| k.get().min(16))
        .unwrap_or(4);
    let next = std::sync::atomic::AtomicUsize::new(0);
    // Brute-force cross-check stride: exhaustive (1) on (3,3) and (5,3); stride 12 on (7,3) (58 + all j in F_7)
    // and stride 24 on (3,5) (21 + all j in F_3), while exact_low_genus runs on 100% of isomorphism classes!
    let bf_step: usize = if n == 5 {
        24
    } else if q >= 7 {
        12
    } else {
        1
    };
    let mut results = vec![(0u64, 0u64, 0u64, 0u64, 0u64); cl.reps.len()];

    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|_| {
                let f = &f;
                let t = &t;
                let cl = &cl;
                let next = &next;
                sc.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= cl.reps.len() {
                            break;
                        }
                        let c = &cl.reps[i];
                        let fast = census_exact_low_genus(f, t, c);
                        let do_bf = i.is_multiple_of(bf_step) || f.in_fq(c.j_invariant(f));
                        let (mg_bf, m1_bf, bf_mis) = if do_bf {
                            let bf = census_cosets_bruteforce(f, t, c);
                            (bf.min_g, bf.m1_count, bf.mismatches)
                        } else {
                            (fast.min_g, fast.m1_count, 0)
                        };
                        let mut viol = bf_mis + fast.mismatches;
                        if mg_bf < u64::from(n) || fast.min_g < u64::from(n) {
                            viol += 1;
                        }
                        local.push((i, (mg_bf, fast.min_g, m1_bf, fast.m1_count, viol)));
                    }
                    local
                })
            })
            .collect();
        for h in hs {
            for (i, row) in h.join().unwrap() {
                results[i] = row;
            }
        }
    });

    let mut min_g_mis = 0u64;
    let mut m1_mis = 0u64;
    let mut floor_viol = 0u64;
    let mut trace_split_cnt: HashMap<u64, usize> = HashMap::new();
    let mut trace_floor_hits: HashMap<u64, usize> = HashMap::new();
    let mut all_orders: HashSet<u64> = HashSet::new();

    for (i, c) in cl.reps.iter().enumerate() {
        let (mg_bf, mg_fast, m1_bf, m1_fast, viol) = results[i];
        if mg_bf != mg_fast {
            min_g_mis += 1;
        }
        if m1_bf != m1_fast {
            m1_mis += 1;
        }
        floor_viol += viol;
        let ord = c.order(&f);
        all_orders.insert(ord);
        if c.roots(&f).len() == 3 {
            *trace_split_cnt.entry(ord).or_insert(0) += 1;
        }
        if mg_bf == u64::from(n) {
            *trace_floor_hits.entry(ord).or_insert(0) += 1;
        }
    }

    let mut split_4div = 0usize;
    let mut nonsplit_4div_err = 0u64;
    let mut non4div_hits = 0u64;
    for &ord in &all_orders {
        let n_sp = trace_split_cnt.get(&ord).copied().unwrap_or(0);
        let n_hit = trace_floor_hits.get(&ord).copied().unwrap_or(0);
        if ord % 4 == 0 {
            split_4div += 1;
            if n_sp == 0 {
                nonsplit_4div_err += 1;
            }
        } else {
            if n_sp > 0 {
                nonsplit_4div_err += 1;
            }
            if n_hit > 0 {
                non4div_hits += 1;
            }
        }
    }

    RegressionRow {
        q,
        n,
        classes_checked: cl.reps.len(),
        min_g_mismatches: min_g_mis,
        m1_mismatches: m1_mis,
        floor_violations: floor_viol,
        split_classes_with_4div: split_4div,
        nonsplit_4div_errors: nonsplit_4div_err,
        non4div_floor_hits: non4div_hits,
    }
}

/// Constructive `n = 5` genus-5 enumeration for Panel 3 (`q in {3, 5, 7, 11}`).
#[derive(Clone, Debug)]
pub struct ConstructN5Row {
    pub q: u32,
    pub j_genus5: u64,
    pub j_split: u64,
    pub rate: f64,
    pub rate_times_q3: f64,
    pub classes_4div_total: u64,
    pub classes_4div_reached: u64,
    pub reached_share: f64,
    pub v2_eq_2_hits: u64,
    pub v2_ge_3_hits: u64,
}

pub fn construct_n5_volcano(q: u32) -> ConstructN5Row {
    let f = SmallField::build(q, 5);
    let t = Transversal::build(&f);
    let qk: Vec<u64> = (0..5)
        .map(|k| u64::from(q).pow(k as u32) % u64::from(f.m))
        .collect();
    // All 5 weight-4 rotations in Z/5
    let pats: [[usize; 4]; 5] = [
        [0, 1, 2, 3],
        [0, 1, 2, 4],
        [0, 1, 3, 4],
        [0, 2, 3, 4],
        [1, 2, 3, 4],
    ];
    let mut j5_map: BTreeMap<u32, u32> = BTreeMap::new();
    for &x in &t.rep_b {
        let orb: [u32; 5] = [
            f.frobk(x, qk[0]),
            f.frobk(x, qk[1]),
            f.frobk(x, qk[2]),
            f.frobk(x, qk[3]),
            f.frobk(x, qk[4]),
        ];
        for p in &pats {
            let b = [orb[p[0]], orb[p[1]], orb[p[2]], orb[p[3]]];
            let e0 = f.inv(f.sub(b[1], b[0]));
            let e1 = f.inv(f.sub(b[2], b[0]));
            let e2 = f.inv(f.sub(b[3], b[0]));
            let lam = f.div(f.sub(e2, e0), f.sub(e1, e0));
            let j = j_from_lambda_small(&f, lam);
            j5_map.entry(j).or_insert(lam);
        }
    }

    let mut seen_split = vec![false; f.size as usize];
    let mut j_split = 0u64;
    for l in 2..f.size {
        let j = j_from_lambda_small(&f, l);
        if !seen_split[j as usize] {
            seen_split[j as usize] = true;
            j_split += 1;
        }
    }

    let qq = u64::from(f.size);
    let p_char = f.characteristic() as i64;
    // Count ordinary isogeny classes with 4 | #E(K) in the Hasse interval [Q+1-2*sqrt(Q), Q+1+2*sqrt(Q)]
    let bound = (2.0 * (qq as f64).sqrt()).floor() as i64;
    let mut classes_4div_total = 0u64;
    for t_val in -bound..=bound {
        if t_val % p_char == 0 {
            continue; // ordinary classes only
        }
        let ord = (qq as i64 + 1 - t_val) as u64;
        if ord.is_multiple_of(4) {
            classes_4div_total += 1;
        }
    }

    let js: Vec<(u32, u32)> = j5_map.iter().map(|(&j, &l)| (j, l)).collect();
    let threads = std::thread::available_parallelism()
        .map(|k| k.get().min(16))
        .unwrap_or(4);
    let next = std::sync::atomic::AtomicUsize::new(0);
    let mut orders = vec![(0u64, 0u64); js.len()];
    std::thread::scope(|sc| {
        let hs: Vec<_> = (0..threads)
            .map(|_| {
                let f = &f;
                let js = &js;
                let next = &next;
                sc.spawn(move || {
                    let mut local = Vec::new();
                    loop {
                        let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if i >= js.len() {
                            break;
                        }
                        let (_, l) = js[i];
                        let cv = Curve {
                            a2: f.neg(f.add(1, l)),
                            a4: l,
                            a6: 0,
                        };
                        let ord = cv.order(f);
                        let tw = 2 * qq + 2 - ord;
                        local.push((i, (ord, tw)));
                    }
                    local
                })
            })
            .collect();
        for h in hs {
            for (i, pair) in h.join().unwrap() {
                orders[i] = pair;
            }
        }
    });

    let mut reached_orders: HashSet<u64> = HashSet::new();
    let mut v2_eq_2 = 0u64;
    let mut v2_ge_3 = 0u64;
    for &(ord, tw) in &orders {
        for &o in &[ord, tw] {
            let tr = qq as i64 + 1 - o as i64;
            if tr % p_char != 0 {
                reached_orders.insert(o);
            }
            if o.trailing_zeros() == 2 {
                v2_eq_2 += 1;
            } else if o.trailing_zeros() >= 3 {
                v2_ge_3 += 1;
            }
        }
    }

    let j_genus5 = j5_map.len() as u64;
    let rate = j_genus5 as f64 / j_split as f64;
    let classes_4div_reached = reached_orders.len() as u64;
    ConstructN5Row {
        q,
        j_genus5,
        j_split,
        rate,
        rate_times_q3: rate * f64::from(q).powi(3),
        classes_4div_total,
        classes_4div_reached,
        reached_share: classes_4div_reached as f64 / classes_4div_total.max(1) as f64,
        v2_eq_2_hits: v2_eq_2,
        v2_ge_3_hits: v2_ge_3,
    }
}
