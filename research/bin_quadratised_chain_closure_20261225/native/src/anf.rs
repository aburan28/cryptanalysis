//! Boolean ANF polynomial algebra over F_2[x_0, ..., x_{N-1}] / <x_i^2 + x_i>
//! and Weil-descended builders for all four representation arms.

use crate::curve::{Curve, Pt};
use crate::gf2n::{Gf, Rng};
use std::collections::{BTreeMap, BTreeSet, HashSet};

pub type Mono = u128;

pub fn mono_var(v: usize) -> Mono {
    assert!(v < 128, "Boolean variable index {v} exceeds 128-bit monomial cap");
    1u128 << v
}

pub fn mono_deg(m: Mono) -> u32 {
    m.count_ones()
}

/// Boolean polynomial in sorted, deduplicated Algebraic Normal Form (0 = constant 1).
#[derive(Clone, Default, Debug, PartialEq, Eq)]
pub struct Anf(pub Vec<Mono>);

impl Anf {
    pub fn zero() -> Self {
        Anf(Vec::new())
    }

    pub fn one() -> Self {
        Anf(vec![0u128])
    }

    pub fn var(v: usize) -> Self {
        Anf(vec![mono_var(v)])
    }

    pub fn is_zero(&self) -> bool {
        self.0.is_empty()
    }

    pub fn add_assign(&mut self, other: &Anf) {
        if other.0.is_empty() {
            return;
        }
        if self.0.is_empty() {
            self.0 = other.0.clone();
            return;
        }
        let mut out = Vec::with_capacity(self.0.len() + other.0.len());
        let (mut i, mut j) = (0usize, 0usize);
        let (a, b) = (&self.0, &other.0);
        while i < a.len() && j < b.len() {
            match a[i].cmp(&b[j]) {
                std::cmp::Ordering::Less => {
                    out.push(a[i]);
                    i += 1;
                }
                std::cmp::Ordering::Greater => {
                    out.push(b[j]);
                    j += 1;
                }
                std::cmp::Ordering::Equal => {
                    i += 1;
                    j += 1;
                }
            }
        }
        out.extend_from_slice(&a[i..]);
        out.extend_from_slice(&b[j..]);
        self.0 = out;
    }

    pub fn mul(&self, other: &Anf) -> Anf {
        if self.0.is_empty() || other.0.is_empty() {
            return Anf::zero();
        }
        let mut raw = Vec::with_capacity(self.0.len() * other.0.len());
        for &a in &self.0 {
            for &b in &other.0 {
                raw.push(a | b);
            }
        }
        raw.sort_unstable();
        let mut out = Vec::with_capacity(raw.len());
        let mut i = 0;
        while i < raw.len() {
            let m = raw[i];
            let mut count = 1usize;
            while i + count < raw.len() && raw[i + count] == m {
                count += 1;
            }
            if count % 2 == 1 {
                out.push(m);
            }
            i += count;
        }
        Anf(out)
    }

    pub fn degree(&self) -> u32 {
        self.0.iter().map(|&m| mono_deg(m)).max().unwrap_or(0)
    }

    pub fn eval(&self, bits: &[bool]) -> bool {
        let mut mask = 0u128;
        for (i, &b) in bits.iter().enumerate() {
            if b {
                mask |= 1u128 << i;
            }
        }
        self.eval_mask(mask)
    }

    pub fn eval_mask(&self, mask: u128) -> bool {
        let mut acc = false;
        for &m in &self.0 {
            if (m & !mask) == 0 {
                acc = !acc;
            }
        }
        acc
    }
}

/// GF(2^n) element whose polynomial-basis coordinates are Boolean ANF polynomials.
#[derive(Clone, Debug)]
pub struct Fe(pub Vec<Anf>);

pub struct Ctx {
    pub f: Gf,
    pub nvars: usize,
}

impl Ctx {
    pub fn new(f: Gf) -> Self {
        Self { f, nvars: 0 }
    }

    pub fn constant(&self, c: u64) -> Fe {
        Fe((0..self.f.n)
            .map(|i| if (c >> i) & 1 == 1 { Anf::one() } else { Anf::zero() })
            .collect())
    }

    pub fn in_span(&mut self, basis: &[u64]) -> Fe {
        let mut x = self.constant(0);
        for &v in basis {
            let b = Anf::var(self.nvars);
            self.nvars += 1;
            for i in 0..self.f.n as usize {
                if (v >> i) & 1 == 1 {
                    x.0[i].add_assign(&b);
                }
            }
        }
        x
    }

    pub fn free(&mut self) -> Fe {
        let basis: Vec<u64> = (0..self.f.n).map(|i| 1u64 << i).collect();
        self.in_span(&basis)
    }

    pub fn add(&self, a: &Fe, b: &Fe) -> Fe {
        let mut r = a.clone();
        for i in 0..r.0.len() {
            r.0[i].add_assign(&b.0[i]);
        }
        r
    }

    pub fn mul(&self, a: &Fe, b: &Fe) -> Fe {
        let n = self.f.n as usize;
        let mut t: Vec<Anf> = vec![Anf::zero(); 2 * n - 1];
        for i in 0..n {
            if a.0[i].is_zero() {
                continue;
            }
            for j in 0..n {
                if !b.0[j].is_zero() {
                    let p = a.0[i].mul(&b.0[j]);
                    t[i + j].add_assign(&p);
                }
            }
        }
        for k in (n..2 * n - 1).rev() {
            let hi = std::mem::take(&mut t[k]);
            if hi.is_zero() {
                continue;
            }
            for &e in self.f.low {
                t[k - n + e as usize].add_assign(&hi);
            }
        }
        t.truncate(n);
        Fe(t)
    }

    pub fn sq(&self, a: &Fe) -> Fe {
        let mut r = self.constant(0);
        for i in 0..self.f.n as usize {
            let img = self.f.sq(1u64 << i);
            for k in 0..self.f.n as usize {
                if (img >> k) & 1 == 1 {
                    r.0[k].add_assign(&a.0[i]);
                }
            }
        }
        r
    }

    pub fn trace(&self, a: &Fe) -> Anf {
        let mut r = Anf::zero();
        for i in 0..self.f.n as usize {
            if self.f.trace(1u64 << i) == 1 {
                r.add_assign(&a.0[i]);
            }
        }
        r
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Arm {
    Arm1ChainedS3Cubic,
    Arm2GenericQuadW,
    Arm3GeometricMuE2,
    Arm4ChainedS3PlusTrace,
}

impl Arm {
    pub const ALL: [Arm; 4] = [
        Arm::Arm1ChainedS3Cubic,
        Arm::Arm2GenericQuadW,
        Arm::Arm3GeometricMuE2,
        Arm::Arm4ChainedS3PlusTrace,
    ];

    pub fn name(self) -> &'static str {
        match self {
            Arm::Arm1ChainedS3Cubic => "arm1_chained_s3_cubic",
            Arm::Arm2GenericQuadW => "arm2_generic_quad_w",
            Arm::Arm3GeometricMuE2 => "arm3_geometric_mu_e2",
            Arm::Arm4ChainedS3PlusTrace => "arm4_chained_s3_plus_trace",
        }
    }
}

#[derive(Clone, Debug)]
pub struct Plant {
    pub basis: Vec<u64>,
    pub fb_bits: Vec<Vec<bool>>,
    pub pts: Vec<Pt>,
    pub sums: Vec<Pt>,
}

pub fn random_basis(f: &Gf, l: usize, rng: &mut Rng) -> Vec<u64> {
    for _ in 0..4096 {
        let b: Vec<u64> = (0..l).map(|_| rng.nonzero(f)).collect();
        if rank_f2(&b) == l {
            return b;
        }
    }
    panic!("failed to draw full-rank basis of dim {l} over GF(2^{})", f.n);
}

fn rank_f2(v: &[u64]) -> usize {
    let mut rows = v.to_vec();
    let mut r = 0usize;
    for bit in (0..64).rev() {
        if let Some(p) = (r..rows.len()).find(|&i| (rows[i] >> bit) & 1 == 1) {
            rows.swap(r, p);
            for i in 0..rows.len() {
                if i != r && (rows[i] >> bit) & 1 == 1 {
                    rows[i] ^= rows[r];
                }
            }
            r += 1;
        }
    }
    r
}

fn x_of(p: Pt) -> Option<u64> {
    match p {
        Pt::A(x, _) => Some(x),
        Pt::Inf => None,
    }
}

pub fn plant(c: &Curve, l: usize, m: usize, rng: &mut Rng) -> Plant {
    for _ in 0..512 {
        let basis = random_basis(&c.f, l, rng);
        if let Some(p) = try_plant(c, &basis, m, rng) {
            return p;
        }
    }
    panic!("failed to plant m={m}, l={l} decomposition over GF(2^{})", c.f.n);
}

fn try_plant(c: &Curve, basis: &[u64], m: usize, rng: &mut Rng) -> Option<Plant> {
    'retry: for _ in 0..4096 {
        let mut bits = Vec::with_capacity(m);
        let mut pts = Vec::with_capacity(m);
        let mut draws = 0usize;
        while pts.len() < m {
            draws += 1;
            if draws > 4096 {
                return None;
            }
            let b: Vec<bool> = (0..basis.len()).map(|_| rng.next_u64() & 1 == 1).collect();
            let x = basis
                .iter()
                .zip(&b)
                .filter(|(_, &on)| on)
                .fold(0u64, |acc, (&v, _)| acc ^ v);
            if let Some(p) = c.lift(x) {
                pts.push(if rng.next_u64() & 1 == 1 { c.neg(p) } else { p });
                bits.push(b);
            }
        }
        let mut sums = Vec::with_capacity(m - 1);
        let mut acc = pts[0];
        for &p in &pts[1..] {
            let (xa, xb) = (x_of(acc), x_of(p));
            if xa.is_none() || xa == xb {
                continue 'retry;
            }
            acc = c.add(acc, p);
            if x_of(acc).is_none() {
                continue 'retry;
            }
            sums.push(acc);
        }
        return Some(Plant {
            basis: basis.to_vec(),
            fb_bits: bits,
            pts,
            sums,
        });
    }
    None
}

#[derive(Clone, Debug)]
pub struct BuiltSystem {
    pub arm: Arm,
    pub n: u32,
    pub m: usize,
    pub l: usize,
    pub basis: Vec<u64>,
    pub xr: u64,
    pub nvars: usize,
    pub polys: Vec<Anf>,
    pub planted: Option<Vec<bool>>,
}

#[derive(Clone, Debug)]
pub struct SystemStats {
    pub nvars: usize,
    pub neqs: usize,
    pub max_degree: u32,
    pub terms: usize,
    pub distinct_monomials: usize,
    pub terms_by_degree: BTreeMap<u32, usize>,
}

fn push_bits(out: &mut Vec<bool>, f: &Gf, v: u64) {
    for i in 0..f.n {
        out.push((v >> i) & 1 == 1);
    }
}

pub fn build_planted(c: &Curve, arm: Arm, p: &Plant) -> BuiltSystem {
    let xr = x_of(*p.sums.last().expect("non-empty sums")).expect("affine target");
    build_inner(c, arm, &p.basis, p.pts.len(), xr, Some(p))
}

pub fn build_target(c: &Curve, arm: Arm, basis: &[u64], m: usize, xr: u64) -> BuiltSystem {
    build_inner(c, arm, basis, m, xr, None)
}

fn build_inner(
    c: &Curve,
    arm: Arm,
    basis: &[u64],
    m: usize,
    xr: u64,
    plant_opt: Option<&Plant>,
) -> BuiltSystem {
    let f = &c.f;
    let mut cx = Ctx::new(*f);
    let mut planted = Vec::new();
    let mut xs = Vec::with_capacity(m);
    for i in 0..m {
        xs.push(cx.in_span(basis));
        if let Some(p) = plant_opt {
            planted.extend_from_slice(&p.fb_bits[i]);
        }
    }
    let bconst = cx.constant(c.b);
    let aconst = cx.constant(c.a);
    let mut eqs: Vec<Fe> = Vec::new();
    let mut bool_eqs: Vec<Anf> = Vec::new();

    let mut cur = xs[0].clone();
    let mut cur_pt = plant_opt.map(|p| p.pts[0]);

    for (k, x_k) in xs.iter().enumerate().take(m).skip(1) {
        let last = k == m - 1;
        let sum_pt = plant_opt.map(|p| p.sums[k - 1]);
        let xc = if last {
            cx.constant(xr)
        } else {
            let u = cx.free();
            if let Some(s) = sum_pt {
                push_bits(&mut planted, f, x_of(s).expect("affine partial sum"));
            }
            u
        };
        let xa = cur.clone();
        let xb = x_k.clone();
        let vals = plant_opt.map(|p| {
            let pa = cur_pt.expect("cur_pt");
            let pb = p.pts[k];
            (
                x_of(pa).expect("xa"),
                x_of(pb).expect("xb"),
                x_of(sum_pt.expect("sum_pt")).expect("xc"),
            )
        });
        let s3 = |cx: &Ctx| -> Fe {
            let ab = cx.mul(&xa, &xb);
            let sq = cx.add(
                &cx.add(&cx.sq(&ab), &cx.mul(&cx.sq(&xa), &cx.sq(&xc))),
                &cx.mul(&cx.sq(&xb), &cx.sq(&xc)),
            );
            cx.add(&cx.add(&sq, &cx.mul(&ab, &xc)), &bconst)
        };
        match arm {
            Arm::Arm1ChainedS3Cubic => {
                eqs.push(s3(&cx));
            }
            Arm::Arm4ChainedS3PlusTrace => {
                eqs.push(s3(&cx));
                let z = cx.add(&cx.add(&xa, &xb), &cx.add(&xc, &aconst));
                bool_eqs.push(cx.trace(&z));
            }
            Arm::Arm2GenericQuadW => {
                if !last {
                    let w = cx.free();
                    if let Some((xav, xbv, _)) = vals {
                        push_bits(&mut planted, f, f.mul(xav, xbv));
                    }
                    let lifted = cx.mul(&xa, &xb);
                    let sq_sum = cx.add(
                        &cx.add(&cx.sq(&w), &cx.mul(&cx.sq(&xa), &cx.sq(&xc))),
                        &cx.mul(&cx.sq(&xb), &cx.sq(&xc)),
                    );
                    eqs.push(cx.add(&w, &lifted));
                    eqs.push(cx.add(&cx.add(&sq_sum, &cx.mul(&w, &xc)), &bconst));
                } else {
                    eqs.push(s3(&cx));
                }
            }
            Arm::Arm3GeometricMuE2 => {
                if !last {
                    let mu = cx.free();
                    if let Some((xav, xbv, xcv)) = vals {
                        let e2 = f.mul(xav, xbv) ^ f.mul(xav, xcv) ^ f.mul(xbv, xcv);
                        push_bits(&mut planted, f, e2);
                    }
                    let apb = cx.add(&xa, &xb);
                    // mu + x_a x_b + (x_a + x_b) x_U = 0
                    eqs.push(cx.add(&cx.add(&cx.mul(&xa, &xb), &cx.mul(&xc, &apb)), &mu));
                    // mu^2 + mu x_U + (x_a + x_b) x_U^2 + b = 0
                    eqs.push(cx.add(
                        &cx.add(&cx.mul(&mu, &xc), &cx.mul(&cx.sq(&xc), &apb)),
                        &cx.add(&cx.sq(&mu), &bconst),
                    ));
                } else {
                    eqs.push(s3(&cx));
                }
            }
        }
        cur = xc;
        cur_pt = sum_pt;
    }

    let polys: Vec<Anf> = eqs
        .into_iter()
        .flat_map(|e| e.0.into_iter())
        .chain(bool_eqs)
        .filter(|p| !p.is_zero())
        .collect();

    BuiltSystem {
        arm,
        n: f.n,
        m,
        l: basis.len(),
        basis: basis.to_vec(),
        xr,
        nvars: cx.nvars,
        polys,
        planted: plant_opt.map(|_| planted),
    }
}

impl BuiltSystem {
    pub fn stats(&self) -> SystemStats {
        let mut all = BTreeSet::new();
        let mut terms = 0usize;
        let mut max_degree = 0u32;
        let mut terms_by_degree: BTreeMap<u32, usize> = BTreeMap::new();
        for p in &self.polys {
            terms += p.0.len();
            max_degree = max_degree.max(p.degree());
            for &m in &p.0 {
                *terms_by_degree.entry(mono_deg(m)).or_default() += 1;
                all.insert(m);
            }
        }
        SystemStats {
            nvars: self.nvars,
            neqs: self.polys.len(),
            max_degree,
            terms,
            distinct_monomials: all.len(),
            terms_by_degree,
        }
    }

    pub fn eval_holds(&self, bits: &[bool]) -> bool {
        self.polys.iter().all(|p| !p.eval(bits))
    }

    pub fn planted_holds(&self) -> bool {
        match &self.planted {
            Some(bits) => self.eval_holds(bits),
            None => false,
        }
    }

    /// Extract outer factor-base abscissa tuple (x_1, ..., x_m) from a full Boolean assignment.
    pub fn outer_abscissas(&self, bits: &[bool]) -> Vec<u64> {
        let mut out = Vec::with_capacity(self.m);
        for slot in 0..self.m {
            let mut x = 0u64;
            for j in 0..self.l {
                if bits[slot * self.l + j] {
                    x ^= self.basis[j];
                }
            }
            out.push(x);
        }
        out
    }

    /// Count how many single-bit flips of the planted assignment violate at least one equation.
    pub fn single_bit_flip_detection(&self, max_flips: usize) -> (usize, usize) {
        let bits = self.planted.as_ref().expect("planted assignment required");
        let flips = self.nvars.min(max_flips);
        let mut detected = 0usize;
        let mut trial = bits.clone();
        for v in 0..flips {
            trial[v] = !trial[v];
            if !self.eval_holds(&trial) {
                detected += 1;
            }
            trial[v] = bits[v];
        }
        (detected, flips)
    }
}

/// All factor-base points on E_{a,b} with abscissa in span(basis), including 2-torsion T = (0, sqrt(b)).
pub fn factor_base_points(c: &Curve, basis: &[u64]) -> Vec<Pt> {
    let f = &c.f;
    let mut pts = vec![Pt::A(0, f.pow(c.b, 1u128 << (f.n - 1)))];
    for mask in 1u64..(1u64 << basis.len()) {
        let mut x = 0u64;
        for (i, &bv) in basis.iter().enumerate() {
            if (mask >> i) & 1 == 1 {
                x ^= bv;
            }
        }
        if let Some(p) = c.lift(x) {
            pts.push(p);
            pts.push(c.neg(p));
        }
    }
    pts
}

/// Exhaustive check: is target point R a sum of m factor-base points (repetition allowed)?
pub fn decomposable(c: &Curve, basis: &[u64], m: usize, r: Pt) -> bool {
    let fb = factor_base_points(c, basis);
    let mut level: HashSet<Pt> = HashSet::from([Pt::Inf]);
    for _ in 0..m {
        let mut next = HashSet::with_capacity(level.len() * 4);
        for &s in &level {
            for &p in &fb {
                next.insert(c.add(s, p));
            }
        }
        level = next;
    }
    level.contains(&r)
}

/// Verify that an outer abscissa tuple (x_1, ..., x_m) lifts to an actual signed decomposition
/// sum_{i=1}^m s_i P_i = +-R on E_{a,b} (abscissa of sum equals xr).
pub fn verify_outer_tuple_lifts(c: &Curve, xs: &[u64], xr: u64) -> bool {
    let mut choices: Vec<Vec<Pt>> = Vec::with_capacity(xs.len());
    for &x in xs {
        if x == 0 {
            let t = Pt::A(0, c.f.pow(c.b, 1u128 << (c.f.n - 1)));
            choices.push(vec![t]);
        } else if let Some(p) = c.lift(x) {
            choices.push(vec![p, c.neg(p)]);
        } else {
            return false;
        }
    }
    let mut sums = vec![Pt::Inf];
    for ch in &choices {
        let mut next = Vec::with_capacity(sums.len() * ch.len());
        for &s in &sums {
            for &p in ch {
                next.push(c.add(s, p));
            }
        }
        sums = next;
    }
    sums.iter().any(|s| matches!(s, Pt::A(x, _) if *x == xr))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gf2n::field;

    #[test]
    fn four_arms_satisfy_planted_and_arm2_arm3_share_exact_support() {
        let f = field(13);
        let c = Curve { f, a: 0, b: 1 };
        let mut rng = Rng(0xABCD);
        let p = plant(&c, 4, 3, &mut rng);
        let b1 = build_planted(&c, Arm::Arm1ChainedS3Cubic, &p);
        let b2 = build_planted(&c, Arm::Arm2GenericQuadW, &p);
        let b3 = build_planted(&c, Arm::Arm3GeometricMuE2, &p);
        let b4 = build_planted(&c, Arm::Arm4ChainedS3PlusTrace, &p);
        for b in [&b1, &b2, &b3, &b4] {
            assert!(b.planted_holds(), "{} failed planted check", b.arm.name());
        }
        let s2 = b2.stats();
        let s3 = b3.stats();
        assert_eq!(s2.nvars, s3.nvars);
        assert_eq!(s2.neqs, s3.neqs);
        assert_eq!(s2.max_degree, 2);
        assert_eq!(s3.max_degree, 2);
        assert_eq!(s2.distinct_monomials, s3.distinct_monomials);
        assert!(s3.terms > s2.terms);
        let outer = b1.outer_abscissas(b1.planted.as_ref().unwrap());
        assert!(verify_outer_tuple_lifts(&c, &outer, b1.xr));
    }
}
