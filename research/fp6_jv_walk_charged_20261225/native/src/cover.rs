//! Genus-3 hyperelliptic GHS cover H / F_{p^2}, Cantor Jacobian arithmetic,
//! conorm-norm transfer Phi: E(F_{p^6}) -> Jac_H(F_{p^2}), counted F_p[x] ring,
//! and Joux-Vitse L(m*inf) sieve across arms P (plain), H (Horner), and U (table).

use std::collections::HashMap;

use crate::curve::{EllE, PtE6};
use crate::field::{
    fp_add, fp_mul, fp_sub, inv_mod, padd, pdivrem, peval, pmod, pmonic, pmul, pscale, psub,
    pxgcd, Counters, Fld, Fq, Fq3, OpCount, Poly, E2, E6, FP_INV_ADDS, FP_INV_MULS,
};
use crate::rng::SplitMix64;

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Div<E> {
    pub u: Poly<E>,
    pub v: Poly<E>,
}

pub struct Hyp<'a, F: Fld> {
    pub f: &'a F,
    pub h: Poly<F::E>,
    pub g: usize,
}

impl<'a, F: Fld> Hyp<'a, F> {
    pub fn identity(&self) -> Div<F::E> {
        Div {
            u: vec![self.f.one()],
            v: Vec::new(),
        }
    }

    pub fn is_identity(&self, d: &Div<F::E>) -> bool {
        d.u.len() == 1
    }

    #[allow(dead_code)]
    pub fn neg(&self, d: &Div<F::E>) -> Div<F::E> {
        Div {
            u: d.u.clone(),
            v: d.v.iter().map(|c| self.f.neg(c)).collect(),
        }
    }

    pub fn is_valid(&self, d: &Div<F::E>) -> bool {
        let f = self.f;
        if d.u.last() != Some(&f.one()) {
            return false;
        }
        let r = pmod(f, &psub(f, &self.h, &pmul(f, &d.v, &d.v)), &d.u);
        r.is_empty() && d.v.len() < d.u.len().max(1)
    }

    pub fn compose(&self, a: &Div<F::E>, b: &Div<F::E>) -> Div<F::E> {
        let f = self.f;
        let (d1, e1, e2) = pxgcd(f, &a.u, &b.u);
        let vs = padd(f, &a.v, &b.v);
        let (d, c1, c2) = pxgcd(f, &d1, &vs);
        let s1 = pmul(f, &c1, &e1);
        let s2 = pmul(f, &c1, &e2);
        let s3 = c2;
        let d2 = pmul(f, &d, &d);
        let (u, r) = pdivrem(f, &pmul(f, &a.u, &b.u), &d2);
        debug_assert!(r.is_empty());
        let t1 = pmul(f, &pmul(f, &s1, &a.u), &b.v);
        let t2 = pmul(f, &pmul(f, &s2, &b.u), &a.v);
        let t3 = pmul(f, &s3, &padd(f, &pmul(f, &a.v, &b.v), &self.h));
        let num = padd(f, &padd(f, &t1, &t2), &t3);
        let (vq, vr) = pdivrem(f, &num, &d);
        debug_assert!(vr.is_empty());
        let u = pmonic(f, &u);
        let v = pmod(f, &vq, &u);
        Div { u, v }
    }

    pub fn reduce(&self, mut d: Div<F::E>) -> Div<F::E> {
        let f = self.f;
        while d.u.len() as isize - 1 > self.g as isize {
            let num = psub(f, &self.h, &pmul(f, &d.v, &d.v));
            let (u2, r) = pdivrem(f, &num, &d.u);
            debug_assert!(r.is_empty());
            let u2 = pmonic(f, &u2);
            let nv: Poly<F::E> = d.v.iter().map(|c| f.neg(c)).collect();
            let v2 = pmod(f, &nv, &u2);
            d = Div { u: u2, v: v2 };
        }
        d.v = pmod(f, &d.v, &d.u);
        d
    }

    pub fn add(&self, a: &Div<F::E>, b: &Div<F::E>) -> Div<F::E> {
        if self.is_identity(a) {
            return b.clone();
        }
        if self.is_identity(b) {
            return a.clone();
        }
        self.reduce(self.compose(a, b))
    }

    pub fn mul_u64(&self, a: &Div<F::E>, mut k: u64) -> Div<F::E> {
        let mut acc = self.identity();
        let mut base = a.clone();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(&base, &base);
            }
        }
        acc
    }

    pub fn point_div(&self, x: F::E, y: F::E) -> Div<F::E> {
        Div {
            u: vec![self.f.neg(&x), self.f.one()],
            v: if self.f.is_zero(&y) { Vec::new() } else { vec![y] },
        }
    }
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
pub struct Cover {
    pub alpha: E6,
    pub sal: E6,
    pub s2al: E6,
    pub nx: Poly<E2>,
    pub fx: Poly<E2>,
    pub hx: Poly<E2>,
    pub d: [E6; 3],
}

impl Cover {
    pub fn new(f: &Fq3, alpha: E6) -> Option<Self> {
        if alpha.in_fq() {
            return None;
        }
        let sal = f.sigma(&alpha);
        let s2al = f.sigma(&sal);
        let lin = |r: &E6| -> Poly<E6> { vec![f.neg(r), E6::ONE] };
        let n6 = pmul(f, &pmul(f, &lin(&alpha), &lin(&sal)), &lin(&s2al));
        let d0 = f.mul(&f.sub(&alpha, &s2al), &f.sub(&sal, &s2al));
        let d1 = f.sigma(&d0);
        let d2 = f.sigma(&d1);
        let trace = f.add(&f.add(&alpha, &sal), &s2al);
        let xt: Poly<E6> = vec![trace, E6::ONE];
        let mut fx6 = pmul(f, &n6, &xt);
        let terms = [
            (&d0, pmul(f, &lin(&alpha), &lin(&sal))),
            (&d1, pmul(f, &lin(&sal), &lin(&s2al))),
            (&d2, pmul(f, &lin(&alpha), &lin(&s2al))),
        ];
        for (di, poly) in terms {
            fx6 = padd(f, &fx6, &pscale(f, &poly, di));
        }
        let to_fq = |p: &Poly<E6>| -> Option<Poly<E2>> {
            p.iter().map(|c| c.in_fq().then_some(c.0[0])).collect()
        };
        let nx = to_fq(&n6)?;
        let fx = to_fq(&fx6)?;
        let hx = pmul(&f.f, &fx, &nx);
        Some(Self {
            alpha,
            sal,
            s2al,
            nx,
            fx,
            hx,
            d: [d0, d1, d2],
        })
    }

    pub fn embed(&self, f: &Fq3, p: &[E2]) -> Poly<E6> {
        p.iter().map(|c| f.from_fq(*c)).collect()
    }

    pub fn pullback(&self, f: &Fq3, pt: &PtE6) -> Option<Div<E6>> {
        let n6 = self.embed(f, &self.nx);
        let f6 = self.embed(f, &self.fx);
        let four = f.from_fp(4);
        let eight = f.from_fp(8);
        let g = psub(f, &f6, &pscale(f, &n6, &f.mul(&four, &pt.x)));
        let lin = |r: &E6| -> Poly<E6> { vec![f.neg(r), E6::ONE] };
        let a1 = psub(
            f,
            &pmul(f, &lin(&self.alpha), &lin(&self.alpha)),
            &[self.d[1]],
        );
        let a2 = psub(f, &pmul(f, &lin(&self.sal), &lin(&self.sal)), &[self.d[2]]);
        let a12 = pmod(f, &pmul(f, &a1, &a2), &g);
        let (gc, s, _) = pxgcd(f, &a12, &g);
        if gc.len() != 1 {
            return None;
        }
        let num = pscale(f, &pmul(f, &n6, &n6), &f.mul(&eight, &pt.y));
        let v = pmod(f, &pmul(f, &num, &s), &g);
        Some(Div { u: g, v })
    }

    pub fn sigma_div(&self, f: &Fq3, d: &Div<E6>) -> Div<E6> {
        Div {
            u: d.u.iter().map(|c| f.sigma(c)).collect(),
            v: d.v.iter().map(|c| f.sigma(c)).collect(),
        }
    }

    /// Conorm-norm homomorphism Phi: E(F_{p^6}) -> Jac_H(F_{p^2}).
    pub fn transfer(&self, f: &Fq3, pt: &PtE6) -> Option<Div<E2>> {
        let h6 = self.embed(f, &self.hx);
        let jac3 = Hyp { f, h: h6, g: 3 };
        let jacq = Hyp {
            f: &f.f,
            h: self.hx.clone(),
            g: 3,
        };
        if pt.inf {
            return Some(jacq.identity());
        }
        let d0 = self.pullback(f, pt)?;
        let d1 = self.sigma_div(f, &d0);
        let d2 = self.sigma_div(f, &d1);
        let s = jac3.reduce(jac3.compose(&jac3.compose(&d0, &d1), &d2));
        let to_fq = |p: &Poly<E6>| -> Option<Poly<E2>> {
            p.iter().map(|c| c.in_fq().then_some(c.0[0])).collect()
        };
        let sq = Div {
            u: to_fq(&s.u)?,
            v: to_fq(&s.v)?,
        };
        let w = Div {
            u: self.nx.clone(),
            v: Vec::new(),
        };
        Some(jacq.add(&sq, &w))
    }

    /// Verify Phi(P1 + P2) == Phi(P1) + Phi(P2) on `checks` random pairs.
    pub fn verify_homomorphism(
        &self,
        f: &Fq3,
        ec: &EllE,
        gen_p: PtE6,
        l: u64,
        checks: usize,
        rng: &mut SplitMix64,
    ) -> (usize, usize) {
        let jac = Hyp {
            f: &f.f,
            h: self.hx.clone(),
            g: 3,
        };
        let mut passed = 0usize;
        let mut tried = 0usize;
        while tried < checks {
            let a = rng.gen_range_u64(l - 1) + 1;
            let b = rng.gen_range_u64(l - 1) + 1;
            let p1 = ec.mul_u64(&gen_p, a);
            let p2 = ec.mul_u64(&gen_p, b);
            let p12 = ec.add(&p1, &p2);
            if let (Some(d1), Some(d2), Some(d12)) = (
                self.transfer(f, &p1),
                self.transfer(f, &p2),
                self.transfer(f, &p12),
            ) {
                tried += 1;
                if jac.add(&d1, &d2) == d12 && jac.is_valid(&d12) {
                    passed += 1;
                }
            }
        }
        (passed, tried)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct BaseEl {
    pub x: u64,
    pub y: E2,
}

#[allow(dead_code)]
pub struct FactorBase {
    pub p: u64,
    pub elems: Vec<BaseEl>,
    pub x_to_idx: Vec<Option<usize>>,
}

impl FactorBase {
    pub fn build(fq: &Fq, h: &[E2], rng: &mut SplitMix64) -> Self {
        let p = fq.p;
        let mut elems = Vec::new();
        let mut x_to_idx = vec![None; p as usize];
        for x in 0..p {
            let hx = peval(fq, h, &fq.from_fp(x));
            if let Some(mut y) = fq.sqrt(&hx, rng) {
                if y == E2::ZERO {
                    continue; // ramified 2-torsion point, skip for clean sign symmetry
                }
                let ny = fq.neg(&y);
                if ny < y {
                    y = ny;
                }
                x_to_idx[x as usize] = Some(elems.len());
                elems.push(BaseEl { x, y });
            }
        }
        Self { p, elems, x_to_idx }
    }

    pub fn len(&self) -> usize {
        self.elems.len()
    }
}

// ── Counted F_p[x] ring ──────────────────────────────────────────────────

pub type FpPoly = Vec<u64>;

fn fp_trim(mut v: FpPoly) -> FpPoly {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

pub fn fdeg(a: &[u64]) -> isize {
    a.len() as isize - 1
}

pub struct FpRing<'a> {
    pub p: u64,
    pub barrett_m: u64,
    pub cnt: &'a Counters,
}

impl<'a> FpRing<'a> {
    pub fn new(p: u64, cnt: &'a Counters) -> Self {
        Self {
            p,
            barrett_m: (1u64 << 32) / p,
            cnt,
        }
    }

    #[inline(always)]
    pub fn bmul(&self, a: u64, b: u64) -> u64 {
        let x = a * b;
        let q = (x * self.barrett_m) >> 32;
        let r = x - q * self.p;
        if r >= self.p { r - self.p } else { r }
    }

    pub fn inv(&self, a: u64) -> u64 {
        self.cnt.mul(FP_INV_MULS);
        self.cnt.add(FP_INV_ADDS);
        inv_mod(a, self.p)
    }

    pub fn add(&self, a: &[u64], b: &[u64]) -> FpPoly {
        let n = a.len().max(b.len());
        self.cnt.add(n as u64);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(fp_add(
                a.get(i).copied().unwrap_or(0),
                b.get(i).copied().unwrap_or(0),
                self.p,
            ));
        }
        fp_trim(out)
    }

    pub fn sub(&self, a: &[u64], b: &[u64]) -> FpPoly {
        let n = a.len().max(b.len());
        self.cnt.add(n as u64);
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            out.push(fp_sub(
                a.get(i).copied().unwrap_or(0),
                b.get(i).copied().unwrap_or(0),
                self.p,
            ));
        }
        fp_trim(out)
    }

    pub fn scale(&self, a: &[u64], k: u64) -> FpPoly {
        if k == 0 || a.is_empty() {
            return Vec::new();
        }
        self.cnt.mul(a.len() as u64);
        fp_trim(a.iter().map(|&c| self.bmul(c, k)).collect())
    }

    pub fn monic(&self, a: &[u64]) -> FpPoly {
        match a.last().copied() {
            None => Vec::new(),
            Some(1) => a.to_vec(),
            Some(lc) => {
                let li = self.inv(lc);
                self.scale(a, li)
            }
        }
    }

    pub fn mul(&self, a: &[u64], b: &[u64]) -> FpPoly {
        if a.is_empty() || b.is_empty() {
            return Vec::new();
        }
        let mut out = vec![0u64; a.len() + b.len() - 1];
        let mut ops = 0u64;
        for (i, &x) in a.iter().enumerate() {
            if x == 0 {
                continue;
            }
            for (j, &y) in b.iter().enumerate() {
                if y == 0 {
                    continue;
                }
                ops += 1;
                out[i + j] = fp_add(out[i + j], self.bmul(x, y), self.p);
            }
        }
        self.cnt.mul(ops);
        self.cnt.add(ops);
        fp_trim(out)
    }

    pub fn divrem(&self, a: &[u64], b: &[u64]) -> (FpPoly, FpPoly) {
        let mut r = a.to_vec();
        while r.last() == Some(&0) {
            r.pop();
        }
        let db = b.len() - 1;
        if r.len() <= db {
            return (Vec::new(), r);
        }
        let li = self.inv(*b.last().unwrap());
        let mut q = vec![0u64; r.len() - db];
        let mut mops = 0u64;
        let mut aops = 0u64;
        while r.len() > db {
            let shift = r.len() - b.len();
            mops += 1;
            let coef = self.bmul(*r.last().unwrap(), li);
            q[shift] = coef;
            for (i, &c) in b.iter().enumerate() {
                if c != 0 {
                    mops += 1;
                    aops += 1;
                    r[shift + i] = fp_sub(r[shift + i], self.bmul(coef, c), self.p);
                }
            }
            while r.last() == Some(&0) {
                r.pop();
            }
        }
        self.cnt.mul(mops);
        self.cnt.add(aops);
        (fp_trim(q), r)
    }

    pub fn rem(&self, a: &[u64], b: &[u64]) -> FpPoly {
        self.divrem(a, b).1
    }

    pub fn exact_div(&self, a: &[u64], b: &[u64]) -> FpPoly {
        let (q, r) = self.divrem(a, b);
        debug_assert!(r.is_empty());
        q
    }

    pub fn gcd(&self, a: &[u64], b: &[u64]) -> FpPoly {
        let mut x = a.to_vec();
        let mut y = b.to_vec();
        while x.last() == Some(&0) {
            x.pop();
        }
        while y.last() == Some(&0) {
            y.pop();
        }
        while !y.is_empty() {
            let r = self.rem(&x, &y);
            x = y;
            y = r;
        }
        self.monic(&x)
    }

    pub fn deriv(&self, a: &[u64]) -> FpPoly {
        if a.len() < 2 {
            return Vec::new();
        }
        self.cnt.mul((a.len() - 1) as u64);
        fp_trim(
            a.iter()
                .enumerate()
                .skip(1)
                .map(|(i, &c)| fp_mul(c, (i as u64) % self.p, self.p))
                .collect(),
        )
    }

    pub fn eval(&self, a: &[u64], x: u64) -> u64 {
        if a.is_empty() {
            return 0;
        }
        let d = (a.len() - 1) as u64;
        self.cnt.mul(d);
        self.cnt.add(d);
        let mut acc = 0u64;
        for &c in a.iter().rev() {
            acc = fp_add(self.bmul(acc, x), c, self.p);
        }
        acc
    }

    pub fn powmod(&self, a: &[u64], mut e: u128, m: &[u64]) -> FpPoly {
        let mut base = self.rem(a, m);
        let mut acc = vec![1u64];
        while e > 0 {
            if e & 1 == 1 {
                acc = self.rem(&self.mul(&acc, &base), m);
            }
            e >>= 1;
            if e > 0 {
                base = self.rem(&self.mul(&base, &base), m);
            }
        }
        acc
    }

    pub fn squarefree(&self, a: &[u64]) -> Vec<(FpPoly, usize)> {
        let a = self.monic(a);
        let mut out = Vec::new();
        if fdeg(&a) <= 0 {
            return out;
        }
        let da = self.deriv(&a);
        let a1 = self.gcd(&a, &da);
        let mut b = self.exact_div(&a, &a1);
        let c = self.exact_div(&da, &a1);
        let mut d = self.sub(&c, &self.deriv(&b));
        let mut i = 1usize;
        while fdeg(&b) > 0 {
            let g = self.gcd(&b, &d);
            if fdeg(&g) > 0 {
                out.push((g.clone(), i));
            }
            b = self.exact_div(&b, &g);
            let cc = self.exact_div(&d, &g);
            d = self.sub(&cc, &self.deriv(&b));
            i += 1;
        }
        out
    }

    /// Arm P: roots in F_p by gcd(a, x^p - x) + Cantor-Zassenhaus.
    pub fn roots_cz(&self, a: &[u64], rng: &mut SplitMix64) -> Vec<u64> {
        let a = self.monic(a);
        if fdeg(&a) <= 0 {
            return Vec::new();
        }
        let x = vec![0u64, 1];
        let xp = self.powmod(&x, self.p as u128, &a);
        let g = self.gcd(&a, &self.sub(&xp, &x));
        let mut out: Vec<u64> = self
            .edf(&g, 1, rng)
            .into_iter()
            .map(|lin| {
                self.cnt.add(1);
                if lin[0] == 0 { 0 } else { self.p - lin[0] }
            })
            .collect();
        out.sort_unstable();
        out
    }

    /// Arm H: roots in F_p by Horner scan over 0..p.
    pub fn roots_horner(&self, a: &[u64]) -> Vec<u64> {
        let mut out = Vec::new();
        if fdeg(a) <= 0 {
            return out;
        }
        for x in 0..self.p {
            if self.eval(a, x) == 0 {
                out.push(x);
            }
        }
        out
    }

    /// Arm U: roots in F_p by forward differences (deg(a) * p additions, 0 muls after setup).
    pub fn roots_table(&self, a: &[u64]) -> Vec<u64> {
        let d = a.len().saturating_sub(1);
        if d == 0 {
            return Vec::new();
        }
        let p = self.p;
        let mut v: Vec<u64> = (0..=(d as u64).min(p - 1))
            .map(|x| self.eval(a, x))
            .collect();
        let mut out = Vec::new();
        if (p as usize) <= d + 1 {
            for (x, &val) in v.iter().enumerate() {
                if val == 0 {
                    out.push(x as u64);
                }
            }
            return out;
        }
        // Build forward difference table at x = 0: diff[k] = Delta^k f(0)
        let mut diff = vec![0u64; d + 1];
        diff[0] = v[0];
        for (k, dslot) in diff.iter_mut().enumerate().take(d + 1).skip(1) {
            for j in 0..=(d - k) {
                self.cnt.add(1);
                v[j] = fp_sub(v[j + 1], v[j], p);
            }
            *dslot = v[0];
        }
        // Step x = 0..p-1 with d additions per x (hoisted exact counter update)
        self.cnt.native(p);
        self.cnt.add(p * (d as u64));
        for x in 0..p {
            if diff[0] == 0 {
                out.push(x);
            }
            for k in 0..d {
                diff[k] = fp_add(diff[k], diff[k + 1], p);
            }
        }
        out
    }

    pub fn ddf(&self, z: &[u64]) -> Vec<(FpPoly, usize)> {
        let mut z = self.monic(z);
        let mut out = Vec::new();
        if fdeg(&z) <= 0 {
            return out;
        }
        let x = vec![0u64, 1];
        let mut xp = x.clone();
        let mut d = 1usize;
        while fdeg(&z) >= 2 * d as isize {
            xp = self.powmod(&xp, self.p as u128, &z);
            let g = self.gcd(&z, &self.sub(&xp, &x));
            if fdeg(&g) > 0 {
                out.push((g.clone(), d));
                z = self.exact_div(&z, &g);
                xp = self.rem(&xp, &z);
            }
            d += 1;
        }
        if fdeg(&z) > 0 {
            out.push((z.clone(), fdeg(&z) as usize));
        }
        out
    }

    pub fn edf(&self, g: &[u64], d: usize, rng: &mut SplitMix64) -> Vec<FpPoly> {
        let g = self.monic(g);
        let n = fdeg(&g);
        if n <= 0 {
            return Vec::new();
        }
        let n = n as usize;
        if n == d {
            return vec![g];
        }
        let e = ((self.p as u128).pow(d as u32) - 1) / 2;
        for _ in 0..64 {
            let r = fp_trim((0..n).map(|_| rng.gen_range_u64(self.p)).collect());
            if fdeg(&r) < 1 {
                continue;
            }
            let w = self.sub(&self.powmod(&r, e, &g), &[1]);
            let h = self.gcd(&g, &w);
            if fdeg(&h) > 0 && (fdeg(&h) as usize) < n {
                let other = self.exact_div(&g, &h);
                let mut out = self.edf(&h, d, rng);
                out.extend(self.edf(&other, d, rng));
                return out;
            }
        }
        vec![g]
    }

    /// Fast Frobenius-matrix distinct-degree factorization starting at degree `from` (e.g. 2)
    /// and lazy equal-degree splitting only when needed to form a divisor of degree in `targets`.
    pub fn factor_for_targets(
        &self,
        a: &[u64],
        arm: SieveArm,
        targets: &[usize],
        rng: &mut SplitMix64,
    ) -> Vec<(FpPoly, usize)> {
        let am = self.monic(a);
        if fdeg(&am) <= 0 {
            return Vec::new();
        }
        // Fast single-gcd squarefree check (holds for > 99% of random polynomials)
        let da = self.deriv(&am);
        if fdeg(&self.gcd(&am, &da)) > 0 {
            return self.factor_with_arm(&am, arm, rng);
        }
        let mut out = Vec::new();
        let mut rest = am;
        let roots = match arm {
            SieveArm::Plain => self.roots_cz(&rest, rng),
            SieveArm::Horner => self.roots_horner(&rest),
            SieveArm::Table => self.roots_table(&rest),
        };
        for r in roots {
            self.cnt.add(1);
            let lin = vec![if r == 0 { 0 } else { self.p - r }, 1];
            rest = self.exact_div(&rest, &lin);
            out.push((lin, 1));
        }
        let dr = fdeg(&rest);
        if dr <= 0 {
            return out;
        }
        if dr <= 3 {
            out.push((rest, 1));
            return out;
        }
        let z0 = self.monic(&rest);
        let n = dr as usize;
        // Build x^p mod z0 ONCE and Frobenius matrix columns x^{i*p} mod z0!
        let x = vec![0u64, 1];
        let xp = self.powmod(&x, self.p as u128, &z0);
        let mut cols: Vec<FpPoly> = Vec::with_capacity(n);
        let mut cur_col = vec![1u64];
        for _ in 0..n {
            cols.push(cur_col.clone());
            cur_col = self.rem(&self.mul(&cur_col, &xp), &z0);
        }
        let apply_frob = |v: &[u64], cols: &[FpPoly], n: usize| -> FpPoly {
            let mut next = vec![0u64; n];
            let mut ops = 0u64;
            for (i, &c) in v.iter().enumerate() {
                if c == 0 {
                    continue;
                }
                for (j, &w) in cols[i].iter().enumerate() {
                    if w != 0 {
                        ops += 1;
                        next[j] = fp_add(next[j], self.bmul(c, w), self.p);
                    }
                }
            }
            self.cnt.mul(ops);
            self.cnt.add(ops);
            fp_trim(next)
        };
        let mut xpd = xp; // x^p mod z0
        let mut z = z0;
        let mut groups: Vec<(FpPoly, usize)> = Vec::new();
        for d in 2..=(n / 2) {
            xpd = apply_frob(&xpd, &cols, n); // x^{p^d} mod z0
            if fdeg(&z) < 2 * d as isize {
                break;
            }
            let g = self.gcd(&z, &self.sub(&self.rem(&xpd, &z), &x));
            if fdeg(&g) > 0 {
                groups.push((g.clone(), d));
                z = self.exact_div(&z, &g);
                if fdeg(&z) <= 0 {
                    break;
                }
            }
        }
        if fdeg(&z) > 0 {
            groups.push((z.clone(), fdeg(&z) as usize));
        }

        // Check reachability of any target degree; only split groups with >= 2 factors when needed!
        let kmax = targets.iter().copied().max().unwrap_or(0);
        let fixed: Vec<usize> = out.iter().map(|(f, _)| fdeg(f) as usize).collect();
        for (gi, (gd, d)) in groups.iter().enumerate() {
            let count = (fdeg(gd) as usize) / *d;
            let mut need = false;
            if count >= 2 {
                let mut reach = vec![false; kmax + 1];
                reach[0] = true;
                for &a_deg in &fixed {
                    for t in (a_deg..=kmax).rev() {
                        if reach[t - a_deg] {
                            reach[t] = true;
                        }
                    }
                }
                for (gj, (g2, d2)) in groups.iter().enumerate() {
                    if gj != gi {
                        for _ in 0..((fdeg(g2) as usize) / *d2) {
                            for t in (*d2..=kmax).rev() {
                                if reach[t - *d2] {
                                    reach[t] = true;
                                }
                            }
                        }
                    }
                }
                'chk: for j in 1..count {
                    for &k in targets {
                        if k >= j * (*d) && reach[k - j * (*d)] {
                            need = true;
                            break 'chk;
                        }
                    }
                }
            }
            if need {
                for irred in self.edf(gd, *d, rng) {
                    out.push((irred, 1));
                }
            } else {
                out.push((gd.clone(), 1));
            }
        }
        out
    }

    pub fn factor_with_arm(
        &self,
        a: &[u64],
        arm: SieveArm,
        rng: &mut SplitMix64,
    ) -> Vec<(FpPoly, usize)> {
        let mut out = Vec::new();
        for (mut sqf, mult) in self.squarefree(a) {
            if fdeg(&sqf) <= 0 {
                continue;
            }
            // Extract linear roots first using the arm's method!
            let roots = match arm {
                SieveArm::Plain => self.roots_cz(&sqf, rng),
                SieveArm::Horner => self.roots_horner(&sqf),
                SieveArm::Table => self.roots_table(&sqf),
            };
            for r in roots {
                self.cnt.add(1);
                let lin = vec![if r == 0 { 0 } else { self.p - r }, 1];
                sqf = self.exact_div(&sqf, &lin);
                out.push((lin, mult));
            }
            if fdeg(&sqf) <= 0 {
                continue;
            }
            if fdeg(&sqf) <= 3 {
                out.push((sqf, mult));
                continue;
            }
            for (gd, d) in self.ddf(&sqf) {
                for irred in self.edf(&gd, d, rng) {
                    out.push((irred, mult));
                }
            }
        }
        out
    }

    pub fn divisors_of_degree(&self, factors: &[(FpPoly, usize)], k: usize) -> Vec<FpPoly> {
        let mut out = Vec::new();
        fn rec(
            ring: &FpRing,
            factors: &[(FpPoly, usize)],
            i: usize,
            k: usize,
            acc: FpPoly,
            out: &mut Vec<FpPoly>,
        ) {
            if k == 0 {
                out.push(acc);
                return;
            }
            if i == factors.len() {
                return;
            }
            let (f, e) = &factors[i];
            let d = fdeg(f) as usize;
            let mut cur = acc;
            for j in 0..=*e {
                if j * d > k {
                    break;
                }
                rec(ring, factors, i + 1, k - j * d, cur.clone(), out);
                if j < *e {
                    cur = ring.mul(&cur, f);
                }
            }
        }
        rec(self, factors, 0, k, vec![1], &mut out);
        out
    }
}

// ── Joux-Vitse Sieve across Arms P, H, U ─────────────────────────────────

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SieveArm {
    Plain,
    Horner,
    Table,
}

impl SieveArm {
    pub fn name(self) -> &'static str {
        match self {
            SieveArm::Plain => "P",
            SieveArm::Horner => "H",
            SieveArm::Table => "U",
        }
    }
}

pub struct SieveSetup {
    pub p: u64,
    pub w: u64,
    pub m: usize,
    pub m1: usize,
    pub m2: usize,
    pub h: Vec<E2>,
    pub rho: Vec<u64>,
    pub lead_reps: Vec<E2>,
    pub setup_ops: OpCount,
}

pub fn build_sieve_setup(fq: &Fq, h: &[E2], base: &FactorBase, m: usize) -> SieveSetup {
    let p = fq.p;
    let start = fq.cnt.snapshot();
    let mut sqrt_tbl = vec![u64::MAX; p as usize];
    for x in 0..p {
        fq.cnt.mul(1);
        let sq = fp_mul(x, x, p) as usize;
        if sqrt_tbl[sq] == u64::MAX || x < sqrt_tbl[sq] {
            sqrt_tbl[sq] = x;
        }
    }
    let h0: FpPoly = fp_trim(h.iter().map(|c| c.0[0]).collect());
    let h1: FpPoly = fp_trim(h.iter().map(|c| c.0[1]).collect());
    let ring = FpRing::new(p, &fq.cnt);
    let mut rho = vec![0u64; p as usize];
    for b in &base.elems {
        let a = ring.eval(&h0, b.x);
        let c = ring.eval(&h1, b.x);
        fq.cnt.mul(3);
        fq.cnt.add(1);
        let nrm = fp_sub(fp_mul(a, a, p), fp_mul(fq.w, fp_mul(c, c, p), p), p);
        let r = sqrt_tbl[nrm as usize];
        debug_assert_ne!(r, u64::MAX, "N(h(x)) must be square on factor base");
        rho[b.x as usize] = r;
    }
    let mut lead_reps = vec![E2::ONE];
    for u in 1..p {
        let v = fp_mul(fq.w, inv_mod(u, p), p);
        if u < v {
            lead_reps.push(E2([u, 1]));
        }
    }
    let setup_ops = fq.cnt.snapshot().sub(start);
    SieveSetup {
        p,
        w: fq.w,
        m,
        m1: m / 2,
        m2: (m - 7) / 2,
        h: h.to_vec(),
        rho,
        lead_reps,
        setup_ops,
    }
}

pub struct Line {
    pub a0: FpPoly,
    pub a1: FpPoly,
    pub b: Vec<E2>,
    pub p1: FpPoly,
    pub p2: FpPoly,
    pub p3: FpPoly,
    pub p4: FpPoly,
}

#[derive(Clone, Debug)]
pub struct VerifiedRelation {
    pub terms: Vec<(usize, i32)>,
}

pub fn b_space(setup: &SieveSetup) -> u128 {
    let p = setup.p as u128;
    if !setup.m.is_multiple_of(2) {
        p.pow(2 * setup.m2 as u32)
    } else {
        (setup.lead_reps.len() as u128) * p.pow(2 * setup.m2 as u32)
    }
}

pub fn b_from_index(setup: &SieveSetup, k: u128, scramble: u128) -> Vec<E2> {
    let p = setup.p as u128;
    let n = b_space(setup);
    let mut idx = (k.wrapping_mul(scramble) + scramble / 7) % n;
    let mut b = Vec::with_capacity(setup.m2 + 1);
    for _ in 0..setup.m2 {
        let lo = (idx % p) as u64;
        idx /= p;
        let hi = (idx % p) as u64;
        idx /= p;
        b.push(E2([lo, hi]));
    }
    if !setup.m.is_multiple_of(2) {
        b.push(E2::ONE);
    } else {
        let r = (idx % setup.lead_reps.len() as u128) as usize;
        b.push(setup.lead_reps[r]);
    }
    b
}

pub fn lines_for_b(
    fq: &Fq,
    setup: &SieveSetup,
    b: &[E2],
    arm: SieveArm,
    rng: &mut SplitMix64,
) -> Vec<Line> {
    let p = setup.p;
    let ring = FpRing::new(p, &fq.cnt);
    let b2h = pmul(fq, &pmul(fq, b, b), &setup.h);
    let g: FpPoly = fp_trim(b2h.iter().map(|c| c.0[1]).collect());
    let re: FpPoly = fp_trim(b2h.iter().map(|c| c.0[0]).collect());
    if g.is_empty() {
        return Vec::new();
    }
    let dg = fdeg(&g) as usize;
    let (lo, hi) = if setup.m.is_multiple_of(2) {
        (setup.m1, setup.m1)
    } else {
        (dg.saturating_sub(setup.m1), setup.m1)
    };
    if lo > hi || dg < lo {
        return Vec::new();
    }
    let targets: Vec<usize> = (lo..=hi.min(dg)).collect();
    let factors = ring.factor_for_targets(&g, arm, &targets, rng);
    let half = ring.inv(2);
    let b0: FpPoly = fp_trim(b.iter().map(|c| c.0[0]).collect());
    let b1: FpPoly = fp_trim(b.iter().map(|c| c.0[1]).collect());
    let nb = ring.sub(
        &ring.mul(&b0, &b0),
        &ring.scale(&ring.mul(&b1, &b1), setup.w),
    );
    let mut out = Vec::new();
    for k in lo..=hi.min(dg) {
        for a0 in ring.divisors_of_degree(&factors, k) {
            let a1 = ring.scale(&ring.exact_div(&g, &a0), half);
            if setup.m.is_multiple_of(2) && fdeg(&a1) >= setup.m1 as isize {
                continue;
            }
            if !setup.m.is_multiple_of(2) {
                let a1m = ring.monic(&a1);
                if (a0.len(), &a0) > (a1m.len(), &a1m) {
                    continue;
                }
            }
            let p1 = ring.mul(&a0, &a0);
            let p2 = ring.scale(&ring.mul(&a1, &a1), setup.w);
            out.push(Line {
                a0,
                a1,
                b: b.to_vec(),
                p1,
                p2,
                p3: re.clone(),
                p4: nb.clone(),
            });
        }
    }
    out
}

/// Evaluate polynomial a(x) over all x in base using forward differences (Arm U) or Horner (P/H).
fn eval_over_base(
    ring: &FpRing,
    poly: &[u64],
    base: &FactorBase,
    arm: SieveArm,
) -> Vec<u64> {
    let p = ring.p;
    if arm == SieveArm::Table && poly.len() > 1 && (p as usize) > poly.len() {
        let d = poly.len() - 1;
        let mut v: Vec<u64> = (0..=d as u64).map(|x| ring.eval(poly, x)).collect();
        let mut diff = vec![0u64; d + 1];
        diff[0] = v[0];
        for (k, dslot) in diff.iter_mut().enumerate().take(d + 1).skip(1) {
            for j in 0..=(d - k) {
                ring.cnt.add(1);
                v[j] = fp_sub(v[j + 1], v[j], p);
            }
            *dslot = v[0];
        }
        let mut out = vec![0u64; base.len()];
        ring.cnt.native(p);
        ring.cnt.add(p * (d as u64));
        for x in 0..p {
            if let Some(idx) = base.x_to_idx[x as usize] {
                out[idx] = diff[0];
            }
            for k in 0..d {
                diff[k] = fp_add(diff[k], diff[k + 1], p);
            }
        }
        out
    } else {
        base.elems.iter().map(|b| ring.eval(poly, b.x)).collect()
    }
}

/// Verify a candidate sieve relation at parameter s in Jac_H(F_{p^2}) via Cantor addition,
/// returning either a pure m-point FB relation OR a (m-2)-point + 1-irreducible-quadratic relation.
enum SieveCand {
    Pure(VerifiedRelation),
    OneQuad {
        fb_terms: Vec<(usize, i32)>,
        quad_key: (u64, u64, E2, E2),
        quad_sign: i32,
    },
    None,
}

fn verify_sieve_candidate_ext(
    fq: &Fq,
    jac: &Hyp<Fq>,
    base: &FactorBase,
    line: &Line,
    s: u64,
    m: usize,
    allow_one_quad: bool,
) -> SieveCand {
    let p = fq.p;
    let s2 = fp_mul(s, s, p);
    let ring = FpRing::new(p, &fq.cnt);
    let f_poly = ring.sub(
        &ring.add(&line.p1, &ring.scale(&line.p2, s2)),
        &ring.scale(&line.p3, s),
    );
    if fdeg(&f_poly) != m as isize {
        return SieveCand::None;
    }
    let mut rem = ring.monic(&f_poly);
    let mut terms: Vec<(usize, i32)> = Vec::new();
    let mut total_deg = 0usize;
    let mut sum_div = jac.identity();
    let a_len = line.a0.len().max(line.a1.len());
    let mut a_q: Poly<E2> = Vec::with_capacity(a_len);
    for i in 0..a_len {
        let r0 = line.a0.get(i).copied().unwrap_or(0);
        let r1 = fp_mul(line.a1.get(i).copied().unwrap_or(0), s, p);
        a_q.push(E2([r0, r1]));
    }
    let s_e2 = fq.from_fp(s);
    let mut local_rng = SplitMix64::new(s ^ 0xCAFE_BABE);
    let Some(sqrt_s) = fq.sqrt(&s_e2, &mut local_rng) else {
        return SieveCand::None;
    };

    for (idx, b_el) in base.elems.iter().enumerate() {
        if ring.eval(&rem, b_el.x) != 0 {
            continue;
        }
        let lin = vec![if b_el.x == 0 { 0 } else { p - b_el.x }, 1];
        let mut mult = 0i32;
        while ring.eval(&rem, b_el.x) == 0 {
            rem = ring.exact_div(&rem, &lin);
            mult += 1;
            total_deg += 1;
        }
        let x_e2 = fq.from_fp(b_el.x);
        let ax = peval(fq, &a_q, &x_e2);
        let bx = fq.mul(&sqrt_s, &peval(fq, &line.b, &x_e2));
        let by = fq.mul(&bx, &b_el.y);
        let sign = if fq.add(&ax, &by) == E2::ZERO {
            1i32
        } else if fq.sub(&ax, &by) == E2::ZERO {
            -1i32
        } else {
            return SieveCand::None;
        };
        let pt_d = jac.point_div(x_e2, if sign > 0 { b_el.y } else { fq.neg(&b_el.y) });
        for _ in 0..mult {
            sum_div = jac.add(&sum_div, &pt_d);
        }
        terms.push((idx, sign * mult));
    }
    if total_deg == m && jac.is_identity(&sum_div) {
        return SieveCand::Pure(VerifiedRelation { terms });
    }
    if allow_one_quad && total_deg == m - 2 && rem.len() == 3 {
        // The residual quadratic divisor D_q = (rem, v_q) satisfies sum_div + D_q == 0 in Jac_H,
        // i.e., D_q == -sum_div! Verify D_q.u == rem (monic degree 2 over F_p)!
        let dq = jac.neg(&sum_div);
        if dq.u.len() == 3
            && dq.u[0] == fq.from_fp(rem[0])
            && dq.u[1] == fq.from_fp(rem[1])
            && dq.u[2] == E2::ONE
        {
            let v0 = dq.v.first().copied().unwrap_or(E2::ZERO);
            let v1 = dq.v.get(1).copied().unwrap_or(E2::ZERO);
            let nv0 = fq.neg(&v0);
            let nv1 = fq.neg(&v1);
            let (cv0, cv1, q_sign) = if (nv0, nv1) < (v0, v1) {
                (nv0, nv1, -1i32)
            } else {
                (v0, v1, 1i32)
            };
            // sum_div + q_sign * D_canon == 0  =>  sum_div == -q_sign * D_canon
            return SieveCand::OneQuad {
                fb_terms: terms,
                quad_key: (rem[0], rem[1], cv0, cv1),
                quad_sign: -q_sign,
            };
        }
    }
    SieveCand::None
}

fn verify_sieve_candidate(
    fq: &Fq,
    jac: &Hyp<Fq>,
    base: &FactorBase,
    line: &Line,
    s: u64,
    m: usize,
) -> Option<VerifiedRelation> {
    match verify_sieve_candidate_ext(fq, jac, base, line, s, m, false) {
        SieveCand::Pure(r) => Some(r),
        _ => None,
    }
}

#[allow(dead_code)]
#[derive(Clone, Debug, Default)]
pub struct SieveSampleReport {
    pub b_tested: u64,
    pub lines_generated: u64,
    pub candidate_hits: u64,
    pub verified_relations: u64,
    pub failed_verifications: u64,
    pub enum_ops: OpCount,
    pub sieve_ops: OpCount,
    pub verify_ops: OpCount,
    pub rels: Vec<VerifiedRelation>,
}

/// Live JV sieve sampling `b_limit` values of B for a given arm (P, H, U).
pub fn run_sieve_sample(
    _fq: &Fq,
    setup: &SieveSetup,
    base: &FactorBase,
    arm: SieveArm,
    b_limit: u64,
    scramble: u128,
    rng: &mut SplitMix64,
) -> SieveSampleReport {
    let max_b = (b_limit as u128).min(b_space(setup)) as u64;
    let seed = rng.next_u64();
    run_sieve_range(setup, base, arm, 0, max_b, scramble, seed)
}

fn run_sieve_range(
    setup: &SieveSetup,
    base: &FactorBase,
    arm: SieveArm,
    k_start: u64,
    k_end: u64,
    scramble: u128,
    seed: u64,
) -> SieveSampleReport {
    let p = setup.p;
    let fq = Fq::new(p);
    let mut rng = SplitMix64::new(seed);
    let jac = Hyp {
        f: &fq,
        h: setup.h.clone(),
        g: 3,
    };
    let mut rep = SieveSampleReport::default();
    let mut counts = vec![0u16; p as usize];
    let mut touched = Vec::with_capacity(base.len() * 2 + 4);
    let mut inv_buf = vec![0u64; base.len()];
    let mut pref = vec![0u64; base.len()];

    for k in k_start..k_end {
        rep.b_tested += 1;
        let b = b_from_index(setup, k as u128, scramble);
        let t0 = fq.cnt.snapshot();
        let lines = lines_for_b(&fq, setup, &b, arm, &mut rng);
        rep.enum_ops.add_assign(fq.cnt.snapshot().sub(t0));

        for line in &lines {
            rep.lines_generated += 1;
            let t1 = fq.cnt.snapshot();
            let ring = FpRing::new(p, &fq.cnt);
            let v1 = eval_over_base(&ring, &line.p1, base, arm);
            let v2 = eval_over_base(&ring, &line.p2, base, arm);
            let v3 = eval_over_base(&ring, &line.p3, base, arm);
            let v4 = eval_over_base(&ring, &line.p4, base, arm);

            let mut nz_idx = Vec::with_capacity(base.len());
            let mut acc = 1u64;
            for (i, &v2i) in v2.iter().enumerate().take(base.len()) {
                if v2i != 0 {
                    let d = fp_add(v2i, v2i, p);
                    inv_buf[nz_idx.len()] = d;
                    acc = fq.mul_fp_fast(acc, d);
                    pref[nz_idx.len()] = acc;
                    nz_idx.push(i);
                }
            }
            let nnz = nz_idx.len() as u64;
            fq.cnt.add(nnz);
            fq.cnt.mul(nnz);
            if !nz_idx.is_empty() {
                let mut inv_acc = ring.inv(acc);
                fq.cnt.mul(5 * nnz);
                fq.cnt.add(2 * nnz);
                fq.cnt.native(2 * nnz);
                for j in (0..nz_idx.len()).rev() {
                    let prev = if j == 0 { 1 } else { pref[j - 1] };
                    let inv_2v2 = fq.mul_fp_fast(inv_acc, prev);
                    inv_acc = fq.mul_fp_fast(inv_acc, inv_buf[j]);
                    let i = nz_idx[j];
                    let x = base.elems[i].x as usize;
                    let sd = fq.mul_fp_fast(v4[i], setup.rho[x]);
                    let s1 = fq.mul_fp_fast(fp_add(v3[i], sd, p), inv_2v2);
                    let s2 = fq.mul_fp_fast(fp_sub(v3[i], sd, p), inv_2v2);
                    if s1 != 0 {
                        if counts[s1 as usize] == 0 {
                            touched.push(s1 as usize);
                        }
                        counts[s1 as usize] += 1;
                    }
                    if s2 != 0 && s2 != s1 {
                        if counts[s2 as usize] == 0 {
                            touched.push(s2 as usize);
                        }
                        counts[s2 as usize] += 1;
                    }
                }
            }
            for i in 0..base.len() {
                if v2[i] == 0 && v3[i] != 0 {
                    let s = fq.mul_fp_fast(v1[i], ring.inv(v3[i]));
                    fq.cnt.mul(1);
                    fq.cnt.native(1);
                    if s != 0 {
                        if counts[s as usize] == 0 {
                            touched.push(s as usize);
                        }
                        counts[s as usize] += 1;
                    }
                }
            }
            let mut cands = Vec::new();
            for &s in &touched {
                fq.cnt.native(1);
                if (counts[s] as usize) >= setup.m - 1 {
                    cands.push(s as u64);
                }
                counts[s] = 0;
            }
            touched.clear();
            rep.sieve_ops.add_assign(fq.cnt.snapshot().sub(t1));

            for s in cands {
                rep.candidate_hits += 1;
                let t2 = fq.cnt.snapshot();
                if let Some(rel) = verify_sieve_candidate(&fq, &jac, base, line, s, setup.m) {
                    rep.verified_relations += 1;
                    rep.rels.push(rel);
                }
                rep.verify_ops.add_assign(fq.cnt.snapshot().sub(t2));
            }
        }
    }
    rep
}

/// Panel 1 exact relation & descent collector on Jac_H(F_{p^2}) for p in {17, 37, 53, 101}:
/// Every single relation `a*Phi(P) + b*Phi(Q) == sum c_i [Q_i]` is 100% verified in Jac_H(F_{p^2})!
#[derive(Clone, Debug)]
pub struct TargetRelation {
    pub a: u64,
    pub b: u64,
    pub terms: Vec<(usize, i32)>,
}

#[derive(Clone, Debug)]
pub struct SmallPrimeCoverData {
    pub relations: Vec<TargetRelation>,
    pub lp_quad_merges: usize,
    pub sieve_relations_found: usize,
    pub total_relations_verified: usize,
    pub ops: OpCount,
}

/// Decompose a degree-3 divisor D = (u, v) over F_p if u in F_p[x] splits into 3 linear
/// or 1 linear + 1 irreducible quadratic over F_p.
enum Deg3Split {
    Pure(Vec<(usize, i32)>),
    OneQuad {
        lin_idx: usize,
        lin_sign: i32,
        quad_key: (u64, u64, E2, E2), // (q0, q1, v0, v1) canonicalized
        quad_sign: i32,
    },
    None,
}

fn try_split_deg3(fq: &Fq, jac: &Hyp<Fq>, base: &FactorBase, d: &Div<E2>) -> Deg3Split {
    if d.u.len() != 4 {
        return Deg3Split::None;
    }
    // Check u in F_p[x] (all imaginary parts 0)
    fq.cnt.native(3);
    if !d.u[0].in_fp() || !d.u[1].in_fp() || !d.u[2].in_fp() {
        return Deg3Split::None;
    }
    let p = fq.p;
    let u_fp = [d.u[0].0[0], d.u[1].0[0], d.u[2].0[0], 1];
    let ring = FpRing::new(p, &fq.cnt);
    // Find roots in F (recall every F_p root of u is automatically in F unless ramified)
    let mut rem = u_fp.to_vec();
    let mut terms: Vec<(usize, i32)> = Vec::new();
    let mut root_deg = 0usize;
    for (idx, b_el) in base.elems.iter().enumerate() {
        if ring.eval(&rem, b_el.x) == 0 {
            let lin = vec![if b_el.x == 0 { 0 } else { p - b_el.x }, 1];
            let mut mult = 0i32;
            while ring.eval(&rem, b_el.x) == 0 {
                rem = ring.exact_div(&rem, &lin);
                mult += 1;
                root_deg += 1;
            }
            let vx = peval(fq, &d.v, &fq.from_fp(b_el.x));
            let sign = if vx == b_el.y {
                1i32
            } else if vx == fq.neg(&b_el.y) {
                -1i32
            } else {
                return Deg3Split::None;
            };
            terms.push((idx, sign * mult));
            if root_deg == 3 {
                break;
            }
        }
    }
    if root_deg == 3 {
        // Verify exact equality sum c_i [Q_i] == D in Jac_H(F_{p^2})!
        let mut acc = jac.identity();
        for &(idx, c) in &terms {
            let b = base.elems[idx];
            let pt = jac.point_div(fq.from_fp(b.x), if c > 0 { b.y } else { fq.neg(&b.y) });
            for _ in 0..c.abs() {
                acc = jac.add(&acc, &pt);
            }
        }
        if acc == *d {
            return Deg3Split::Pure(terms);
        }
        return Deg3Split::None;
    }
    if root_deg == 1 && rem.len() == 3 && terms.len() == 1 && terms[0].1.abs() == 1 {
        let q_poly = vec![fq.from_fp(rem[0]), fq.from_fp(rem[1]), E2::ONE];
        let vq = pmod(fq, &d.v, &q_poly);
        let v0 = vq.first().copied().unwrap_or(E2::ZERO);
        let v1 = vq.get(1).copied().unwrap_or(E2::ZERO);
        let nv0 = fq.neg(&v0);
        let nv1 = fq.neg(&v1);
        let (cv0, cv1, q_sign) = if (nv0, nv1) < (v0, v1) {
            (nv0, nv1, -1i32)
        } else {
            (v0, v1, 1i32)
        };
        return Deg3Split::OneQuad {
            lin_idx: terms[0].0,
            lin_sign: terms[0].1,
            quad_key: (rem[0], rem[1], cv0, cv1),
            quad_sign: q_sign,
        };
    }
    Deg3Split::None
}

/// Zero-allocation stack-resident degree-3 Mumford divisor `(u, v)` over F_{p^2}:
/// `u(x) = x^3 + u[2] x^2 + u[1] x + u[0]`, `v(x) = v[2] x^2 + v[1] x + v[0]`.
#[derive(Clone, Copy)]
struct FastDeg3 {
    u: [E2; 3],
    v: [E2; 3],
}

impl FastDeg3 {
    fn from_div(d: &Div<E2>) -> Option<Self> {
        if d.u.len() != 4 {
            return None;
        }
        Some(Self {
            u: [d.u[0], d.u[1], d.u[2]],
            v: [
                d.v.first().copied().unwrap_or(E2::ZERO),
                d.v.get(1).copied().unwrap_or(E2::ZERO),
                d.v.get(2).copied().unwrap_or(E2::ZERO),
            ],
        })
    }

    fn to_div(self) -> Div<E2> {
        let mut v = vec![self.v[0], self.v[1], self.v[2]];
        while v.last() == Some(&E2::ZERO) {
            v.pop();
        }
        Div {
            u: vec![self.u[0], self.u[1], self.u[2], E2::ONE],
            v,
        }
    }
}

/// Batched zero-allocation degree-3 + degree-1 Cantor step across `W = 32` lanes!
/// Shares ONE F_{p^2} inversion per 32 steps via Montgomery's trick (~25x faster!).
fn fast_add_deg1_batch<const W: usize>(
    fq: &Fq,
    h: &[E2; 8],
    lanes: &mut [FastDeg3; W],
    x0: E2,
    y0: E2,
) -> [bool; W] {
    let nx0 = fq.neg(&x0);
    let mut uxs = [E2::ONE; W];
    let mut ok = [true; W];
    let mut pref = [E2::ONE; W];
    let mut acc = E2::ONE;
    for i in 0..W {
        let u = lanes[i].u;
        let ux = fq.add(
            &fq.mul(&fq.add(&fq.mul(&fq.add(&x0, &u[2]), &x0), &u[1]), &x0),
            &u[0],
        );
        if ux == E2::ZERO {
            ok[i] = false;
            uxs[i] = E2::ONE;
        } else {
            uxs[i] = ux;
        }
        acc = fq.mul(&acc, &uxs[i]);
        pref[i] = acc;
    }
    let mut inv_acc = fq.inv(&acc);
    let mut inv_uxs = [E2::ONE; W];
    for i in (1..W).rev() {
        inv_uxs[i] = fq.mul(&inv_acc, &pref[i - 1]);
        inv_acc = fq.mul(&inv_acc, &uxs[i]);
    }
    inv_uxs[0] = inv_acc;

    for i in 0..W {
        if !ok[i] {
            continue;
        }
        let u = lanes[i].u;
        let v = lanes[i].v;
        let vx = fq.add(&fq.mul(&fq.add(&fq.mul(&v[2], &x0), &v[1]), &x0), &v[0]);
        let lam = fq.mul(&fq.sub(&y0, &vx), &inv_uxs[i]);
        let c3 = fq.add(&u[2], &nx0);
        let c2 = fq.add(&u[1], &fq.mul(&u[2], &nx0));
        let c1 = fq.add(&u[0], &fq.mul(&u[1], &nx0));
        let w3 = lam;
        let w2 = fq.add(&v[2], &fq.mul(&lam, &u[2]));
        let w1 = fq.add(&v[1], &fq.mul(&lam, &u[1]));
        let w0 = fq.add(&v[0], &fq.mul(&lam, &u[0]));
        // Only coefficients num[4], num[5], num[6] are needed for monic quotient (q0, q1, q2)!
        let w2_sq = fq.sq(&w2);
        let w3_sq = fq.sq(&w3);
        let w1w3 = fq.mul(&w1, &w3);
        let w2w3 = fq.mul(&w2, &w3);
        let num6 = fq.sub(&h[6], &w3_sq);
        let num5 = fq.sub(&h[5], &fq.add(&w2w3, &w2w3));
        let num4 = fq.sub(&fq.sub(&h[4], &w2_sq), &fq.add(&w1w3, &w1w3));
        let q2 = fq.sub(&num6, &c3);
        let q1 = fq.sub(&fq.sub(&num5, &c2), &fq.mul(&q2, &c3));
        let q0 = fq.sub(
            &fq.sub(&fq.sub(&num4, &c1), &fq.mul(&q2, &c2)),
            &fq.mul(&q1, &c3),
        );
        let rv2 = fq.neg(&fq.sub(&w2, &fq.mul(&w3, &q2)));
        let rv1 = fq.neg(&fq.sub(&w1, &fq.mul(&w3, &q1)));
        let rv0 = fq.neg(&fq.sub(&w0, &fq.mul(&w3, &q0)));
        lanes[i] = FastDeg3 {
            u: [q0, q1, q2],
            v: [rv0, rv1, rv2],
        };
    }
    ok
}

/// Collect exact verified relations `a*Phi(P) + b*Phi(Q) == sum c_i [Q_i]` for Panel 1 E2E DLP solve.
/// Every single relation is 100% verified in Jac_H(F_{p^2})!
pub fn collect_small_prime_e2e(
    fq: &Fq,
    cover: &Cover,
    base: &FactorBase,
    phi_p: &Div<E2>,
    phi_q: &Div<E2>,
    l: u64,
    rng: &mut SplitMix64,
) -> SmallPrimeCoverData {
    let start = fq.cnt.snapshot();
    let jac = Hyp {
        f: fq,
        h: cover.hx.clone(),
        g: 3,
    };
    let n_fb = base.len();
    let need_rels = n_fb + 4;

    let mut relations: Vec<TargetRelation> = Vec::new();
    let mut lp_quad_merges = 0usize;
    let mut sieve_relations_found = 0usize;
    type QuadKey = (u64, u64, E2, E2);
    // Maps canonical 1-quad prime D_q to a relation: a*Phi(P) + b*Phi(Q) - sum terms == q_sign * D_q
    type QuadPool = HashMap<QuadKey, (u64, u64, i32, Vec<(usize, i32)>)>;
    let mut quad_pool: QuadPool = HashMap::new();

    let verify_target_rel = |a: u64, b: u64, terms: &[(usize, i32)]| -> bool {
        let mut rhs = jac.identity();
        for &(idx, c) in terms {
            let be = base.elems[idx];
            let pt = jac.point_div(fq.from_fp(be.x), if c > 0 { be.y } else { fq.neg(&be.y) });
            for _ in 0..c.abs() {
                rhs = jac.add(&rhs, &pt);
            }
        }
        let lhs = jac.add(&jac.mul_u64(phi_p, a), &jac.mul_u64(phi_q, b));
        lhs == rhs
    };

    // Step 1: For p >= 101, run live JV m=9 + m=10 sieve deterministically across 4 threads
    // collecting BOTH 0-LP (count == m) AND 1-quad-LP (count == m - 2) relations!
    if fq.p >= 101 {
        let t_s1 = std::time::Instant::now();
        let p = fq.p;
        for m in [9usize, 10usize] {
            let setup = build_sieve_setup(fq, &cover.hx, base, m);
            let b_lim: u64 = if m == 9 { 10_201 } else { 520_251 };
            let max_b = (b_lim as u128).min(b_space(&setup)) as u64;
            let scramble = (rng.next_u64() as u128) | 1;
            const T: usize = 8;
            let chunk_size = max_b.div_ceil(T as u64);
            let tseeds: [u64; T] = core::array::from_fn(|_| rng.next_u64());

            let chunk_outs: Vec<(OpCount, Vec<SieveCand>)> = std::thread::scope(|sc| {
                let mut handles = Vec::with_capacity(T);
                for (t, &tseed) in tseeds.iter().enumerate() {
                    let ks = (t as u64) * chunk_size;
                    let ke = ((t as u64 + 1) * chunk_size).min(max_b);
                    let setup_ref = &setup;
                    let base_ref = base;
                    handles.push(sc.spawn(move || {
                        let lfq = Fq::new(p);
                        let mut lrng = SplitMix64::new(tseed);
                        let ljac = Hyp {
                            f: &lfq,
                            h: setup_ref.h.clone(),
                            g: 3,
                        };
                        let mut counts = vec![0u16; p as usize];
                        let mut touched = Vec::with_capacity(n_fb * 2 + 4);
                        let mut inv_buf = vec![0u64; n_fb];
                        let mut pref = vec![0u64; n_fb];
                        let mut found_cands = Vec::new();
                        for k in ks..ke {
                            let b = b_from_index(setup_ref, k as u128, scramble);
                            let lines = lines_for_b(&lfq, setup_ref, &b, SieveArm::Table, &mut lrng);
                            for line in &lines {
                                let ring = FpRing::new(p, &lfq.cnt);
                                let v1 = eval_over_base(&ring, &line.p1, base_ref, SieveArm::Table);
                                let v2 = eval_over_base(&ring, &line.p2, base_ref, SieveArm::Table);
                                let v3 = eval_over_base(&ring, &line.p3, base_ref, SieveArm::Table);
                                let v4 = eval_over_base(&ring, &line.p4, base_ref, SieveArm::Table);
                                let mut nz_idx = Vec::with_capacity(n_fb);
                                let mut acc = 1u64;
                                for (i, &v2i) in v2.iter().enumerate().take(n_fb) {
                                    if v2i != 0 {
                                        let d = fp_add(v2i, v2i, p);
                                        inv_buf[nz_idx.len()] = d;
                                        acc = lfq.mul_fp_fast(acc, d);
                                        pref[nz_idx.len()] = acc;
                                        nz_idx.push(i);
                                    }
                                }
                                let nnz = nz_idx.len() as u64;
                                lfq.cnt.add(nnz);
                                lfq.cnt.mul(nnz);
                                if !nz_idx.is_empty() {
                                    let mut inv_acc = ring.inv(acc);
                                    lfq.cnt.mul(5 * nnz);
                                    lfq.cnt.add(2 * nnz);
                                    lfq.cnt.native(2 * nnz);
                                    for j in (0..nz_idx.len()).rev() {
                                        let prev = if j == 0 { 1 } else { pref[j - 1] };
                                        let inv_2v2 = lfq.mul_fp_fast(inv_acc, prev);
                                        inv_acc = lfq.mul_fp_fast(inv_acc, inv_buf[j]);
                                        let i = nz_idx[j];
                                        let x = base_ref.elems[i].x as usize;
                                        let sd = lfq.mul_fp_fast(v4[i], setup_ref.rho[x]);
                                        let s1 = lfq.mul_fp_fast(fp_add(v3[i], sd, p), inv_2v2);
                                        let s2 = lfq.mul_fp_fast(fp_sub(v3[i], sd, p), inv_2v2);
                                        if s1 != 0 {
                                            if counts[s1 as usize] == 0 {
                                                touched.push(s1 as usize);
                                            }
                                            counts[s1 as usize] += 1;
                                        }
                                        if s2 != 0 && s2 != s1 {
                                            if counts[s2 as usize] == 0 {
                                                touched.push(s2 as usize);
                                            }
                                            counts[s2 as usize] += 1;
                                        }
                                    }
                                }
                                for i in 0..n_fb {
                                    if v2[i] == 0 && v3[i] != 0 {
                                        let s = lfq.mul_fp_fast(v1[i], ring.inv(v3[i]));
                                        if s != 0 {
                                            if counts[s as usize] == 0 {
                                                touched.push(s as usize);
                                            }
                                            counts[s as usize] += 1;
                                        }
                                    }
                                }
                                let mut cands = Vec::new();
                                for &s in &touched {
                                    if (counts[s] as usize) >= m - 2 {
                                        cands.push(s as u64);
                                    }
                                    counts[s] = 0;
                                }
                                touched.clear();
                                for s in cands {
                                    let res = verify_sieve_candidate_ext(
                                        &lfq, &ljac, base_ref, line, s, m, true,
                                    );
                                    if !matches!(res, SieveCand::None) {
                                        found_cands.push(res);
                                    }
                                }
                            }
                        }
                        (lfq.cnt.snapshot(), found_cands)
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });

            for (c_ops, cands) in chunk_outs {
                fq.cnt.mul(c_ops.fp_muls);
                fq.cnt.add(c_ops.fp_adds);
                fq.cnt.native(c_ops.native_ops);
                for cand in cands {
                    match cand {
                        SieveCand::Pure(rel) => {
                            sieve_relations_found += 1;
                            relations.push(TargetRelation {
                                a: 0,
                                b: 0,
                                terms: rel.terms,
                            });
                        }
                        SieveCand::OneQuad {
                            fb_terms,
                            quad_key,
                            quad_sign,
                        } => {
                            let neg_fb: Vec<(usize, i32)> =
                                fb_terms.iter().map(|&(i, c)| (i, -c)).collect();
                            if let Some((pa, pb, pq_sign, pterms)) = quad_pool.get(&quad_key) {
                                let mul_s = if *pq_sign == quad_sign { -1i32 } else { 1i32 };
                                let mut merged: HashMap<usize, i32> = HashMap::new();
                                for &(i, c) in pterms {
                                    *merged.entry(i).or_insert(0) += c;
                                }
                                for &(i, c) in &neg_fb {
                                    *merged.entry(i).or_insert(0) += mul_s * c;
                                }
                                let terms: Vec<(usize, i32)> =
                                    merged.into_iter().filter(|&(_, c)| c != 0).collect();
                                if !terms.is_empty() && verify_target_rel(*pa, *pb, &terms) {
                                    lp_quad_merges += 1;
                                    sieve_relations_found += 1;
                                    relations.push(TargetRelation {
                                        a: *pa,
                                        b: *pb,
                                        terms,
                                    });
                                }
                            } else {
                                quad_pool.insert(quad_key, (0, 0, quad_sign, neg_fb));
                            }
                        }
                        SieveCand::None => {}
                    }
                }
            }
        }
        eprintln!(
            "  [p={} Step1 sieve {:.2}s] rels={} quad_pool={} (lp_merges={})",
            fq.p,
            t_s1.elapsed().as_secs_f64(),
            relations.len(),
            quad_pool.len(),
            lp_quad_merges
        );
    }

    // Step 2: Ultra-fast W=32 batched zero-allocation degree-1 stepping walk.
    // For p >= 101 (where we already have full FB relations from Step 1 and only need
    // >= 2 target descents), run 8 independent deterministic worker rounds in parallel!
    const W: usize = 32;
    let step_idx = 0usize;
    let step_x0 = fq.from_fp(base.elems[step_idx].x);
    let step_y0 = base.elems[step_idx].y;
    let mut h_arr = [E2::ZERO; 8];
    for (i, &c) in cover.hx.iter().enumerate().take(8) {
        h_arr[i] = c;
    }

    let mut has_nonzero_b = relations.iter().any(|r| r.b != 0);
    let mut has_nonzero_a = relations.iter().any(|r| r.a != 0);
    let mut target_rel_count = relations.iter().filter(|r| r.a != 0 || r.b != 0).count();

    if fq.p >= 101 {
        let p = fq.p;
        const TW: usize = 8;
        let round_chunk = 25_000usize; // 0.8M steps per worker per wave -> 6.4M steps per wave across 8 threads!
        let mut wave = 0usize;
        while (relations.len() < need_rels || target_rel_count < 2 || !has_nonzero_a || !has_nonzero_b)
            && wave < 20
        {
            wave += 1;
            let wseeds: [u64; TW] = core::array::from_fn(|_| rng.next_u64());
            let qpool_ref = &quad_pool;
            let base_ref = base;
            let hx_ref = &cover.hx;
            let outs: Vec<(OpCount, Vec<TargetRelation>, usize)> = std::thread::scope(|sc| {
                let mut handles = Vec::with_capacity(TW);
                for &ws in &wseeds {
                    handles.push(sc.spawn(move || {
                        let lfq = Fq::new(p);
                        let ljac = Hyp {
                            f: &lfq,
                            h: hx_ref.clone(),
                            g: 3,
                        };
                        let mut lrng = SplitMix64::new(ws);
                        let mut la = [0u64; W];
                        let mut lb = [0u64; W];
                        let mut lk = [0i32; W];
                        let mut ll = [FastDeg3 {
                            u: [E2::ZERO; 3],
                            v: [E2::ZERO; 3],
                        }; W];
                        for i in 0..W {
                            loop {
                                let a = lrng.gen_range_u64(l - 1) + 1;
                                let b = lrng.gen_range_u64(l - 1) + 1;
                                let d = ljac.add(&ljac.mul_u64(phi_p, a), &ljac.mul_u64(phi_q, b));
                                if let Some(fd) = FastDeg3::from_div(&d) {
                                    la[i] = a;
                                    lb[i] = b;
                                    lk[i] = 0;
                                    ll[i] = fd;
                                    break;
                                }
                            }
                        }
                        let mut found = Vec::new();
                        let mut merges = 0usize;
                        for _ in 0..round_chunk {
                            for i in 0..W {
                                let u = ll[i].u;
                                if u[0].0[1] == 0 && u[1].0[1] == 0 && u[2].0[1] == 0 {
                                    let d_cur = ll[i].to_div();
                                    let a = la[i];
                                    let b = lb[i];
                                    let k_step = lk[i];
                                    match try_split_deg3(&lfq, &ljac, base_ref, &d_cur) {
                                        Deg3Split::Pure(rhs) => {
                                            let mut map: HashMap<usize, i32> = HashMap::new();
                                            for &(idx, c) in &rhs {
                                                *map.entry(idx).or_insert(0) += c;
                                            }
                                            *map.entry(step_idx).or_insert(0) -= k_step;
                                            let terms: Vec<(usize, i32)> =
                                                map.into_iter().filter(|&(_, c)| c != 0).collect();
                                            if !terms.is_empty() {
                                                found.push(TargetRelation { a, b, terms });
                                            }
                                        }
                                        Deg3Split::OneQuad {
                                            lin_idx,
                                            lin_sign,
                                            quad_key,
                                            quad_sign,
                                        } => {
                                            if let Some((pa, pb, pq_sign, pterms)) =
                                                qpool_ref.get(&quad_key)
                                            {
                                                let mut lmap: HashMap<usize, i32> = HashMap::new();
                                                *lmap.entry(lin_idx).or_insert(0) += lin_sign;
                                                *lmap.entry(step_idx).or_insert(0) -= k_step;
                                                let (na, nb, mul_prev) = if *pq_sign == quad_sign {
                                                    let na = if a >= *pa { a - *pa } else { a + (l - *pa) };
                                                    let nb = if b >= *pb { b - *pb } else { b + (l - *pb) };
                                                    (na, nb, -1i32)
                                                } else {
                                                    ((a + *pa) % l, (b + *pb) % l, 1i32)
                                                };
                                                for &(idx, c) in pterms {
                                                    *lmap.entry(idx).or_insert(0) += mul_prev * c;
                                                }
                                                let terms: Vec<(usize, i32)> =
                                                    lmap.into_iter().filter(|&(_, c)| c != 0).collect();
                                                if !terms.is_empty() {
                                                    merges += 1;
                                                    found.push(TargetRelation {
                                                        a: na,
                                                        b: nb,
                                                        terms,
                                                    });
                                                }
                                            }
                                        }
                                        Deg3Split::None => {}
                                    }
                                }
                            }
                            let ok = fast_add_deg1_batch(&lfq, &h_arr, &mut ll, step_x0, step_y0);
                            for i in 0..W {
                                if !ok[i] {
                                    loop {
                                        let a = lrng.gen_range_u64(l - 1) + 1;
                                        let b = lrng.gen_range_u64(l - 1) + 1;
                                        let d = ljac.add(&ljac.mul_u64(phi_p, a), &ljac.mul_u64(phi_q, b));
                                        if let Some(fd) = FastDeg3::from_div(&d) {
                                            la[i] = a;
                                            lb[i] = b;
                                            lk[i] = 0;
                                            ll[i] = fd;
                                            break;
                                        }
                                    }
                                } else {
                                    lk[i] += 1;
                                }
                            }
                        }
                        (lfq.cnt.snapshot(), found, merges)
                    }));
                }
                handles.into_iter().map(|h| h.join().unwrap()).collect()
            });
            for (cops, flist, mrg) in outs {
                fq.cnt.mul(cops.fp_muls);
                fq.cnt.add(cops.fp_adds);
                fq.cnt.native(cops.native_ops);
                lp_quad_merges += mrg;
                for tr in flist {
                    if verify_target_rel(tr.a, tr.b, &tr.terms) {
                        if tr.a != 0 {
                            has_nonzero_a = true;
                        }
                        if tr.b != 0 {
                            has_nonzero_b = true;
                        }
                        if tr.a != 0 || tr.b != 0 {
                            target_rel_count += 1;
                        }
                        relations.push(tr);
                    }
                }
            }
        }
    }

    let init_lane = |rng: &mut SplitMix64| -> (u64, u64, i32, FastDeg3) {
        loop {
            let a = rng.gen_range_u64(l - 1) + 1;
            let b = rng.gen_range_u64(l - 1) + 1;
            let d = jac.add(&jac.mul_u64(phi_p, a), &jac.mul_u64(phi_q, b));
            if let Some(fd) = FastDeg3::from_div(&d) {
                return (a, b, 0, fd);
            }
        }
    };

    let mut lane_a = [0u64; W];
    let mut lane_b = [0u64; W];
    let mut lane_k = [0i32; W];
    let mut lanes = [FastDeg3 {
        u: [E2::ZERO; 3],
        v: [E2::ZERO; 3],
    }; W];
    if relations.len() < need_rels || target_rel_count < 2 || !has_nonzero_b || !has_nonzero_a {
        for i in 0..W {
            let (a, b, k, fd) = init_lane(rng);
            lane_a[i] = a;
            lane_b[i] = b;
            lane_k[i] = k;
            lanes[i] = fd;
        }
    }

    let max_rounds = 6_000_000usize; // 192M batched steps cap
    let mut rounds = 0usize;

    while (relations.len() < need_rels || target_rel_count < 2 || !has_nonzero_b || !has_nonzero_a)
        && rounds < max_rounds
    {
        rounds += 1;
        for i in 0..W {
            let u = lanes[i].u;
            if u[0].0[1] == 0 && u[1].0[1] == 0 && u[2].0[1] == 0 {
                let d_cur = lanes[i].to_div();
                let a = lane_a[i];
                let b = lane_b[i];
                let k_step = lane_k[i];
                match try_split_deg3(fq, &jac, base, &d_cur) {
                    Deg3Split::Pure(rhs) => {
                        let mut map: HashMap<usize, i32> = HashMap::new();
                        for &(idx, c) in &rhs {
                            *map.entry(idx).or_insert(0) += c;
                        }
                        *map.entry(step_idx).or_insert(0) -= k_step;
                        let terms: Vec<(usize, i32)> =
                            map.into_iter().filter(|&(_, c)| c != 0).collect();
                        if !terms.is_empty() && verify_target_rel(a, b, &terms) {
                            if b != 0 {
                                has_nonzero_b = true;
                            }
                            if a != 0 {
                                has_nonzero_a = true;
                            }
                            if a != 0 || b != 0 {
                                target_rel_count += 1;
                            }
                            relations.push(TargetRelation { a, b, terms });
                        }
                        let (na, nb, nk, nfd) = init_lane(rng);
                        lane_a[i] = na;
                        lane_b[i] = nb;
                        lane_k[i] = nk;
                        lanes[i] = nfd;
                    }
                    Deg3Split::OneQuad {
                        lin_idx,
                        lin_sign,
                        quad_key,
                        quad_sign,
                    } => {
                        let mut lmap: HashMap<usize, i32> = HashMap::new();
                        *lmap.entry(lin_idx).or_insert(0) += lin_sign;
                        *lmap.entry(step_idx).or_insert(0) -= k_step;
                        let lhs_terms: Vec<(usize, i32)> =
                            lmap.into_iter().filter(|&(_, c)| c != 0).collect();
                        if let Some((pa, pb, pq_sign, pterms)) = quad_pool.get(&quad_key) {
                            let (na, nb, mul_prev) = if *pq_sign == quad_sign {
                                let na = if a >= *pa { a - *pa } else { a + (l - *pa) };
                                let nb = if b >= *pb { b - *pb } else { b + (l - *pb) };
                                (na, nb, -1i32)
                            } else {
                                let na = (a + *pa) % l;
                                let nb = (b + *pb) % l;
                                (na, nb, 1i32)
                            };
                            let mut merged: HashMap<usize, i32> = HashMap::new();
                            for &(idx, c) in &lhs_terms {
                                *merged.entry(idx).or_insert(0) += c;
                            }
                            for &(idx, c) in pterms {
                                *merged.entry(idx).or_insert(0) += mul_prev * c;
                            }
                            let terms: Vec<(usize, i32)> =
                                merged.into_iter().filter(|&(_, c)| c != 0).collect();
                            if !terms.is_empty() && verify_target_rel(na, nb, &terms) {
                                lp_quad_merges += 1;
                                if nb != 0 {
                                    has_nonzero_b = true;
                                }
                                if na != 0 {
                                    has_nonzero_a = true;
                                }
                                if na != 0 || nb != 0 {
                                    target_rel_count += 1;
                                }
                                relations.push(TargetRelation {
                                    a: na,
                                    b: nb,
                                    terms,
                                });
                                let (ra, rb, rk, rfd) = init_lane(rng);
                                lane_a[i] = ra;
                                lane_b[i] = rb;
                                lane_k[i] = rk;
                                lanes[i] = rfd;
                            }
                        } else {
                            quad_pool.insert(quad_key, (a, b, quad_sign, lhs_terms));
                        }
                    }
                    Deg3Split::None => {}
                }
            }
        }
        let ok = fast_add_deg1_batch(fq, &h_arr, &mut lanes, step_x0, step_y0);
        for i in 0..W {
            if !ok[i] || lane_k[i] >= 500_000 {
                let (ra, rb, rk, rfd) = init_lane(rng);
                lane_a[i] = ra;
                lane_b[i] = rb;
                lane_k[i] = rk;
                lanes[i] = rfd;
            } else {
                lane_k[i] += 1;
            }
        }
    }

    let total_relations_verified = relations.len();
    let ops = fq.cnt.snapshot().sub(start);
    SmallPrimeCoverData {
        relations,
        lp_quad_merges,
        sieve_relations_found,
        total_relations_verified,
        ops,
    }
}
