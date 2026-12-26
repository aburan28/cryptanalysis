#![forbid(unsafe_code)]

use crate::poly_semaev::{
    GagTopology, MAX_VARS, PolySystem, SparsePoly, build_separating_form,
};
use crate::{
    CanonicalRelation, SplitMix64, fp_add, fp_inv, fp_mul, fp_neg, fp_sqr, fp_sub,
    uni_roots_in_fp,
};

pub type Elem3 = [u64; 3];
pub type ExtPoint3 = Option<(Elem3, Elem3)>;

/// Cubic extension field `F_{p^3} = F_p[t] / (t^3 + c1 * t + c0)` (`c1 = 1`, `c0 in {1, 9}`).
#[derive(Clone, Copy, Debug)]
pub struct Fp3Field {
    pub p: u64,
    pub c0: u64,
    pub c1: u64,
    /// `t^k mod (t^3 + c1*t + c0)` for `k in 0..5`.
    pub tpow: [Elem3; 5],
}

impl Fp3Field {
    pub fn new(p: u64, c0: u64, c1: u64) -> Self {
        let neg_c0 = fp_neg(c0 % p, p);
        let neg_c1 = fp_neg(c1 % p, p);
        let tpow = [
            [1, 0, 0],
            [0, 1, 0],
            [0, 0, 1],
            [neg_c0, neg_c1, 0],
            [0, neg_c0, neg_c1],
        ];
        Self { p, c0: c0 % p, c1: c1 % p, tpow }
    }

    pub fn frozen_for_prime(p: u64) -> Self {
        match p {
            307 => Self::new(307, 1, 1),
            1009 => Self::new(1009, 9, 1),
            4099 => Self::new(4099, 1, 1),
            _ => panic!("unsupported Panel 2 prime {p}"),
        }
    }

    #[inline]
    pub fn zero(&self) -> Elem3 {
        [0, 0, 0]
    }

    #[inline]
    pub fn one(&self) -> Elem3 {
        [1, 0, 0]
    }

    #[inline]
    pub fn base(&self, x: u64) -> Elem3 {
        [x % self.p, 0, 0]
    }

    #[inline]
    pub fn is_zero(&self, a: Elem3) -> bool {
        a == [0, 0, 0]
    }

    #[inline]
    pub fn in_base_fp(&self, a: Elem3) -> bool {
        a[1] == 0 && a[2] == 0
    }

    #[inline]
    pub fn add(&self, a: Elem3, b: Elem3) -> Elem3 {
        [
            fp_add(a[0], b[0], self.p),
            fp_add(a[1], b[1], self.p),
            fp_add(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn sub(&self, a: Elem3, b: Elem3) -> Elem3 {
        [
            fp_sub(a[0], b[0], self.p),
            fp_sub(a[1], b[1], self.p),
            fp_sub(a[2], b[2], self.p),
        ]
    }

    #[inline]
    pub fn neg(&self, a: Elem3) -> Elem3 {
        [
            fp_neg(a[0], self.p),
            fp_neg(a[1], self.p),
            fp_neg(a[2], self.p),
        ]
    }

    #[inline]
    pub fn scale(&self, a: Elem3, c: u64) -> Elem3 {
        let cv = c % self.p;
        [
            fp_mul(a[0], cv, self.p),
            fp_mul(a[1], cv, self.p),
            fp_mul(a[2], cv, self.p),
        ]
    }

    pub fn mul(&self, a: Elem3, b: Elem3) -> Elem3 {
        let p = self.p;
        let mut conv = [0u64; 5];
        for i in 0..3 {
            if a[i] == 0 {
                continue;
            }
            for j in 0..3 {
                if b[j] != 0 {
                    conv[i + j] = fp_add(conv[i + j], fp_mul(a[i], b[j], p), p);
                }
            }
        }
        // t^3 = -c0 - c1*t, t^4 = -c0*t - c1*t^2
        let mut out = [conv[0], conv[1], conv[2]];
        if conv[3] != 0 {
            out[0] = fp_sub(out[0], fp_mul(conv[3], self.c0, p), p);
            out[1] = fp_sub(out[1], fp_mul(conv[3], self.c1, p), p);
        }
        if conv[4] != 0 {
            out[1] = fp_sub(out[1], fp_mul(conv[4], self.c0, p), p);
            out[2] = fp_sub(out[2], fp_mul(conv[4], self.c1, p), p);
        }
        out
    }

    pub fn sqr(&self, a: Elem3) -> Elem3 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: Elem3, mut exp: u64) -> Elem3 {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            base = self.sqr(base);
            exp >>= 1;
        }
        acc
    }

    pub fn q(&self) -> u64 {
        self.p * self.p * self.p
    }

    /// Multiplicative inverse in `F_{p^3}` via norm `N(a) = a * a^p * a^{p^2} in F_p^*`.
    pub fn inv(&self, a: Elem3) -> Elem3 {
        assert!(!self.is_zero(a), "inverse of zero in F_{{p^3}}");
        let p = self.p;
        let ap = self.pow(a, p);
        let ap2 = self.pow(ap, p);
        let conj = self.mul(ap, ap2);
        let norm = self.mul(a, conj);
        debug_assert!(self.in_base_fp(norm) && norm[0] != 0);
        self.scale(conj, fp_inv(norm[0], p))
    }

    pub fn is_square(&self, a: Elem3) -> bool {
        self.is_zero(a) || self.pow(a, (self.q() - 1) / 2) == self.one()
    }

    /// Deterministic Tonelli-Shanks square root over `F_{p^3}`, normalized to `min(y, -y)`.
    pub fn sqrt(&self, a: Elem3) -> Option<Elem3> {
        if self.is_zero(a) {
            return Some(self.zero());
        }
        if !self.is_square(a) {
            return None;
        }
        let q = self.q();
        if q % 4 == 3 {
            let r = self.pow(a, (q + 1) / 4);
            let nr = self.neg(r);
            return Some(r.min(nr));
        }
        let mut odd_q = q - 1;
        let mut s = 0u32;
        while odd_q.is_multiple_of(2) {
            odd_q /= 2;
            s += 1;
        }
        let mut rng = SplitMix64::new(0xA5A5_F303_2026_1223 ^ self.p);
        let z = loop {
            let cand = [
                rng.next_range(self.p),
                rng.next_range(self.p),
                rng.next_range(self.p),
            ];
            if !self.is_zero(cand) && !self.is_square(cand) {
                break cand;
            }
        };
        let mut m = s;
        let mut c = self.pow(z, odd_q);
        let mut t = self.pow(a, odd_q);
        let mut r = self.pow(a, odd_q.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut t2 = self.sqr(t);
            while t2 != self.one() {
                t2 = self.sqr(t2);
                i += 1;
            }
            let mut b = c;
            for _ in 0..(m - i - 1) {
                b = self.sqr(b);
            }
            m = i;
            c = self.sqr(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        let nr = self.neg(r);
        Some(r.min(nr))
    }

    pub fn random_elem(&self, rng: &mut SplitMix64) -> Elem3 {
        [
            rng.next_range(self.p),
            rng.next_range(self.p),
            rng.next_range(self.p),
        ]
    }
}

/// Non-singular short-Weierstrass curve `y^2 = x^3 + a*x + b` over `F_{p^3}` with cached `F_p`-abscissa factor base.
#[derive(Clone, Debug)]
pub struct ExtCurve3 {
    pub f: Fp3Field,
    pub a: Elem3,
    pub b: Elem3,
    pub fb_lifts: Vec<Option<(Elem3, Elem3)>>,
    pub fb_points: Vec<(u64, (Elem3, Elem3))>,
}

impl ExtCurve3 {
    pub fn try_new(f: Fp3Field, a: Elem3, b: Elem3) -> Option<Self> {
        // Need non-zero non-base-field curve coefficients so Weil descent is genuinely 3-dimensional,
        // and non-singular discriminant 4*a^3 + 27*b^2 != 0 with j not in {0, 1728}.
        if f.in_base_fp(a) && f.in_base_fp(b) {
            return None;
        }
        let a3 = f.mul(f.sqr(a), a);
        let b2 = f.sqr(b);
        let disc = f.add(f.scale(a3, 4), f.scale(b2, 27));
        if f.is_zero(disc) || f.is_zero(a) || f.is_zero(b) {
            return None;
        }
        let mut fb_lifts = Vec::with_capacity(f.p as usize);
        let mut fb_points = Vec::new();
        for x in 0..f.p {
            let xe = f.base(x);
            let rhs = f.add(f.add(f.mul(f.sqr(xe), xe), f.mul(a, xe)), b);
            let pt = f.sqrt(rhs).map(|y| (xe, y));
            if let Some(p_aff) = pt
                && !f.is_zero(p_aff.1)
            {
                // Keep non-2-torsion F_p-abscissa points in factor base (or all F_p lifts; check y != 0 avoids 2-torsion ambiguity)
                fb_points.push((x, p_aff));
            }
            fb_lifts.push(pt);
        }
        // Note: also include any y == 0 F_p-abscissa point in fb_points if present so factor base equals {P in E(F_{p^3}) : x(P) in F_p}!
        let mut full_fb = Vec::with_capacity(fb_points.len() + 3);
        for (x, opt) in fb_lifts.iter().copied().enumerate() {
            if let Some(pt) = opt {
                full_fb.push((x as u64, pt));
            }
        }
        Some(Self { f, a, b, fb_lifts, fb_points: full_fb })
    }

    pub fn sample_curve_and_planted_target(
        f: Fp3Field,
        rng: &mut SplitMix64,
    ) -> (Self, (Elem3, Elem3), [u64; 3]) {
        let curve = loop {
            let a = f.random_elem(rng);
            let b = f.random_elem(rng);
            if let Some(c) = Self::try_new(f, a, b) {
                break c;
            }
        };
        let n_fb = curve.fb_points.len();
        assert!(n_fb >= 16);
        loop {
            let mut idxs = [0usize; 3];
            idxs[0] = rng.next_range(n_fb as u64) as usize;
            idxs[1] = rng.next_range(n_fb as u64) as usize;
            idxs[2] = rng.next_range(n_fb as u64) as usize;
            if idxs[0] == idxs[1] || idxs[1] == idxs[2] || idxs[0] == idxs[2] {
                continue;
            }
            let p0 = if rng.next_u64() & 1 == 1 {
                curve.neg(Some(curve.fb_points[idxs[0]].1))
            } else {
                Some(curve.fb_points[idxs[0]].1)
            };
            let p1 = if rng.next_u64() & 1 == 1 {
                curve.neg(Some(curve.fb_points[idxs[1]].1))
            } else {
                Some(curve.fb_points[idxs[1]].1)
            };
            let p2 = if rng.next_u64() & 1 == 1 {
                curve.neg(Some(curve.fb_points[idxs[2]].1))
            } else {
                Some(curve.fb_points[idxs[2]].1)
            };
            let Some(p01) = curve.add(p0, p1) else {
                continue;
            };
            let Some(p12) = curve.add(p1, p2) else {
                continue;
            };
            let Some(r_pt) = curve.add(Some(p01), p2) else {
                continue;
            };
            if p01.0 == p2.unwrap().0 || p12.0 == p0.unwrap().0 {
                continue;
            }
            let mut planted_xs = [
                curve.fb_points[idxs[0]].0,
                curve.fb_points[idxs[1]].0,
                curve.fb_points[idxs[2]].0,
            ];
            planted_xs.sort_unstable();
            return (curve, r_pt, planted_xs);
        }
    }

    pub fn rhs(&self, x: Elem3) -> Elem3 {
        self.f.add(
            self.f.add(self.f.mul(self.f.sqr(x), x), self.f.mul(self.a, x)),
            self.b,
        )
    }

    pub fn on_curve(&self, pt: ExtPoint3) -> bool {
        match pt {
            None => true,
            Some((x, y)) => self.f.sqr(y) == self.rhs(x),
        }
    }

    pub fn neg(&self, pt: ExtPoint3) -> ExtPoint3 {
        pt.map(|(x, y)| (x, self.f.neg(y)))
    }

    pub fn add(&self, p1: ExtPoint3, p2: ExtPoint3) -> ExtPoint3 {
        let (Some((x1, y1)), Some((x2, y2))) = (p1, p2) else {
            return p1.or(p2);
        };
        let f = &self.f;
        let lam = if x1 == x2 {
            if f.is_zero(f.add(y1, y2)) {
                return None;
            }
            let num = f.add(f.scale(f.sqr(x1), 3), self.a);
            let den = f.inv(f.scale(y1, 2));
            f.mul(num, den)
        } else {
            let num = f.sub(y2, y1);
            let den = f.inv(f.sub(x2, x1));
            f.mul(num, den)
        };
        let x3 = f.sub(f.sub(f.sqr(lam), x1), x2);
        let y3 = f.sub(f.mul(lam, f.sub(x1, x3)), y1);
        Some((x3, y3))
    }

    #[inline]
    pub fn fb_point(&self, x: u64) -> ExtPoint3 {
        self.fb_lifts.get((x % self.f.p) as usize).copied().flatten()
    }
}

// ---- Symbolic F_{p^3}-valued polynomials (`[SparsePoly; 3]`) and Weil descent ----

type ExtPoly3 = [SparsePoly; 3];

fn e_const(f: &Fp3Field, c: Elem3) -> ExtPoly3 {
    [
        SparsePoly::constant(c[0], f.p),
        SparsePoly::constant(c[1], f.p),
        SparsePoly::constant(c[2], f.p),
    ]
}

fn e_base_var(idx: usize) -> ExtPoly3 {
    [SparsePoly::var(idx), SparsePoly::zero(), SparsePoly::zero()]
}

fn e_ext_wire(first_idx: usize) -> ExtPoly3 {
    [
        SparsePoly::var(first_idx),
        SparsePoly::var(first_idx + 1),
        SparsePoly::var(first_idx + 2),
    ]
}

fn e_add(f: &Fp3Field, a: &ExtPoly3, b: &ExtPoly3) -> ExtPoly3 {
    [
        a[0].add(&b[0], f.p),
        a[1].add(&b[1], f.p),
        a[2].add(&b[2], f.p),
    ]
}

fn e_sub(f: &Fp3Field, a: &ExtPoly3, b: &ExtPoly3) -> ExtPoly3 {
    [
        a[0].sub(&b[0], f.p),
        a[1].sub(&b[1], f.p),
        a[2].sub(&b[2], f.p),
    ]
}

fn e_scale(f: &Fp3Field, a: &ExtPoly3, s: u64) -> ExtPoly3 {
    [
        a[0].scale(s, f.p),
        a[1].scale(s, f.p),
        a[2].scale(s, f.p),
    ]
}

fn e_mul(f: &Fp3Field, a: &ExtPoly3, b: &ExtPoly3) -> ExtPoly3 {
    let p = f.p;
    let mut conv: [SparsePoly; 5] = std::array::from_fn(|_| SparsePoly::zero());
    for i in 0..3 {
        if a[i].terms.is_empty() {
            continue;
        }
        for j in 0..3 {
            if !b[j].terms.is_empty() {
                conv[i + j] = conv[i + j].add(&a[i].mul(&b[j], p), p);
            }
        }
    }
    let mut out: [SparsePoly; 3] = std::array::from_fn(|_| SparsePoly::zero());
    for (k, ck) in conv.iter().enumerate() {
        if ck.terms.is_empty() {
            continue;
        }
        for (j, &r) in f.tpow[k].iter().enumerate() {
            if r != 0 {
                out[j] = out[j].add(&ck.scale(r, p), p);
            }
        }
    }
    out
}

fn s3_ext_coeffs(
    f: &Fp3Field,
    curve: &ExtCurve3,
    x1: &ExtPoly3,
    x2: &ExtPoly3,
) -> (ExtPoly3, ExtPoly3, ExtPoly3) {
    let a = e_const(f, curve.a);
    let b = e_const(f, curve.b);
    let diff = e_sub(f, x1, x2);
    let a_c = e_mul(f, &diff, &diff);
    let sum = e_add(f, x1, x2);
    let prod = e_mul(f, x1, x2);
    let inner = e_add(f, &e_mul(f, &sum, &e_add(f, &prod, &a)), &e_scale(f, &b, 2));
    let b_c = e_scale(f, &inner, fp_neg(2, f.p));
    let pa = e_sub(f, &prod, &a);
    let c_c = e_sub(f, &e_mul(f, &pa, &pa), &e_scale(f, &e_mul(f, &b, &sum), 4));
    (a_c, b_c, c_c)
}

fn s3_ext(f: &Fp3Field, curve: &ExtCurve3, x1: &ExtPoly3, x2: &ExtPoly3, x3: &ExtPoly3) -> ExtPoly3 {
    let (a_c, b_c, c_c) = s3_ext_coeffs(f, curve, x1, x2);
    let x3_sq = e_mul(f, x3, x3);
    e_add(f, &e_add(f, &e_mul(f, &a_c, &x3_sq), &e_mul(f, &b_c, x3)), &c_c)
}

/// Builds the Weil-descended `E(F_{p^3})` `n = m = 3` system over `F_p` for `topology`.
pub fn build_weil_fp3_system(
    curve: &ExtCurve3,
    x_r: Elem3,
    topology: GagTopology,
    lin_coeffs: &[u64],
) -> PolySystem {
    let f = &curve.f;
    let p = f.p;
    let base = topology.base_kind();
    let has_wire = base != GagTopology::Monolithic;
    let nv = if has_wire { 7 } else { 4 };
    assert!(lin_coeffs.len() >= nv - 1 && nv <= MAX_VARS);

    let x1 = e_base_var(0);
    let x2 = e_base_var(1);
    let x3 = e_base_var(2);
    let xr = e_const(f, x_r);

    let mut canon_polys: Vec<SparsePoly> = Vec::new();
    match base {
        GagTopology::Chain => {
            let u1 = e_ext_wire(3);
            let eq1 = s3_ext(f, curve, &x1, &x2, &u1);
            let eq2 = s3_ext(f, curve, &u1, &x3, &xr);
            for coord in eq1.into_iter().chain(eq2) {
                if !coord.terms.is_empty() {
                    canon_polys.push(coord);
                }
            }
        }
        GagTopology::BalancedTree => {
            let u1 = e_ext_wire(3);
            let eq1 = s3_ext(f, curve, &x2, &x3, &u1);
            let eq2 = s3_ext(f, curve, &x1, &u1, &xr);
            for coord in eq1.into_iter().chain(eq2) {
                if !coord.terms.is_empty() {
                    canon_polys.push(coord);
                }
            }
        }
        GagTopology::Monolithic => {
            // Contract wire u1 over F_{p^3} BEFORE Weil descent: S_4 = Res_{u1}(S_3(x1,x2,u1), S_3(x3,xR,u1)).
            let (a0, b0, c0) = s3_ext_coeffs(f, curve, &x1, &x2);
            let (a1, b1, c1) = s3_ext_coeffs(f, curve, &x3, &xr);
            let t1 = e_sub(f, &e_mul(f, &a0, &c1), &e_mul(f, &c0, &a1));
            let t2 = e_sub(f, &e_mul(f, &a0, &b1), &e_mul(f, &b0, &a1));
            let t3 = e_sub(f, &e_mul(f, &b0, &c1), &e_mul(f, &c0, &b1));
            let s4 = e_sub(f, &e_mul(f, &t1, &t1), &e_mul(f, &t2, &t3));
            for coord in s4 {
                if !coord.terms.is_empty() {
                    canon_polys.push(coord);
                }
            }
        }
        _ => unreachable!(),
    }

    if topology.is_reversed_aa() {
        let mut old_to_new = vec![0usize; nv];
        let mut names = vec![String::new(); nv];
        let mut outer_idx = vec![0usize; 3];
        for i in 0..3 {
            let new_pos = 2 - i;
            old_to_new[i] = new_pos;
            names[new_pos] = format!("x{}", i + 1);
            outer_idx[i] = new_pos;
        }
        if has_wire {
            for j in 0..3 {
                let new_pos = 3 + (2 - j);
                old_to_new[3 + j] = new_pos;
                names[new_pos] = format!("u1c{j}");
            }
        }
        old_to_new[nv - 1] = nv - 1;
        names[nv - 1] = "z".to_string();

        let mut polys: Vec<SparsePoly> =
            canon_polys.into_iter().map(|poly| poly.permute_vars(&old_to_new, p)).collect();
        polys.push(build_separating_form(nv, lin_coeffs, p));
        PolySystem { names, polys, p, m: 3, outer_var_indices: outer_idx }
    } else {
        let mut names = vec!["x1".to_string(), "x2".to_string(), "x3".to_string()];
        if has_wire {
            names.push("u1c0".to_string());
            names.push("u1c1".to_string());
            names.push("u1c2".to_string());
        }
        names.push("z".to_string());
        canon_polys.push(build_separating_form(nv, lin_coeffs, p));
        PolySystem {
            names,
            polys: canon_polys,
            p,
            m: 3,
            outer_var_indices: vec![0, 1, 2],
        }
    }
}

/// Lifts a candidate `F_p^3` abscissa triple `[x1, x2, x3]` to a canonical sorted signed relation on `E(F_{p^3})`.
pub fn lift_fp3_relation(
    curve: &ExtCurve3,
    mut xs: Vec<u64>,
    target: (Elem3, Elem3),
) -> Option<CanonicalRelation> {
    xs.sort_unstable();
    let mut pts = Vec::with_capacity(xs.len());
    for &x in &xs {
        pts.push(curve.fb_point(x)?);
    }
    let m = pts.len();
    for mask in 0..(1usize << m) {
        let mut acc: ExtPoint3 = None;
        let mut rel = Vec::with_capacity(m);
        for (i, &pt) in pts.iter().enumerate() {
            let neg_bit = (mask >> i) & 1 == 1;
            let sgn = if neg_bit { -1i8 } else { 1i8 };
            let signed_pt = if neg_bit { curve.neg(Some(pt)) } else { Some(pt) };
            acc = curve.add(acc, signed_pt);
            rel.push((xs[i], sgn));
        }
        if acc == Some(target) {
            return Some(rel);
        }
    }
    None
}

/// Fast exact `O(|F|)` group-law + `[t^1, t^2]` linear-`e_2` elimination enumerator for `m = 3`
/// decompositions `R = +/- P_1 +/- P_2 +/- P_3` with `x(P_i) in F_p` on `E(F_{p^3})`.
pub fn enumerate_fp3_m3_exact(curve: &ExtCurve3, target: (Elem3, Elem3)) -> Vec<CanonicalRelation> {
    let f = &curve.f;
    let p = f.p;
    let a2 = f.sqr(curve.a);
    let mut cand_triples: Vec<[u64; 3]> = Vec::new();

    for &(x3, pt3) in &curve.fb_points {
        for s3 in [false, true] {
            let p3_signed = if s3 { curve.neg(Some(pt3)) } else { Some(pt3) };
            let rem = curve.add(Some(target), curve.neg(p3_signed));
            let Some((q, _)) = rem else {
                // R - s3*P3 = O  <=>  s1*P1 + s2*P2 = O  <=>  x1 == x2 in F
                for &(x1, _) in &curve.fb_points {
                    let mut tr = [x1, x1, x3];
                    tr.sort_unstable();
                    cand_triples.push(tr);
                }
                continue;
            };

            // Solve S_3^{sym}(e1, e2, q) = 0 for (e1, e2) in F_p^2:
            // e2^2 + q^2 * e1^2 - 2*q*(e1*e2) - (4*q^2 + 2*a)*e2 - (2*a*q + 4*b)*e1 + (a^2 - 4*b*q) = 0.
            let q2 = f.sqr(q);
            let u = f.add(f.scale(q2, 4), f.scale(curve.a, 2));
            let v = f.add(f.scale(f.mul(curve.a, q), 2), f.scale(curve.b, 4));
            let w = f.sub(a2, f.scale(f.mul(curve.b, q), 4));

            // For k in {1, 2}: L_k(e1) * e2 + Q_k(e1) = 0 (mod p), where
            // L_k(e1) = -u[k] + (-2*q[k])*e1
            // Q_k(e1) = w[k] + (-v[k])*e1 + q2[k]*e1^2
            let l1 = [fp_neg(u[1], p), fp_neg(fp_mul(2, q[1], p), p)];
            let l2 = [fp_neg(u[2], p), fp_neg(fp_mul(2, q[2], p), p)];
            let q_poly1 = [w[1], fp_neg(v[1], p), q2[1]];
            let q_poly2 = [w[2], fp_neg(v[2], p), q2[2]];

            let c_cubic = crate::uni_sub(
                &crate::uni_mul(&l1, &q_poly2, p),
                &crate::uni_mul(&l2, &q_poly1, p),
                p,
            );

            let check_e1 = |e1: u64, out: &mut Vec<[u64; 3]>| {
                let l1v = fp_add(l1[0], fp_mul(l1[1], e1, p), p);
                let l2v = fp_add(l2[0], fp_mul(l2[1], e1, p), p);
                let q1v = crate::uni_eval(&q_poly1, e1, p);
                let q2v = crate::uni_eval(&q_poly2, e1, p);

                let mut e2_cands = Vec::with_capacity(2);
                if l1v != 0 {
                    let e2 = fp_mul(fp_neg(q1v, p), fp_inv(l1v, p), p);
                    if fp_add(fp_mul(l2v, e2, p), q2v, p) == 0 {
                        e2_cands.push(e2);
                    }
                } else if q1v == 0 {
                    if l2v != 0 {
                        e2_cands.push(fp_mul(fp_neg(q2v, p), fp_inv(l2v, p), p));
                    } else if q2v == 0 {
                        // Solve k = 0 quadratic: e2^2 + (-u[0] - 2*q[0]*e1)*e2 + (w[0] - v[0]*e1 + q2[0]*e1^2) = 0
                        let b0 = fp_neg(fp_add(u[0], fp_mul(2, fp_mul(q[0], e1, p), p), p), p);
                        let c0 = fp_add(
                            fp_sub(w[0], fp_mul(v[0], e1, p), p),
                            fp_mul(q2[0], fp_sqr(e1, p), p),
                            p,
                        );
                        let disc = fp_sub(fp_sqr(b0, p), fp_mul(4, c0, p), p);
                        if let Some(s) = crate::fp_sqrt(disc, p) {
                            let inv2 = fp_inv(2, p);
                            e2_cands.push(fp_mul(fp_sub(s, b0, p), inv2, p));
                            e2_cands.push(fp_mul(fp_sub(fp_neg(s, p), b0, p), inv2, p));
                        }
                    }
                }

                for e2 in e2_cands {
                    // Check k = 0 coordinate
                    let b0 = fp_neg(fp_add(u[0], fp_mul(2, fp_mul(q[0], e1, p), p), p), p);
                    let c0 = fp_add(
                        fp_sub(w[0], fp_mul(v[0], e1, p), p),
                        fp_mul(q2[0], fp_sqr(e1, p), p),
                        p,
                    );
                    let res0 = fp_add(fp_add(fp_sqr(e2, p), fp_mul(b0, e2, p), p), c0, p);
                    if res0 != 0 {
                        continue;
                    }
                    // Recover x1, x2 in F_p from x^2 - e1*x + e2 = 0
                    let disc_x = fp_sub(fp_sqr(e1, p), fp_mul(4, e2, p), p);
                    if let Some(sx) = crate::fp_sqrt(disc_x, p) {
                        let inv2 = fp_inv(2, p);
                        let x1 = fp_mul(fp_add(e1, sx, p), inv2, p);
                        let x2 = fp_mul(fp_sub(e1, sx, p), inv2, p);
                        let mut tr = [x1, x2, x3];
                        tr.sort_unstable();
                        out.push(tr);
                    }
                }
            };

            if !c_cubic.is_empty() {
                for e1 in uni_roots_in_fp(&c_cubic, p) {
                    check_e1(e1, &mut cand_triples);
                }
            } else {
                // Degenerate proportional [t^1], [t^2] equations: substitute into k = 0 or scan F_p.
                let l_nonempty = if l1 != [0, 0] {
                    Some((&l1, &q_poly1))
                } else if l2 != [0, 0] {
                    Some((&l2, &q_poly2))
                } else {
                    None
                };
                if let Some((lk, qk)) = l_nonempty {
                    let l0 = [fp_neg(u[0], p), fp_neg(fp_mul(2, q[0], p), p)];
                    let q0 = [w[0], fp_neg(v[0], p), q2[0]];
                    // Q_k^2 - L_k * L_0 * Q_k + L_k^2 * Q_0 = 0
                    let t_a = crate::uni_mul(qk, qk, p);
                    let t_b = crate::uni_mul(&crate::uni_mul(lk, &l0, p), qk, p);
                    let t_c = crate::uni_mul(&crate::uni_mul(lk, lk, p), &q0, p);
                    let d_quartic = crate::uni_sub(&crate::uni_sub(&t_a, &t_b, p), &crate::uni_sub(&[], &t_c, p), p);
                    if !d_quartic.is_empty() {
                        for e1 in uni_roots_in_fp(&d_quartic, p) {
                            check_e1(e1, &mut cand_triples);
                        }
                        for e1 in uni_roots_in_fp(lk, p) {
                            check_e1(e1, &mut cand_triples);
                        }
                    } else {
                        for e1 in 0..p {
                            check_e1(e1, &mut cand_triples);
                        }
                    }
                } else {
                    // Both l1 and l2 are identically 0 (e.g. q in F_p): scan x1 in fb_points directly!
                    for &(x1, pt1) in &curve.fb_points {
                        for s1 in [false, true] {
                            let p1_signed = if s1 { curve.neg(Some(pt1)) } else { Some(pt1) };
                            if let Some((rem2_x, _)) = curve.add(rem, curve.neg(p1_signed))
                                && f.in_base_fp(rem2_x)
                            {
                                let mut tr = [x1, rem2_x[0], x3];
                                tr.sort_unstable();
                                cand_triples.push(tr);
                            }
                        }
                    }
                }
            }
        }
    }

    cand_triples.sort_unstable();
    cand_triples.dedup();
    let mut rels: Vec<CanonicalRelation> = cand_triples
        .into_iter()
        .filter_map(|tr| lift_fp3_relation(curve, tr.to_vec(), target))
        .collect();
    rels.sort();
    rels.dedup();
    rels
}

/// Reference `O(|F|^2)` pair-sweep enumerator on `E(F_{p^3})` for unit-test cross-checking.
pub fn enumerate_fp3_m3_bruteforce_pairs(
    curve: &ExtCurve3,
    target: (Elem3, Elem3),
) -> Vec<CanonicalRelation> {
    let f = &curve.f;
    let n = curve.fb_points.len();
    let mut cand_triples: Vec<[u64; 3]> = Vec::new();
    for i in 0..n {
        let (x1, pt1) = curve.fb_points[i];
        for s1 in [false, true] {
            let p1 = if s1 { curve.neg(Some(pt1)) } else { Some(pt1) };
            let r1 = curve.add(Some(target), curve.neg(p1));
            for &(x2, pt2) in curve.fb_points.iter().skip(i) {
                for s2 in [false, true] {
                    let p2 = if s2 { curve.neg(Some(pt2)) } else { Some(pt2) };
                    if let Some((qx, _)) = curve.add(r1, curve.neg(p2))
                        && f.in_base_fp(qx)
                    {
                        let mut tr = [x1, x2, qx[0]];
                        tr.sort_unstable();
                        cand_triples.push(tr);
                    }
                }
            }
        }
    }
    cand_triples.sort_unstable();
    cand_triples.dedup();
    let mut rels: Vec<CanonicalRelation> = cand_triples
        .into_iter()
        .filter_map(|tr| lift_fp3_relation(curve, tr.to_vec(), target))
        .collect();
    rels.sort();
    rels.dedup();
    rels
}
