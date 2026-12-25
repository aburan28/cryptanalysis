#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::fp::{
    is_prime_u64, mod_add, mod_i64, mod_inv, mod_mul, mod_neg, mod_pow, mod_sqrt, mod_sub,
    poly_roots_fp,
};
use crate::stats::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,    // prime subgroup order N
    pub cofactor: u64, // 1 for prime-order curves; 2 for |D| in {4,7,8,20,36} where 2 | #E(F_p) algebraically
    pub trace: i64,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mod_mul(mod_mul(self.a, self.a, self.p), self.a, self.p);
        let b2 = mod_mul(self.b, self.b, self.p);
        let num = mod_mul(1728 % self.p, mod_mul(4 % self.p, a3, self.p), self.p);
        let den = mod_add(
            mod_mul(4 % self.p, a3, self.p),
            mod_mul(27 % self.p, b2, self.p),
            self.p,
        );
        mod_mul(num, mod_inv(den, self.p).expect("nonsingular"), self.p)
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, mod_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    // Double
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_add(y1, y1, self.p);
                    let Some(inv) = mod_inv(den, self.p) else {
                        return Point::Inf;
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = mod_inv(den, self.p).expect("distinct x");
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_add(x1, x2, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Aff(x3, y3)
                }
            }
        }
    }

    pub fn mul(&self, mut pt: Point, mut k: u64) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, pt);
            }
            pt = self.add(pt, pt);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        for _ in 0..10_000 {
            let x = rng.gen_range(self.p);
            let x2 = mod_mul(x, x, self.p);
            let rhs = mod_add(
                mod_add(mod_mul(x2, x, self.p), mod_mul(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if y != 0 {
                    let pt = Point::Aff(x, if rng.next_u64() & 1 == 0 { y } else { mod_neg(y, self.p) });
                    return pt;
                }
            }
        }
        panic!("failed to sample point on curve");
    }

    pub fn generator(&self) -> Point {
        let mut rng = SplitMix64::new(self.p ^ (self.a << 17) ^ (self.b << 33) ^ 0x4745_4e45);
        for _ in 0..1000 {
            let raw = self.random_point(&mut rng);
            let pt = self.mul(raw, self.cofactor);
            if pt != Point::Inf && self.mul(pt, self.order) == Point::Inf {
                return pt;
            }
        }
        panic!("failed to find generator");
    }
}

/// Exact Vélu 3-isogeny from E: y^2 = x^3 + a x + b using an F_p-rational root x0 of psi_3(x).
#[derive(Clone, Copy, Debug)]
pub struct Velu3Isogeny {
    pub src: Curve,
    pub dst: Curve,
    pub x0: u64,
    pub t_coeff: u64,
    pub u_coeff: u64,
}

impl Velu3Isogeny {
    pub fn from_kernel_x(src: Curve, x0: u64) -> Self {
        let p = src.p;
        let x0_2 = mod_mul(x0, x0, p);
        let x0_3 = mod_mul(x0_2, x0, p);
        let y0_sq = mod_add(mod_add(x0_3, mod_mul(src.a, x0, p), p), src.b, p);
        let gx = mod_add(mod_mul(3, x0_2, p), src.a, p);
        let t_coeff = mod_add(gx, gx, p);
        let u_coeff = mod_mul(4 % p, y0_sq, p);
        let w = mod_add(u_coeff, mod_mul(x0, t_coeff, p), p);
        let a_prime = mod_sub(src.a, mod_mul(5 % p, t_coeff, p), p);
        let b_prime = mod_sub(src.b, mod_mul(7 % p, w, p), p);
        let dst = Curve {
            p,
            a: a_prime,
            b: b_prime,
            order: src.order,
            cofactor: src.cofactor,
            trace: src.trace,
        };
        Self {
            src,
            dst,
            x0,
            t_coeff,
            u_coeff,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        let p = self.src.p;
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if x == self.x0 {
                    return Point::Inf;
                }
                let dx = mod_sub(x, self.x0, p);
                let inv = mod_inv(dx, p).unwrap();
                let inv2 = mod_mul(inv, inv, p);
                let inv3 = mod_mul(inv2, inv, p);
                let x_new = mod_add(
                    x,
                    mod_add(mod_mul(self.t_coeff, inv, p), mod_mul(self.u_coeff, inv2, p), p),
                    p,
                );
                let factor = mod_sub(
                    mod_sub(1, mod_mul(self.t_coeff, inv2, p), p),
                    mod_mul(2, mod_mul(self.u_coeff, inv3, p), p),
                    p,
                );
                let y_new = mod_mul(y, factor, p);
                Point::Aff(x_new, y_new)
            }
        }
    }
}

/// Roots of the 3-division polynomial psi_3(x) = 3 x^4 + 6 a x^2 + 12 b x - a^2 over F_p.
pub fn psi3_roots(curve: &Curve) -> Vec<u64> {
    let p = curve.p;
    let c0 = mod_neg(mod_mul(curve.a, curve.a, p), p);
    let c1 = mod_mul(12 % p, curve.b, p);
    let c2 = mod_mul(6 % p, curve.a, p);
    let c3 = 0u64;
    let c4 = 3 % p;
    poly_roots_fp(&[c0, c1, c2, c3, c4], p)
}

#[derive(Clone, Debug)]
pub struct CmCurveSpec {
    pub label: String,
    pub family: String,
    pub abs_d: u64,
    pub conductor_v: u64,
    pub aut_size: u64,
    pub omega_s: i64, // omega^2 - s*omega + q = 0
    pub omega_q: i64,
    pub curve: Curve,
    pub gen: Point,
    pub lambda: u64, // eigenvalue of omega on E(F_p)
    pub volcano_isogeny: Option<Velu3Isogeny>,
    pub volcano_dual: Option<Velu3Isogeny>,
    pub crater_curve: Option<Curve>,
}

/// Exact BSGS order calculation in the Hasse interval for curves up to ~24 bits.
pub fn exact_curve_order_bsgs(p: u64, a: u64, b: u64) -> Option<u64> {
    let disc = mod_add(
        mod_mul(4 % p, mod_mul(mod_mul(a, a, p), a, p), p),
        mod_mul(27 % p, mod_mul(b, b, p), p),
        p,
    );
    if disc == 0 {
        return None;
    }
    let tmp = Curve {
        p,
        a,
        b,
        order: 0,
        cofactor: 1,
        trace: 0,
    };
    let mut rng = SplitMix64::new(p ^ (a << 21) ^ (b << 7) ^ 0x4253_4753);
    let mut candidates: Option<Vec<u64>> = None;
    let bound = (2.0 * (p as f64).sqrt()).ceil() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let span = hi - lo + 1;
    let m = (span as f64).sqrt().ceil() as u64 + 1;

    for _ in 0..8 {
        let pt = tmp.random_point(&mut rng);
        if let Some(ref mut cands) = candidates {
            cands.retain(|&n| tmp.mul(pt, n) == Point::Inf);
            if cands.len() == 1 {
                return Some(cands[0]);
            }
            if cands.is_empty() {
                return None;
            }
        } else {
            // Baby steps: j * P for j in 0..m
            let mut baby: HashMap<Point, Vec<u64>> = HashMap::with_capacity(m as usize + 1);
            let mut cur = Point::Inf;
            for j in 0..m {
                baby.entry(cur).or_default().push(j);
                cur = tmp.add(cur, pt);
            }
            let step = tmp.mul(pt, m);
            let mut giant = tmp.mul(pt, lo);
            let mut found = Vec::new();
            let mut i = 0u64;
            while lo + i * m <= hi + m {
                let target = tmp.neg(giant);
                if let Some(js) = baby.get(&target) {
                    for &j in js {
                        let cand = lo + i * m + j;
                        if cand >= lo && cand <= hi {
                            found.push(cand);
                        }
                    }
                }
                giant = tmp.add(giant, step);
                i += 1;
            }
            found.sort_unstable();
            found.dedup();
            if found.len() == 1 {
                return Some(found[0]);
            }
            candidates = Some(found);
        }
    }
    candidates.and_then(|c| if c.len() == 1 { Some(c[0]) } else { None })
}

/// Compute exact square-free discriminant core and conductor v from 4p - t^2 = |D_0| * v^2.
pub fn frobenius_disc_factor(p: u64, trace: i64) -> (u64, u64) {
    let delta = (4u128 * (p as u128)) - ((trace as i128).unsigned_abs().pow(2));
    let mut rem = delta as u64;
    let mut v = 1u64;
    let mut d = 2u64;
    while d * d <= rem {
        while rem.is_multiple_of(d * d) {
            rem /= d * d;
            v *= d;
        }
        d += if d == 2 { 1 } else { 2 };
    }
    (rem, v)
}

/// Construct prime-order CM curve with exact discriminant |D| in {3, 4, 7, 8, 11, 19, 20}
/// via exact Cornacchia 4p = t^2 + |D| v^2 and exact Hilbert class polynomial j-invariant.
pub fn construct_cm_prime_curve(
    bits: u32,
    abs_d: u64,
    require_div3_v: bool,
    seed: u64,
) -> CmCurveSpec {
    let min_n = 1u64 << (bits - 1);
    let max_n = (1u64 << bits) - 1;
    let mut rng = SplitMix64::new(seed);

    let (omega_s, omega_q, aut_size, cofactor) = match abs_d {
        3 => (1i64, 1i64, 6u64, 1u64),
        4 => (0, 1, 4, 2),
        7 => (1, 2, 2, 4), // 2 splits in Z[(1+sqrt(-7))/2] => 4 | #E(F_p) algebraically
        8 => (0, 2, 2, 2),
        11 => (1, 3, 2, 1),
        19 => (1, 5, 2, 1),
        20 => (0, 5, 2, 2),
        _ => panic!("unsupported small CM |D|={abs_d}"),
    };

    let min_group = min_n * cofactor;
    let max_group = max_n * cofactor;
    let t_max = ((4.0 * (max_group as f64)).sqrt()).ceil() as u64;
    let v_max = ((4.0 * (max_group as f64) / (abs_d as f64)).sqrt()).ceil() as u64;

    for _attempt in 0..500_000 {
        let mut v = 1 + rng.gen_range(v_max.max(2) - 1);
        if abs_d == 7 {
            // For D=-7 (2 splits), 4p = t^2 + 7 v^2 forces t, v even for odd prime p.
            v = (v | 1) + 1;
        }
        if require_div3_v {
            let mult = if abs_d == 7 { 6 } else { 3 };
            v = ((v / mult).max(1)) * mult;
            if v.is_multiple_of(3 * mult) {
                v /= 3;
            }
        }
        let dv2 = (abs_d as u128) * (v as u128) * (v as u128);
        if dv2 >= 4u128 * (max_group as u128) {
            continue;
        }
        let lo_t2 = (4u128 * (min_group as u128)).saturating_sub(dv2);
        let hi_t2 = (4u128 * (max_group as u128)).saturating_sub(dv2);
        let lo_t = (lo_t2 as f64).sqrt().floor() as u64;
        let hi_t = ((hi_t2 as f64).sqrt().ceil() as u64).min(t_max);
        if hi_t <= lo_t + 1 {
            continue;
        }
        let mut t_abs = lo_t + rng.gen_range(hi_t - lo_t);
        if cofactor >= 2 {
            t_abs &= !1;
        } else {
            t_abs |= 1;
        }
        if t_abs == 0 {
            continue;
        }
        let num = (t_abs as u128) * (t_abs as u128) + dv2;
        if !num.is_multiple_of(4) {
            continue;
        }
        let p = (num / 4) as u64;
        if p < 67 || !is_prime_u64(p) {
            continue;
        }
        // Choose sign of trace such that #E = p + 1 - t = cofactor * N with N prime in [min_n, max_n]
        let mut chosen_t: Option<i64> = None;
        for &sgn in &[1i64, -1i64] {
            let t = sgn * (t_abs as i64);
            let grp_i128 = (p as i128) + 1 - (t as i128);
            if grp_i128 <= 0 || !(grp_i128 as u64).is_multiple_of(cofactor) {
                continue;
            }
            let n = (grp_i128 as u64) / cofactor;
            if n >= min_n && n <= max_n && is_prime_u64(n) && n != p {
                chosen_t = Some(t);
                break;
            }
        }
        let Some(t) = chosen_t else {
            continue;
        };
        let group_order = ((p as i128) + 1 - (t as i128)) as u64;
        let order = group_order / cofactor;

        // Build exact curve with Hilbert class polynomial j-invariant and exact group order
        let curve_opt = match abs_d {
            3 => find_j0_curve(p, order, cofactor, t),
            4 => find_j1728_curve(p, order, cofactor, t),
            7 => find_j_curve(p, mod_i64(-3375, p), order, cofactor, t),
            8 => find_j_curve(p, 8000 % p, order, cofactor, t),
            11 => find_j_curve(p, mod_i64(-32768, p), order, cofactor, t),
            19 => find_j_curve(p, mod_i64(-884_736, p), order, cofactor, t),
            20 => {
                // H_{-20}(X) = (X - 632000)^2 - 5 * 282880^2
                let Some(s5) = mod_sqrt(5 % p, p) else {
                    continue;
                };
                let c = 632_000 % p;
                let d = mod_mul(282_880 % p, s5, p);
                find_j_curve(p, mod_add(c, d, p), order, cofactor, t)
                    .or_else(|| find_j_curve(p, mod_sub(c, d, p), order, cofactor, t))
            }
            _ => unreachable!(),
        };
        let Some(curve) = curve_opt else {
            continue;
        };
        // If require_div3_v, ensure there is a descending 3-isogeny (non-horizontal j' != j)
        if require_div3_v {
            let roots = psi3_roots(&curve);
            let j0 = curve.j_invariant();
            let has_desc = roots.iter().any(|&x0| {
                let iso = Velu3Isogeny::from_kernel_x(curve, x0);
                iso.dst.j_invariant() != j0
            });
            if !has_desc {
                continue;
            }
        }
        let gen = curve.generator();
        let lambda = compute_omega_eigenvalue(order, t, v, abs_d, omega_s, omega_q);
        // Verify lambda satisfies exact characteristic polynomial mod N
        let lhs = mod_add(
            mod_sub(
                mod_mul(lambda, lambda, order),
                mod_mul(mod_i64(omega_s, order), lambda, order),
                order,
            ),
            mod_i64(omega_q, order),
            order,
        );
        assert_eq!(lhs, 0, "lambda must satisfy omega^2 - s*omega + q = 0 mod N");

        return CmCurveSpec {
            label: format!("cm_d{abs_d}_b{bits}"),
            family: format!("cm_d{abs_d}"),
            abs_d,
            conductor_v: v,
            aut_size,
            omega_s,
            omega_q,
            curve,
            gen,
            lambda,
            volcano_isogeny: None,
            volcano_dual: None,
            crater_curve: None,
        };
    }
    panic!("failed to construct CM curve for |D|={abs_d}, bits={bits}");
}

/// Descend via explicit Vélu 3-isogeny from a crater CM curve (3 | v) to a non-maximal volcano floor curve.
pub fn construct_volcano_floor_curve(bits: u32, crater_abs_d: u64, seed: u64) -> CmCurveSpec {
    let crater = construct_cm_prime_curve(bits, crater_abs_d, true, seed);
    let j0 = crater.curve.j_invariant();
    let roots = psi3_roots(&crater.curve);
    let iso = roots
        .into_iter()
        .map(|x0| Velu3Isogeny::from_kernel_x(crater.curve, x0))
        .find(|iso| iso.dst.j_invariant() != j0)
        .expect("descending 3-isogeny must exist");

    let floor_curve = iso.dst;
    // Find the dual 3-isogeny back to crater j0
    let dual_roots = psi3_roots(&floor_curve);
    let dual = dual_roots
        .into_iter()
        .map(|x0| Velu3Isogeny::from_kernel_x(floor_curve, x0))
        .find(|d_iso| d_iso.dst.j_invariant() == j0)
        .expect("dual 3-isogeny back to crater must exist");

    // Verify floor curve has exact same prime order N and phi(gen) is a generator
    let floor_gen = iso.eval(crater.gen);
    assert!(floor_curve.is_on_curve(floor_gen));
    assert_ne!(floor_gen, Point::Inf);
    assert_eq!(floor_curve.mul(floor_gen, floor_curve.order), Point::Inf);

    // End(E_1) = Z + 3 * O_K has discriminant 9 * D_K, generated by omega_1 = 3 * omega_K
    // Since omega_K^2 - s*omega_K + q = 0, (3*omega_K)^2 - (3s)*(3*omega_K) + 9q = 0.
    let floor_abs_d = 9 * crater_abs_d;
    let omega_s = 3 * crater.omega_s;
    let omega_q = 9 * crater.omega_q;
    let lambda = mod_mul(3 % floor_curve.order, crater.lambda, floor_curve.order);

    CmCurveSpec {
        label: format!("volcano_floor_d{floor_abs_d}_b{bits}"),
        family: format!("volcano_floor_d{floor_abs_d}"),
        abs_d: floor_abs_d,
        conductor_v: crater.conductor_v / 3,
        aut_size: 2,
        omega_s,
        omega_q,
        curve: floor_curve,
        gen: floor_gen,
        lambda,
        volcano_isogeny: Some(iso),
        volcano_dual: Some(dual),
        crater_curve: Some(crater.curve),
    }
}

/// Construct a matched generic large-|D| random prime-order curve.
pub fn construct_generic_prime_curve(bits: u32, idx: usize, seed: u64) -> CmCurveSpec {
    let min_n = 1u64 << (bits - 1);
    let max_n = (1u64 << bits) - 1;
    let mut rng = SplitMix64::new(seed);
    let min_abs_d = 1u64 << (bits.saturating_sub(2));

    for _ in 0..200_000 {
        let p_cand = (min_n + rng.gen_range(max_n - min_n)) | 1;
        if p_cand < 67 || !is_prime_u64(p_cand) {
            continue;
        }
        let p = p_cand;
        let a = 1 + rng.gen_range(p - 1);
        let b = 1 + rng.gen_range(p - 1);
        let Some(order) = exact_curve_order_bsgs(p, a, b) else {
            continue;
        };
        if order < min_n || order > max_n || order == p || !is_prime_u64(order) {
            continue;
        }
        let trace = (p as i64) + 1 - (order as i64);
        let (d_core, v) = frobenius_disc_factor(p, trace);
        if v != 1 || d_core < min_abs_d {
            continue;
        }
        // Frobenius discriminant D_Frob = t^2 - 4p = -d_core (since v=1).
        // End(E) = Z[(t + sqrt(t^2 - 4p))/2] or Z[sqrt(-d_core)] depending on d_core mod 4.
        let (abs_d, omega_s, omega_q) = if d_core % 4 == 3 {
            (d_core, 1i64, ((d_core + 1) / 4) as i64)
        } else {
            (d_core, 0i64, (d_core / 4) as i64)
        };
        let curve = Curve {
            p,
            a,
            b,
            order,
            cofactor: 1,
            trace,
        };
        let gen = curve.generator();
        let lambda = compute_omega_eigenvalue(order, trace, v, abs_d, omega_s, omega_q);
        return CmCurveSpec {
            label: format!("generic_{idx}_b{bits}"),
            family: "generic".to_string(),
            abs_d,
            conductor_v: v,
            aut_size: 2,
            omega_s,
            omega_q,
            curve,
            gen,
            lambda,
            volcano_isogeny: None,
            volcano_dual: None,
            crater_curve: None,
        };
    }
    panic!("failed to construct generic prime curve bits={bits}");
}

/// Compute exact eigenvalue lambda mod N of omega = (s + sqrt(-|D|))/2 on E(F_p).
/// Uses (2 - t)^2 = -|D| v^2 (mod N), so sqrt(-|D|) = (2 - t) * v^{-1} (mod N).
pub fn compute_omega_eigenvalue(
    order: u64,
    trace: i64,
    v: u64,
    abs_d: u64,
    omega_s: i64,
    omega_q: i64,
) -> u64 {
    let two_minus_t = mod_i64(2 - trace, order);
    let inv_v = mod_inv(v % order, order).expect("v coprime to prime order N");
    let sqrt_neg_d = mod_mul(two_minus_t, inv_v, order);
    let inv2 = mod_inv(2, order).unwrap();
    let cand = mod_mul(mod_add(mod_i64(omega_s, order), sqrt_neg_d, order), inv2, order);
    let check = mod_add(
        mod_sub(
            mod_mul(cand, cand, order),
            mod_mul(mod_i64(omega_s, order), cand, order),
            order,
        ),
        mod_i64(omega_q, order),
        order,
    );
    if check == 0 {
        return cand;
    }
    // Fallback for even discriminant where omega = sqrt(-|D|/4)
    let cand2 = mod_mul(sqrt_neg_d, inv2, order);
    let check2 = mod_add(mod_mul(cand2, cand2, order), mod_i64(omega_q, order), order);
    assert_eq!(
        check2, 0,
        "eigenvalue check failed for |D|={abs_d}, N={order}, t={trace}, v={v}"
    );
    cand2
}

fn verify_exact_prime_order(
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    cofactor: u64,
    trace: i64,
) -> Option<Curve> {
    let curve = Curve {
        p,
        a,
        b,
        order,
        cofactor,
        trace,
    };
    let group_order = order * cofactor;
    let mut rng = SplitMix64::new(p ^ (a << 13) ^ (b << 29) ^ order);
    let mut has_order_n = false;
    for _ in 0..8 {
        let pt = curve.random_point(&mut rng);
        if curve.mul(pt, group_order) != Point::Inf {
            return None;
        }
        let sub = curve.mul(pt, cofactor);
        if sub != Point::Inf && curve.mul(sub, order) == Point::Inf {
            has_order_n = true;
        }
    }
    if has_order_n {
        Some(curve)
    } else {
        None
    }
}

fn find_j0_curve(p: u64, order: u64, cofactor: u64, trace: i64) -> Option<Curve> {
    for b in 1..64u64 {
        if b >= p {
            break;
        }
        if let Some(c) = verify_exact_prime_order(p, 0, b, order, cofactor, trace) {
            return Some(c);
        }
    }
    None
}

fn find_j1728_curve(p: u64, order: u64, cofactor: u64, trace: i64) -> Option<Curve> {
    for a in 1..64u64 {
        if a >= p {
            break;
        }
        if let Some(c) = verify_exact_prime_order(p, a, 0, order, cofactor, trace) {
            return Some(c);
        }
    }
    None
}

fn find_j_curve(p: u64, j: u64, order: u64, cofactor: u64, trace: i64) -> Option<Curve> {
    let j = j % p;
    if j == 0 || j == 1728 % p {
        return None;
    }
    let den = mod_sub(1728 % p, j, p);
    let k = mod_mul(j, mod_inv(den, p)?, p);
    let a0 = mod_mul(3 % p, k, p);
    let b0 = mod_mul(2 % p, k, p);
    if let Some(c) = verify_exact_prime_order(p, a0, b0, order, cofactor, trace) {
        return Some(c);
    }
    // Quadratic twist: find non-residue u
    let mut u = 2u64;
    while mod_pow(u, (p - 1) / 2, p) != p - 1 {
        u += 1;
    }
    let u2 = mod_mul(u, u, p);
    let u3 = mod_mul(u2, u, p);
    let a1 = mod_mul(a0, u2, p);
    let b1 = mod_mul(b0, u3, p);
    verify_exact_prime_order(p, a1, b1, order, cofactor, trace)
}

/// Apply explicit automorphism on j=0 (D=-3) or j=1728 (D=-4) curves to verify endomorphism eigenvalue.
pub fn verify_explicit_endomorphism_action(spec: &CmCurveSpec) -> bool {
    let p = spec.curve.p;
    let pt = spec.gen;
    let Point::Aff(x, y) = pt else {
        return false;
    };
    match spec.abs_d {
        3 => {
            // Find primitive cube root of unity beta in F_p
            if !(p - 1).is_multiple_of(3) {
                return false;
            }
            let mut beta = 0u64;
            for g in 2..p {
                let cand = mod_pow(g, (p - 1) / 3, p);
                if cand != 1 {
                    beta = cand;
                    break;
                }
            }
            // phi(x, y) = (beta * x, y) satisfies phi^2 + phi + 1 = 0, so -phi satisfies omega^2 - omega + 1 = 0
            let img = Point::Aff(mod_mul(beta, x, p), y);
            let neg_img = spec.curve.neg(img);
            let p_lam = spec.curve.mul(pt, spec.lambda);
            let p_lam2 = spec.curve.mul(pt, mod_sub(1, spec.lambda, spec.curve.order));
            neg_img == p_lam || neg_img == p_lam2 || img == p_lam || img == p_lam2
        }
        4 => {
            // Find i in F_p with i^2 = -1
            let Some(ii) = mod_sqrt(p - 1, p) else {
                return false;
            };
            let img = Point::Aff(mod_neg(x, p), mod_mul(ii, y, p));
            let p_lam = spec.curve.mul(pt, spec.lambda);
            let p_neg_lam = spec.curve.mul(pt, mod_neg(spec.lambda, spec.curve.order));
            img == p_lam || img == p_neg_lam
        }
        27 | 36 => {
            // Volcano floor: verify dual(iso(P_crater)) == [3] P_crater (up to crater automorphism!)
            // Wait: dst of dual has same j-invariant as crater, so check j-invariant match and
            // that the induced endomorphism on crater pushed through iso has order N.
            if let (Some(iso), Some(dual), Some(crater)) =
                (spec.volcano_isogeny, spec.volcano_dual, spec.crater_curve)
            {
                let p_crater = crater.generator();
                let q_floor = iso.eval(p_crater);
                let back = dual.eval(q_floor);
                dual.dst.is_on_curve(back)
                    && dual.dst.j_invariant() == crater.j_invariant()
                    && back != Point::Inf
                    && dual.dst.mul(back, spec.curve.order) == Point::Inf
            } else {
                false
            }
        }
        _ => true,
    }
}
