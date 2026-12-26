//! Short-Weierstrass ordinary elliptic curves, unified bielliptic / `(2,2)`-glued genus-2
//! curve covers `C : Y^2 = a_6 X^6 + a_4 X^4 + a_2 X^2 + a_0`, deterministic cover builders
//! for both `BiellipticCofactorEvenPrym` and `UniversalSelfGluingPrimeOrder`, and matched
//! `iota_1`-paired lift-atom factor bases `F_C` + folded image bases `phi_2(F_C)`.

use std::collections::HashMap;

use crate::field::{is_prime_u64, Fp, OpMetrics};

pub type EcPoint = Option<(u64, u64)>;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CoverFamily {
    BiellipticCofactorEvenPrym,
    UniversalSelfGluingPrimeOrder,
}

impl CoverFamily {
    pub const fn as_str(&self) -> &'static str {
        match self {
            Self::BiellipticCofactorEvenPrym => "bielliptic_cofactor_even_prym",
            Self::UniversalSelfGluingPrimeOrder => "universal_self_gluing_prime_order",
        }
    }
}

/// Strictly ordinary non-special short Weierstrass elliptic curve `Y^2 = X^3 + a X + b` over `F_p`.
#[derive(Clone, Debug)]
pub struct ShortWeierstrassCurve {
    pub fp: Fp,
    pub a: u64,
    pub b: u64,
    pub j: u64,
    pub order: u64,
    pub trace: i64,
}

impl ShortWeierstrassCurve {
    /// Builds and validates a strictly ordinary non-special curve `Y^2 = X^3 + a X + b` over `F_p`
    /// (`Delta != 0`, `j notin {0, 1728}`, `t_E != 0 mod p`, `#E != p`).
    /// Returns `None` if singular or special.
    pub fn try_new(fp: Fp, a: u64, b: u64, order_hint: Option<u64>) -> Option<Self> {
        Self::try_new_with_qr(fp, a, b, order_hint, None)
    }

    pub fn try_new_with_qr(
        fp: Fp,
        a: u64,
        b: u64,
        order_hint: Option<u64>,
        qr_table: Option<&[u8]>,
    ) -> Option<Self> {
        let p = fp.p;
        let mut m = OpMetrics::default();
        let a3 = fp.mul(fp.sqr(a, &mut m), a, &mut m);
        let b2 = fp.sqr(b, &mut m);
        let four_a3 = fp.mul(4 % p, a3, &mut m);
        let twenty7_b2 = fp.mul(27 % p, b2, &mut m);
        let disc_term = fp.add(four_a3, twenty7_b2, &mut m);
        if disc_term == 0 {
            return None;
        }
        let inv_disc = fp.inv(disc_term, &mut m)?;
        let j = fp.mul(fp.mul(1728 % p, four_a3, &mut m), inv_disc, &mut m);
        if j == 0 || j == (1728 % p) {
            return None;
        }
        let order = match (order_hint, qr_table) {
            (Some(ord), _) => ord,
            (None, Some(qt)) => count_short_weierstrass_order_with_table(&fp, a, b, qt),
            (None, None) => count_short_weierstrass_order(&fp, a, b),
        };
        let trace = (p as i64 + 1) - (order as i64);
        if trace == 0 || trace.unsigned_abs().is_multiple_of(p) || order == p {
            return None;
        }
        Some(Self {
            fp,
            a,
            b,
            j,
            order,
            trace,
        })
    }

    #[inline]
    pub fn eval_rhs(&self, x: u64, m: &mut OpMetrics) -> u64 {
        let x2 = self.fp.sqr(x, m);
        let x3 = self.fp.mul(x2, x, m);
        let ax = self.fp.mul(self.a, x, m);
        self.fp.add(self.fp.add(x3, ax, m), self.b, m)
    }

    #[inline]
    pub fn is_on_curve(&self, pt: EcPoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let mut m = OpMetrics::default();
                self.fp.sqr(y, &mut m) == self.eval_rhs(x, &mut m)
            }
        }
    }

    #[inline]
    pub fn ec_neg(&self, pt: EcPoint, m: &mut OpMetrics) -> EcPoint {
        pt.map(|(x, y)| (x, self.fp.neg(y, m)))
    }

    pub fn ec_double(&self, pt: EcPoint, m: &mut OpMetrics) -> EcPoint {
        let (x, y) = pt?;
        if y == 0 {
            return None;
        }
        let x2 = self.fp.sqr(x, m);
        let three_x2 = self.fp.add(self.fp.add(x2, x2, m), x2, m);
        let num = self.fp.add(three_x2, self.a, m);
        let den = self.fp.add(y, y, m);
        let inv_den = self.fp.inv(den, m)?;
        let lam = self.fp.mul(num, inv_den, m);
        let x3 = self.fp.sub(self.fp.sqr(lam, m), self.fp.add(x, x, m), m);
        let y3 = self
            .fp
            .sub(self.fp.mul(lam, self.fp.sub(x, x3, m), m), y, m);
        Some((x3, y3))
    }

    pub fn ec_add(&self, p1: EcPoint, p2: EcPoint, m: &mut OpMetrics) -> EcPoint {
        match (p1, p2) {
            (None, q) => q,
            (p, None) => p,
            (Some((x1, y1)), Some((x2, y2))) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.ec_double(Some((x1, y1)), m)
                    } else {
                        None
                    }
                } else {
                    let num = self.fp.sub(y2, y1, m);
                    let den = self.fp.sub(x2, x1, m);
                    let inv_den = self.fp.inv(den, m)?;
                    let lam = self.fp.mul(num, inv_den, m);
                    let x3 = self
                        .fp
                        .sub(self.fp.sub(self.fp.sqr(lam, m), x1, m), x2, m);
                    let y3 = self
                        .fp
                        .sub(self.fp.mul(lam, self.fp.sub(x1, x3, m), m), y1, m);
                    Some((x3, y3))
                }
            }
        }
    }

    pub fn ec_mul(&self, mut k: u64, mut base: EcPoint, m: &mut OpMetrics) -> EcPoint {
        let mut acc: EcPoint = None;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.ec_add(acc, base, m);
            }
            k >>= 1;
            if k > 0 {
                base = self.ec_double(base, m);
            }
        }
        acc
    }

    /// Computes `T^p mod (T^3 + a T + b)` in `O(log p)` operations to extract the
    /// Frobenius order-3 Möbius map when `#E(F_p)` is odd (`f(T)` irreducible).
    pub fn frobenius_cubic_mod_f(&self, m: &mut OpMetrics) -> [u64; 3] {
        let fp = &self.fp;
        let neg_a = fp.neg(self.a, m);
        let neg_b = fp.neg(self.b, m);
        let mul_mod = |u: [u64; 3], v: [u64; 3], m: &mut OpMetrics| -> [u64; 3] {
            let mut c = [0u64; 5];
            for i in 0..3 {
                for j in 0..3 {
                    let prod = fp.mul(u[i], v[j], m);
                    c[i + j] = fp.add(c[i + j], prod, m);
                }
            }
            // Reduce c[4] T^4 -> c[4] (-a T^2 - b T)
            let c4 = c[4];
            if c4 != 0 {
                let t2 = fp.mul(c4, neg_a, m);
                let t1 = fp.mul(c4, neg_b, m);
                c[2] = fp.add(c[2], t2, m);
                c[1] = fp.add(c[1], t1, m);
            }
            // Reduce c[3] T^3 -> c[3] (-a T - b)
            let c3 = c[3];
            if c3 != 0 {
                let t1 = fp.mul(c3, neg_a, m);
                let t0 = fp.mul(c3, neg_b, m);
                c[1] = fp.add(c[1], t1, m);
                c[0] = fp.add(c[0], t0, m);
            }
            [c[0], c[1], c[2]]
        };

        let mut acc = [1u64, 0, 0];
        let mut base = [0u64, 1, 0];
        let mut exp = fp.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = mul_mod(acc, base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = mul_mod(base, base, m);
            }
        }
        acc
    }
}

pub fn build_qr_count_table(p: u64) -> Vec<u8> {
    let pu = p as usize;
    let mut qr_count = vec![0u8; pu];
    qr_count[0] = 1;
    for y in 1..=((pu - 1) / 2) {
        let sq = ((y as u128 * y as u128) % (pu as u128)) as usize;
        qr_count[sq] = 2;
    }
    qr_count
}

pub fn count_short_weierstrass_order_with_table(fp: &Fp, a: u64, b: u64, qr_count: &[u8]) -> u64 {
    let p = fp.p;
    let mut total = 1u64;
    for x in 0..p {
        let x2 = ((x as u128 * x as u128) % (p as u128)) as u64;
        let x3 = ((x2 as u128 * x as u128) % (p as u128)) as u64;
        let ax = ((a as u128 * x as u128) % (p as u128)) as u64;
        let mut rhs = x3 + ax;
        if rhs >= p {
            rhs -= p;
        }
        rhs += b;
        if rhs >= p {
            rhs -= p;
        }
        total += qr_count[rhs as usize] as u64;
    }
    total
}

/// Exact point count `#E(F_p)` on `Y^2 = X^3 + a X + b` using an `O(p)` QR table for toy `p <= 16411`.
pub fn count_short_weierstrass_order(fp: &Fp, a: u64, b: u64) -> u64 {
    let qr_count = build_qr_count_table(fp.p);
    count_short_weierstrass_order_with_table(fp, a, b, &qr_count)
}

/// Unified bielliptic / `(2,2)`-glued genus-2 curve cover:
/// `C : Y^2 = F_6(X) = a_6 X^6 + a_4 X^4 + a_2 X^2 + a_0`
/// with short-Weierstrass elliptic quotients `E_1` and `E_2`:
/// - `phi_1(X, Y) = (a_6 X^2 + a_4 / 3, a_6 Y)` onto `E_1`
/// - `phi_2(X, Y) = (a_0 / X^2 + a_2 / 3, a_0 Y / X^3)` (`phi_2(0, +-sqrt(a_0)) = O_{E_2}`) onto `E_2`.
#[derive(Clone, Debug)]
pub struct BiellipticCoverG2 {
    pub family: CoverFamily,
    pub fp: Fp,
    pub a6: u64,
    pub a4: u64,
    pub a2: u64,
    pub a0: u64,
    pub inv_a6: u64,
    pub inv_a0: u64,
    pub a4_div3: u64,
    pub a2_div3: u64,
    pub e1: ShortWeierstrassCurve,
    pub e2: ShortWeierstrassCurve,
    /// Prime subgroup order `r` on `E_2(F_p)` (`#E_2 = cofactor_e2 * r`).
    pub r: u64,
    pub cofactor_e2: u64,
    /// Canonical prime-order-`r` generator `G in E_2(F_p)[r]`.
    pub gen_e2: (u64, u64),
    /// Optional odd-`2`-coset shift witness `(x_w, y_0)` on `C(F_p)` (`F_6(x_w) = 0`, `F_6(0) = y_0^2`)
    /// when `2 | #E_1(F_p)`, so `D_odd = [(x_w, 0)] + [(0, y_0)] - (inf_+ + inf_-)` spans
    /// `E_1(F_p) \ [2]E_1(F_p)` while `phi_{2*}(D_odd) in E_2[2]` has `0` log mod `r`.
    pub odd_coset_witness: Option<(u64, u64)>,
    pub setup_ops: OpMetrics,
}

impl BiellipticCoverG2 {
    #[inline]
    pub fn eval_f6(&self, x: u64, m: &mut OpMetrics) -> u64 {
        let x2 = self.fp.sqr(x, m);
        let t1 = self.fp.add(self.fp.mul(self.a6, x2, m), self.a4, m);
        let t2 = self.fp.add(self.fp.mul(t1, x2, m), self.a2, m);
        self.fp.add(self.fp.mul(t2, x2, m), self.a0, m)
    }

    #[inline]
    pub fn is_on_cover(&self, x: u64, y: u64) -> bool {
        let mut m = OpMetrics::default();
        self.fp.sqr(y, &mut m) == self.eval_f6(x, &mut m)
    }

    #[inline]
    pub fn iota1(&self, x: u64, y: u64, m: &mut OpMetrics) -> (u64, u64) {
        (self.fp.neg(x, m), y)
    }

    #[inline]
    pub fn iota2_deck(&self, x: u64, y: u64, m: &mut OpMetrics) -> (u64, u64) {
        (self.fp.neg(x, m), self.fp.neg(y, m))
    }

    /// First elliptic projection `phi_1(X, Y) -> E_1(F_p)`.
    pub fn phi1(&self, x: u64, y: u64, m: &mut OpMetrics) -> (u64, u64) {
        let x2 = self.fp.sqr(x, m);
        let u1 = self.fp.add(self.fp.mul(self.a6, x2, m), self.a4_div3, m);
        let v1 = self.fp.mul(self.a6, y, m);
        (u1, v1)
    }

    /// Second (Prym) elliptic projection `phi_2(X, Y) -> E_2(F_p)`.
    pub fn phi2(&self, x: u64, y: u64, m: &mut OpMetrics) -> EcPoint {
        if x == 0 {
            return None;
        }
        let inv_x = self.fp.inv(x, m)?;
        let inv_x2 = self.fp.sqr(inv_x, m);
        let inv_x3 = self.fp.mul(inv_x2, inv_x, m);
        let u2 = self.fp.add(self.fp.mul(self.a0, inv_x2, m), self.a2_div3, m);
        let v2 = self.fp.mul(self.a0, self.fp.mul(y, inv_x3, m), m);
        Some((u2, v2))
    }

    /// Pulls back `S_1 = (U_1, V_1) in E_1(F_p)` to `(s_1, y_1)` representing the `F_p`-rational
    /// balanced degree-2 Mumford divisor `phi_1^*(S_1) = (X^2 - s_1, y_1)`.
    #[inline]
    pub fn phi1_pullback_params(&self, s1_pt: (u64, u64), m: &mut OpMetrics) -> (u64, u64) {
        let du = self.fp.sub(s1_pt.0, self.a4_div3, m);
        let s1 = self.fp.mul(du, self.inv_a6, m);
        let y1 = self.fp.mul(s1_pt.1, self.inv_a6, m);
        (s1, y1)
    }

    /// Pulls back `R_2 = (U_2, V_2) in E_2(F_p)` to `(s_2, k_3)` representing the `F_p`-rational
    /// balanced degree-2 Mumford divisor `phi_2^*(R_2) = (X^2 - s_2, k_3 X)` (`1` inversion).
    /// Returns `None` if `U_2 == a_2 / 3` (`z == 0`, whose pullback is `inf_+ + inf_-`).
    #[inline]
    pub fn phi2_pullback_params(&self, r2_pt: (u64, u64), m: &mut OpMetrics) -> Option<(u64, u64)> {
        let dz = self.fp.sub(r2_pt.0, self.a2_div3, m);
        if dz == 0 {
            return None;
        }
        let inv_dz = self.fp.inv(dz, m)?;
        let s2 = self.fp.mul(self.a0, inv_dz, m);
        let k3 = self.fp.mul(r2_pt.1, inv_dz, m);
        Some((s2, k3))
    }
}

/// Converts `v^2 = c3 t^3 + c2 t^2 + c1 t + c0` (`c3 != 0`, `p >= 5`) to short Weierstrass
/// `V^2 = U^3 + A U + B` via `U = c3 t + c2 / 3`, `V = c3 v`.
fn cubic_to_short_weierstrass(
    fp: Fp,
    c3: u64,
    c2: u64,
    c1: u64,
    c0: u64,
    order_hint: Option<u64>,
    qr_table: Option<&[u8]>,
) -> Option<(ShortWeierstrassCurve, u64)> {
    let mut m = OpMetrics::default();
    let inv3 = fp.inv(3, &mut m)?;
    let c2_div3 = fp.mul(c2, inv3, &mut m);
    let c2_sq_div3 = fp.mul(c2, c2_div3, &mut m);
    let a = fp.sub(fp.mul(c3, c1, &mut m), c2_sq_div3, &mut m);

    let inv27 = fp.mul(fp.sqr(inv3, &mut m), inv3, &mut m);
    let c2_cub = fp.mul(fp.sqr(c2, &mut m), c2, &mut m);
    let term1 = fp.mul(fp.add(c2_cub, c2_cub, &mut m), inv27, &mut m);
    let term2 = fp.mul(c3, fp.mul(c1, c2_div3, &mut m), &mut m);
    let term3 = fp.mul(fp.sqr(c3, &mut m), c0, &mut m);
    let b = fp.add(fp.sub(term1, term2, &mut m), term3, &mut m);

    let curve = ShortWeierstrassCurve::try_new_with_qr(fp, a, b, order_hint, qr_table)?;
    Some((curve, c2_div3))
}

/// Deterministically selects the frozen `CoverFamily` instance at prime `p` per `SEEDS.json`.
pub fn build_frozen_cover(family: CoverFamily, p: u64) -> BiellipticCoverG2 {
    assert!(is_prime_u64(p) && p >= 257);
    let fp = Fp::new(p);
    match family {
        CoverFamily::BiellipticCofactorEvenPrym => build_bielliptic_cofactor_even_cover(fp),
        CoverFamily::UniversalSelfGluingPrimeOrder => build_universal_self_gluing_cover(fp),
    }
}

fn find_prime_order_generator(curve: &ShortWeierstrassCurve, cofactor: u64, r: u64) -> Option<(u64, u64)> {
    let mut m = OpMetrics::default();
    for x in 1..curve.fp.p {
        let rhs = curve.eval_rhs(x, &mut m);
        if rhs == 0 {
            continue;
        }
        if let Some(y) = curve.fp.sqrt_if_qr(rhs, &mut m) {
            if let Some(g) = curve.ec_mul(cofactor, Some((x, y)), &mut m) {
                if curve.ec_mul(r, Some(g), &mut m).is_none() {
                    return Some(g);
                }
            }
        }
    }
    None
}

fn count_valid_lifting_orbits(cover: &BiellipticCoverG2, cap: usize) -> usize {
    let mut m = OpMetrics::default();
    let mut seen_u2 = Vec::with_capacity(cap);
    for x in 1..=((cover.fp.p - 1) / 2) {
        let rhs = cover.eval_f6(x, &mut m);
        if rhs == 0 {
            continue;
        }
        let Some(y) = cover.fp.sqrt_if_qr(rhs, &mut m) else {
            continue;
        };
        let Some(a_pt) = cover.phi2(x, y, &mut m) else {
            continue;
        };
        if cover.cofactor_e2 > 1 && cover.e2.ec_mul(cover.r, Some(a_pt), &mut m).is_some() {
            continue;
        }
        if !seen_u2.contains(&a_pt.0) {
            seen_u2.push(a_pt.0);
            if seen_u2.len() >= cap {
                return seen_u2.len();
            }
        }
    }
    seen_u2.len()
}

fn build_bielliptic_cofactor_even_cover(fp: Fp) -> BiellipticCoverG2 {
    let p = fp.p;
    let qr_table = build_qr_count_table(p);
    let mut m = OpMetrics::default();
    // F_6(X) = (X^2 - x_w^2)(X^4 + c_2 X^2 - (y_0 / x_w)^2) = X^6 + a_4 X^4 + a_2 X^2 + y_0^2
    for x_w in 1..p.min(17) {
        let xw2 = fp.sqr(x_w, &mut m);
        let inv_xw = fp.inv(x_w, &mut m).unwrap();
        for y_0 in 1..p.min(17) {
            let a0 = fp.sqr(y_0, &mut m);
            let ratio_sq = fp.sqr(fp.mul(y_0, inv_xw, &mut m), &mut m);
            let c0 = fp.neg(ratio_sq, &mut m); // so -xw2 * c0 = +y_0^2 = a0
            for c_2 in 1..p {
                // Require U^2 + c_2 U + c0 to be irreducible (`disc_q` QNR) so `E_1[2](F_p)` and `E_2[2](F_p)`
                // both have cyclic 2-torsion of size 2 (`#E_2 = 2 * r` possible, `[2]E_1` has exact index 2):
                let disc_q = fp.sub(
                    fp.sqr(c_2, &mut m),
                    fp.mul(4, c0, &mut m),
                    &mut m,
                );
                if disc_q == 0 || qr_table[disc_q as usize] != 0 {
                    continue;
                }
                let a6 = 1u64;
                let a4 = fp.sub(c_2, xw2, &mut m);
                let a2 = fp.sub(c0, fp.mul(xw2, c_2, &mut m), &mut m);

                let Some((e2, a2_div3)) =
                    cubic_to_short_weierstrass(fp, a0, a2, a4, a6, None, Some(&qr_table))
                else {
                    continue;
                };
                if e2.order % 2 != 0 {
                    continue;
                }
                let r = e2.order / 2;
                if r < 101 || !is_prime_u64(r) {
                    continue;
                }
                let Some((e1, a4_div3)) =
                    cubic_to_short_weierstrass(fp, a6, a4, a2, a0, None, Some(&qr_table))
                else {
                    continue;
                };
                if e1.order % 2 != 0 {
                    continue;
                }
                // Since `E_1[2](F_p) ~ Z/2Z`, the 2-Sylow of `E_1(F_p)` is cyclic (`Z / 2^e Z`),
                // so `D_odd = [(x_w, 0)] + [(0, y_0)] - (inf_+ + inf_-)` spans the odd 2-coset
                // `E_1(F_p) \ [2]E_1(F_p)` iff `[#E_1 / 2] (phi_1(x_w, 0) + phi_1(0, y_0)) != O_{E_1}`:
                let t1_e1 = (fp.add(xw2, a4_div3, &mut m), 0);
                let q0_e1 = (a4_div3, y_0);
                let sum_e1 = e1.ec_add(Some(t1_e1), Some(q0_e1), &mut m);
                if e1.ec_mul(e1.order / 2, sum_e1, &mut m).is_none() {
                    continue;
                }
                let Some(gen_e2) = find_prime_order_generator(&e2, 2, r) else {
                    continue;
                };
                let inv_a0 = fp.inv(a0, &mut m).unwrap();
                let cover = BiellipticCoverG2 {
                    family: CoverFamily::BiellipticCofactorEvenPrym,
                    fp,
                    a6,
                    a4,
                    a2,
                    a0,
                    inv_a6: 1,
                    inv_a0,
                    a4_div3,
                    a2_div3,
                    e1,
                    e2,
                    r,
                    cofactor_e2: 2,
                    gen_e2,
                    odd_coset_witness: Some((x_w, y_0)),
                    setup_ops: OpMetrics::default(),
                };
                if count_valid_lifting_orbits(&cover, 20) >= 20 {
                    return cover;
                }
            }
        }
    }
    panic!("No valid BiellipticCofactorEvenPrym cover found at p={p}");
}

fn build_universal_self_gluing_cover(fp: Fp) -> BiellipticCoverG2 {
    let p = fp.p;
    let qr_table = build_qr_count_table(p);
    for a in 1..p {
        for b in 1..p {
            let Some(e_base) = ShortWeierstrassCurve::try_new_with_qr(fp, a, b, None, Some(&qr_table))
            else {
                continue;
            };
            let r = e_base.order;
            if r < 101 || (r & 1) == 0 || !is_prime_u64(r) {
                continue;
            }
            let mut setup_ops = OpMetrics::default();
            let [u0, u1, u2] = e_base.frobenius_cubic_mod_f(&mut setup_ops);
            if u2 == 0 {
                continue;
            }
            let inv_u2 = fp.inv(u2, &mut setup_ops).unwrap();
            let x0 = fp.mul(u1, inv_u2, &mut setup_ops);
            let u1_x0 = fp.mul(u1, x0, &mut setup_ops);
            let a_u2 = fp.mul(a, u2, &mut setup_ops);
            let alpha = fp.sub(fp.sub(u0, u1_x0, &mut setup_ops), a_u2, &mut setup_ops);
            let d_diff = fp.sub(alpha, x0, &mut setup_ops);
            if d_diff == 0 {
                continue;
            }
            let a6 = fp.neg(d_diff, &mut setup_ops);
            let a4 = fp.mul(3, x0, &mut setup_ops);
            let a2 = fp.mul(3, alpha, &mut setup_ops);
            let a0 = d_diff;
            let inv_a6 = fp.inv(a6, &mut setup_ops).unwrap();
            let inv_a0 = fp.inv(a0, &mut setup_ops).unwrap();

            let (e1, a4_div3) =
                cubic_to_short_weierstrass(fp, a6, a4, a2, a0, Some(r), None).expect("E1 isomorphic to E");
            let (e2, a2_div3) =
                cubic_to_short_weierstrass(fp, a0, a2, a4, a6, Some(r), None).expect("E2 isomorphic to E");
            debug_assert_eq!(e1.a, a);
            debug_assert_eq!(e1.b, b);
            debug_assert_eq!(e2.a, a);
            debug_assert_eq!(e2.b, b);

            let Some(gen_e2) = find_prime_order_generator(&e2, 1, r) else {
                continue;
            };
            let cover = BiellipticCoverG2 {
                family: CoverFamily::UniversalSelfGluingPrimeOrder,
                fp,
                a6,
                a4,
                a2,
                a0,
                inv_a6,
                inv_a0,
                a4_div3,
                a2_div3,
                e1,
                e2,
                r,
                cofactor_e2: 1,
                gen_e2,
                odd_coset_witness: None,
                setup_ops,
            };
            if count_valid_lifting_orbits(&cover, 20) >= 20 {
                return cover;
            }
        }
    }
    panic!("No valid UniversalSelfGluingPrimeOrder cover found at p={p}");
}

#[derive(Clone, Copy, Debug)]
pub struct FoldedLookupEntry {
    pub y_pos: u64,
    pub folded_col: usize,
    /// `phi_2(x, +y_pos) == sign_at_ypos * A_{folded_col}` (`+1` at `+x_i`, `-1` at `-x_i`).
    pub sign_at_ypos: i8,
    /// Unfolded column index for `(x, +y_pos)`: `2 * folded_col` at `+x_i`, `2 * folded_col + 1` at `-x_i`.
    pub unfolded_col: usize,
}

/// Matched `|B| = 2k` lift-atom factor base `F_C` on `C(F_p)` and `k`-element folded image
/// factor base `phi_2(F_C) = {A_0, ..., A_{k-1}}` on `E_2(F_p)[r]`.
#[derive(Clone, Debug)]
pub struct AtomFactorBase {
    pub b_atoms: usize,
    pub k_folded: usize,
    /// Unfolded lift atoms `[P_0^+, P_0^-, P_1^+, P_1^-, ..., P_{k-1}^+, P_{k-1}^-]`.
    pub unfolded_atoms: Vec<(u64, u64)>,
    /// Folded `E_2(F_p)[r]` image points `[A_0, ..., A_{k-1}]` (`A_i = phi_2(P_i^+)`).
    pub folded_e2_atoms: Vec<(u64, u64)>,
    /// Map from `X in F_p` (`+x_i` or `-x_i`) to `FoldedLookupEntry`.
    pub x_cover_map: HashMap<u64, FoldedLookupEntry>,
    /// Map from `X^2 in F_p` (`x_i^2`) to `folded_col in 0..k`.
    pub x_sq_to_orbit: HashMap<u64, usize>,
    /// Map from `E_2` abscissa `x(A_i)` to `(folded_col, y(A_i))`.
    pub e2_x_map: HashMap<u64, (usize, u64)>,
    pub build_ops: OpMetrics,
}

impl AtomFactorBase {
    pub fn build(cover: &BiellipticCoverG2, b_atoms: usize) -> Self {
        assert!(b_atoms >= 4 && b_atoms.is_multiple_of(2));
        let k_folded = b_atoms / 2;
        let fp = &cover.fp;
        let mut m = OpMetrics::default();

        let mut unfolded_atoms = Vec::with_capacity(b_atoms);
        let mut folded_e2_atoms = Vec::with_capacity(k_folded);
        let mut x_cover_map = HashMap::with_capacity(b_atoms);
        let mut x_sq_to_orbit = HashMap::with_capacity(k_folded);
        let mut e2_x_map = HashMap::with_capacity(k_folded);

        for x in 1..=((fp.p - 1) / 2) {
            let rhs = cover.eval_f6(x, &mut m);
            if rhs == 0 {
                continue;
            }
            let Some(y) = fp.sqrt_if_qr(rhs, &mut m) else {
                continue;
            };
            let Some(a_pt) = cover.phi2(x, y, &mut m) else {
                continue;
            };
            if cover.cofactor_e2 > 1 && cover.e2.ec_mul(cover.r, Some(a_pt), &mut m).is_some() {
                continue;
            }
            if e2_x_map.contains_key(&a_pt.0) {
                continue;
            }
            let orbit = folded_e2_atoms.len();
            let neg_x = fp.neg(x, &mut m);
            let x_sq = fp.sqr(x, &mut m);

            unfolded_atoms.push((x, y));
            unfolded_atoms.push((neg_x, y));
            folded_e2_atoms.push(a_pt);
            x_sq_to_orbit.insert(x_sq, orbit);
            e2_x_map.insert(a_pt.0, (orbit, a_pt.1));

            x_cover_map.insert(
                x,
                FoldedLookupEntry {
                    y_pos: y,
                    folded_col: orbit,
                    sign_at_ypos: 1,
                    unfolded_col: 2 * orbit,
                },
            );
            x_cover_map.insert(
                neg_x,
                FoldedLookupEntry {
                    y_pos: y,
                    folded_col: orbit,
                    sign_at_ypos: -1,
                    unfolded_col: 2 * orbit + 1,
                },
            );

            if folded_e2_atoms.len() == k_folded {
                break;
            }
        }
        assert_eq!(
            folded_e2_atoms.len(),
            k_folded,
            "Insufficient lifting <G>-orbits for |B|={b_atoms} at p={}",
            fp.p
        );

        Self {
            b_atoms,
            k_folded,
            unfolded_atoms,
            folded_e2_atoms,
            x_cover_map,
            x_sq_to_orbit,
            e2_x_map,
            build_ops: m,
        }
    }
}
