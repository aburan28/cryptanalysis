//! Serre-Tate canonical lift E_0^can / (Z / p^2 Z) via Hilbert class polynomial
//! Hensel-Newton iteration, formal-kernel E_1(Z / p^2 Z) subgroup collapse check,
//! partial-Velu half-sum w_1(P_tilde) mod p^2, and torsor-invariant Greenberg 1-jet xi_can(P).

use crate::ec_volcano::{hilbert_cubic_coeffs, CurveFp, PtFp};
use crate::fp_poly::{fp_from_i128, fp_inv, fp_mul, fp_sub, mod_inv_u64};

#[inline]
fn z2_add(a: u64, b: u64, p2: u64) -> u64 {
    let s = a + b;
    if s >= p2 {
        s - p2
    } else {
        s
    }
}

#[inline]
fn z2_sub(a: u64, b: u64, p2: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p2 - (b - a)
    }
}

#[inline]
fn z2_neg(a: u64, p2: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p2 - a
    }
}

#[inline]
fn z2_mul(a: u64, b: u64, p2: u64) -> u64 {
    ((a as u128 * b as u128) % (p2 as u128)) as u64
}

#[inline]
fn z2_inv(a: u64, p2: u64) -> u64 {
    mod_inv_u64(a, p2).expect("invertible element in (Z / p^2 Z)^x expected")
}

/// Canonical normalized projective point `(x : y : z)` in `P^2(Z / p^2 Z)`:
/// - If `z % p != 0`: normalized to `(x * z^{-1} mod p^2, y * z^{-1} mod p^2, 1)`.
/// - If `z % p == 0`: lies in formal kernel `E_1(Z / p^2 Z)`, normalized to `(x * y^{-1} mod p^2, 1, z * y^{-1} mod p^2)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct ProjZp2 {
    pub x: u64,
    pub y: u64,
    pub z: u64,
}

#[derive(Clone, Copy, Debug)]
pub struct CanonicalLiftZp2 {
    pub p: u64,
    pub p2: u64,
    pub j_can: u64,
    pub a_can: u64,
    pub b_can: u64,
}

impl CanonicalLiftZp2 {
    /// Lift `e0 / F_p` (on the `O_{D_0}` crater) to `E_0^can / (Z / p^2 Z)` with `H_{D_0}(j_can) == 0 (mod p^2)`
    /// and `(a_can, b_can) == (e0.a, e0.b) (mod p)`.
    pub fn from_crater_curve(disc_abs: u64, e0: CurveFp) -> Self {
        let p = e0.p;
        let p2 = p * p;
        let j0 = e0.j_invariant();
        let [c3, c2, c1, c0] = hilbert_cubic_coeffs(disc_abs);

        // Evaluate H(j0) mod p^2 and H'(j0) mod p
        let eval_mod = |x: u64, m: u64| -> u64 {
            let xm = x as i128;
            let mm = m as i128;
            let v = ((((c3 % mm) * xm + (c2 % mm)) % mm * xm + (c1 % mm)) % mm * xm + (c0 % mm)) % mm;
            if v < 0 {
                (v + mm) as u64
            } else {
                v as u64
            }
        };
        let deriv_p = {
            let x = j0 as i128;
            let mp = p as i128;
            let v = ((3 * c3 % mp) * ((x * x) % mp) + (2 * c2 % mp) * x + (c1 % mp)) % mp;
            fp_from_i128(v, p)
        };
        let h_j0_p2 = eval_mod(j0, p2);
        let j_can = z2_sub(j0, z2_mul(h_j0_p2, fp_inv(deriv_p, p), p2), p2);
        assert_eq!(eval_mod(j_can, p2), 0, "Hensel lift of j_can must satisfy H_D(j_can) == 0 mod p^2");

        // Lift a_can = e0.a + p * da (take da = 0, solve b_can = e0.b + p * db so j(a_can, b_can) == j_can mod p^2):
        // j(a, b) = 6912 a^3 / (4 a^3 + 27 b^2) == j_can (mod p^2)
        // => 27 j_can b^2 == (6912 - 4 j_can) a^3 (mod p^2).
        let a_can = e0.a;
        let a3 = z2_mul(z2_mul(a_can, a_can, p2), a_can, p2);
        let rhs = z2_mul(
            z2_sub(6912 % p2, z2_mul(4 % p2, j_can, p2), p2),
            a3,
            p2,
        );
        let lhs_coeff = z2_mul(27 % p2, j_can, p2);
        let target_b2 = z2_mul(rhs, z2_inv(lhs_coeff, p2), p2);
        // Hensel lift b_0 = e0.b to b_can^2 == target_b2 (mod p^2)
        let b0 = e0.b;
        let resid = z2_sub(target_b2, z2_mul(b0, b0, p2), p2);
        let two_b0_inv = fp_inv(fp_mul(2, b0, p), p);
        let b_can = z2_add(b0, z2_mul(resid, two_b0_inv, p2), p2);

        let lift = Self {
            p,
            p2,
            j_can,
            a_can,
            b_can,
        };
        assert_eq!(lift.j_invariant_mod_p2(), j_can);
        assert_eq!(a_can % p, e0.a);
        assert_eq!(b_can % p, e0.b);
        lift
    }

    pub fn j_invariant_mod_p2(&self) -> u64 {
        let p2 = self.p2;
        let a3 = z2_mul(z2_mul(self.a_can, self.a_can, p2), self.a_can, p2);
        let four_a3 = z2_mul(4 % p2, a3, p2);
        let b2 = z2_mul(self.b_can, self.b_can, p2);
        let denom = z2_add(four_a3, z2_mul(27 % p2, b2, p2), p2);
        let num = z2_mul(1728 % p2, four_a3, p2);
        z2_mul(num, z2_inv(denom, p2), p2)
    }

    #[inline]
    pub fn inf(&self) -> ProjZp2 {
        ProjZp2 { x: 0, y: 1, z: 0 }
    }

    /// Canonical generator `T = (-p : 1 : 0)` of `E_1(Z / p^2 Z) ~= Z / p Z`.
    #[inline]
    pub fn torsion_t(&self) -> ProjZp2 {
        ProjZp2 {
            x: self.p2 - self.p,
            y: 1,
            z: 0,
        }
    }

    pub fn normalize(&self, pt: ProjZp2) -> ProjZp2 {
        let p = self.p;
        let p2 = self.p2;
        if !pt.z.is_multiple_of(p) {
            let inv_z = z2_inv(pt.z, p2);
            ProjZp2 {
                x: z2_mul(pt.x, inv_z, p2),
                y: z2_mul(pt.y, inv_z, p2),
                z: 1,
            }
        } else {
            assert!(
                !pt.y.is_multiple_of(p),
                "degenerated projective triple in Z/p^2 Z"
            );
            let inv_y = z2_inv(pt.y, p2);
            ProjZp2 {
                x: z2_mul(pt.x, inv_y, p2),
                y: 1,
                z: z2_mul(pt.z, inv_y, p2),
            }
        }
    }

    pub fn on_curve(&self, pt: ProjZp2) -> bool {
        let p2 = self.p2;
        let y2z = z2_mul(z2_mul(pt.y, pt.y, p2), pt.z, p2);
        let x2 = z2_mul(pt.x, pt.x, p2);
        let x3 = z2_mul(x2, pt.x, p2);
        let z2 = z2_mul(pt.z, pt.z, p2);
        let z3 = z2_mul(z2, pt.z, p2);
        let axz2 = z2_mul(self.a_can, z2_mul(pt.x, z2, p2), p2);
        let bz3 = z2_mul(self.b_can, z3, p2);
        y2z == z2_add(z2_add(x3, axz2, p2), bz3, p2)
    }

    /// Complete Renes-Costello-Batina projective addition on `Y^2 Z = X^3 + A X Z^2 + B Z^3 (mod p^2)`.
    pub fn add(&self, p1: ProjZp2, p2_pt: ProjZp2) -> ProjZp2 {
        let p2 = self.p2;
        let a = self.a_can;
        let b3 = z2_mul(3 % p2, self.b_can, p2);
        let a_sq = z2_mul(a, a, p2);

        let x1x2 = z2_mul(p1.x, p2_pt.x, p2);
        let y1y2 = z2_mul(p1.y, p2_pt.y, p2);
        let z1z2 = z2_mul(p1.z, p2_pt.z, p2);

        let x1y2_x2y1 = z2_add(
            z2_mul(p1.x, p2_pt.y, p2),
            z2_mul(p2_pt.x, p1.y, p2),
            p2,
        );
        let x1z2_x2z1 = z2_add(
            z2_mul(p1.x, p2_pt.z, p2),
            z2_mul(p2_pt.x, p1.z, p2),
            p2,
        );
        let y1z2_y2z1 = z2_add(
            z2_mul(p1.y, p2_pt.z, p2),
            z2_mul(p2_pt.y, p1.z, p2),
            p2,
        );

        let a_xz = z2_mul(a, x1z2_x2z1, p2);
        let b3_zz = z2_mul(b3, z1z2, p2);
        let shift = z2_add(a_xz, b3_zz, p2);
        let ym = z2_sub(y1y2, shift, p2);
        let yp = z2_add(y1y2, shift, p2);

        let mid = z2_sub(
            z2_add(z2_mul(a, x1x2, p2), z2_mul(b3, x1z2_x2z1, p2), p2),
            z2_mul(a_sq, z1z2, p2),
            p2,
        );
        let three_xx_azz = z2_add(
            z2_mul(3 % p2, x1x2, p2),
            z2_mul(a, z1z2, p2),
            p2,
        );

        let x3 = z2_sub(
            z2_mul(x1y2_x2y1, ym, p2),
            z2_mul(y1z2_y2z1, mid, p2),
            p2,
        );
        let y3 = z2_add(
            z2_mul(three_xx_azz, mid, p2),
            z2_mul(yp, ym, p2),
            p2,
        );
        let z3 = z2_add(
            z2_mul(y1z2_y2z1, yp, p2),
            z2_mul(x1y2_x2y1, three_xx_azz, p2),
            p2,
        );
        self.normalize(ProjZp2 {
            x: x3,
            y: y3,
            z: z3,
        })
    }

    pub fn neg(&self, pt: ProjZp2) -> ProjZp2 {
        self.normalize(ProjZp2 {
            x: pt.x,
            y: z2_neg(pt.y, self.p2),
            z: pt.z,
        })
    }

    pub fn mul(&self, mut base: ProjZp2, mut k: u64) -> ProjZp2 {
        let mut acc = self.inf();
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Standard Hensel y-lift: `X = x_0 in [0, p-1]`, `Y` Hensel-lifted to `E_0^can(Z / p^2 Z)`.
    pub fn hensel_y_lift(&self, pt: PtFp) -> ProjZp2 {
        let PtFp::Aff(x0, y0) = pt else {
            return self.inf();
        };
        assert!(y0 != 0, "odd-order point must have y0 != 0 mod p");
        let p = self.p;
        let p2 = self.p2;
        let x2 = z2_mul(x0, x0, p2);
        let rhs = z2_add(
            z2_add(z2_mul(x2, x0, p2), z2_mul(self.a_can, x0, p2), p2),
            self.b_can,
            p2,
        );
        let resid = z2_sub(rhs, z2_mul(y0, y0, p2), p2);
        let inv_2y0 = fp_inv(fp_mul(2, y0, p), p);
        let y_lift = z2_add(y0, z2_mul(resid, inv_2y0, p2), p2);
        let res = ProjZp2 {
            x: x0,
            y: y_lift,
            z: 1,
        };
        debug_assert!(self.on_curve(res));
        res
    }

    /// Formal-group logarithm `psi(P_tilde) = ((-X([r] P_tilde) * Y([r] P_tilde)^{-1} mod p^2) / p) mod p`.
    pub fn psi_mod_p(&self, pt_lift: ProjZp2, r: u64) -> u64 {
        let ker_pt = self.mul(pt_lift, r);
        assert_eq!(ker_pt.z, 0, "[r] P_tilde must lie in E_1(Z / p^2 Z) with Z == 0 mod p^2");
        assert_eq!(ker_pt.y, 1);
        let neg_x = z2_neg(ker_pt.x, self.p2);
        assert_eq!(neg_x % self.p, 0);
        (neg_x / self.p) % self.p
    }

    /// Torsor-invariant Greenberg 1-jet coordinate `xi_can(P) in Z / p Z` of the unique `r`-torsion
    /// canonical eigenlift `P_tilde^can = P_tilde - [r^{-1} psi(P_tilde)] T`.
    pub fn greenberg_jet1_from_lift(&self, pt_fp: PtFp, pt_lift: ProjZp2, r: u64) -> u64 {
        let PtFp::Aff(x0, y0) = pt_fp else {
            return 0;
        };
        let p = self.p;
        let norm = self.normalize(pt_lift);
        assert_eq!(norm.z, 1);
        assert_eq!(norm.x % p, x0);
        let x1 = (norm.x - x0) / p;
        let psi = self.psi_mod_p(norm, r);
        let r_inv = fp_inv(r % p, p);
        let shift = fp_mul(fp_mul(2 % p, y0, p), fp_mul(r_inv, psi, p), p);
        fp_sub(x1, shift, p)
    }

    /// Partial-Velu half-sum `w_1(P_tilde) = sum_{1 <= m <= (p-1)/2, r \nmid m} (3 x([m] P_tilde)^2 + a_can) mod p^2`
    /// and its `p^1`-digit `floor(w_1 / p) mod p`.
    pub fn partial_velu_w1_p1_digit(&self, pt_lift: ProjZp2, r: u64) -> (u64, u64) {
        let p = self.p;
        let p2 = self.p2;
        let half = (p - 1) / 2;
        let mut cur = self.inf();
        let mut w1 = 0u64;
        for m in 1..=half {
            cur = self.add(cur, pt_lift);
            if m.is_multiple_of(r) {
                continue;
            }
            assert_eq!(cur.z, 1);
            let x2 = z2_mul(cur.x, cur.x, p2);
            let term = z2_add(z2_mul(3 % p2, x2, p2), self.a_can, p2);
            w1 = z2_add(w1, term, p2);
        }
        (w1, (w1 / p) % p)
    }

    /// Verify that `<[r] pt_lift>` as a point set in `P^2(Z / p^2 Z)` equals the full formal
    /// `p`-subgroup `E_1(Z / p^2 Z)` and returns its canonical quotient `j`-invariant `j_can mod p^2`.
    pub fn verify_e1_subgroup_collapse(&self, pt_lift: ProjZp2, r: u64) -> Option<u64> {
        let gen = self.mul(pt_lift, r);
        if gen == self.inf() {
            return None;
        }
        let p = self.p as usize;
        let mut generated = Vec::with_capacity(p);
        let mut cur = self.inf();
        for _ in 0..p {
            generated.push(cur);
            cur = self.add(cur, gen);
        }
        assert_eq!(cur, self.inf(), "[p]([r] P_tilde) must vanish mod p^2");
        generated.sort_unstable();
        generated.dedup();
        if generated.len() != p {
            return None;
        }
        // Expected canonical E_1(Z / p^2 Z) = { (-s * p mod p^2, 1, 0) | s = 0..p-1 }
        let mut expected = Vec::with_capacity(p);
        for s in 0..(self.p) {
            let x = if s == 0 {
                0
            } else {
                self.p2 - s * self.p
            };
            expected.push(ProjZp2 { x, y: 1, z: 0 });
        }
        expected.sort_unstable();
        if generated == expected {
            // Since the generated subgroup is the unique canonical formal subgroup E_1,
            // E_0^can / E_1 = (E_0^can)^{(p)} = E_0^can over Z_p (Frobenius fixes j_0^can in Z_p).
            Some(self.j_can)
        } else {
            None
        }
    }
}
