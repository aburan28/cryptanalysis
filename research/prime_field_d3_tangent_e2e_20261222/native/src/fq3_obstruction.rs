#![forbid(unsafe_code)]

use crate::field::{fp_add_raw, fp_inv_raw, fp_mul_raw, fp_sub_raw};

/// Cubic extension field F_{q^3} = F_q[t] / (t^3 - c1*t - c0).
#[derive(Clone, Debug)]
pub struct Fq3Field {
    pub q: u64,
    pub c0: u64,
    pub c1: u64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Fq3(pub [u64; 3]);

impl Fq3Field {
    pub fn find_irreducible(q: u64) -> Self {
        for c0 in 1..q {
            for c1 in 0..q {
                // Check if x^3 - c1*x - c0 has no root in F_q
                let mut has_root = false;
                for x in 0..q {
                    let x2 = fp_mul_raw(x, x, q);
                    let x3 = fp_mul_raw(x2, x, q);
                    let val = fp_sub_raw(fp_sub_raw(x3, fp_mul_raw(c1, x, q), q), c0, q);
                    if val == 0 {
                        has_root = true;
                        break;
                    }
                }
                if !has_root {
                    return Self { q, c0, c1 };
                }
            }
        }
        panic!("no irreducible cubic found for q={q}");
    }

    pub fn zero(&self) -> Fq3 {
        Fq3([0, 0, 0])
    }

    pub fn one(&self) -> Fq3 {
        Fq3([1, 0, 0])
    }

    pub fn is_in_fq(&self, a: Fq3) -> bool {
        a.0[1] == 0 && a.0[2] == 0
    }

    pub fn add(&self, a: Fq3, b: Fq3) -> Fq3 {
        Fq3([
            fp_add_raw(a.0[0], b.0[0], self.q),
            fp_add_raw(a.0[1], b.0[1], self.q),
            fp_add_raw(a.0[2], b.0[2], self.q),
        ])
    }

    pub fn sub(&self, a: Fq3, b: Fq3) -> Fq3 {
        Fq3([
            fp_sub_raw(a.0[0], b.0[0], self.q),
            fp_sub_raw(a.0[1], b.0[1], self.q),
            fp_sub_raw(a.0[2], b.0[2], self.q),
        ])
    }

    pub fn scale(&self, a: Fq3, s: u64) -> Fq3 {
        Fq3([
            fp_mul_raw(a.0[0], s % self.q, self.q),
            fp_mul_raw(a.0[1], s % self.q, self.q),
            fp_mul_raw(a.0[2], s % self.q, self.q),
        ])
    }

    pub fn mul(&self, a: Fq3, b: Fq3) -> Fq3 {
        let mut t = [0u64; 5];
        for i in 0..3 {
            for j in 0..3 {
                t[i + j] = fp_add_raw(t[i + j], fp_mul_raw(a.0[i], b.0[j], self.q), self.q);
            }
        }
        // Reduce t[4]*x^4 using x^3 = c1*x + c0 => x^4 = c1*x^2 + c0*x
        let t4 = t[4];
        t[2] = fp_add_raw(t[2], fp_mul_raw(t4, self.c1, self.q), self.q);
        t[1] = fp_add_raw(t[1], fp_mul_raw(t4, self.c0, self.q), self.q);
        // Reduce t[3]*x^3 using x^3 = c1*x + c0
        let t3 = t[3];
        t[1] = fp_add_raw(t[1], fp_mul_raw(t3, self.c1, self.q), self.q);
        t[0] = fp_add_raw(t[0], fp_mul_raw(t3, self.c0, self.q), self.q);
        Fq3([t[0], t[1], t[2]])
    }

    pub fn pow(&self, mut base: Fq3, mut exp: u128) -> Fq3 {
        let mut acc = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                acc = self.mul(acc, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.mul(base, base);
            }
        }
        acc
    }

    pub fn inv(&self, a: Fq3) -> Fq3 {
        assert!(a != self.zero(), "Fq3 division by zero");
        let order = (self.q as u128).pow(3);
        self.pow(a, order - 2)
    }

    pub fn frobenius(&self, a: Fq3) -> Fq3 {
        self.pow(a, self.q as u128)
    }

    pub fn is_square(&self, a: Fq3) -> bool {
        if a == self.zero() {
            return true;
        }
        let order = (self.q as u128).pow(3);
        self.pow(a, (order - 1) / 2) == self.one()
    }

    pub fn sqrt(&self, a: Fq3) -> Option<Fq3> {
        if a == self.zero() {
            return Some(self.zero());
        }
        if !self.is_square(a) {
            return None;
        }
        let order = (self.q as u128).pow(3);
        if order % 4 == 3 {
            return Some(self.pow(a, (order + 1) / 4));
        }
        let mut s = 0u32;
        let mut qm = order - 1;
        while qm.is_multiple_of(2) {
            qm /= 2;
            s += 1;
        }
        let mut z = Fq3([2 % self.q, 1, 0]);
        let mut idx = 0u64;
        while self.is_square(z) {
            idx += 1;
            z = Fq3([idx % self.q, (idx / self.q + 1) % self.q, 0]);
        }
        let mut m = s;
        let mut c = self.pow(z, qm);
        let mut t = self.pow(a, qm);
        let mut r = self.pow(a, qm.div_ceil(2));
        while t != self.one() {
            let mut i = 1u32;
            let mut t2 = self.mul(t, t);
            while t2 != self.one() && i < m {
                t2 = self.mul(t2, t2);
                i += 1;
            }
            let b = self.pow(c, 1u128 << (m - i - 1));
            m = i;
            c = self.mul(b, b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        Some(r)
    }
}

#[derive(Clone, Debug)]
pub struct Fq3ObstructionResult {
    pub q: u64,
    pub mod_poly_c0: u64,
    pub mod_poly_c1: u64,
    pub j_in_fq: bool,
    pub lam_in_fq: bool,
    pub c0_in_fq: bool,
    pub frob_lam_differs: bool,
    pub frob_c0_differs: bool,
    pub minimal_field_degree: usize,
    pub obstructed: bool,
}

/// Explicitly verify the base-field obstruction for an ordinary curve E / F_{q^3} with j(E) not in F_q:
/// the tangent cover C : z^3 = ell_tan(x, y) is defined over F_{q^3}, NOT F_q.
pub fn check_fq3_obstruction(q: u64) -> Fq3ObstructionResult {
    let f = Fq3Field::find_irreducible(q);
    // Curve E: y^2 = x^3 + a*x + b with a = t (not in F_q), b = 1
    let a = Fq3([0, 1, 0]);
    let b = Fq3([1, 0, 0]);
    // j(E) = 1728 * 4a^3 / (4a^3 + 27b^2)
    let a3 = f.mul(f.mul(a, a), a);
    let b2 = f.mul(b, b);
    let four_a3 = f.scale(a3, 4);
    let disc = f.add(four_a3, f.scale(b2, 27));
    assert!(disc != f.zero(), "singular Fq3 curve");
    let j = f.mul(f.scale(four_a3, 1728), f.inv(disc));
    let j_in_fq = f.is_in_fq(j);

    // Find a rational point T = (x_T, y_T) in E(F_{q^3}) with y_T != 0
    let mut tx = f.zero();
    let mut ty = f.zero();
    let mut found = false;
    for k in 0..(q * q) {
        let cand_x = Fq3([k % q, (k / q) % q, 0]);
        let x2 = f.mul(cand_x, cand_x);
        let x3 = f.mul(x2, cand_x);
        let rhs = f.add(f.add(x3, f.mul(a, cand_x)), b);
        if rhs != f.zero() {
            if let Some(y) = f.sqrt(rhs) {
                tx = cand_x;
                ty = y;
                found = true;
                break;
            }
        }
    }
    assert!(found, "no Fq3 point found for q={q}");

    // Tangent line at T: lam = (3*x_T^2 + a) / (2*y_T), c0 = y_T - lam*x_T
    let num = f.add(f.scale(f.mul(tx, tx), 3), a);
    let den = f.scale(ty, 2);
    let lam = f.mul(num, f.inv(den));
    let c0 = f.sub(ty, f.mul(lam, tx));

    let lam_in_fq = f.is_in_fq(lam);
    let c0_in_fq = f.is_in_fq(c0);
    let frob_lam_differs = f.frobenius(lam) != lam;
    let frob_c0_differs = f.frobenius(c0) != c0;

    let minimal_field_degree = if j_in_fq && lam_in_fq && c0_in_fq {
        1
    } else {
        3
    };
    let obstructed = !j_in_fq && (!lam_in_fq || !c0_in_fq);

    let _ = fp_inv_raw;
    Fq3ObstructionResult {
        q,
        mod_poly_c0: f.c0,
        mod_poly_c1: f.c1,
        j_in_fq,
        lam_in_fq,
        c0_in_fq,
        frob_lam_differs,
        frob_c0_differs,
        minimal_field_degree,
        obstructed,
    }
}
