//! Exact zero-dependency Cantor-Mumford Jacobian arithmetic for:
//! - Odd-degree imaginary hyperelliptic curves `C_g: y^2 = f(x)` (`deg f = 2g + 1`, `g in {2, 3}`)
//! - Even-degree balanced bielliptic genus-2 curves `C_2: y^2 = x^6 + A*x^2 + B`
//!   (Galbraith-Harrison-Mireles Morales 2008 balanced divisor representation).

use crate::field::{
    fp_add, fp_mul_raw, fp_neg, fp_pow_raw, fp_sqrt_raw, legendre_raw, poly_add, poly_deg,
    poly_divmod, poly_monic, poly_mul, poly_neg, poly_strip, poly_sub, poly_xgcd, EcPoint,
    FieldCounters, Fq3Ctx, PolyFp,
};

// ---------------------------------------------------------------------------
// Odd-degree imaginary hyperelliptic Jacobian Jac(C_g)(F_p), deg f = 2g + 1
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct DivOdd {
    pub u: PolyFp,
    pub v: PolyFp,
}

#[derive(Clone, Debug)]
pub struct JacOdd {
    pub p: u64,
    pub g: usize,
    pub f: PolyFp, // monic, squarefree, degree 2g + 1
}

impl JacOdd {
    pub fn identity(&self) -> DivOdd {
        DivOdd {
            u: vec![1],
            v: Vec::new(),
        }
    }

    pub fn neg(&self, d: &DivOdd) -> DivOdd {
        let mut dummy = FieldCounters::default();
        let (_, v_neg) = poly_divmod(&poly_neg(&d.v, self.p), &d.u, self.p, &mut dummy);
        DivOdd {
            u: d.u.clone(),
            v: v_neg,
        }
    }

    pub fn is_valid(&self, d: &DivOdd) -> bool {
        let du = poly_deg(&d.u);
        if du < 0 || du as usize > self.g {
            return false;
        }
        if *d.u.last().unwrap() != 1 {
            return false;
        }
        if poly_deg(&d.v) >= du {
            return false;
        }
        let mut ctr = FieldCounters::default();
        let v2 = poly_mul(&d.v, &d.v, self.p, &mut ctr);
        let diff = poly_sub(&self.f, &v2, self.p);
        let (_, rem) = poly_divmod(&diff, &d.u, self.p, &mut ctr);
        rem.is_empty()
    }

    pub fn add(&self, d1: &DivOdd, d2: &DivOdd, ctr: &mut FieldCounters) -> DivOdd {
        if d1.u.len() == 1 {
            return d2.clone();
        }
        if d2.u.len() == 1 {
            return d1.clone();
        }
        let p = self.p;
        // Cantor composition
        let (d_1, e1, e2) = poly_xgcd(&d1.u, &d2.u, p, ctr);
        let v_sum = poly_add(&d1.v, &d2.v, p);
        let (d, c1, c2) = poly_xgcd(&d_1, &v_sum, p, ctr);

        let s1 = poly_mul(&c1, &e1, p, ctr);
        let s2 = poly_mul(&c1, &e2, p, ctr);
        let s3 = c2;

        let u1_u2 = poly_mul(&d1.u, &d2.u, p, ctr);
        let d_sq = poly_mul(&d, &d, p, ctr);
        let (u_raw, rem_u) = poly_divmod(&u1_u2, &d_sq, p, ctr);
        debug_assert!(rem_u.is_empty());
        let mut u = poly_monic(&u_raw, p, ctr);

        let t1 = poly_mul(&poly_mul(&s1, &d1.u, p, ctr), &d2.v, p, ctr);
        let t2 = poly_mul(&poly_mul(&s2, &d2.u, p, ctr), &d1.v, p, ctr);
        let v1_v2 = poly_mul(&d1.v, &d2.v, p, ctr);
        let t3 = poly_mul(&s3, &poly_add(&v1_v2, &self.f, p), p, ctr);
        let num = poly_add(&poly_add(&t1, &t2, p), &t3, p);
        let (v_div, rem_v) = poly_divmod(&num, &d, p, ctr);
        debug_assert!(rem_v.is_empty());
        let (_, mut v) = poly_divmod(&v_div, &u, p, ctr);

        // Cantor reduction while deg(u) > g
        while poly_deg(&u) as usize > self.g {
            let v2 = poly_mul(&v, &v, p, ctr);
            let f_minus_v2 = poly_sub(&self.f, &v2, p);
            let (u_next, rem) = poly_divmod(&f_minus_v2, &u, p, ctr);
            debug_assert!(rem.is_empty());
            let u_next = poly_monic(&u_next, p, ctr);
            let (_, v_next) = poly_divmod(&poly_neg(&v, p), &u_next, p, ctr);
            u = u_next;
            v = v_next;
        }
        DivOdd { u, v }
    }

    pub fn scalar_mul(&self, mut k: u64, d: &DivOdd, ctr: &mut FieldCounters) -> DivOdd {
        let mut res = self.identity();
        let mut base = d.clone();
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(&res, &base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(&base, &base, ctr);
            }
        }
        res
    }

    /// Affine point divisor `(x - xp, yp)` on `C_g`.
    pub fn point_div(&self, xp: u64, yp: u64) -> DivOdd {
        DivOdd {
            u: vec![fp_neg(xp, self.p), 1],
            v: if yp == 0 { Vec::new() } else { vec![yp] },
        }
    }
}

/// Exact `#Jac(C_3)(F_q)` for an odd-degree genus-3 curve `y^2 = f_7(x)` over small prime `q`
/// via exact point counts `M_1 = #C_3(F_q)`, `M_2 = #C_3(F_{q^2})`, `M_3 = #C_3(F_{q^3})`
/// and Newton's identities for the numerator `L(T)` of the zeta function.
pub fn count_jac3_order(q: u64, f: &[u64]) -> u64 {
    let mut leg_tbl = vec![-1i8; q as usize];
    leg_tbl[0] = 0;
    for y in 1..=((q - 1) / 2) {
        leg_tbl[((y * y) % q) as usize] = 1;
    }

    let eval_fq = |x: u64| -> u64 {
        let mut r = 0u64;
        for &c in f.iter().rev() {
            r = (r * x + c) % q;
        }
        r
    };
    let mut m1 = 1i64;
    for x in 0..q {
        m1 += 1 + i64::from(leg_tbl[eval_fq(x) as usize]);
    }

    // F_{q^2} = F_q[w] / (w^2 - nqr)
    let mut nqr = 2u64;
    while leg_tbl[nqr as usize] != -1 {
        nqr += 1;
    }
    let mut m2 = 1i64;
    for a0 in 0..q {
        for a1 in 0..q {
            let mut r0 = 0u64;
            let mut r1 = 0u64;
            for &c in f.iter().rev() {
                let nr0 = (r0 * a0 + nqr * ((r1 * a1) % q) + c) % q;
                let nr1 = (r0 * a1 + r1 * a0) % q;
                r0 = nr0;
                r1 = nr1;
            }
            let nrm = (r0 * r0 + q * q - (nqr * ((r1 * r1) % q)) % q) % q;
            let leg = if r0 == 0 && r1 == 0 {
                0
            } else {
                i64::from(leg_tbl[nrm as usize])
            };
            m2 += 1 + leg;
        }
    }

    // F_{q^3} using precomputed O(1) Frobenius and O(1) Legendre table
    let ctx3 = Fq3Ctx::new(q);
    let mut dummy = FieldCounters::default();
    let mut m3 = 1i64;
    // Notice: for a1 == 0 && a2 == 0, x is in F_q -> already counted in m1!
    // Wait: loop all (a0, a1, a2) cleanly in fast arithmetic:
    let c0_3 = ctx3.c0;
    let c1_3 = ctx3.c1;
    let tf0 = ctx3.t_frob.0;
    let tf1 = ctx3.t_frob.1;
    let tf2 = ctx3.t_frob.2;
    let t2f0 = ctx3.t2_frob.0;
    let t2f1 = ctx3.t2_frob.1;
    let t2f2 = ctx3.t2_frob.2;
    let mul_fast = |a: (u64, u64, u64), b: (u64, u64, u64)| -> (u64, u64, u64) {
        let d0 = a.0 * b.0;
        let d1 = a.0 * b.1 + a.1 * b.0;
        let d2 = a.0 * b.2 + a.1 * b.1 + a.2 * b.0;
        let d3 = (a.1 * b.2 + a.2 * b.1) % q;
        let d4 = (a.2 * b.2) % q;
        (
            (d0 + c0_3 * d3) % q,
            (d1 + c0_3 * d4 + c1_3 * d3) % q,
            (d2 + c1_3 * d4) % q,
        )
    };
    let frob_fast = |a: (u64, u64, u64)| -> (u64, u64, u64) {
        (
            (a.0 + a.1 * tf0 + a.2 * t2f0) % q,
            (a.1 * tf1 + a.2 * t2f1) % q,
            (a.1 * tf2 + a.2 * t2f2) % q,
        )
    };
    for a0 in 0..q {
        for a1 in 0..q {
            for a2 in 0..q {
                let x = (a0, a1, a2);
                let mut r = (0u64, 0u64, 0u64);
                for &c in f.iter().rev() {
                    r = mul_fast(r, x);
                    r.0 = (r.0 + c) % q;
                }
                let leg = if r == (0, 0, 0) {
                    0
                } else {
                    let rf = frob_fast(r);
                    let rf2 = frob_fast(rf);
                    let nrm = mul_fast(mul_fast(r, rf), rf2).0;
                    i64::from(leg_tbl[nrm as usize])
                };
                m3 += 1 + leg;
            }
        }
    }
    let _ = (&mut dummy, fp_pow_raw(1, 1, q), legendre_raw(1, q));

    let qi = i128::from(q);
    let s1 = qi + 1 - i128::from(m1);
    let s2 = qi * qi + 1 - i128::from(m2);
    let s3 = qi * qi * qi + 1 - i128::from(m3);
    let a1 = -s1;
    let a2 = (s1 * s1 - s2) / 2;
    let a3 = -(s1 * s1 * s1 - 3 * s1 * s2 + 2 * s3) / 6;
    let order = (qi * qi * qi + 1) + a1 * (qi * qi + 1) + a2 * (qi + 1) + a3;
    assert!(order > 0);
    order as u64
}

// ---------------------------------------------------------------------------
// Even-degree balanced genus-2 Jacobian Jac(C_2)(F_p): y^2 = x^6 + A*x^2 + B
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct DivEven2 {
    pub u: PolyFp,
    pub v: PolyFp,
    pub n_inf: i32,
}

#[derive(Clone, Debug)]
pub struct JacEven2 {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub f: PolyFp,
    pub h_pos: PolyFp,
    pub h_neg: PolyFp,
}

impl JacEven2 {
    pub fn new(p: u64, a: u64, b: u64) -> Self {
        Self {
            p,
            a,
            b,
            f: vec![b % p, 0, a % p, 0, 0, 0, 1],
            h_pos: vec![0, 0, 0, 1],
            h_neg: vec![0, 0, 0, p - 1],
        }
    }

    pub fn identity(&self) -> DivEven2 {
        DivEven2 {
            u: vec![1],
            v: Vec::new(),
            n_inf: 1,
        }
    }

    pub fn pi_star(&self, pt: EcPoint) -> DivEven2 {
        match pt {
            EcPoint::Inf => self.identity(),
            EcPoint::Aff(x, y) => DivEven2 {
                u: vec![fp_neg(x, self.p), 0, 1],
                v: if y == 0 { Vec::new() } else { vec![y] },
                n_inf: 0,
            },
        }
    }

    pub fn neg(&self, d: &DivEven2) -> DivEven2 {
        let mut dummy = FieldCounters::default();
        let (_, v_neg) = poly_divmod(&poly_neg(&d.v, self.p), &d.u, self.p, &mut dummy);
        let m_inf = 2 - poly_deg(&d.u) as i32 - d.n_inf;
        DivEven2 {
            u: d.u.clone(),
            v: v_neg,
            n_inf: m_inf,
        }
    }

    pub fn is_valid(&self, d: &DivEven2) -> bool {
        let du = poly_deg(&d.u);
        if !(0..=2).contains(&du) || *d.u.last().unwrap() != 1 || poly_deg(&d.v) >= du {
            return false;
        }
        let m = 2 - du as i32 - d.n_inf;
        if d.n_inf < 0 || m < 0 {
            return false;
        }
        let mut ctr = FieldCounters::default();
        let v2 = poly_mul(&d.v, &d.v, self.p, &mut ctr);
        let diff = poly_sub(&self.f, &v2, self.p);
        let (_, rem) = poly_divmod(&diff, &d.u, self.p, &mut ctr);
        rem.is_empty()
    }

    fn ord_inf(&self, v_poly: &[u64], diff: &[u64]) -> (i32, i32) {
        let dv = poly_deg(v_poly) as i32;
        let dd = poly_deg(diff) as i32;
        if dv > 3 {
            (-dv, -dv)
        } else if dv < 3 {
            (-3, -3)
        } else {
            let lc = v_poly[3];
            if lc == 1 {
                (3 - dd, -3)
            } else if lc == self.p - 1 {
                (-3, 3 - dd)
            } else {
                (-3, -3)
            }
        }
    }

    fn reduce_step(
        &self,
        u: &[u64],
        v: &[u64],
        n: i32,
        m: i32,
        mode: u8, // 0=plain, 1=pos, 2=neg
        ctr: &mut FieldCounters,
    ) -> (PolyFp, PolyFp, i32, i32) {
        let p = self.p;
        let v_big = match mode {
            0 => v.to_vec(),
            1 => {
                let (_, rem) = poly_divmod(&poly_sub(&self.h_pos, v, p), u, p, ctr);
                poly_sub(&self.h_pos, &rem, p)
            }
            _ => {
                let (_, rem) = poly_divmod(&poly_sub(&self.h_neg, v, p), u, p, ctr);
                poly_sub(&self.h_neg, &rem, p)
            }
        };
        let v2 = poly_mul(&v_big, &v_big, p, ctr);
        let diff = poly_sub(&self.f, &v2, p);
        let (kp, km) = self.ord_inf(&v_big, &diff);
        let (u_raw, rem) = poly_divmod(&diff, u, p, ctr);
        debug_assert!(rem.is_empty());
        let u_new = poly_monic(&u_raw, p, ctr);
        let (_, v_new) = poly_divmod(&poly_neg(&v_big, p), &u_new, p, ctr);
        let du_new = poly_deg(&u_new) as i32;
        let n_new = n - (du_new + kp);
        let m_new = m - (du_new + km);
        debug_assert_eq!(du_new + n_new + m_new, 2);
        (u_new, v_new, n_new, m_new)
    }

    fn balance(
        &self,
        mut u: PolyFp,
        mut v: PolyFp,
        mut n: i32,
        mut m: i32,
        ctr: &mut FieldCounters,
    ) -> DivEven2 {
        for _ in 0..32 {
            let du = poly_deg(&u) as i32;
            if du <= 2 && n >= 0 && m >= 0 {
                return DivEven2 { u, v, n_inf: n };
            }
            let mode = if du > 2 {
                if du == 3 {
                    if n < m { 1 } else { 2 }
                } else {
                    0
                }
            } else if n < 0 {
                2
            } else {
                1
            };
            let (un, vn, nn, mn) = self.reduce_step(&u, &v, n, m, mode, ctr);
            u = un;
            v = vn;
            n = nn;
            m = mn;
        }
        panic!("JacEven2 balance did not converge");
    }

    pub fn add(&self, d1: &DivEven2, d2: &DivEven2, ctr: &mut FieldCounters) -> DivEven2 {
        if d1.u.len() == 1 && d1.n_inf == 1 {
            return d2.clone();
        }
        if d2.u.len() == 1 && d2.n_inf == 1 {
            return d1.clone();
        }
        let p = self.p;
        let m1 = 2 - poly_deg(&d1.u) as i32 - d1.n_inf;
        let m2 = 2 - poly_deg(&d2.u) as i32 - d2.n_inf;

        let (d_1, e1, e2) = poly_xgcd(&d1.u, &d2.u, p, ctr);
        let v_sum = poly_add(&d1.v, &d2.v, p);
        let (d, c1, c2) = poly_xgcd(&d_1, &v_sum, p, ctr);

        let s1 = poly_mul(&c1, &e1, p, ctr);
        let s2 = poly_mul(&c1, &e2, p, ctr);
        let s3 = c2;

        let u1_u2 = poly_mul(&d1.u, &d2.u, p, ctr);
        let d_sq = poly_mul(&d, &d, p, ctr);
        let (u_raw, rem_u) = poly_divmod(&u1_u2, &d_sq, p, ctr);
        debug_assert!(rem_u.is_empty());
        let u = poly_monic(&u_raw, p, ctr);

        let t1 = poly_mul(&poly_mul(&s1, &d1.u, p, ctr), &d2.v, p, ctr);
        let t2 = poly_mul(&poly_mul(&s2, &d2.u, p, ctr), &d1.v, p, ctr);
        let v1_v2 = poly_mul(&d1.v, &d2.v, p, ctr);
        let t3 = poly_mul(&s3, &poly_add(&v1_v2, &self.f, p), p, ctr);
        let num = poly_add(&poly_add(&t1, &t2, p), &t3, p);
        let (v_div, rem_v) = poly_divmod(&num, &d, p, ctr);
        debug_assert!(rem_v.is_empty());
        let (_, v) = poly_divmod(&v_div, &u, p, ctr);

        let dd = poly_deg(&d) as i32;
        let n = d1.n_inf + d2.n_inf - 1 + dd;
        let m = m1 + m2 - 1 + dd;
        debug_assert_eq!(poly_deg(&u) as i32 + n + m, 2);
        self.balance(u, v, n, m, ctr)
    }

    pub fn scalar_mul(&self, mut k: u64, d: &DivEven2, ctr: &mut FieldCounters) -> DivEven2 {
        let mut res = self.identity();
        let mut base = d.clone();
        while k > 0 {
            if k & 1 == 1 {
                res = self.add(&res, &base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.add(&base, &base, ctr);
            }
        }
        res
    }

    /// Finds a non-trivial divisor in the complementary `E_2` component (`[N] D_rand`),
    /// whose order divides `4 * #E_2` and is coprime to prime `N = #E_1`.
    pub fn find_e2_randomizer(&self, n_e1: u64) -> DivEven2 {
        let mut ctr = FieldCounters::default();
        for x in 1..self.p {
            let x2 = fp_mul_raw(x, x, self.p);
            let x6 = fp_mul_raw(fp_mul_raw(x2, x2, self.p), x2, self.p);
            let rhs = fp_add(
                fp_add(x6, fp_mul_raw(self.a, x2, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = fp_sqrt_raw(rhs, self.p) {
                if y == 0 {
                    continue;
                }
                let d_pt = DivEven2 {
                    u: vec![fp_neg(x, self.p), 1],
                    v: vec![y],
                    n_inf: 0,
                };
                let d2 = self.scalar_mul(n_e1, &d_pt, &mut ctr);
                if d2 != self.identity() {
                    return d2;
                }
            }
        }
        panic!("no E_2 randomizer found on JacEven2");
    }

    /// Canonical degree-1 point divisor `(x - xp, yp, 0)` for testing.
    pub fn affine_point_div(&self, xp: u64, yp: u64) -> DivEven2 {
        DivEven2 {
            u: poly_strip(vec![fp_neg(xp, self.p), 1]),
            v: if yp == 0 { Vec::new() } else { vec![yp] },
            n_inf: 0,
        }
    }
}
