use crate::curve::{EllipticCurve, EllipticCurveP2, Point, PointP2};
use crate::field::{Fp, Fp2, Fp2Elem, Fp3, Fp3Elem, SplitMix64, ZModP2};

/// Inert-infinity degree-6 bielliptic genus-2 curve C / F_p:
///   Y^2 = f6(X) = f1(s + mu * X^2) = c6*X^6 + c4*X^4 + c2*X^2 + c0,
/// where mu = delta * f1(s) is a NON-SQUARE in F_p, so c6 = mu^3 is a non-square!
///
/// Projections:
///   pi1(X, Y) = (s + mu * X^2, Y)                                  in E1(F_p)
///   pi2(X, Y) = (t + 1 / (f1(s) * X^2), Y / (f1(s)^2 * X^3))       in E2(F_p)
///
/// Because c6 is a non-square in F_p, EVERY nonzero divisor class in Jac(C)(F_p)
/// has a UNIQUE reduced Mumford representation <X^2 + u1*X + u0, v1*X + v0>
/// relative to D_infty = (infty_+) + (infty_-).
#[derive(Clone, Debug)]
pub struct GluedGenus2 {
    pub fp: Fp,
    pub e1: EllipticCurve,
    pub e2: EllipticCurve,
    pub s: u64,
    pub t: u64,
    pub delta: u64,
    pub mu: u64,
    pub f1_s: u64,
    /// Even-degree coefficients [c0, c2, c4, c6] of f6(X) = c6*X^6 + c4*X^4 + c2*X^2 + c0.
    pub f6_even: [u64; 4],
    /// Full degree-6 polynomial f6(X) = [c0, 0, c2, 0, c4, 0, c6].
    pub f6: [u64; 7],
}

/// Reduced divisor in Jac(C)(F_p) for an inert-infinity degree-6 curve.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Divisor {
    Identity,
    /// u(X) = X^2 + u1*X + u0, v(X) = v1*X + v0, with u | (v^2 - f6).
    Deg2 {
        u1: u64,
        u0: u64,
        v1: u64,
        v0: u64,
    },
}

/// Cantor step Miller-function record for Panel 3.
#[derive(Clone, Debug)]
pub enum MillerStepFn {
    /// Division/cancellation by monic polynomial d(X) (deg 1 or 2) with no reduction.
    Vertical(Vec<u64>),
    /// Reduction step: (d(X) * (Y - b(X))) / a_next(X), where deg(b) <= 3, deg(a_next) == 2.
    Reduction {
        d: Vec<u64>,
        b: Vec<u64>,
        a_next: [u64; 3],
    },
}

/// Solve the unique Mobius map M(x) = t + delta / (x - s) taking alpha_i -> beta_i (i=0,1,2)
/// over F_p. Returns None if M is affine (no finite pole s) or degenerate.
pub fn mobius_from_three_fp(
    fp: Fp,
    alpha: [u64; 3],
    beta: [u64; 3],
) -> Option<(u64, u64, u64)> {
    // (alpha_i - s)(beta_i - t) = delta => alpha_i*beta_i - t*alpha_i - s*beta_i + (s*t - delta) = 0.
    // Subtracting i=0 from i=1 and i=2 gives a 2x2 linear system for (t, s):
    //   (a1 - a0)*t + (b1 - b0)*s = a1*b1 - a0*b0
    //   (a2 - a0)*t + (b2 - b0)*s = a2*b2 - a0*b0
    let a10 = fp.sub(alpha[1], alpha[0]);
    let b10 = fp.sub(beta[1], beta[0]);
    let r1 = fp.sub(fp.mul(alpha[1], beta[1]), fp.mul(alpha[0], beta[0]));

    let a20 = fp.sub(alpha[2], alpha[0]);
    let b20 = fp.sub(beta[2], beta[0]);
    let r2 = fp.sub(fp.mul(alpha[2], beta[2]), fp.mul(alpha[0], beta[0]));

    let det = fp.sub(fp.mul(a10, b20), fp.mul(a20, b10));
    if det == 0 {
        return None;
    }
    let inv_det = fp.inv(det)?;
    let t = fp.mul(fp.sub(fp.mul(r1, b20), fp.mul(r2, b10)), inv_det);
    let s = fp.mul(fp.sub(fp.mul(a10, r2), fp.mul(a20, r1)), inv_det);
    let delta = fp.mul(fp.sub(alpha[0], s), fp.sub(beta[0], t));
    if delta == 0 {
        return None;
    }
    Some((s, t, delta))
}

/// Same Mobius solver over F_{p^3}, returning (s, t, delta) in F_p when Galois-invariant!
pub fn mobius_from_three_fp3(
    f3: Fp3,
    alpha: [Fp3Elem; 3],
    beta: [Fp3Elem; 3],
) -> Option<(u64, u64, u64)> {
    let a10 = f3.sub(alpha[1], alpha[0]);
    let b10 = f3.sub(beta[1], beta[0]);
    let r1 = f3.sub(f3.mul(alpha[1], beta[1]), f3.mul(alpha[0], beta[0]));

    let a20 = f3.sub(alpha[2], alpha[0]);
    let b20 = f3.sub(beta[2], beta[0]);
    let r2 = f3.sub(f3.mul(alpha[2], beta[2]), f3.mul(alpha[0], beta[0]));

    let det = f3.sub(f3.mul(a10, b20), f3.mul(a20, b10));
    if det == f3.zero() {
        return None;
    }
    let inv_det = f3.inv(det)?;
    let t = f3.mul(f3.sub(f3.mul(r1, b20), f3.mul(r2, b10)), inv_det);
    let s = f3.mul(f3.sub(f3.mul(a10, r2), f3.mul(a20, r1)), inv_det);
    let delta = f3.mul(f3.sub(alpha[0], s), f3.sub(beta[0], t));
    if delta == f3.zero() {
        return None;
    }
    // Verify Galois invariance: all three must lie in the prime subfield F_p!
    if s.c[1] != 0 || s.c[2] != 0 || t.c[1] != 0 || t.c[2] != 0 || delta.c[1] != 0 || delta.c[2] != 0 {
        return None;
    }
    Some((s.c[0], t.c[0], delta.c[0]))
}

impl GluedGenus2 {
    /// Construct GluedGenus2 from (e1, e2, s, t, delta) verifying inert infinity (mu non-square)
    /// and exact curve-equation identity f2(t + delta/(x1 - s)) == delta^3 / (f1(s)(x1 - s)^3) f1(x1).
    pub fn from_mobius(
        e1: EllipticCurve,
        e2: EllipticCurve,
        s: u64,
        t: u64,
        delta: u64,
    ) -> Option<Self> {
        let fp = e1.fp;
        assert_eq!(fp.p, e2.fp.p);
        let f1_s = e1.eval_rhs(s);
        if f1_s == 0 || delta == 0 {
            return None;
        }
        let mu = fp.mul(delta, f1_s);
        // Require inert infinity: mu non-square in F_p => c6 = mu^3 non-square in F_p!
        if fp.legendre(mu) != -1 {
            return None;
        }
        // Expand f1(s + mu*X^2) = c0 + c2*X^2 + c4*X^4 + c6*X^6.
        // f1(s + z) = f1(s) + f1'(s)*z + (3*s + e1.c2)*z^2 + z^3.
        let c0 = f1_s;
        let k1 = e1.eval_rhs_deriv(s);
        let k2 = fp.add(fp.mul(3 % fp.p, s), e1.c2);
        let mu2 = fp.sq(mu);
        let mu3 = fp.mul(mu2, mu);
        let c2 = fp.mul(k1, mu);
        let c4 = fp.mul(k2, mu2);
        let c6 = mu3;

        // Cross-check that the induced e2 equation matches e2 identically!
        // f2(x2) must equal (x2 - t)^3 + (k1*delta/f1_s)*(x2 - t)^2 + (k2*delta^2/f1_s)*(x2 - t) + delta^3/f1_s.
        let inv_f1_s = fp.inv(f1_s)?;
        let d2 = fp.sq(delta);
        let d3 = fp.mul(d2, delta);
        let b2 = fp.mul(fp.mul(k1, delta), inv_f1_s);
        let b1 = fp.mul(fp.mul(k2, d2), inv_f1_s);
        let b0 = fp.mul(d3, inv_f1_s);
        // Shift u = x2 - t => u^3 + b2*u^2 + b1*u + b0 in terms of x2:
        let neg_t = fp.neg(t);
        let t2 = fp.sq(neg_t);
        let t3 = fp.mul(t2, neg_t);
        let check_c2 = fp.add(fp.mul(3 % fp.p, neg_t), b2);
        let check_c1 = fp.add(
            fp.add(fp.mul(3 % fp.p, t2), fp.mul(fp.add(b2, b2), neg_t)),
            b1,
        );
        let check_c0 = fp.add(fp.add(fp.add(t3, fp.mul(b2, t2)), fp.mul(b1, neg_t)), b0);
        if check_c2 != e2.c2 || check_c1 != e2.c1 || check_c0 != e2.c0 {
            return None;
        }

        // Check smoothness of C: disc(g(u)) != 0 where g(u) = c6*u^3 + c4*u^2 + c2*u + c0, and c0 != 0, c6 != 0.
        // Since g(u) = f1(s + mu*u) and e1 is smooth with f1(s) != 0 and mu != 0, f6 is automatically squarefree!
        if !e1.is_smooth() {
            return None;
        }

        Some(Self {
            fp,
            e1,
            e2,
            s,
            t,
            delta,
            mu,
            f1_s,
            f6_even: [c0, c2, c4, c6],
            f6: [c0, 0, c2, 0, c4, 0, c6],
        })
    }

    /// Glue two elliptic curves with full F_p-rational 2-torsion (trying all 6 bijections
    /// to obtain inert infinity mu non-square).
    pub fn glue_split_2torsion(
        e1: EllipticCurve,
        r1: [u64; 3],
        e2: EllipticCurve,
        r2: [u64; 3],
    ) -> Option<Self> {
        const PERMS: [[usize; 3]; 6] = [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ];
        for perm in PERMS {
            let b = [r2[perm[0]], r2[perm[1]], r2[perm[2]]];
            if let Some((s, t, delta)) = mobius_from_three_fp(e1.fp, r1, b)
                && let Some(g) = Self::from_mobius(e1, e2, s, t, delta)
            {
                return Some(g);
            }
        }
        None
    }

    /// Glue two elliptic curves whose 2-torsion cubics are BOTH irreducible over F_p
    /// (e.g., prime-order E_hard and anomalous E_aux) via the 3 Galois-equivariant matchings!
    pub fn glue_irreducible_2torsion(
        e1: EllipticCurve,
        e2: EllipticCurve,
        rng: &mut SplitMix64,
    ) -> Option<Self> {
        let f3 = Fp3::new(e1.fp.p, e1.c0, e1.c1, e1.c2);
        let a0 = f3.generator();
        let a1 = f3.frob(a0);
        let a2 = f3.frob(a1);
        let b0 = f3.find_cubic_root([e2.c0, e2.c1, e2.c2], rng)?;
        let b1 = f3.frob(b0);
        let b2 = f3.frob(b1);
        let cyclic = [[b0, b1, b2], [b1, b2, b0], [b2, b0, b1]];
        for bs in cyclic {
            if let Some((s, t, delta)) = mobius_from_three_fp3(f3, [a0, a1, a2], bs)
                && let Some(g) = Self::from_mobius(e1, e2, s, t, delta)
            {
                return Some(g);
            }
        }
        None
    }

    pub fn eval_f6(&self, x: u64) -> u64 {
        let fp = self.fp;
        let x2 = fp.sq(x);
        let t = fp.add(fp.mul(self.f6_even[3], x2), self.f6_even[2]);
        let t = fp.add(fp.mul(t, x2), self.f6_even[1]);
        fp.add(fp.mul(t, x2), self.f6_even[0])
    }

    pub fn eval_f6_fp2(&self, f2: Fp2, x: Fp2Elem) -> Fp2Elem {
        let x2 = f2.sq(x);
        let t = f2.add(f2.mul(f2.from_fp(self.f6_even[3]), x2), f2.from_fp(self.f6_even[2]));
        let t = f2.add(f2.mul(t, x2), f2.from_fp(self.f6_even[1]));
        f2.add(f2.mul(t, x2), f2.from_fp(self.f6_even[0]))
    }

    /// Projection pi1: C(F_p) -> E1(F_p): (X, Y) -> (s + mu*X^2, Y).
    pub fn pi1(&self, x: u64, y: u64) -> Point {
        let fp = self.fp;
        let x1 = fp.add(self.s, fp.mul(self.mu, fp.sq(x)));
        Point::Affine(x1, y)
    }

    /// Projection pi2: C(F_p) -> E2(F_p): (X, Y) -> (t + 1/(f1_s*X^2), Y/(f1_s^2*X^3)).
    pub fn pi2(&self, x: u64, y: u64) -> Point {
        if x == 0 {
            return Point::Infinity;
        }
        let fp = self.fp;
        let x2_pow = fp.sq(x);
        let x3_pow = fp.mul(x2_pow, x);
        let x2 = fp.add(
            self.t,
            fp.inv(fp.mul(self.f1_s, x2_pow)).expect("x != 0"),
        );
        let y2 = fp
            .div(y, fp.mul(fp.sq(self.f1_s), x3_pow))
            .expect("x != 0");
        Point::Affine(x2, y2)
    }

    /// Pullback pi1^*(P - O1) = <X^2 - u_P, y1> in Jac(C)(F_p).
    pub fn pullback1(&self, p: Point) -> Divisor {
        match p {
            Point::Infinity => Divisor::Identity,
            Point::Affine(x1, y1) => {
                let fp = self.fp;
                let u_p = fp.div(fp.sub(x1, self.s), self.mu).expect("mu != 0");
                Divisor::Deg2 {
                    u1: 0,
                    u0: fp.neg(u_p),
                    v1: 0,
                    v0: y1,
                }
            }
        }
    }

    /// Pullback pi2^*(R - O2) = <X^2 - u_R, v_R * X> in Jac(C)(F_p).
    pub fn pullback2(&self, r: Point) -> Divisor {
        match r {
            Point::Infinity => Divisor::Identity,
            Point::Affine(x2, y2) => {
                let fp = self.fp;
                // x2 - t is NEVER 0 on E2(F_p) because f2(t) = mu^3 / f1_s^4 is a non-square!
                let denom = fp.mul(self.f1_s, fp.sub(x2, self.t));
                let u_r = fp.inv(denom).expect("x2 != t on E2(F_p)");
                let v_r = fp.mul(fp.mul(fp.sq(self.f1_s), y2), u_r);
                Divisor::Deg2 {
                    u1: 0,
                    u0: fp.neg(u_r),
                    v1: v_r,
                    v0: 0,
                }
            }
        }
    }

    /// Forward Richelot gluing homomorphism Phi(P, R) = pi1^*(P - O1) + pi2^*(R - O2).
    pub fn phi(&self, p: Point, r: Point) -> Divisor {
        self.add(self.pullback1(p), self.pullback2(r))
    }

    /// Check Mumford invariant u | (v^2 - f6).
    pub fn is_valid_divisor(&self, d: Divisor) -> bool {
        match d {
            Divisor::Identity => true,
            Divisor::Deg2 { u1, u0, v1, v0 } => {
                let fp = self.fp;
                let u = vec![u0, u1, 1];
                let v2 = poly_mul_fp(fp, &[v0, v1], &[v0, v1]);
                let diff = poly_sub_fp(fp, &self.f6, &v2);
                let (_, rem) = poly_div_rem_fp(fp, &diff, &u);
                rem.is_empty()
            }
        }
    }

    pub fn neg(&self, d: Divisor) -> Divisor {
        match d {
            Divisor::Identity => Divisor::Identity,
            Divisor::Deg2 { u1, u0, v1, v0 } => Divisor::Deg2 {
                u1,
                u0,
                v1: self.fp.neg(v1),
                v0: self.fp.neg(v0),
            },
        }
    }

    /// Exact inert-infinity degree-6 Cantor addition, optionally returning the Miller step function.
    pub fn add_with_miller(&self, d1: Divisor, d2: Divisor) -> (Divisor, Option<MillerStepFn>) {
        let fp = self.fp;
        match (d1, d2) {
            (Divisor::Identity, d) | (d, Divisor::Identity) => (d, None),
            (
                Divisor::Deg2 {
                    u1: u1_1,
                    u0: u1_0,
                    v1: v1_1,
                    v0: v1_0,
                },
                Divisor::Deg2 {
                    u1: u2_1,
                    u0: u2_0,
                    v1: v2_1,
                    v0: v2_0,
                },
            ) => {
                let u1 = vec![u1_0, u1_1, 1];
                let u2 = vec![u2_0, u2_1, 1];
                let v1 = poly_trim_fp(vec![v1_0, v1_1]);
                let v2 = poly_trim_fp(vec![v2_0, v2_1]);
                let v_sum = poly_add_fp(fp, &v1, &v2);

                let (d_1, e1, e2) = poly_xgcd_fp(fp, &u1, &u2);
                let (d, c1, c2) = poly_xgcd_fp(fp, &d_1, &v_sum);

                let s1 = poly_mul_fp(fp, &c1, &e1);
                let s2 = poly_mul_fp(fp, &c1, &e2);
                let s3 = c2;

                let d2_poly = poly_mul_fp(fp, &d, &d);
                let u1u2 = poly_mul_fp(fp, &u1, &u2);
                let (a, rem_a) = poly_div_rem_fp(fp, &u1u2, &d2_poly);
                debug_assert!(rem_a.is_empty());

                if a.len() == 1 {
                    // Sum is Identity; divisor(d) = D1 + D2 - 0.
                    return (Divisor::Identity, Some(MillerStepFn::Vertical(d)));
                }

                // b = (s1*u1*v2 + s2*u2*v1 + s3*(v1*v2 + f6)) / d mod a
                let t1 = poly_mul_fp(fp, &poly_mul_fp(fp, &s1, &u1), &v2);
                let t2 = poly_mul_fp(fp, &poly_mul_fp(fp, &s2, &u2), &v1);
                let v1v2_f6 = poly_add_fp(fp, &poly_mul_fp(fp, &v1, &v2), &self.f6);
                let t3 = poly_mul_fp(fp, &s3, &v1v2_f6);
                let num = poly_add_fp(fp, &poly_add_fp(fp, &t1, &t2), &t3);
                let (b_raw, rem_b) = poly_div_rem_fp(fp, &num, &d);
                debug_assert!(rem_b.is_empty());
                let (_, b) = poly_div_rem_fp(fp, &b_raw, &a);

                if a.len() == 3 {
                    // Already reduced (deg a == 2); make monic.
                    let a_m = poly_monic_fp(fp, &a);
                    let div_out = Divisor::Deg2 {
                        u1: a_m[1],
                        u0: a_m[0],
                        v1: *b.get(1).unwrap_or(&0),
                        v0: *b.first().unwrap_or(&0),
                    };
                    return (div_out, Some(MillerStepFn::Vertical(d)));
                }

                // Inert-infinity theorem: deg(a) == 4 and c6 non-square => deg(f6 - b^2) == 6 ALWAYS,
                // so a' = monic((f6 - b^2) / a) has EXACTLY degree 2 in ONE step!
                debug_assert_eq!(a.len(), 5);
                let b2 = poly_mul_fp(fp, &b, &b);
                let diff = poly_sub_fp(fp, &self.f6, &b2);
                let (a_next_raw, rem_r) = poly_div_rem_fp(fp, &diff, &a);
                debug_assert!(rem_r.is_empty());
                let a_next = poly_monic_fp(fp, &a_next_raw);
                debug_assert_eq!(a_next.len(), 3);
                let neg_b: Vec<u64> = b.iter().map(|&c| fp.neg(c)).collect();
                let (_, b_next) = poly_div_rem_fp(fp, &neg_b, &a_next);

                let div_out = Divisor::Deg2 {
                    u1: a_next[1],
                    u0: a_next[0],
                    v1: *b_next.get(1).unwrap_or(&0),
                    v0: *b_next.first().unwrap_or(&0),
                };
                let step_fn = MillerStepFn::Reduction {
                    d,
                    b,
                    a_next: [a_next[0], a_next[1], a_next[2]],
                };
                (div_out, Some(step_fn))
            }
        }
    }

    pub fn add(&self, d1: Divisor, d2: Divisor) -> Divisor {
        self.add_with_miller(d1, d2).0
    }

    pub fn double(&self, d: Divisor) -> Divisor {
        self.add(d, d)
    }

    pub fn mul(&self, d: Divisor, mut k: u64) -> Divisor {
        let mut acc = Divisor::Identity;
        let mut base = d;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    /// Dual Richelot projection Phi_hat(D) = (pi1_*(D), pi2_*(D)) in E1(F_p) x E2(F_p),
    /// exact for BOTH split and irreducible u(X)!
    pub fn phi_hat(&self, d: Divisor) -> (Point, Point) {
        let fp = self.fp;
        let Divisor::Deg2 { u1, u0, v1, v0 } = d else {
            return (Point::Infinity, Point::Infinity);
        };
        let disc = fp.sub(fp.sq(u1), fp.mul(4 % fp.p, u0));
        let inv2 = fp.inv(2).unwrap();
        if disc == 0 {
            // Double root r = -u1 / 2
            let r = fp.mul(fp.neg(u1), inv2);
            let y = fp.add(fp.mul(v1, r), v0);
            let p1 = self.e1.double(self.pi1(r, y));
            let p2 = self.e2.double(self.pi2(r, y));
            return (p1, p2);
        }
        if let Some(sd) = fp.sqrt(disc) {
            let x1 = fp.mul(fp.sub(sd, u1), inv2);
            let x2 = fp.mul(fp.sub(fp.neg(sd), u1), inv2);
            let y1 = fp.add(fp.mul(v1, x1), v0);
            let y2 = fp.add(fp.mul(v1, x2), v0);
            let p1 = self.e1.add(self.pi1(x1, y1), self.pi1(x2, y2));
            let p2 = self.e2.add(self.pi2(x1, y1), self.pi2(x2, y2));
            (p1, p2)
        } else {
            // Irreducible u(X): work in F_p(sqrt(disc)) where X1, X2 are Galois conjugates.
            let f2 = Fp2::new(fp.p, disc);
            let neg_u1_half = fp.mul(fp.neg(u1), inv2);
            let x1 = Fp2Elem {
                c0: neg_u1_half,
                c1: inv2,
            };
            let x2 = Fp2Elem {
                c0: neg_u1_half,
                c1: fp.neg(inv2),
            };
            let y1 = f2.add(f2.mul(f2.from_fp(v1), x1), f2.from_fp(v0));
            let y2 = f2.add(f2.mul(f2.from_fp(v1), x2), f2.from_fp(v0));

            let e1_p1 = crate::curve::PointFp2::Affine(
                f2.add(f2.from_fp(self.s), f2.mul(f2.from_fp(self.mu), f2.sq(x1))),
                y1,
            );
            let e1_p2 = crate::curve::PointFp2::Affine(
                f2.add(f2.from_fp(self.s), f2.mul(f2.from_fp(self.mu), f2.sq(x2))),
                y2,
            );
            let sum1 = match self.e1.add_fp2(f2, e1_p1, e1_p2) {
                crate::curve::PointFp2::Infinity => Point::Infinity,
                crate::curve::PointFp2::Affine(rx, ry) => {
                    debug_assert_eq!(rx.c1, 0);
                    debug_assert_eq!(ry.c1, 0);
                    Point::Affine(rx.c0, ry.c0)
                }
            };

            let f1_s_f2 = f2.from_fp(self.f1_s);
            let f1_s2_f2 = f2.from_fp(fp.sq(self.f1_s));
            let t_f2 = f2.from_fp(self.t);
            let x1_2 = f2.sq(x1);
            let x1_3 = f2.mul(x1_2, x1);
            let x2_2 = f2.sq(x2);
            let x2_3 = f2.mul(x2_2, x2);
            let e2_p1 = crate::curve::PointFp2::Affine(
                f2.add(t_f2, f2.inv(f2.mul(f1_s_f2, x1_2)).unwrap()),
                f2.div(y1, f2.mul(f1_s2_f2, x1_3)).unwrap(),
            );
            let e2_p2 = crate::curve::PointFp2::Affine(
                f2.add(t_f2, f2.inv(f2.mul(f1_s_f2, x2_2)).unwrap()),
                f2.div(y2, f2.mul(f1_s2_f2, x2_3)).unwrap(),
            );
            let sum2 = match self.e2.add_fp2(f2, e2_p1, e2_p2) {
                crate::curve::PointFp2::Infinity => Point::Infinity,
                crate::curve::PointFp2::Affine(rx, ry) => {
                    debug_assert_eq!(rx.c1, 0);
                    debug_assert_eq!(ry.c1, 0);
                    Point::Affine(rx.c0, ry.c0)
                }
            };
            (sum1, sum2)
        }
    }

    /// If D splits over F_p into (A1) + (A2) - D_infty, return the two F_p-points ((x1, y1), (x2, y2)).
    pub fn split_points_fp(&self, d: Divisor) -> Option<((u64, u64), (u64, u64))> {
        let Divisor::Deg2 { u1, u0, v1, v0 } = d else {
            return None;
        };
        let fp = self.fp;
        let disc = fp.sub(fp.sq(u1), fp.mul(4 % fp.p, u0));
        let sd = fp.sqrt(disc)?;
        let inv2 = fp.inv(2).unwrap();
        let x1 = fp.mul(fp.sub(sd, u1), inv2);
        let x2 = fp.mul(fp.sub(fp.neg(sd), u1), inv2);
        let y1 = fp.add(fp.mul(v1, x1), v0);
        let y2 = fp.add(fp.mul(v1, x2), v0);
        Some(((x1, y1), (x2, y2)))
    }

    /// Construct a reduced divisor from two affine F_p-points A1 != -A2.
    pub fn divisor_from_two_points(&self, a1: (u64, u64), a2: (u64, u64)) -> Option<Divisor> {
        let fp = self.fp;
        let (x1, y1) = a1;
        let (x2, y2) = a2;
        if x1 == x2 {
            if fp.add(y1, y2) == 0 {
                return Some(Divisor::Identity);
            }
            // Double point (x1, y1): u(X) = (X - x1)^2, v(x1) = y1, 2*y1*v1 = f6'(x1)
            let u1 = fp.neg(fp.add(x1, x1));
            let u0 = fp.sq(x1);
            // f6'(x) = 6*c6*x^5 + 4*c4*x^3 + 2*c2*x
            let x2p = fp.sq(x1);
            let x3p = fp.mul(x2p, x1);
            let x5p = fp.mul(x3p, x2p);
            let df = fp.add(
                fp.add(
                    fp.mul(6 % fp.p, fp.mul(self.f6_even[3], x5p)),
                    fp.mul(4 % fp.p, fp.mul(self.f6_even[2], x3p)),
                ),
                fp.mul(2 % fp.p, fp.mul(self.f6_even[1], x1)),
            );
            let v1 = fp.div(df, fp.add(y1, y1))?;
            let v0 = fp.sub(y1, fp.mul(v1, x1));
            return Some(Divisor::Deg2 { u1, u0, v1, v0 });
        }
        let u1 = fp.neg(fp.add(x1, x2));
        let u0 = fp.mul(x1, x2);
        let v1 = fp.div(fp.sub(y2, y1), fp.sub(x2, x1))?;
        let v0 = fp.sub(y1, fp.mul(v1, x1));
        Some(Divisor::Deg2 { u1, u0, v1, v0 })
    }
}

/// Exact Z / p^2 Z lift of GluedGenus2 preserving pi1: C_tilde -> E1_tilde and pi2: C_tilde -> E2_tilde!
#[derive(Clone, Debug)]
pub struct GluedGenus2P2 {
    pub ring: ZModP2,
    pub base: GluedGenus2,
    pub e1_p2: EllipticCurveP2,
    pub e2_p2: EllipticCurveP2,
    pub s: u128,
    pub t: u128,
    pub delta: u128,
    pub mu: u128,
    pub f1_s: u128,
    pub f6: [u128; 7],
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DivisorP2 {
    Identity,
    Deg2 {
        u1: u128,
        u0: u128,
        v1: u128,
        v0: u128,
    },
}

impl GluedGenus2P2 {
    /// Lift C, E1, E2 compatibly to Z / p^2 Z with optional p-multiples perturbation on E1/s/t/delta.
    pub fn lift(base: GluedGenus2, shift_c0: u64, shift_c1: u64) -> Self {
        let ring = ZModP2::new(base.fp.p);
        let p_u = u128::from(base.fp.p);
        let e1_p2 = EllipticCurveP2::new(
            base.fp.p,
            u128::from(base.e1.c2),
            ring.add(u128::from(base.e1.c1), u128::from(shift_c1) * p_u),
            ring.add(u128::from(base.e1.c0), u128::from(shift_c0) * p_u),
        );
        let s = u128::from(base.s);
        let t = u128::from(base.t);
        let delta = u128::from(base.delta);
        let f1_s = e1_p2.eval_rhs(s);
        let mu = ring.mul(delta, f1_s);

        let k1 = e1_p2.eval_rhs_deriv(s);
        let k2 = ring.add(ring.mul(3, s), e1_p2.c2);
        let mu2 = ring.mul(mu, mu);
        let mu3 = ring.mul(mu2, mu);
        let c0 = f1_s;
        let c2 = ring.mul(k1, mu);
        let c4 = ring.mul(k2, mu2);
        let c6 = mu3;

        // Exact induced lifted E2 over Z/p^2Z
        let inv_f1_s = ring.inv(f1_s).expect("f1_s unit mod p^2");
        let d2 = ring.mul(delta, delta);
        let d3 = ring.mul(d2, delta);
        let b2 = ring.mul(ring.mul(k1, delta), inv_f1_s);
        let b1 = ring.mul(ring.mul(k2, d2), inv_f1_s);
        let b0 = ring.mul(d3, inv_f1_s);
        let neg_t = ring.neg(t);
        let t2 = ring.mul(neg_t, neg_t);
        let t3 = ring.mul(t2, neg_t);
        let e2_c2 = ring.add(ring.mul(3, neg_t), b2);
        let e2_c1 = ring.add(
            ring.add(ring.mul(3, t2), ring.mul(ring.add(b2, b2), neg_t)),
            b1,
        );
        let e2_c0 = ring.add(ring.add(ring.add(t3, ring.mul(b2, t2)), ring.mul(b1, neg_t)), b0);
        let e2_p2 = EllipticCurveP2::new(base.fp.p, e2_c2, e2_c1, e2_c0);

        Self {
            ring,
            base,
            e1_p2,
            e2_p2,
            s,
            t,
            delta,
            mu,
            f1_s,
            f6: [c0, 0, c2, 0, c4, 0, c6],
        }
    }

    pub fn pullback1_p2(&self, pt: PointP2) -> Option<DivisorP2> {
        match pt {
            PointP2::Infinity => Some(DivisorP2::Identity),
            PointP2::Affine(x1, y1) => {
                let r = self.ring;
                let u_p = r.div(r.sub(x1, self.s), self.mu)?;
                Some(DivisorP2::Deg2 {
                    u1: 0,
                    u0: r.neg(u_p),
                    v1: 0,
                    v0: y1,
                })
            }
        }
    }

    pub fn pullback2_p2(&self, pt: PointP2) -> Option<DivisorP2> {
        match pt {
            PointP2::Infinity => Some(DivisorP2::Identity),
            PointP2::Affine(x2, y2) => {
                let r = self.ring;
                let denom = r.mul(self.f1_s, r.sub(x2, self.t));
                let u_r = r.inv(denom)?;
                let v_r = r.mul(r.mul(r.mul(self.f1_s, self.f1_s), y2), u_r);
                Some(DivisorP2::Deg2 {
                    u1: 0,
                    u0: r.neg(u_r),
                    v1: v_r,
                    v0: 0,
                })
            }
        }
    }

    pub fn phi_p2(&self, p: PointP2, r: PointP2) -> Option<DivisorP2> {
        let d1 = self.pullback1_p2(p)?;
        let d2 = self.pullback2_p2(r)?;
        self.add_p2(d1, d2)
    }

    /// Exact degree-6 inert-infinity Cantor doubling over Z / p^2 Z.
    /// For odd-order Jacobians, gcd(u, 2v) = 1 mod p ALWAYS, so Bezout inverse exists in Z/p^2Z!
    pub fn double_p2(&self, d: DivisorP2) -> Option<DivisorP2> {
        let r = self.ring;
        let DivisorP2::Deg2 { u1, u0, v1, v0 } = d else {
            return Some(DivisorP2::Identity);
        };
        let u = [u0, u1, 1];
        let two_v = [r.add(v0, v0), r.add(v1, v1)];
        // Solve s_u * u + s_v * (2v) = 1 mod u (since deg u = 2, deg 2v <= 1).
        let (inv_2v_mod_u, ok) = poly_inv_mod_deg2_p2(r, two_v, u);
        if !ok {
            return None;
        }
        // Hensel step for b = v + u * ((f6 - v^2)/u * inv_2v mod u) mod u^2.
        let v = vec![v0, v1];
        let v2 = poly_mul_p2(r, &v, &v);
        let diff = poly_sub_p2(r, &self.f6, &v2);
        let (q, rem) = poly_div_rem_monic_p2(r, &diff, &u);
        debug_assert!(rem.iter().all(|&c| c == 0));
        let k_raw = poly_mul_p2(r, &q, &inv_2v_mod_u);
        let (_, k) = poly_div_rem_monic_p2(r, &k_raw, &u);
        let a = poly_mul_p2(r, &u, &u); // monic deg 4
        let b = poly_add_p2(r, &v, &poly_mul_p2(r, &u, &k));
        let (_, b) = poly_div_rem_monic_p2(r, &b, &a);
        self.reduce_deg4_p2(&a, &b)
    }

    /// Exact degree-6 inert-infinity Cantor addition over Z / p^2 Z for coprime u1, u2 mod p
    /// (with automatic delegate to double_p2 when D1 == D2).
    pub fn add_p2(&self, d1: DivisorP2, d2: DivisorP2) -> Option<DivisorP2> {
        let r = self.ring;
        match (d1, d2) {
            (DivisorP2::Identity, d) | (d, DivisorP2::Identity) => Some(d),
            (
                DivisorP2::Deg2 {
                    u1: u1_1,
                    u0: u1_0,
                    v1: v1_1,
                    v0: v1_0,
                },
                DivisorP2::Deg2 {
                    u1: u2_1,
                    u0: u2_0,
                    v1: v2_1,
                    v0: v2_0,
                },
            ) => {
                if d1 == d2 {
                    return self.double_p2(d1);
                }
                let u1 = [u1_0, u1_1, 1];
                let u2 = [u2_0, u2_1, 1];
                // Compute s1 * u1 == 1 mod u2 using explicit 2x2 Sylvester / linear reduction.
                let (s1, ok) = poly_inv_deg2_mod_deg2_p2(r, u1, u2);
                if !ok {
                    return None;
                }
                // CRT: b = v1 + u1 * (s1 * (v2 - v1) mod u2) mod (u1*u2)
                let v1 = vec![v1_0, v1_1];
                let v2 = vec![v2_0, v2_1];
                let dv = poly_sub_p2(r, &v2, &v1);
                let prod = poly_mul_p2(r, &s1, &dv);
                let (_, k) = poly_div_rem_monic_p2(r, &prod, &u2);
                let a = poly_mul_p2(r, &u1, &u2);
                let b = poly_add_p2(r, &v1, &poly_mul_p2(r, &u1, &k));
                let (_, b) = poly_div_rem_monic_p2(r, &b, &a);
                self.reduce_deg4_p2(&a, &b)
            }
        }
    }

    fn reduce_deg4_p2(&self, a: &[u128], b: &[u128]) -> Option<DivisorP2> {
        let r = self.ring;
        let b2 = poly_mul_p2(r, b, b);
        let diff = poly_sub_p2(r, &self.f6, &b2);
        let (a_next_raw, rem) = poly_div_rem_monic_p2(r, &diff, a);
        debug_assert!(rem.iter().all(|&c| c == 0));
        // Inert infinity => leading coeff of a_next_raw is c6 - b3^2, ALWAYS a unit mod p^2!
        if a_next_raw.len() < 3 {
            return None;
        }
        let lead_inv = r.inv(a_next_raw[2])?;
        let a_next = [
            r.mul(a_next_raw[0], lead_inv),
            r.mul(a_next_raw[1], lead_inv),
            1,
        ];
        let neg_b: Vec<u128> = b.iter().map(|&c| r.neg(c)).collect();
        let (_, b_next) = poly_div_rem_monic_p2(r, &neg_b, &a_next);
        Some(DivisorP2::Deg2 {
            u1: a_next[1],
            u0: a_next[0],
            v1: *b_next.get(1).unwrap_or(&0),
            v0: *b_next.first().unwrap_or(&0),
        })
    }

    pub fn mul_p2(&self, d: DivisorP2, mut k: u64) -> Option<DivisorP2> {
        let mut acc = DivisorP2::Identity;
        let mut base = d;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add_p2(acc, base)?;
            }
            k >>= 1;
            if k > 0 {
                base = self.double_p2(base)?;
            }
        }
        Some(acc)
    }

    /// Exact 2-dimensional genus-2 formal-group logarithm (ell_1, ell_2) in (F_p)^2
    /// of [m]D in Jac(C_tilde)_1(Z/p^2Z) on (omega_1, omega_2) = (dX/2Y, X dX/2Y),
    /// computed directly from D_prev = [m-1]D reducing to -D mod p!
    pub fn formal_group_log_of_multiple(&self, d: DivisorP2, m: u64) -> Option<(u64, u64)> {
        let DivisorP2::Deg2 { u1, u0, v1, v0 } = d else {
            return None;
        };
        let d_prev = self.mul_p2(d, m - 1)?;
        let DivisorP2::Deg2 {
            u1: pu1,
            u0: pu0,
            v1: pv1,
            v0: pv0,
        } = d_prev
        else {
            return None;
        };
        let r = self.ring;
        let p_u = u128::from(r.p);
        let fp = Fp::new(r.p);

        let du1 = r.sub(pu1, u1);
        let du0 = r.sub(pu0, u0);
        debug_assert_eq!(du1 % p_u, 0);
        debug_assert_eq!(du0 % p_u, 0);
        debug_assert_eq!(r.add(pv1, v1) % p_u, 0);
        debug_assert_eq!(r.add(pv0, v0) % p_u, 0);

        let d1 = (du1 / p_u) as u64;
        let d0 = (du0 / p_u) as u64;
        let u1_p = (u1 % p_u) as u64;
        let u0_p = (u0 % p_u) as u64;
        let v1_p = (v1 % p_u) as u64;
        let v0_p = (v0 % p_u) as u64;

        // Res(u, v) = v(T1)*v(T2) = v1^2*u0 - v1*v0*u1 + v0^2 mod p
        let res = fp.add(
            fp.sub(
                fp.mul(fp.sq(v1_p), u0_p),
                fp.mul(fp.mul(v1_p, v0_p), u1_p),
            ),
            fp.sq(v0_p),
        );
        let denom = fp.add(res, res); // 2 * Res(u, v)
        let inv_denom = fp.inv(denom)?;

        // ell_1 = (d1*v0 - d0*v1) / (2*Res(u, v))
        let num1 = fp.sub(fp.mul(d1, v0_p), fp.mul(d0, v1_p));
        let ell_1 = fp.mul(num1, inv_denom);

        // ell_2 = (d1*v1*u0 - d1*v0*u1 + d0*v0) / (2*Res(u, v))
        let num2 = fp.add(
            fp.sub(
                fp.mul(fp.mul(d1, v1_p), u0_p),
                fp.mul(fp.mul(d1, v0_p), u1_p),
            ),
            fp.mul(d0, v0_p),
        );
        let ell_2 = fp.mul(num2, inv_denom);

        Some((ell_1, ell_2))
    }
}

// --- Polynomial helpers over F_p ---

fn poly_trim_fp(mut v: Vec<u64>) -> Vec<u64> {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

fn poly_add_fp(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, c) in out.iter_mut().enumerate() {
        let av = *a.get(i).unwrap_or(&0);
        let bv = *b.get(i).unwrap_or(&0);
        *c = fp.add(av, bv);
    }
    poly_trim_fp(out)
}

fn poly_sub_fp(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len());
    let mut out = vec![0u64; n];
    for (i, c) in out.iter_mut().enumerate() {
        let av = *a.get(i).unwrap_or(&0);
        let bv = *b.get(i).unwrap_or(&0);
        *c = fp.sub(av, bv);
    }
    poly_trim_fp(out)
}

fn poly_mul_fp(fp: Fp, a: &[u64], b: &[u64]) -> Vec<u64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0u64; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        if ai == 0 {
            continue;
        }
        for (j, &bj) in b.iter().enumerate() {
            if bj == 0 {
                continue;
            }
            out[i + j] = fp.add(out[i + j], fp.mul(ai, bj));
        }
    }
    poly_trim_fp(out)
}

fn poly_monic_fp(fp: Fp, a: &[u64]) -> Vec<u64> {
    let mut v = poly_trim_fp(a.to_vec());
    if let Some(&lead) = v.last()
        && lead != 1
    {
        let inv = fp.inv(lead).expect("nonzero lead");
        for c in &mut v {
            *c = fp.mul(*c, inv);
        }
    }
    v
}

fn poly_div_rem_fp(fp: Fp, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>) {
    let mut r = poly_trim_fp(a.to_vec());
    let b = poly_trim_fp(b.to_vec());
    assert!(!b.is_empty(), "poly division by zero");
    if r.len() < b.len() {
        return (vec![], r);
    }
    let db = b.len() - 1;
    let inv_lead = fp.inv(b[db]).expect("nonzero lead");
    let mut q = vec![0u64; r.len() - db];
    while r.len() >= b.len() {
        let dr = r.len() - 1;
        let coeff = fp.mul(r[dr], inv_lead);
        let shift = dr - db;
        q[shift] = coeff;
        for i in 0..=db {
            r[shift + i] = fp.sub(r[shift + i], fp.mul(coeff, b[i]));
        }
        r = poly_trim_fp(r);
    }
    (poly_trim_fp(q), r)
}

fn poly_xgcd_fp(fp: Fp, a: &[u64], b: &[u64]) -> (Vec<u64>, Vec<u64>, Vec<u64>) {
    let (mut r0, mut r1) = (poly_trim_fp(a.to_vec()), poly_trim_fp(b.to_vec()));
    let (mut s0, mut s1) = (vec![1u64], vec![]);
    let (mut t0, mut t1) = (vec![], vec![1u64]);
    while !r1.is_empty() {
        let (q, r2) = poly_div_rem_fp(fp, &r0, &r1);
        let s2 = poly_sub_fp(fp, &s0, &poly_mul_fp(fp, &q, &s1));
        let t2 = poly_sub_fp(fp, &t0, &poly_mul_fp(fp, &q, &t1));
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
        t0 = t1;
        t1 = t2;
    }
    if let Some(&lead) = r0.last()
        && lead != 1
    {
        let inv = fp.inv(lead).expect("nonzero gcd lead");
        for c in &mut r0 {
            *c = fp.mul(*c, inv);
        }
        for c in &mut s0 {
            *c = fp.mul(*c, inv);
        }
        for c in &mut t0 {
            *c = fp.mul(*c, inv);
        }
    }
    (r0, s0, t0)
}

// --- Polynomial helpers over Z / p^2 Z ---

fn poly_trim_p2(mut v: Vec<u128>) -> Vec<u128> {
    while v.last() == Some(&0) {
        v.pop();
    }
    v
}

fn poly_add_p2(r: ZModP2, a: &[u128], b: &[u128]) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for (i, c) in out.iter_mut().enumerate() {
        *c = r.add(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0));
    }
    poly_trim_p2(out)
}

fn poly_sub_p2(r: ZModP2, a: &[u128], b: &[u128]) -> Vec<u128> {
    let n = a.len().max(b.len());
    let mut out = vec![0u128; n];
    for (i, c) in out.iter_mut().enumerate() {
        *c = r.sub(*a.get(i).unwrap_or(&0), *b.get(i).unwrap_or(&0));
    }
    poly_trim_p2(out)
}

fn poly_mul_p2(r: ZModP2, a: &[u128], b: &[u128]) -> Vec<u128> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut out = vec![0u128; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] = r.add(out[i + j], r.mul(ai, bj));
        }
    }
    poly_trim_p2(out)
}

fn poly_div_rem_monic_p2(r: ZModP2, a: &[u128], b: &[u128]) -> (Vec<u128>, Vec<u128>) {
    let mut rem = poly_trim_p2(a.to_vec());
    let db = b.len() - 1;
    debug_assert_eq!(b[db], 1);
    if rem.len() < b.len() {
        return (vec![], rem);
    }
    let mut q = vec![0u128; rem.len() - db];
    while rem.len() >= b.len() {
        let dr = rem.len() - 1;
        let coeff = rem[dr];
        let shift = dr - db;
        q[shift] = coeff;
        for i in 0..=db {
            rem[shift + i] = r.sub(rem[shift + i], r.mul(coeff, b[i]));
        }
        rem = poly_trim_p2(rem);
    }
    (poly_trim_p2(q), rem)
}

/// Invert a degree <= 1 polynomial f(X) = f0 + f1*X modulo monic quadratic u(X) = u0 + u1*X + X^2
/// in (Z / p^2 Z)[X] by solving the 2x2 linear system for (a0 + a1*X) * (f0 + f1*X) == 1 mod u.
fn poly_inv_mod_deg2_p2(r: ZModP2, f: [u128; 2], u: [u128; 3]) -> (Vec<u128>, bool) {
    // (a0 + a1*X)*(f0 + f1*X) = a0*f0 + (a0*f1 + a1*f0)*X + a1*f1*(-u0 - u1*X)
    // = (f0*a0 - f1*u0*a1) + (f1*a0 + (f0 - f1*u1)*a1)*X == 1 + 0*X
    let m00 = f[0];
    let m01 = r.neg(r.mul(f[1], u[0]));
    let m10 = f[1];
    let m11 = r.sub(f[0], r.mul(f[1], u[1]));
    let det = r.sub(r.mul(m00, m11), r.mul(m01, m10));
    let Some(inv_det) = r.inv(det) else {
        return (vec![], false);
    };
    let a0 = r.mul(m11, inv_det);
    let a1 = r.mul(r.neg(m10), inv_det);
    (poly_trim_p2(vec![a0, a1]), true)
}

/// Invert monic quadratic u1 modulo monic quadratic u2 in (Z / p^2 Z)[X].
fn poly_inv_deg2_mod_deg2_p2(r: ZModP2, u1: [u128; 3], u2: [u128; 3]) -> (Vec<u128>, bool) {
    // u1 mod u2 = (u1[0] - u2[0]) + (u1[1] - u2[1])*X
    let f = [r.sub(u1[0], u2[0]), r.sub(u1[1], u2[1])];
    poly_inv_mod_deg2_p2(r, f, u2)
}
