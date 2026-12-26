#![forbid(unsafe_code)]

use crate::fp::{
    mod_add, mod_inv, mod_mul, mod_neg, mod_norm, mod_pow, mod_sqrt, mod_sub, MultiPoly,
};
use crate::sha256_rng::SplitMix64;
use std::collections::{BTreeSet, HashMap};
use std::time::Instant;

/// Affine point on short Weierstrass `y^2 = x^3 + A x + B (mod p)`, or `None` for infinity.
pub type WPoint = Option<(u64, u64)>;

#[derive(Clone, Debug)]
pub struct WeierstrassCurve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub cofactor: u64,
    pub n: u64,
    pub order: u64,
    pub j: u64,
}

impl WeierstrassCurve {
    pub fn is_on_curve(&self, pt: WPoint) -> bool {
        match pt {
            None => true,
            Some((x, y)) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: WPoint) -> WPoint {
        pt.map(|(x, y)| (x, mod_neg(y, self.p)))
    }

    pub fn add(&self, p1: WPoint, p2: WPoint) -> WPoint {
        let (x1, y1) = match p1 {
            None => return p2,
            Some(v) => v,
        };
        let (x2, y2) = match p2 {
            None => return p1,
            Some(v) => v,
        };
        let lam = if x1 == x2 {
            if mod_add(y1, y2, self.p) == 0 {
                return None;
            }
            let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
            let den = mod_mul(2, y1, self.p);
            mod_mul(num, mod_inv(den, self.p), self.p)
        } else {
            let num = mod_sub(y2, y1, self.p);
            let den = mod_sub(x2, x1, self.p);
            mod_mul(num, mod_inv(den, self.p), self.p)
        };
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
        let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
        Some((x3, y3))
    }

    pub fn mul(&self, mut k: u64, mut base: WPoint) -> WPoint {
        let mut acc: WPoint = None;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Deterministically find a generator `G` of the prime-order subgroup `G` of order `self.n`.
    pub fn subgroup_generator(&self) -> (u64, u64) {
        for x in 0..self.p {
            let x2 = mod_mul(x, x, self.p);
            let x3 = mod_mul(x2, x, self.p);
            let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
            if let Some(y) = mod_sqrt(rhs, self.p) {
                if let Some(g) = self.mul(self.cofactor, Some((x, y))) {
                    assert!(self.mul(self.n, Some(g)).is_none(), "generator order check");
                    return g;
                }
            }
        }
        panic!("no subgroup generator found for p={}", self.p);
    }

    /// Matched `W = 16` cycle-free Floyd Pollard rho on prime-order subgroup `<G>` of order `self.n`.
    /// Returns `(solved_count, mean_group_ops, mean_wall_ms)`.
    pub fn pollard_rho_w16(
        &self,
        g: (u64, u64),
        trials: usize,
        stream_name: &str,
    ) -> (usize, f64, f64) {
        let mut rng = SplitMix64::from_stream(stream_name);
        let mut total_ops = 0u64;
        let mut solved = 0usize;
        let t0 = Instant::now();

        for _ in 0..trials {
            let secret_k = 1 + rng.next_range(self.n - 1);
            let q = self.mul(secret_k, Some(g)).expect("nonzero target");
            let mut found_k: Option<u64> = None;

            for _attempt in 0..16 {
                let mut r_a = [0u64; 16];
                let mut r_b = [0u64; 16];
                let mut r_pt: [WPoint; 16] = [None; 16];
                for j in 0..16 {
                    r_a[j] = 1 + rng.next_range(self.n - 1);
                    r_b[j] = 1 + rng.next_range(self.n - 1);
                    r_pt[j] = self.add(self.mul(r_a[j], Some(g)), self.mul(r_b[j], Some(q)));
                }

                let step = |pt: WPoint, ca: u64, cb: u64, ops: &mut u64| -> (WPoint, u64, u64) {
                    let branch = match pt {
                        None => 0usize,
                        Some((x, _)) => (x as usize) & 15,
                    };
                    *ops += 1;
                    let np = self.add(pt, r_pt[branch]);
                    let na = mod_add(ca, r_a[branch], self.n);
                    let nb = mod_add(cb, r_b[branch], self.n);
                    (np, na, nb)
                };

                let a0 = 1 + rng.next_range(self.n - 1);
                let b0 = 1 + rng.next_range(self.n - 1);
                let start = self.add(self.mul(a0, Some(g)), self.mul(b0, Some(q)));
                let (mut t_pt, mut t_a, mut t_b) = (start, a0, b0);
                let (mut h_pt, mut h_a, mut h_b) = (start, a0, b0);

                let max_steps = 40 * (self.n as f64).sqrt().ceil() as u64 + 64;
                for _ in 0..max_steps {
                    let s1 = step(t_pt, t_a, t_b, &mut total_ops);
                    t_pt = s1.0;
                    t_a = s1.1;
                    t_b = s1.2;

                    let h1 = step(h_pt, h_a, h_b, &mut total_ops);
                    let h2 = step(h1.0, h1.1, h1.2, &mut total_ops);
                    h_pt = h2.0;
                    h_a = h2.1;
                    h_b = h2.2;

                    if t_pt == h_pt {
                        let db = mod_sub(h_b, t_b, self.n);
                        if db != 0 {
                            let da = mod_sub(t_a, h_a, self.n);
                            let cand = mod_mul(da, mod_inv(db, self.n), self.n);
                            if self.mul(cand, Some(g)) == Some(q) {
                                found_k = Some(cand);
                            }
                        }
                        break;
                    }
                }
                if found_k.is_some() {
                    break;
                }
            }
            if found_k == Some(secret_k) {
                solved += 1;
            }
        }
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        (
            solved,
            total_ops as f64 / trials as f64,
            elapsed_ms / trials as f64,
        )
    }
}

/// Level-`3` Hessian cubic `X^3 + Y^3 + Z^3 = 3 d X Y Z` in `P^2(F_p)`.
#[derive(Clone, Debug)]
pub struct HessianCurve {
    pub p: u64,
    pub d: u64,
    pub weierstrass: WeierstrassCurve,
}

impl HessianCurve {
    pub fn new(p: u64, d: u64, cofactor: u64, n: u64, order: u64) -> Self {
        let d3 = mod_pow(d, 3, p);
        assert_ne!(d3, 1, "singular Hessian d^3 == 1");
        let a = mod_norm(-27 * i128::from(d) * i128::from(mod_add(d3, 8, p)), p);
        let d6 = mod_mul(d3, d3, p);
        let b_inner = mod_sub(mod_sub(d6, mod_mul(20, d3, p), p), 8, p);
        let b = mod_mul(54, b_inner, p);
        let disc = mod_add(
            mod_mul(4, mod_pow(a, 3, p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        assert_ne!(disc, 0);
        let j = mod_mul(
            mod_mul(1728 % p, mod_mul(4, mod_pow(a, 3, p), p), p),
            mod_inv(disc, p),
            p,
        );
        assert_ne!(j, 0);
        assert_ne!(j, 1728 % p);
        Self {
            p,
            d,
            weierstrass: WeierstrassCurve {
                p,
                a,
                b,
                cofactor,
                n,
                order,
                j,
            },
        }
    }

    pub fn is_on_affine(&self, u: u64, v: u64) -> bool {
        let u3 = mod_pow(u, 3, self.p);
        let v3 = mod_pow(v, 3, self.p);
        let lhs = mod_add(mod_add(u3, v3, self.p), 1, self.p);
        let rhs = mod_mul(mod_mul(3, self.d, self.p), mod_mul(u, v, self.p), self.p);
        lhs == rhs
    }

    /// Exact birational map `E_W -> E_H` (projective `(X, Y, Z)` with `Z = 1` on `G \ {O}`).
    pub fn w_to_hess(&self, pt: WPoint) -> (u64, u64, u64) {
        let p = self.p;
        let (x, y) = match pt {
            None => return (1, mod_neg(1, p), 0),
            Some(v) => v,
        };
        let d3 = mod_pow(self.d, 3, p);
        let x0 = mod_add(x, mod_mul(9, mod_mul(self.d, self.d, p), p), p);
        assert_ne!(x0, 0, "point hits Hessian inflection line Z=0");
        let s = mod_sub(
            mod_mul(mod_mul(12, mod_sub(d3, 1, p), p), mod_inv(x0, p), p),
            self.d,
            p,
        );
        let t = mod_mul(y, mod_inv(mod_mul(3, x0, p), p), p);
        let inv2 = mod_inv(2, p);
        let u = mod_mul(mod_add(s, t, p), inv2, p);
        let v = mod_mul(mod_sub(s, t, p), inv2, p);
        (u, v, 1)
    }

    /// Exact inverse birational map `E_H -> E_W`.
    pub fn hess_to_w(&self, h: (u64, u64, u64)) -> WPoint {
        let p = self.p;
        let (x, y, z) = h;
        if z == 0 {
            return None;
        }
        let iz = mod_inv(z, p);
        let u = mod_mul(x, iz, p);
        let v = mod_mul(y, iz, p);
        let denom = mod_add(mod_add(u, v, p), self.d, p);
        if denom == 0 {
            return None;
        }
        let d3 = mod_pow(self.d, 3, p);
        let c12 = mod_mul(12, mod_sub(d3, 1, p), p);
        let c36 = mod_mul(36, mod_sub(d3, 1, p), p);
        let iden = mod_inv(denom, p);
        let wx = mod_sub(mod_mul(c12, iden, p), mod_mul(9, mod_mul(self.d, self.d, p), p), p);
        let wy = mod_mul(mod_mul(c36, mod_sub(u, v, p), p), iden, p);
        Some((wx, wy))
    }

    /// Complete rotated biquadratic Hessian addition law on `G x G` (valid for `P = Q` and `P = -Q`!).
    pub fn hess_add_rot(&self, p1: (u64, u64, u64), p2: (u64, u64, u64)) -> (u64, u64, u64) {
        let p = self.p;
        let (x1, y1, z1) = p1;
        let (x2, y2, z2) = p2;
        let x3 = mod_sub(
            mod_mul(mod_mul(x1, x1, p), mod_mul(y2, x2, p), p),
            mod_mul(mod_mul(z2, z2, p), mod_mul(z1, y1, p), p),
            p,
        );
        let y3 = mod_sub(
            mod_mul(mod_mul(z1, z1, p), mod_mul(z2, x2, p), p),
            mod_mul(mod_mul(y2, y2, p), mod_mul(x1, y1, p), p),
            p,
        );
        let z3 = mod_sub(
            mod_mul(mod_mul(y1, y1, p), mod_mul(y2, z2, p), p),
            mod_mul(mod_mul(x2, x2, p), mod_mul(z1, x1, p), p),
            p,
        );
        (x3, y3, z3)
    }

    /// Standard Hessian addition law (non-vanishing whenever `P1 != P2` and `P1 - P2 not in {O}`).
    pub fn hess_add_std(&self, p1: (u64, u64, u64), p2: (u64, u64, u64)) -> (u64, u64, u64) {
        let p = self.p;
        let (x1, y1, z1) = p1;
        let (x2, y2, z2) = p2;
        let x3 = mod_sub(
            mod_mul(mod_mul(y1, y1, p), mod_mul(x2, z2, p), p),
            mod_mul(mod_mul(y2, y2, p), mod_mul(x1, z1, p), p),
            p,
        );
        let y3 = mod_sub(
            mod_mul(mod_mul(x1, x1, p), mod_mul(y2, z2, p), p),
            mod_mul(mod_mul(x2, x2, p), mod_mul(y1, z1, p), p),
            p,
        );
        let z3 = mod_sub(
            mod_mul(mod_mul(z1, z1, p), mod_mul(x2, y2, p), p),
            mod_mul(mod_mul(z2, z2, p), mod_mul(x1, y1, p), p),
            p,
        );
        (x3, y3, z3)
    }

    /// Complete 2-chart Hessian projective addition on all of `E_H(F_p) x E_H(F_p)`.
    pub fn hess_add_complete(&self, p1: (u64, u64, u64), p2: (u64, u64, u64)) -> (u64, u64, u64) {
        let r = self.hess_add_rot(p1, p2);
        if r != (0, 0, 0) {
            r
        } else {
            self.hess_add_std(p1, p2)
        }
    }

    /// All affine points `(u, v) in E_H(F_p)` whose first coordinate `u = X/Z` lies in `u_roots`.
    pub fn preimage_for_u_set(&self, u_roots: &[u64]) -> Vec<(u64, u64)> {
        let uniq: BTreeSet<u64> = u_roots.iter().copied().collect();
        let mut pts = Vec::new();
        for u in uniq {
            for v in 0..self.p {
                if self.is_on_affine(u, v) {
                    pts.push((u, v));
                }
            }
        }
        pts
    }

    /// Build the exact 8-variable `hessian_level3_chained` polynomial system in
    /// `[u1, v1, u2, v2, u3, v3, uR, vR]` for `P1 + P2 = R`, `R = Q + (-P3)`, `u_i in u_roots`.
    pub fn build_chained_system(&self, u_roots: &[u64], q_uv: (u64, u64)) -> Vec<MultiPoly> {
        let p = self.p;
        let (uq, vq) = q_uv;
        let d3_neg = mod_neg(mod_mul(3, self.d, p), p);
        let mut polys = Vec::with_capacity(11);

        let v = |idx: usize| MultiPoly::var(8, idx, p);
        let c = |val: u64| MultiPoly::constant(8, val, p);

        // 4 Hessian cubics u_i^3 + v_i^3 + 1 - 3 d u_i v_i = 0
        for pair in [(0usize, 1usize), (2, 3), (4, 5), (6, 7)] {
            let ui = v(pair.0);
            let vi = v(pair.1);
            let cubic = ui
                .sq()
                .mul(&ui)
                .add(&vi.sq().mul(&vi))
                .add(&c(1))
                .add(&ui.mul(&vi).scale(d3_neg));
            polys.push(cubic);
        }

        // R = P1 + P2 via complete 2-chart Hessian addition (rotated + standard -> empty base locus on E_H x E_H):
        //   Rotated:  X12 = u1^2 u2 v2 - v1, Y12 = u2 - v2^2 u1 v1, Z12 = v1^2 v2 - u2^2 u1
        //   Standard: X12s = v1^2 u2 - v2^2 u1, Y12s = u1^2 v2 - u2^2 v1, Z12s = u2 v2 - u1 v1
        let (u1, v1, u2, v2, u3, v3, ur, vr) = (v(0), v(1), v(2), v(3), v(4), v(5), v(6), v(7));
        let z12 = v1.sq().mul(&v2).sub(&u2.sq().mul(&u1));
        let x12 = u1.sq().mul(&u2).mul(&v2).sub(&v1);
        let y12 = u2.sub(&v2.sq().mul(&u1).mul(&v1));
        polys.push(ur.mul(&z12).sub(&x12));
        polys.push(vr.mul(&z12).sub(&y12));

        let z12s = u2.mul(&v2).sub(&u1.mul(&v1));
        let x12s = v1.sq().mul(&u2).sub(&v2.sq().mul(&u1));
        let y12s = u1.sq().mul(&v2).sub(&u2.sq().mul(&v1));
        polys.push(ur.mul(&z12s).sub(&x12s));
        polys.push(vr.mul(&z12s).sub(&y12s));

        // R = Q + (-P3) where Q=(uq, vq, 1), -P3=(v3, u3, 1) (rotated + standard):
        let zq3 = u3
            .scale(mod_mul(vq, vq, p))
            .sub(&v3.sq().scale(uq));
        let xq3 = u3
            .mul(&v3)
            .scale(mod_mul(uq, uq, p))
            .sub(&c(vq));
        let yq3 = v3.sub(&u3.sq().scale(mod_mul(uq, vq, p)));
        polys.push(ur.mul(&zq3).sub(&xq3));
        polys.push(vr.mul(&zq3).sub(&yq3));

        let zq3s = v3.mul(&u3).sub(&c(mod_mul(uq, vq, p)));
        let xq3s = v3.scale(mod_mul(vq, vq, p)).sub(&u3.sq().scale(uq));
        let yq3s = u3.scale(mod_mul(uq, uq, p)).sub(&v3.sq().scale(vq));
        polys.push(ur.mul(&zq3s).sub(&xq3s));
        polys.push(vr.mul(&zq3s).sub(&yq3s));

        // Native Hessian ratio membership f_B(u_i) = 0
        polys.push(crate::fp::vanishing_poly(8, 0, u_roots, p));
        polys.push(crate::fp::vanishing_poly(8, 2, u_roots, p));
        polys.push(crate::fp::vanishing_poly(8, 4, u_roots, p));
        polys
    }
}

/// Level-`4` Mumford–Jacobi Theta curve `E_Theta = Q_1 cap Q_2 subset P^3(F_p)`
/// in rescaled `F_p`-rational coordinates `(t0 : t1 : t2 : t3) = (theta_0 : b*theta_1 : theta_2 : b*theta_3)`
/// with null-point `(1 : beta : c : beta)` satisfying `2*beta^2 = c*(1 + c^2)`.
#[derive(Clone, Debug)]
pub struct Mumford4Curve {
    pub p: u64,
    pub a_th: u64,
    pub c_th: u64,
    pub beta: u64,
    pub w0: u64,
    pub s_t: u64,
    pub r_t: u64,
    pub shift: u64,
    pub weierstrass: WeierstrassCurve,
}

impl Mumford4Curve {
    pub fn new(p: u64, c_th: u64, beta: u64, cofactor: u64, n: u64, order: u64) -> Self {
        let a_th = 1u64;
        let c2 = mod_mul(c_th, c_th, p);
        let w0 = mod_add(1, c2, p);
        assert_eq!(
            mod_mul(2, mod_mul(beta, beta, p), p),
            mod_mul(c_th, w0, p),
            "X(4) modular null-point identity 2*beta^2 == c*(1+c^2)"
        );

        let r1 = mod_pow(mod_sub(1, c2, p), 2, p);
        let r2 = mod_mul(mod_mul(2, w0, p), mod_pow(mod_add(1, c_th, p), 2, p), p);
        let r3 = mod_mul(mod_mul(2, w0, p), mod_pow(mod_sub(1, c_th, p), 2, p), p);
        assert!(r1 != r2 && r2 != r3 && r1 != r3);

        let poly_c2 = mod_neg(mod_add(mod_add(r1, r2, p), r3, p), p);
        let poly_c1 = mod_add(
            mod_add(mod_mul(r1, r2, p), mod_mul(r2, r3, p), p),
            mod_mul(r3, r1, p),
            p,
        );
        let poly_c0 = mod_neg(mod_mul(mod_mul(r1, r2, p), r3, p), p);
        let shift = mod_mul(poly_c2, mod_inv(3, p), p);
        let a = mod_sub(poly_c1, mod_mul(poly_c2, shift, p), p);
        let b = mod_add(
            mod_sub(poly_c0, mod_mul(poly_c1, shift, p), p),
            mod_mul(2, mod_pow(shift, 3, p), p),
            p,
        );
        let disc = mod_add(
            mod_mul(4, mod_pow(a, 3, p), p),
            mod_mul(27, mod_mul(b, b, p), p),
            p,
        );
        assert_ne!(disc, 0);
        let j = mod_mul(
            mod_mul(1728 % p, mod_mul(4, mod_pow(a, 3, p), p), p),
            mod_inv(disc, p),
            p,
        );
        assert_ne!(j, 0);
        assert_ne!(j, 1728 % p);

        let s_t = mod_mul(mod_mul(2, w0, p), r1, p);
        let r_t = mod_mul(mod_mul(2, c_th, p), w0, p);
        Self {
            p,
            a_th,
            c_th,
            beta,
            w0,
            s_t,
            r_t,
            shift,
            weierstrass: WeierstrassCurve {
                p,
                a,
                b,
                cofactor,
                n,
                order,
                j,
            },
        }
    }

    pub fn null_point(&self) -> [u64; 4] {
        [self.a_th, self.beta, self.c_th, self.beta]
    }

    pub fn neg_theta(t: [u64; 4]) -> [u64; 4] {
        [t[0], t[3], t[2], t[1]]
    }

    pub fn check_quadrics(&self, t: [u64; 4]) -> bool {
        let p = self.p;
        let b2 = mod_mul(self.beta, self.beta, p);
        let a2c2 = self.w0;
        let q1 = mod_sub(
            mod_mul(b2, mod_add(mod_mul(t[0], t[0], p), mod_mul(t[2], t[2], p), p), p),
            mod_mul(a2c2, mod_mul(t[1], t[3], p), p),
            p,
        );
        let q2 = mod_sub(
            mod_mul(
                self.c_th,
                mod_add(mod_mul(t[1], t[1], p), mod_mul(t[3], t[3], p), p),
                p,
            ),
            mod_mul(mod_mul(2, b2, p), mod_mul(t[0], t[2], p), p),
            p,
        );
        q1 == 0 && q2 == 0
    }

    /// Verify exact Hadamard-diagonalized Jacobi intersection equations `J_1 = J_2 = 0`.
    pub fn check_jacobi_hadamard(&self, t: [u64; 4]) -> bool {
        let p = self.p;
        let x0 = mod_add(t[0], t[2], p);
        let x1 = mod_sub(t[0], t[2], p);
        let x2 = mod_add(t[1], t[3], p);
        let x3 = mod_sub(t[1], t[3], p);
        let b2 = mod_mul(self.beta, self.beta, p);
        let c1 = mod_mul(b2, mod_pow(mod_add(1, self.c_th, p), 2, p), p);
        let c2 = mod_mul(b2, mod_pow(mod_sub(1, self.c_th, p), 2, p), p);
        let rhs_c = self.r_t;
        let j1 = mod_sub(
            mod_sub(mod_mul(c1, mod_mul(x0, x0, p), p), mod_mul(c2, mod_mul(x1, x1, p), p), p),
            mod_mul(rhs_c, mod_mul(x2, x2, p), p),
            p,
        );
        let j2 = mod_sub(
            mod_sub(mod_mul(c2, mod_mul(x0, x0, p), p), mod_mul(c1, mod_mul(x1, x1, p), p), p),
            mod_mul(rhs_c, mod_mul(x3, x3, p), p),
            p,
        );
        j1 == 0 && j2 == 0
    }

    /// Exact rational map `E_W -> E_Theta` normalized to `t0 = 1` (valid on every `P in G`).
    pub fn w_to_theta(&self, pt: WPoint) -> [u64; 4] {
        let p = self.p;
        let (x, y) = match pt {
            None => return self.null_point(),
            Some(v) => v,
        };
        let xi = mod_sub(x, self.shift, p);
        let dw = mod_mul(self.s_t, mod_inv(xi, p), p);
        let w = mod_sub(self.w0, dw, p);
        let u = w;
        let v = mod_mul(self.r_t, mod_inv(u, p), p);
        let inv2b = mod_inv(mod_mul(2, self.beta, p), p);
        let x0 = mod_mul(
            mod_mul(mod_add(u, v, p), inv2b, p),
            mod_inv(mod_add(1, self.c_th, p), p),
            p,
        );
        let x1 = mod_mul(
            mod_mul(mod_sub(u, v, p), inv2b, p),
            mod_inv(mod_sub(1, self.c_th, p), p),
            p,
        );
        let a2_m_c2 = mod_sub(1, mod_mul(self.c_th, self.c_th, p), p);
        let x3 = mod_mul(
            mod_mul(y, mod_mul(dw, dw, p), p),
            mod_inv(mod_mul(mod_mul(self.s_t, a2_m_c2, p), w, p), p),
            p,
        );
        let inv2 = mod_inv(2, p);
        let t0 = mod_mul(mod_add(x0, x1, p), inv2, p);
        let t2 = mod_mul(mod_sub(x0, x1, p), inv2, p);
        let t1 = mod_mul(mod_add(1, x3, p), inv2, p);
        let t3 = mod_mul(mod_sub(1, x3, p), inv2, p);
        let it0 = mod_inv(t0, p);
        [
            1,
            mod_mul(t1, it0, p),
            mod_mul(t2, it0, p),
            mod_mul(t3, it0, p),
        ]
    }

    /// Exact inverse rational map `E_Theta -> E_W`.
    pub fn theta_to_w(&self, t: [u64; 4]) -> WPoint {
        let p = self.p;
        let x0 = mod_add(t[0], t[2], p);
        let x1 = mod_sub(t[0], t[2], p);
        let x2 = mod_add(t[1], t[3], p);
        let x3 = mod_sub(t[1], t[3], p);
        if x2 == 0 {
            return None;
        }
        let u = mod_add(
            mod_mul(mod_mul(self.beta, mod_add(1, self.c_th, p), p), x0, p),
            mod_mul(mod_mul(self.beta, mod_sub(1, self.c_th, p), p), x1, p),
            p,
        );
        let ix2 = mod_inv(x2, p);
        let w = mod_mul(u, ix2, p);
        if w == self.w0 {
            return None;
        }
        let dw = mod_sub(self.w0, w, p);
        let idw = mod_inv(dw, p);
        let xi = mod_mul(self.s_t, idw, p);
        let a2_m_c2 = mod_sub(1, mod_mul(self.c_th, self.c_th, p), p);
        let eta = mod_mul(
            mod_mul(mod_mul(self.s_t, a2_m_c2, p), mod_mul(w, mod_mul(x3, ix2, p), p), p),
            mod_mul(idw, idw, p),
            p,
        );
        Some((mod_add(xi, self.shift, p), eta))
    }

    fn eval_riemann_pair(
        &self,
        a4: [[u64; 4]; 4],
        b4: [[u64; 4]; 4],
        i: usize,
        j: usize,
        k: usize,
        l: usize,
    ) -> (u64, u64) {
        let p = self.p;
        let m = (i + j + k + l) / 2;
        let ip = (m + 4 - i) % 4;
        let jp = (m + 4 - j) % 4;
        let kp = (m + 4 - k) % 4;
        let lp = (m + 4 - l) % 4;
        let o1 = (i & 1) + (j & 1) + (k & 1) + (l & 1);
        let o2 = (ip & 1) + (jp & 1) + (kp & 1) + (lp & 1);
        let mx = o1.max(o2);
        let s1 = mod_pow(self.beta, ((mx - o1) / 2) as u64, p);
        let s2 = mod_pow(self.beta, ((mx - o2) / 2) as u64, p);

        let prod = |arr: [[u64; 4]; 4], r0: usize, r1: usize, r2: usize, r3: usize| -> u64 {
            mod_mul(
                mod_mul(arr[0][r0], arr[1][r1], p),
                mod_mul(arr[2][r2], arr[3][r3], p),
                p,
            )
        };
        let lhs = mod_mul(
            s1,
            mod_add(
                prod(a4, i, j, k, l),
                prod(a4, (i + 2) % 4, (j + 2) % 4, (k + 2) % 4, (l + 2) % 4),
                p,
            ),
            p,
        );
        let rhs = mod_mul(
            s2,
            mod_add(
                prod(b4, ip, jp, kp, lp),
                prod(b4, (ip + 2) % 4, (jp + 2) % 4, (kp + 2) % 4, (lp + 2) % 4),
                p,
            ),
            p,
        );
        (lhs, rhs)
    }

    /// Verify all 128 quadratic Riemann differential addition identities `theta_i(P+Q)*theta_j(P-Q)`
    /// share a single nonzero proportionality scalar in `F_p^*`.
    pub fn verify_riemann_quadratic_diff(
        &self,
        tp: [u64; 4],
        tq: [u64; 4],
        t_sum: [u64; 4],
        t_diff: [u64; 4],
    ) -> bool {
        let o = self.null_point();
        let a4 = [t_sum, t_diff, o, o];
        let b4 = [Self::neg_theta(tq), tq, tp, tp];
        let mut ratio: Option<u64> = None;
        for i in 0usize..4 {
            for j in 0usize..4 {
                for k in 0usize..4 {
                    for l in 0usize..4 {
                        if !(i + j + k + l).is_multiple_of(2) {
                            continue;
                        }
                        let (lhs, rhs) = self.eval_riemann_pair(a4, b4, i, j, k, l);
                        if lhs == 0 && rhs == 0 {
                            continue;
                        }
                        if lhs == 0 || rhs == 0 {
                            return false;
                        }
                        let r = mod_mul(lhs, mod_inv(rhs, self.p), self.p);
                        match ratio {
                            None => ratio = Some(r),
                            Some(prev) if prev != r => return false,
                            _ => {}
                        }
                    }
                }
            }
        }
        ratio.is_some()
    }

    /// Verify all 128 exact trilinear Riemann addition identities `(P+Q, O, P, Q) <-> (O, P+Q, Q, P)`.
    pub fn verify_riemann_trilinear(&self, tp: [u64; 4], tq: [u64; 4], t_sum: [u64; 4]) -> bool {
        let o = self.null_point();
        let a4 = [t_sum, o, tp, tq];
        let b4 = [o, t_sum, tq, tp];
        for i in 0usize..4 {
            for j in 0usize..4 {
                for k in 0usize..4 {
                    for l in 0usize..4 {
                        if !(i + j + k + l).is_multiple_of(2) {
                            continue;
                        }
                        let (lhs, rhs) = self.eval_riemann_pair(a4, b4, i, j, k, l);
                        if lhs != rhs {
                            return false;
                        }
                    }
                }
            }
        }
        true
    }

    /// All affine points `(u, v, w)` on `Q_1 = Q_2 = 0` (`t0 = 1`) with `u in u_roots`.
    pub fn preimage_for_u_set(&self, u_roots: &[u64]) -> Vec<(u64, u64, u64)> {
        let p = self.p;
        let uniq: BTreeSet<u64> = u_roots.iter().copied().collect();
        let b2 = mod_mul(self.beta, self.beta, p);
        let inv2b2 = mod_inv(mod_mul(2, b2, p), p);
        let mut pts = Vec::new();
        for u in uniq {
            for w in 0..p {
                let v = mod_mul(
                    mod_mul(self.c_th, mod_add(mod_mul(u, u, p), mod_mul(w, w, p), p), p),
                    inv2b2,
                    p,
                );
                if self.check_quadrics([1, u, v, w]) {
                    pts.push((u, v, w));
                }
            }
        }
        pts
    }

    /// Build the exact 9-variable `mumford_level4_theta_quadric` system in
    /// `[u1, v1, w1, u2, v2, w2, u3, v3, w3]`: 6 quadrics (`Q_1, Q_2`), 16 canonical direct
    /// trilinear Riemann equations for `P1 + P2 + P3 = Q`, and 3 native `f_B(u_i) = 0`.
    pub fn build_direct_riemann_system(&self, u_roots: &[u64], tq: [u64; 4]) -> Vec<MultiPoly> {
        let p = self.p;
        let b2 = mod_mul(self.beta, self.beta, p);
        let b2_2 = mod_mul(2, b2, p);
        let a2c2 = self.w0;
        let mut polys = Vec::with_capacity(25);

        let var = |idx: usize| MultiPoly::var(9, idx, p);
        let c = |val: u64| MultiPoly::constant(9, val, p);

        for pt_idx in 0..3 {
            let base = 3 * pt_idx;
            let u = var(base);
            let v = var(base + 1);
            let w = var(base + 2);
            // Q1: b2*(1 + v^2) - (1+c^2)*u*w = 0
            let q1 = v.sq().add(&c(1)).scale(b2).sub(&u.mul(&w).scale(a2c2));
            // Q2: c*(u^2 + w^2) - 2*b2*v = 0
            let q2 = u.sq().add(&w.sq()).scale(self.c_th).sub(&v.scale(b2_2));
            polys.push(q1);
            polys.push(q2);
            polys.push(crate::fp::vanishing_poly(9, base, u_roots, p));
        }

        // 16 distinct canonical direct 4-point trilinear Riemann relations for (P1, P2, P3, -Q) <-> (-P1, -P2, -P3, Q)
        type QuadTuple = (usize, usize, usize, usize);
        let mut seen: BTreeSet<(BTreeSet<QuadTuple>, BTreeSet<QuadTuple>)> = BTreeSet::new();

        let coord_poly = |pt_idx: usize, coord: usize, neg: bool| -> MultiPoly {
            let cidx = if neg { (4 - coord) % 4 } else { coord };
            match cidx {
                0 => c(1),
                1 => var(3 * pt_idx),
                2 => var(3 * pt_idx + 1),
                _ => var(3 * pt_idx + 2),
            }
        };

        for i in 0usize..4 {
            for j in 0usize..4 {
                for k in 0usize..4 {
                    for l in 0usize..4 {
                        if !(i + j + k + l).is_multiple_of(2) {
                            continue;
                        }
                        let m = (i + j + k + l) / 2;
                        let ip = (m + 4 - i) % 4;
                        let jp = (m + 4 - j) % 4;
                        let kp = (m + 4 - k) % 4;
                        let lp = (m + 4 - l) % 4;

                        let s1: BTreeSet<_> = [
                            (i, j, k, (4 - l) % 4),
                            ((i + 2) % 4, (j + 2) % 4, (k + 2) % 4, (6 - l) % 4),
                        ]
                        .into_iter()
                        .collect();
                        let s2: BTreeSet<_> = [
                            ((4 - ip) % 4, (4 - jp) % 4, (4 - kp) % 4, lp),
                            ((6 - ip) % 4, (6 - jp) % 4, (6 - kp) % 4, (lp + 2) % 4),
                        ]
                        .into_iter()
                        .collect();
                        if s1 == s2 {
                            continue;
                        }
                        let key = if s1 < s2 { (s1, s2) } else { (s2, s1) };
                        if !seen.insert(key) {
                            continue;
                        }

                        let o1 = (i & 1) + (j & 1) + (k & 1) + (l & 1);
                        let o2 = (ip & 1) + (jp & 1) + (kp & 1) + (lp & 1);
                        let mx = o1.max(o2);
                        let scale1 = mod_pow(self.beta, ((mx - o1) / 2) as u64, p);
                        let scale2 = mod_pow(self.beta, ((mx - o2) / 2) as u64, p);

                        let mut poly = MultiPoly::zero(9, p);
                        for sh in [0usize, 2] {
                            let q1 = tq[(4 - ((l + sh) % 4)) % 4];
                            let c1 = mod_mul(scale1, q1, p);
                            if c1 != 0 {
                                let t1 = coord_poly(0, (i + sh) % 4, false)
                                    .mul(&coord_poly(1, (j + sh) % 4, false))
                                    .mul(&coord_poly(2, (k + sh) % 4, false))
                                    .scale(c1);
                                poly = poly.add(&t1);
                            }
                            let q2 = tq[(lp + sh) % 4];
                            let c2 = mod_mul(scale2, q2, p);
                            if c2 != 0 {
                                let t2 = coord_poly(0, (ip + sh) % 4, true)
                                    .mul(&coord_poly(1, (jp + sh) % 4, true))
                                    .mul(&coord_poly(2, (kp + sh) % 4, true))
                                    .scale(c2);
                                poly = poly.sub(&t2);
                            }
                        }
                        polys.push(poly);
                    }
                }
            }
        }
        assert_eq!(polys.len(), 9 + 16, "expected 6 quadrics + 3 f_B + 16 Riemann");
        polys
    }

    /// Compute an exact degree-1 projective hyperplane `h0 + h1*u + h2*v + h3*w = 0` in `P^3(F_p)`
    /// vanishing on the 3 planted theta summands `p1, p2, p3`.
    pub fn planted_hyperplane(&self, p1: [u64; 4], p2: [u64; 4], p3: [u64; 4]) -> [u64; 4] {
        let p = self.p;
        let mut mat = [p1, p2, p3];
        let mut pivot_cols = Vec::new();
        let mut row = 0usize;
        for col in 0..4 {
            if row >= 3 {
                break;
            }
            if let Some(piv) = (row..3).find(|&r| mat[r][col] != 0) {
                mat.swap(row, piv);
                let inv_p = mod_inv(mat[row][col], p);
                for cell in mat[row].iter_mut().skip(col) {
                    *cell = mod_mul(*cell, inv_p, p);
                }
                let piv_row = mat[row];
                for (r, r_row) in mat.iter_mut().enumerate() {
                    if r != row && r_row[col] != 0 {
                        let fac = r_row[col];
                        for (cell, &pv) in r_row.iter_mut().zip(piv_row.iter()).skip(col) {
                            let sub = mod_mul(fac, pv, p);
                            *cell = mod_sub(*cell, sub, p);
                        }
                    }
                }
                pivot_cols.push((row, col));
                row += 1;
            }
        }
        // Pick the last free column and set its coordinate to 1
        let free_col = (0..4)
            .rev()
            .find(|c_idx| !pivot_cols.iter().any(|&(_, pc)| pc == *c_idx))
            .expect("3x4 system must have a free column");
        let mut h = [0u64; 4];
        h[free_col] = 1;
        for &(r, pc) in &pivot_cols {
            h[pc] = mod_neg(mat[r][free_col], p);
        }
        for pt in [p1, p2, p3] {
            let mut dot = 0u64;
            for k in 0..4 {
                dot = mod_add(dot, mod_mul(h[k], pt[k], p), p);
            }
            assert_eq!(dot, 0, "hyperplane must vanish on planted summands");
        }
        h
    }
}

/// Measure exact 3-point relation hit rate of a factor base `fb_pts` (subset of subgroup `G`)
/// across `targets` via pairwise sum table lookup (`P_i + P_j = Q - P_k`).
pub fn measure_3pt_yield(
    curve: &WeierstrassCurve,
    fb_pts: &[(u64, u64)],
    targets: &[(u64, u64)],
) -> usize {
    let mut pair_sums: HashMap<(u64, u64), ()> = HashMap::with_capacity(fb_pts.len() * fb_pts.len());
    let mut has_zero_pair = false;
    for i in 0..fb_pts.len() {
        for j in i..fb_pts.len() {
            match curve.add(Some(fb_pts[i]), Some(fb_pts[j])) {
                None => has_zero_pair = true,
                Some(pt) => {
                    pair_sums.insert(pt, ());
                }
            }
        }
    }
    let mut hits = 0usize;
    for &q in targets {
        let mut found = false;
        for &pk in fb_pts {
            match curve.add(Some(q), curve.neg(Some(pk))) {
                None => {
                    if has_zero_pair {
                        found = true;
                        break;
                    }
                }
                Some(rem) => {
                    if pair_sums.contains_key(&rem) {
                        found = true;
                        break;
                    }
                }
            }
        }
        if found {
            hits += 1;
        }
    }
    hits
}

/// Exact cold end-to-end index-calculus DLP solve in prime-order subgroup `<G>` of order `N`.
/// Uses a factor base `fb_pts` (size `M`), collects `M + 4` exact 3-point relations
/// `a_r G + b_r Q = P_{i1} + P_{i2} + P_{i3}`, and solves the linear system modulo prime `N`
/// via Gaussian elimination to recover the unknown discrete log `k` without peeking at `k`.
pub struct ColdE2EResult {
    pub recovered: bool,
    pub fb_size: usize,
    pub relations_collected: usize,
    pub target_trials: u64,
    pub group_ops: u64,
    pub wall_ms: f64,
}

pub fn cold_e2e_ic_solve(
    curve: &WeierstrassCurve,
    g: (u64, u64),
    q: (u64, u64),
    fb_pts: &[(u64, u64)],
    stream_name: &str,
) -> ColdE2EResult {
    let t0 = Instant::now();
    let m = fb_pts.len();
    let n = curve.n;
    let mut rng = SplitMix64::from_stream(stream_name);
    let mut group_ops = 0u64;

    // Pairwise sum table: P_i + P_j -> (i, j)
    let mut pair_table: HashMap<(u64, u64), (usize, usize)> = HashMap::with_capacity(m * m);
    for i in 0..m {
        for j in i..m {
            group_ops += 1;
            if let Some(s) = curve.add(Some(fb_pts[i]), Some(fb_pts[j])) {
                pair_table.entry(s).or_insert((i, j));
            }
        }
    }

    // Collect `m + 5` relations of the form `a*G + b*Q = P_i + P_j + P_k`.
    // In unknowns `[log(P_0), ..., log(P_{m-1}), log(Q)]` (length `m + 1`):
    //   e_i + e_j + e_k - b * log(Q) = a (mod N)
    let target_rels = m + 5;
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(target_rels);
    let mut trials = 0u64;
    let max_trials = 200_000u64;

    // Start from random walk steps to keep group_ops honest (1 add per step after initial mul)
    let mut cur_a = 1 + rng.next_range(n - 1);
    let mut cur_b = 1 + rng.next_range(n - 1);
    let mut cur_pt = curve.add(curve.mul(cur_a, Some(g)), curve.mul(cur_b, Some(q)));
    group_ops += 32;

    let mut step_a = [0u64; 16];
    let mut step_b = [0u64; 16];
    let mut step_pt: [WPoint; 16] = [None; 16];
    for j in 0..16 {
        step_a[j] = 1 + rng.next_range(n - 1);
        step_b[j] = 1 + rng.next_range(n - 1);
        step_pt[j] = curve.add(curve.mul(step_a[j], Some(g)), curve.mul(step_b[j], Some(q)));
        group_ops += 32;
    }

    while rows.len() < target_rels && trials < max_trials {
        trials += 1;
        let idx = (rng.next_u64() & 15) as usize;
        cur_pt = curve.add(cur_pt, step_pt[idx]);
        cur_a = mod_add(cur_a, step_a[idx], n);
        cur_b = mod_add(cur_b, step_b[idx], n);
        group_ops += 1;

        if let Some(cand) = cur_pt {
            for (k_idx, &pk) in fb_pts.iter().enumerate() {
                group_ops += 1;
                if let Some(rem) = curve.add(Some(cand), curve.neg(Some(pk))) {
                    if let Some(&(i_idx, j_idx)) = pair_table.get(&rem) {
                        let mut row = vec![0u64; m + 2];
                        row[i_idx] = mod_add(row[i_idx], 1, n);
                        row[j_idx] = mod_add(row[j_idx], 1, n);
                        row[k_idx] = mod_add(row[k_idx], 1, n);
                        row[m] = mod_neg(cur_b, n);
                        row[m + 1] = cur_a;
                        rows.push(row);
                        break;
                    }
                }
            }
        }
    }

    // Solve dense linear system over F_N for unknown `x[m] = log_G(Q)`
    let ncols = m + 1;
    let mut mat = rows;
    let mut pivot_row = 0usize;
    let mut pivot_for_col = vec![None; ncols];

    for col in 0..ncols {
        if pivot_row >= mat.len() {
            break;
        }
        if let Some(found) = (pivot_row..mat.len()).find(|&r| mat[r][col] != 0) {
            mat.swap(pivot_row, found);
            let inv_p = mod_inv(mat[pivot_row][col], n);
            for cell in mat[pivot_row].iter_mut().take(ncols + 1).skip(col) {
                *cell = mod_mul(*cell, inv_p, n);
            }
            let piv_row = mat[pivot_row].clone();
            for (r, r_row) in mat.iter_mut().enumerate() {
                if r != pivot_row && r_row[col] != 0 {
                    let fac = r_row[col];
                    for (cell, &pv) in r_row
                        .iter_mut()
                        .zip(piv_row.iter())
                        .take(ncols + 1)
                        .skip(col)
                    {
                        let sub = mod_mul(fac, pv, n);
                        *cell = mod_sub(*cell, sub, n);
                    }
                }
            }
            pivot_for_col[col] = Some(pivot_row);
            pivot_row += 1;
        }
    }

    let recovered = if let Some(r_q) = pivot_for_col[m] {
        // Ensure row r_q has no nonzero entries in columns 0..m
        let pure = (0..m).all(|c_idx| mat[r_q][c_idx] == 0);
        if pure {
            let k_cand = mat[r_q][ncols];
            curve.mul(k_cand, Some(g)) == Some(q)
        } else {
            false
        }
    } else {
        false
    };

    ColdE2EResult {
        recovered,
        fb_size: m,
        relations_collected: mat.len(),
        target_trials: trials,
        group_ops,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hessian_exact_isomorphism_and_rotated_add() {
        let h = HessianCurve::new(103, 5, 9, 13, 117);
        let g = h.weierstrass.subgroup_generator();
        let pts: Vec<WPoint> = (0..13).map(|k| h.weierstrass.mul(k, Some(g))).collect();
        for i in 1..13 {
            let hi = h.w_to_hess(pts[i]);
            assert_eq!(hi.2, 1);
            assert!(h.is_on_affine(hi.0, hi.1));
            assert_eq!(h.hess_to_w(hi), pts[i]);
            for j in 1..13 {
                let hj = h.w_to_hess(pts[j]);
                let hsum = h.hess_add_rot(hi, hj);
                assert_ne!(hsum, (0, 0, 0));
                assert_eq!(h.hess_to_w(hsum), pts[(i + j) % 13]);
            }
        }
    }

    #[test]
    fn mumford4_exact_isomorphism_and_riemann_identities() {
        let m = Mumford4Curve::new(103, 3, 18, 8, 11, 88);
        let g = m.weierstrass.subgroup_generator();
        let pts: Vec<WPoint> = (0..11).map(|k| m.weierstrass.mul(k, Some(g))).collect();
        let tpts: Vec<[u64; 4]> = pts.iter().map(|&pt| m.w_to_theta(pt)).collect();
        for i in 0..11 {
            assert!(m.check_quadrics(tpts[i]));
            assert!(m.check_jacobi_hadamard(tpts[i]));
            if i > 0 {
                assert_eq!(m.theta_to_w(tpts[i]), pts[i]);
            }
        }
        for i in 1..11 {
            for j in 1..11 {
                assert!(m.verify_riemann_quadratic_diff(
                    tpts[i],
                    tpts[j],
                    tpts[(i + j) % 11],
                    tpts[(i + 11 - j) % 11]
                ));
                assert!(m.verify_riemann_trilinear(tpts[i], tpts[j], tpts[(i + j) % 11]));
            }
        }
    }

    #[test]
    fn pollard_rho_and_cold_e2e_recover() {
        let h = HessianCurve::new(1019, 3, 3, 337, 1011);
        let g = h.weierstrass.subgroup_generator();
        let (solved, ops, _ms) = h.weierstrass.pollard_rho_w16(g, 5, "test:rho");
        assert_eq!(solved, 5);
        assert!(ops > 0.0);

        let fb: Vec<(u64, u64)> = (1..=14)
            .map(|k| h.weierstrass.mul(k, Some(g)).unwrap())
            .collect();
        let q = h.weierstrass.mul(173, Some(g)).unwrap();
        let res = cold_e2e_ic_solve(&h.weierstrass, g, q, &fb, "test:e2e");
        assert!(res.recovered, "cold E2E solve must recover target");
    }
}
