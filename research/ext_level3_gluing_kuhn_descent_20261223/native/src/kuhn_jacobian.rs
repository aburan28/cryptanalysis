//! Universal Monic Degree-5 Genus-2 Chebyshev–Kuhn Cover `C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b)`
//! (`a = -3` -> `C_b^{(3)} : V^2 = (U^2 - 36)(U^3 - 27 U - 27 b)`):
//! - Full odd-degree genus-2 Mumford–Cantor Jacobian arithmetic (`cantor_reduce`, `cantor_add`, `cantor_mul`)
//! - `W = 128` Montgomery-batched `1`-inversion zero-alloc Harley degree-2 + degree-2 fast path
//! - Explicit pullback `phi^* : E_{a,b}(K) -> Jac(C_{a,b}^{(3)})(K)` and Prym pullback `phi_{pry}^*`
//! - Explicit general degree-2 Mumford Jacobian norm/pushforward `phi_* : Jac(C_{a,b}^{(3)})(K) -> E_{a,b}(K)`
//!   and Prym norm `phi_{pry,*} : Jac(C_{a,b}^{(3)})(K) -> E'_{pry,a,b}(K)` over `K in {F_p, F_{q^2}, F_{q^3}}`
//!   (handling split, ramified, irreducible quadratic `u(U)`, degree-1, and Weierstrass pole `W_0`)
//! - Exact Weil–Newton–Girard `#Jac(C)(K) == #E(K) * #E'_{pry}(K)` verifier via `K_{quad}`.

use crate::fields::{
    batch_inv_k, poly_add, poly_divmod, poly_monic, poly_mul, poly_neg, poly_sub, poly_trim,
    poly_xgcd, GenCurve, KField, KPoint, OpCounters,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MumfordDiv<E> {
    pub u: Vec<E>,
    pub v: Vec<E>,
}

#[derive(Clone, Copy, Debug)]
pub struct Deg2Raw<E> {
    pub u0: E,
    pub u1: E,
    pub v0: E,
    pub v1: E,
}

pub type CosetEntry<E> = (Deg2Raw<E>, MumfordDiv<E>);

#[derive(Clone, Debug)]
pub struct KuhnCoverG2<K: KField> {
    pub k: K,
    pub a: K::Elem,
    pub b: K::Elem,
    pub target_e: GenCurve<K>,
    pub prym_e: GenCurve<K>,
    pub f5: Vec<K::Elem>,
    pub w0_u0: K::Elem, // 12 * a (at a = -3: -36)
    pub prym_u0: K::Elem, // 3 * a (at a = -3: -9)
    pub c108_b: K::Elem,
    pub c36_a: K::Elem,
    pub c216_b: K::Elem,
    pub c9_a: K::Elem,
    pub c27_b: K::Elem,
    pub inv9: K::Elem,
    pub inv27: K::Elem,
    pub inv2: K::Elem,
}

impl<K: KField> KuhnCoverG2<K> {
    pub fn build(k: K, a: K::Elem, b: K::Elem, c: &mut OpCounters) -> Self {
        assert!(!k.is_zero(a), "Kuhn cover C_{{a,b}}^(3) requires a != 0 (j != 0)");
        let target_e = GenCurve::short_weierstrass(k.clone(), a, b);
        let _ = target_e
            .j_invariant_short(c)
            .expect("target curve E_{a,b} must be non-singular");

        // C_{a,b}^{(3)} : V^2 = (U^2 + 12 a)(U^3 + 9 a U - 27 b)
        // = U^5 + 21 a U^3 - 27 b U^2 + 108 a^2 U - 324 a b
        let w0_u0 = k.mul(k.from_u64(12), a, c);
        let prym_u0 = k.mul(k.from_u64(3), a, c);
        let c21_a = k.mul(k.from_u64(21), a, c);
        let c27_b = k.mul(k.from_u64(27), b, c);
        let a2 = k.sqr(a, c);
        let a3 = k.mul(a2, a, c);
        let c108_a2 = k.mul(k.from_u64(108), a2, c);
        let c324_ab = k.mul(k.from_u64(324), k.mul(a, b, c), c);
        let f5 = vec![
            k.neg(c324_ab),
            c108_a2,
            k.neg(c27_b),
            c21_a,
            k.zero(),
            k.one(),
        ];

        // E'_{pry,a,b} : Z^2 = (W^2 + 108 a^3)(W - 27 b) = W^3 - 27 b W^2 + 108 a^3 W - 2916 a^3 b
        let c108_a3 = k.mul(k.from_u64(108), a3, c);
        let prym_a0 = k.neg(k.mul(c108_a3, c27_b, c));
        let prym_e = GenCurve {
            k: k.clone(),
            a2: k.neg(c27_b),
            a1: c108_a3,
            a0: prym_a0,
        };

        let c108_b = k.mul(k.from_u64(108), b, c);
        let c36_a = k.mul(k.from_u64(36), a, c);
        let c216_b = k.mul(k.from_u64(216), b, c);
        let c9_a = k.mul(k.from_u64(9), a, c);
        let inv9 = k.inv(k.from_u64(9), c).unwrap();
        let inv27 = k.inv(k.from_u64(27), c).unwrap();
        let inv2 = k.inv(k.from_u64(2), c).unwrap();

        Self {
            k,
            a,
            b,
            target_e,
            prym_e,
            f5,
            w0_u0,
            prym_u0,
            c108_b,
            c36_a,
            c216_b,
            c9_a,
            c27_b,
            inv9,
            inv27,
            inv2,
        }
    }

    #[inline]
    pub fn zero_div(&self) -> MumfordDiv<K::Elem> {
        MumfordDiv {
            u: vec![self.k.one()],
            v: vec![self.k.zero()],
        }
    }

    #[inline]
    pub fn w0_div(&self) -> MumfordDiv<K::Elem> {
        MumfordDiv {
            u: vec![self.w0_u0, self.k.zero(), self.k.one()],
            v: vec![self.k.zero()],
        }
    }

    #[inline]
    pub fn eval_f5(&self, u: K::Elem, c: &mut OpCounters) -> K::Elem {
        let u2 = self.k.sqr(u, c);
        let fac1 = self.k.add(u2, self.w0_u0);
        let u3 = self.k.mul(u2, u, c);
        let fac2 = self.k.sub(self.k.add(u3, self.k.mul(self.c9_a, u, c)), self.c27_b);
        self.k.mul(fac1, fac2, c)
    }

    /// Evaluates the target degree-3 morphism `phi(U, V) -> E_{a,b}(K)`.
    #[inline]
    pub fn eval_phi_e(&self, u: K::Elem, v: K::Elem, c: &mut OpCounters) -> KPoint<K::Elem> {
        let u2 = self.k.sqr(u, c);
        let den = self.k.add(u2, self.w0_u0);
        if self.k.is_zero(den) {
            return None;
        }
        let iden = self.k.inv(den, c)?;
        let iden2 = self.k.sqr(iden, c);
        let u3 = self.k.mul(u2, u, c);
        let x_num = self.k.sub(u3, self.c108_b);
        let x = self.k.mul(x_num, self.k.mul(self.inv9, iden, c), c);
        let y_fac = self.k.add(self.k.add(u3, self.k.mul(self.c36_a, u, c)), self.c216_b);
        let y = self.k.mul(
            self.k.mul(y_fac, v, c),
            self.k.mul(self.inv27, iden2, c),
            c,
        );
        Some((x, y))
    }

    /// Evaluates the Prym degree-3 Chebyshev morphism `phi_{pry}(U, V) -> E'_{pry,a,b}(K)`.
    #[inline]
    pub fn eval_phi_pry(&self, u: K::Elem, v: K::Elem, c: &mut OpCounters) -> KPoint<K::Elem> {
        let u2 = self.k.sqr(u, c);
        let u3 = self.k.mul(u2, u, c);
        let w = self.k.add(u3, self.k.mul(self.c9_a, u, c));
        let z = self.k.mul(self.k.add(u2, self.prym_u0), v, c);
        Some((w, z))
    }

    /// Exact `O(|K|)` point count `#C_{a,b}^{(3)}(K)` (including `1` point at infinity).
    pub fn count_curve_points(&self, c: &mut OpCounters) -> u64 {
        let card = self.k.card();
        let mut cnt = 1u64;
        for idx in 0..card {
            let u = self.k.nth_element(idx);
            let rhs = self.eval_f5(u, c);
            if self.k.is_zero(rhs) {
                cnt += 1;
            } else if self.k.is_square(rhs, c) {
                cnt += 2;
            }
        }
        cnt
    }

    /// Exact Weil–Newton–Girard `#Jac(C)(K)` computation via `#C(K)` and `#C(K_{quad})` (`O(|K|^2)`).
    /// Used on calibration cells (`F_{1009}`, `F_{43^2}`, `F_{17^3}`) to prove `#Jac(C)(K) == #E(K) * #E'_{pry}(K)`
    /// purely from the curve's `L`-polynomial without assuming isogeny decomposition.
    pub fn exact_weil_newton_girard_jac_order(&self, c: &mut OpCounters) -> u64 {
        let qk = self.k.card();
        let n1 = self.count_curve_points(c);
        // Find smallest non-square d_ns in K to build K_{quad} = K[T]/(T^2 - d_ns)
        let mut d_ns = self.k.one();
        for idx in 1..qk {
            let cand = self.k.nth_element(idx);
            if !self.k.is_square(cand, c) {
                d_ns = cand;
                break;
            }
        }
        // In K_{quad} = K[T]/(T^2 - d_ns), an element z = z0 + z1*T is a square in K_{quad}^* iff
        // its norm N_{K_{quad}/K}(z) = z0^2 - d_ns * z1^2 is a square in K^*!
        let n_threads = 16u64.min(qk).max(1);
        let chunk_sz = qk.div_ceil(n_threads);
        let partials: Vec<(u64, OpCounters)> = std::thread::scope(|scope| {
            let handles: Vec<_> = (0..n_threads)
                .map(|tid| {
                    let start = tid * chunk_sz;
                    let end = ((tid + 1) * chunk_sz).min(qk);
                    scope.spawn(move || {
                        let mut lc = OpCounters::default();
                        let mut local_pts = 0u64;
                        let q_mul = |x: (K::Elem, K::Elem),
                                     y: (K::Elem, K::Elem),
                                     c: &mut OpCounters|
                         -> (K::Elem, K::Elem) {
                            let v0 = self.k.mul(x.0, y.0, c);
                            let v1 = self.k.mul(x.1, y.1, c);
                            let s = self
                                .k
                                .mul(self.k.add(x.0, x.1), self.k.add(y.0, y.1), c);
                            let re = self.k.add(v0, self.k.mul(d_ns, v1, c));
                            let im = self.k.sub(self.k.sub(s, v0), v1);
                            (re, im)
                        };
                        for i0 in start..end {
                            let u0 = self.k.nth_element(i0);
                            for i1 in 0..qk {
                                let u1 = self.k.nth_element(i1);
                                let u = (u0, u1);
                                let u2 = q_mul(u, u, &mut lc);
                                let fac1 = (self.k.add(u2.0, self.w0_u0), u2.1);
                                let u3 = q_mul(u2, u, &mut lc);
                                let c9u = (
                                    self.k.mul(self.c9_a, u.0, &mut lc),
                                    self.k.mul(self.c9_a, u.1, &mut lc),
                                );
                                let fac2 = (
                                    self.k.sub(self.k.add(u3.0, c9u.0), self.c27_b),
                                    self.k.add(u3.1, c9u.1),
                                );
                                let rhs = q_mul(fac1, fac2, &mut lc);
                                if self.k.is_zero(rhs.0) && self.k.is_zero(rhs.1) {
                                    local_pts += 1;
                                } else {
                                    let nrm = self.k.sub(
                                        self.k.sqr(rhs.0, &mut lc),
                                        self.k.mul(d_ns, self.k.sqr(rhs.1, &mut lc), &mut lc),
                                    );
                                    if self.k.is_square(nrm, &mut lc) {
                                        local_pts += 2;
                                    }
                                }
                            }
                        }
                        (local_pts, lc)
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        let mut n2 = 1u64;
        for (lp, lc) in partials {
            n2 += lp;
            c.fp_mul += lc.fp_mul;
            c.fp_sqr += lc.fp_sqr;
            c.fp_inv += lc.fp_inv;
            c.fr_mul += lc.fr_mul;
            c.fr_inv += lc.fr_inv;
        }
        let s1: i128 = (qk as i128) + 1 - (n1 as i128);
        let p2: i128 = (qk as i128) * (qk as i128) + 1 - (n2 as i128);
        let two_s2 = s1 * s1 - p2;
        assert_eq!(two_s2 & 1, 0);
        let s2 = two_s2 / 2;
        let qk_i = qk as i128;
        let jac = (qk_i * qk_i + 1) - s1 * (qk_i + 1) + s2;
        assert!(jac > 0);
        jac as u64
    }

    pub fn cantor_reduce(
        &self,
        mut u: Vec<K::Elem>,
        mut v: Vec<K::Elem>,
        c: &mut OpCounters,
    ) -> MumfordDiv<K::Elem> {
        u = poly_monic(&self.k, &u, c);
        let mut guard = 0usize;
        while u.len() - 1 > 2 {
            guard += 1;
            assert!(guard <= 16);
            let v2 = poly_mul(&self.k, &v, &v, c);
            let num = poly_sub(&self.k, &self.f5, &v2);
            if num.len() == 1 && self.k.is_zero(num[0]) {
                return self.zero_div();
            }
            let (u_raw, rem) = poly_divmod(&self.k, &num, &u, c);
            debug_assert!(rem.len() == 1 && self.k.is_zero(rem[0]));
            let u_new = poly_monic(&self.k, &u_raw, c);
            let neg_v = poly_neg(&self.k, &v);
            let (_, v_new) = poly_divmod(&self.k, &neg_v, &u_new, c);
            u = u_new;
            v = v_new;
        }
        let (_, v_fin) = poly_divmod(&self.k, &v, &u, c);
        MumfordDiv { u, v: v_fin }
    }

    pub fn cantor_add(
        &self,
        d1: &MumfordDiv<K::Elem>,
        d2: &MumfordDiv<K::Elem>,
        c: &mut OpCounters,
    ) -> MumfordDiv<K::Elem> {
        if d1.u.len() == 1 {
            return d2.clone();
        }
        if d2.u.len() == 1 {
            return d1.clone();
        }
        let (g1, e1, e2) = poly_xgcd(&self.k, &d1.u, &d2.u, c);
        let (u_comp, v_comp) = if g1.len() == 1 && g1[0] == self.k.one() {
            let dv = poly_sub(&self.k, &d2.v, &d1.v);
            let (_, tmp) = poly_divmod(&self.k, &poly_mul(&self.k, &e1, &dv, c), &d2.u, c);
            let v_out = poly_add(&self.k, &d1.v, &poly_mul(&self.k, &d1.u, &tmp, c));
            let u_out = poly_mul(&self.k, &d1.u, &d2.u, c);
            (u_out, v_out)
        } else {
            let v_sum = poly_add(&self.k, &d1.v, &d2.v);
            let (d, c1, c2) = if v_sum.len() == 1 && self.k.is_zero(v_sum[0]) {
                (g1.clone(), vec![self.k.one()], vec![self.k.zero()])
            } else {
                poly_xgcd(&self.k, &g1, &v_sum, c)
            };
            let s1 = poly_mul(&self.k, &c1, &e1, c);
            let s2 = poly_mul(&self.k, &c1, &e2, c);
            let (u1d, _) = poly_divmod(&self.k, &d1.u, &d, c);
            let (u2d, _) = poly_divmod(&self.k, &d2.u, &d, c);
            let u_out = poly_monic(&self.k, &poly_mul(&self.k, &u1d, &u2d, c), c);
            let t1 = poly_mul(&self.k, &poly_mul(&self.k, &s1, &d1.u, c), &d2.v, c);
            let t2 = poly_mul(&self.k, &poly_mul(&self.k, &s2, &d2.u, c), &d1.v, c);
            let t3 = poly_mul(
                &self.k,
                &c2,
                &poly_add(&self.k, &poly_mul(&self.k, &d1.v, &d2.v, c), &self.f5),
                c,
            );
            let sum_t = poly_add(&self.k, &poly_add(&self.k, &t1, &t2), &t3);
            let (num_v, _) = poly_divmod(&self.k, &sum_t, &d, c);
            let (_, v_out) = poly_divmod(&self.k, &num_v, &u_out, c);
            (u_out, v_out)
        };
        self.cantor_reduce(u_comp, v_comp, c)
    }

    pub fn cantor_mul(
        &self,
        mut n: u64,
        mut cur: MumfordDiv<K::Elem>,
        c: &mut OpCounters,
    ) -> MumfordDiv<K::Elem> {
        let mut acc = self.zero_div();
        while n > 0 {
            if (n & 1) == 1 {
                acc = self.cantor_add(&acc, &cur, c);
            }
            n >>= 1;
            if n > 0 {
                cur = self.cantor_add(&cur, &cur, c);
            }
        }
        acc
    }

    #[inline]
    pub fn as_deg2_raw(&self, d: &MumfordDiv<K::Elem>) -> Option<Deg2Raw<K::Elem>> {
        if d.u.len() != 3 {
            return None;
        }
        let z = self.k.zero();
        Some(Deg2Raw {
            u0: d.u[0],
            u1: d.u[1],
            v0: d.v.first().copied().unwrap_or(z),
            v1: d.v.get(1).copied().unwrap_or(z),
        })
    }

    /// Batched `1`-inversion zero-alloc Harley degree-2 + degree-2 Cantor addition of a fixed
    /// probe `d1` against a slice of precomputed degree-2 cosets `d2_batch`.
    /// Calls `on_div(idx, uo1, uo0, Some(raw_or_fallback))` without heap allocation on the `>99%`
    /// generic path, computing `v_out` lazily ONLY when `want_v(uo1, uo0)` returns `true`!
    #[allow(clippy::too_many_arguments)]
    pub fn batch_harley_probe<W, H>(
        &self,
        d1_div: &MumfordDiv<K::Elem>,
        d2_slice: &[CosetEntry<K::Elem>],
        prods: &mut Vec<K::Elem>,
        prefix: &mut Vec<K::Elem>,
        invs: &mut Vec<K::Elem>,
        c: &mut OpCounters,
        mut want_v: W,
        mut on_hit: H,
    ) -> bool
    where
        W: FnMut(K::Elem, K::Elem) -> bool,
        H: FnMut(usize, K::Elem, K::Elem, K::Elem, K::Elem, &mut OpCounters) -> bool,
    {
        let Some(d1) = self.as_deg2_raw(d1_div) else {
            for (idx, (_, d2_div)) in d2_slice.iter().enumerate() {
                let sum = self.cantor_add(d1_div, d2_div, c);
                if sum.u.len() == 3 && want_v(sum.u[1], sum.u[0]) {
                    let z = self.k.zero();
                    let v0 = sum.v.first().copied().unwrap_or(z);
                    let v1 = sum.v.get(1).copied().unwrap_or(z);
                    if on_hit(idx, sum.u[1], sum.u[0], v1, v0, c) {
                        return true;
                    }
                }
            }
            return false;
        };

        let n = d2_slice.len();
        assert!(n <= 128);
        let z0_el = self.k.zero();
        let mut r_arr = [z0_el; 128];
        let mut ts0_arr = [z0_el; 128];
        let mut ts1_arr = [z0_el; 128];
        prods.clear();

        for (i, &(d2, _)) in d2_slice.iter().enumerate() {
            let z1 = self.k.sub(d1.u1, d2.u1);
            let z0 = self.k.sub(d1.u0, d2.u0);
            let z1_u21 = self.k.mul(z1, d2.u1, c);
            let z1_u20 = self.k.mul(z1, d2.u0, c);
            let z2 = self.k.sub(z0, z1_u21);
            let r_res = self.k.add(self.k.mul(z0, z2, c), self.k.mul(z1, z1_u20, c));
            let w1 = self.k.sub(d2.v1, d1.v1);
            let w0 = self.k.sub(d2.v0, d1.v0);
            let ts0 = self.k.add(self.k.mul(z2, w0, c), self.k.mul(z1_u20, w1, c));
            let ts1 = self.k.sub(self.k.mul(z0, w1, c), self.k.mul(z1, w0, c));
            let prod = if self.k.is_zero(r_res) || self.k.is_zero(ts1) {
                z0_el
            } else {
                self.k.mul(r_res, ts1, c)
            };
            prods.push(prod);
            r_arr[i] = r_res;
            ts0_arr[i] = ts0;
            ts1_arr[i] = ts1;
        }

        batch_inv_k(&self.k, prods, prefix, invs, c);

        for idx in 0..n {
            let inv_prod = invs[idx];
            if self.k.is_zero(inv_prod) {
                let sum = self.cantor_add(d1_div, &d2_slice[idx].1, c);
                if sum.u.len() == 3 && want_v(sum.u[1], sum.u[0]) {
                    let z = self.k.zero();
                    let v0 = sum.v.first().copied().unwrap_or(z);
                    let v1 = sum.v.get(1).copied().unwrap_or(z);
                    if on_hit(idx, sum.u[1], sum.u[0], v1, v0, c) {
                        return true;
                    }
                }
                continue;
            }
            let d2 = d2_slice[idx].0;
            let r_res = r_arr[idx];
            let ts0 = ts0_arr[idx];
            let ts1 = ts1_arr[idx];
            let inv_ts1 = self.k.mul(r_res, inv_prod, c);
            let z = self.k.mul(r_res, inv_ts1, c);
            let k0 = self.k.mul(ts0, inv_ts1, c);
            let c2 = self.k.add(k0, d1.u1);
            let c1 = self.k.add(
                self.k.add(self.k.mul(d1.u1, k0, c), d1.u0),
                self.k.mul(z, d1.v1, c),
            );
            let z_sq = self.k.sqr(z, c);
            let two_c2 = self.k.add(c2, c2);
            let a5 = self.k.sub(two_c2, z_sq);
            let two_c1 = self.k.add(c1, c1);
            let a4 = self.k.add(self.k.sqr(c2, c), two_c1);
            let b3 = self.k.add(d1.u1, d2.u1);
            let b2 = self.k.add(self.k.add(d1.u0, d2.u0), self.k.mul(d1.u1, d2.u1, c));
            let uo1 = self.k.sub(a5, b3);
            let uo0 = self.k.sub(self.k.sub(a4, b2), self.k.mul(b3, uo1, c));

            if want_v(uo1, uo0) {
                let s1 = self.k.mul(self.k.sqr(ts1, c), inv_prod, c);
                let c0 = self.k.add(self.k.mul(d1.u0, k0, c), self.k.mul(z, d1.v0, c));
                let d_c2 = self.k.sub(c2, uo1);
                let rem1 = self.k.sub(self.k.sub(c1, uo0), self.k.mul(d_c2, uo1, c));
                let rem0 = self.k.sub(c0, self.k.mul(d_c2, uo0, c));
                let neg_s1 = self.k.neg(s1);
                let vo1 = self.k.mul(neg_s1, rem1, c);
                let vo0 = self.k.mul(neg_s1, rem0, c);
                if on_hit(idx, uo1, uo0, vo1, vo0, c) {
                    return true;
                }
            }
        }
        false
    }

    /// Explicit pullback `phi^* : E_{a,b}(K) -> Jac(C_{a,b}^{(3)})(K)`.
    pub fn pullback_e(&self, pt: KPoint<K::Elem>, c: &mut OpCounters) -> MumfordDiv<K::Elem> {
        let Some((x0, y0)) = pt else {
            return self.zero_div();
        };
        // u3(U) = U^3 - 9 x0 U^2 - 108(a x0 + b)
        let ax_plus_b = self.k.add(self.k.mul(self.a, x0, c), self.b);
        let c0 = self.k.neg(self.k.mul(self.k.from_u64(108), ax_plus_b, c));
        let c2 = self.k.neg(self.k.mul(self.k.from_u64(9), x0, c));
        let u3 = vec![c0, self.k.zero(), c2, self.k.one()];
        if self.k.is_zero(y0) {
            let raw = self.cantor_reduce(u3, vec![self.k.zero()], c);
            return self.cantor_add(&raw, &self.w0_div(), c);
        }
        let denom = vec![self.c216_b, self.c36_a, self.k.zero(), self.k.one()];
        let (g, inv_d, _) = poly_xgcd(&self.k, &denom, &u3, c);
        assert!(g.len() == 1 && g[0] == self.k.one());
        let w0_p = vec![self.w0_u0, self.k.zero(), self.k.one()];
        let w0_sq = poly_mul(&self.k, &w0_p, &w0_p, c);
        let scale = self.k.mul(self.k.from_u64(27), y0, c);
        let num = poly_mul(&self.k, &w0_sq, &[scale], c);
        let (_, v3) = poly_divmod(&self.k, &poly_mul(&self.k, &num, &inv_d, c), &u3, c);
        let raw = self.cantor_reduce(u3, v3, c);
        self.cantor_add(&raw, &self.w0_div(), c)
    }

    /// Explicit Prym pullback `phi_{pry}^* : E'_{pry,a,b}(K) -> Jac(C_{a,b}^{(3)})(K)`.
    /// Returns `None` on the two ramified 2-torsion points `(W_0^2 + 108 a^3 == 0, Z_0 == 0)`.
    pub fn pullback_pry(&self, pt: KPoint<K::Elem>, c: &mut OpCounters) -> Option<MumfordDiv<K::Elem>> {
        let Some((w0, z0)) = pt else {
            return Some(self.zero_div());
        };
        let u3 = vec![self.k.neg(w0), self.c9_a, self.k.zero(), self.k.one()];
        // Closed-form inverse from Theorem 7:
        // (U^2 + 3 a)(6 a U^2 + w0 U + 36 a^2) == w0^2 + 108 a^3 (mod U^3 + 9 a U - w0)
        let denom_val = self.k.add(self.k.sqr(w0, c), self.prym_e.a1);
        if self.k.is_zero(denom_val) {
            // Ramified 2-torsion branch point where U^2 + 3 a shares a root with U^3 + 9 a U - w0
            return None;
        }
        if self.k.is_zero(z0) {
            // Third 2-torsion point (w0 = 27 b, z0 = 0): unramified, V = 0 on all 3 preimages!
            return Some(self.cantor_reduce(u3, vec![self.k.zero()], c));
        }
        let inv_den = self.k.inv(denom_val, c)?;
        let scale = self.k.mul(z0, inv_den, c);
        let c6_a = self.k.mul(self.k.from_u64(6), self.a, c);
        let c36_a2 = self.k.mul(self.c36_a, self.a, c);
        let v3 = poly_trim(
            &self.k,
            vec![
                self.k.mul(scale, c36_a2, c),
                self.k.mul(scale, w0, c),
                self.k.mul(scale, c6_a, c),
            ],
        );
        Some(self.cantor_reduce(u3, v3, c))
    }

    /// General degree-`<= 2` Mumford Jacobian norm/pushforward `phi_* : Jac(C_{a,b}^{(3)})(K) -> E_{a,b}(K)`
    /// via quadratic `K`-algebra `A_u = K[T]/(u(T))` (handles `deg = 0, 1`, `W_0`, pole-sharing,
    /// ramified `disc(u) == 0`, split `u`, and irreducible quadratic `u` over `K`).
    pub fn pushforward_e(&self, div: &MumfordDiv<K::Elem>, c: &mut OpCounters) -> KPoint<K::Elem> {
        let deg = div.u.len() - 1;
        if deg == 0 {
            return None;
        }
        if deg == 1 {
            let u_root = self.k.neg(div.u[0]);
            let v_val = div.v.first().copied().unwrap_or(self.k.zero());
            return self.eval_phi_e(u_root, v_val, c);
        }
        let u0 = div.u[0];
        let u1 = div.u[1];
        let v0 = div.v.first().copied().unwrap_or(self.k.zero());
        let v1 = div.v.get(1).copied().unwrap_or(self.k.zero());

        if self.k.is_zero(u1) && u0 == self.w0_u0 {
            return None;
        }
        // Ramified double root u(U) = (U - r)^2
        let disc = self.k.sub(
            self.k.sqr(u1, c),
            self.k.mul(self.k.from_u64(4), u0, c),
        );
        if self.k.is_zero(disc) {
            let r = self.k.mul(self.k.neg(u1), self.inv2, c);
            let vr = self.k.add(v0, self.k.mul(v1, r, c));
            let pt = self.eval_phi_e(r, vr, c);
            return self.target_e.double(pt, c);
        }
        // Check if u(U) shares a pole with U^2 + 12 a
        let w0_p = vec![self.w0_u0, self.k.zero(), self.k.one()];
        let (gp, _, _) = poly_xgcd(&self.k, &div.u, &w0_p, c);
        if gp.len() == 2 {
            let r_pole = self.k.neg(gp[0]);
            let r_other = self.k.sub(self.k.neg(u1), r_pole);
            let v_other = self.k.add(v0, self.k.mul(v1, r_other, c));
            return self.eval_phi_e(r_other, v_other, c);
        }

        // Quadratic K-algebra A_u = K[T] / (T^2 + u1 T + u0)
        let q_mul = |x: (K::Elem, K::Elem), y: (K::Elem, K::Elem), c: &mut OpCounters| -> (K::Elem, K::Elem) {
            let x0y0 = self.k.mul(x.0, y.0, c);
            let x1y1 = self.k.mul(x.1, y.1, c);
            let x0y1 = self.k.mul(x.0, y.1, c);
            let x1y0 = self.k.mul(x.1, y.0, c);
            let re = self.k.sub(x0y0, self.k.mul(x1y1, u0, c));
            let im = self.k.sub(self.k.add(x0y1, x1y0), self.k.mul(x1y1, u1, c));
            (re, im)
        };
        let q_conj = |x: (K::Elem, K::Elem), c: &mut OpCounters| -> (K::Elem, K::Elem) {
            (
                self.k.sub(x.0, self.k.mul(x.1, u1, c)),
                self.k.neg(x.1),
            )
        };
        let q_inv = |x: (K::Elem, K::Elem), c: &mut OpCounters| -> (K::Elem, K::Elem) {
            let cj = q_conj(x, c);
            let nrm = q_mul(x, cj, c).0;
            let inrm = self.k.inv(nrm, c).expect("invertible in A_u");
            (self.k.mul(cj.0, inrm, c), self.k.mul(cj.1, inrm, c))
        };

        let t = (self.k.zero(), self.k.one());
        let vt = (v0, v1);
        let t2 = q_mul(t, t, c);
        let t3 = q_mul(t2, t, c);
        let den = (self.k.add(t2.0, self.w0_u0), t2.1);
        let iden = q_inv(den, c);
        let iden2 = q_mul(iden, iden, c);
        let sc9 = (self.k.mul(iden.0, self.inv9, c), self.k.mul(iden.1, self.inv9, c));
        let sc27 = (self.k.mul(iden2.0, self.inv27, c), self.k.mul(iden2.1, self.inv27, c));
        let x1 = q_mul((self.k.sub(t3.0, self.c108_b), t3.1), sc9, c);
        let y_fac = (
            self.k.add(t3.0, self.c216_b),
            self.k.add(t3.1, self.c36_a),
        );
        let y1 = q_mul(q_mul(y_fac, vt, c), sc27, c);
        let x2 = q_conj(x1, c);
        let y2 = q_conj(y1, c);

        if x1 == x2 {
            if self.k.is_zero(self.k.add(y1.0, y2.0)) && self.k.is_zero(self.k.add(y1.1, y2.1)) {
                return None;
            }
            debug_assert!(self.k.is_zero(x1.1) && self.k.is_zero(y1.1));
            return self.target_e.double(Some((x1.0, y1.0)), c);
        }

        let dx = (self.k.sub(x2.0, x1.0), self.k.sub(x2.1, x1.1));
        let dy = (self.k.sub(y2.0, y1.0), self.k.sub(y2.1, y1.1));
        let lam_q = q_mul(dy, q_inv(dx, c), c);
        debug_assert!(self.k.is_zero(lam_q.1));
        let lam = lam_q.0;
        let tr_x = self.k.add(x1.0, x2.0);
        let x3 = self.k.sub(self.k.sqr(lam, c), tr_x);
        let y3 = self.k.sub(self.k.mul(lam, self.k.sub(x1.0, x3), c), y1.0);
        Some((x3, y3))
    }

    /// General degree-`<= 2` Mumford Prym norm/pushforward `phi_{pry,*} : Jac(C_{a,b}^{(3)})(K) -> E'_{pry,a,b}(K)`
    /// via quadratic `K`-algebra `A_u = K[T]/(u(T))` (no finite poles!).
    pub fn pushforward_pry(&self, div: &MumfordDiv<K::Elem>, c: &mut OpCounters) -> KPoint<K::Elem> {
        let deg = div.u.len() - 1;
        if deg == 0 {
            return None;
        }
        if deg == 1 {
            let u_root = self.k.neg(div.u[0]);
            let v_val = div.v.first().copied().unwrap_or(self.k.zero());
            return self.eval_phi_pry(u_root, v_val, c);
        }
        let u0 = div.u[0];
        let u1 = div.u[1];
        let v0 = div.v.first().copied().unwrap_or(self.k.zero());
        let v1 = div.v.get(1).copied().unwrap_or(self.k.zero());

        let disc = self.k.sub(
            self.k.sqr(u1, c),
            self.k.mul(self.k.from_u64(4), u0, c),
        );
        if self.k.is_zero(disc) {
            let r = self.k.mul(self.k.neg(u1), self.inv2, c);
            let vr = self.k.add(v0, self.k.mul(v1, r, c));
            let pt = self.eval_phi_pry(r, vr, c);
            return self.prym_e.double(pt, c);
        }

        let q_mul = |x: (K::Elem, K::Elem), y: (K::Elem, K::Elem), c: &mut OpCounters| -> (K::Elem, K::Elem) {
            let x0y0 = self.k.mul(x.0, y.0, c);
            let x1y1 = self.k.mul(x.1, y.1, c);
            let x0y1 = self.k.mul(x.0, y.1, c);
            let x1y0 = self.k.mul(x.1, y.0, c);
            let re = self.k.sub(x0y0, self.k.mul(x1y1, u0, c));
            let im = self.k.sub(self.k.add(x0y1, x1y0), self.k.mul(x1y1, u1, c));
            (re, im)
        };
        let q_conj = |x: (K::Elem, K::Elem), c: &mut OpCounters| -> (K::Elem, K::Elem) {
            (
                self.k.sub(x.0, self.k.mul(x.1, u1, c)),
                self.k.neg(x.1),
            )
        };
        let q_inv = |x: (K::Elem, K::Elem), c: &mut OpCounters| -> (K::Elem, K::Elem) {
            let cj = q_conj(x, c);
            let nrm = q_mul(x, cj, c).0;
            let inrm = self.k.inv(nrm, c).expect("invertible in A_u");
            (self.k.mul(cj.0, inrm, c), self.k.mul(cj.1, inrm, c))
        };

        let t = (self.k.zero(), self.k.one());
        let vt = (v0, v1);
        let t2 = q_mul(t, t, c);
        let t3 = q_mul(t2, t, c);
        let w1 = (t3.0, self.k.add(t3.1, self.c9_a));
        let z1 = q_mul((self.k.add(t2.0, self.prym_u0), t2.1), vt, c);
        let w2 = q_conj(w1, c);
        let z2 = q_conj(z1, c);

        if w1 == w2 {
            if self.k.is_zero(self.k.add(z1.0, z2.0)) && self.k.is_zero(self.k.add(z1.1, z2.1)) {
                return None;
            }
            debug_assert!(self.k.is_zero(w1.1) && self.k.is_zero(z1.1));
            return self.prym_e.double(Some((w1.0, z1.0)), c);
        }

        let dw = (self.k.sub(w2.0, w1.0), self.k.sub(w2.1, w1.1));
        let dz = (self.k.sub(z2.0, z1.0), self.k.sub(z2.1, z1.1));
        let lam_q = q_mul(dz, q_inv(dw, c), c);
        debug_assert!(self.k.is_zero(lam_q.1));
        let lam = lam_q.0;
        let tr_w = self.k.add(w1.0, w2.0);
        let w3 = self.k.sub(self.k.sub(self.k.sqr(lam, c), self.prym_e.a2), tr_w);
        let z3 = self.k.sub(self.k.mul(lam, self.k.sub(w1.0, w3), c), z1.0);
        Some((w3, z3))
    }
}
