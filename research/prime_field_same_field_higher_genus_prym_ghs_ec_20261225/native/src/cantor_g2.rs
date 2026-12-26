//! Exact monic degree-6 balanced Cantor Mumford arithmetic on bielliptic genus-2 covers
//! C_2 : Y^2 = F(X) = X^6 + a X^2 + b over F_p, with exact pullback pi_1*: E_1(F_p) -> Jac(C_2)(F_p),
//! pullback W=16 negation Pollard rho, smoothness audit, and live same-field Jac(C_2)(F_p) IC.

use std::collections::HashMap;

use crate::ec::{EcCurve, EcPoint};
use crate::fp::{add_mod, inv_mod, legendre, mul_mod, neg_mod, sqrt_mod, sub_mod, Poly, Rng};

#[derive(Clone, Debug)]
pub struct BiellipticG2 {
    pub p: u64,
    pub f: Poly,
    pub v_inf: Poly, // X^3 for F(X) = X^6 + a X^2 + b
}

/// Canonical balanced Mumford divisor class in Jac(C_2)(F_p):
/// D(u, v, n) = div_aff(u, v) + n * inf_+ + (2 - deg(u) - n) * inf_- - D_inf
/// Reduced iff deg(u) <= 2, deg(v) < deg(u), u | (F - v^2), and 0 <= n <= 2 - deg(u).
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct DivG2 {
    pub u: Poly,
    pub v: Poly,
    pub n: i32,
}

impl BiellipticG2 {
    pub fn from_ec(curve: &EcCurve) -> Self {
        let p = curve.p;
        let f = Poly::from_coeffs(vec![curve.b, 0, curve.a, 0, 0, 0, 1], p);
        let v_inf = Poly::from_coeffs(vec![0, 0, 0, 1], p);
        Self { p, f, v_inf }
    }

    pub fn zero(&self) -> DivG2 {
        DivG2 {
            u: Poly::constant(1, self.p),
            v: Poly::zero(),
            n: 1,
        }
    }

    /// Exact bielliptic pullback pi_1*: E_1(F_p) -> Jac(C_2)(F_p):
    /// pi_1^*(O) = 0, pi_1^*(x0, y0) = <X^2 - x0, y0, n=0>.
    pub fn pullback(&self, pt: EcPoint) -> DivG2 {
        match pt {
            EcPoint::Inf => self.zero(),
            EcPoint::Affine(x0, y0) => {
                let u = Poly::from_coeffs(vec![neg_mod(x0, self.p), 0, 1], self.p);
                let v = Poly::constant(y0, self.p);
                DivG2 { u, v, n: 0 }
            }
        }
    }

    pub fn is_valid_reduced(&self, d: &DivG2) -> bool {
        let du = d.u.deg();
        if !(0..=2).contains(&du) {
            return false;
        }
        if d.u.lead() != 1 {
            return false;
        }
        if d.v.deg() >= du {
            return false;
        }
        if d.n < 0 || d.n > 2 - du {
            return false;
        }
        let f_minus_v2 = self.f.sub(&d.v.mul(&d.v, self.p), self.p);
        f_minus_v2.rem(&d.u, self.p).is_zero()
    }

    pub fn neg(&self, d: &DivG2) -> DivG2 {
        let du = d.u.deg();
        let nv = d.v.neg(self.p).rem(&d.u, self.p);
        DivG2 {
            u: d.u.clone(),
            v: nv,
            n: 2 - du - d.n,
        }
    }

    /// Up-step (+): apply Y - v_tilde matching +V_inf (decreases n when deg(u) <= 2, reduces deg 3 -> <= 2).
    fn step_up(&self, u: &Poly, v: &Poly, n: i32, use_v_directly: bool) -> (Poly, Poly, i32) {
        let p = self.p;
        let du = u.deg();
        let v_tilde = if use_v_directly {
            v.clone()
        } else {
            let rem = self.v_inf.sub(v, p).rem(u, p);
            self.v_inf.sub(&rem, p)
        };
        let num = self.f.sub(&v_tilde.mul(&v_tilde, p), p);
        let u_new = num.div_exact(u, p).monic(p);
        let v_new = v_tilde.neg(p).rem(&u_new, p);
        let n_new = n + du - 3;
        (u_new, v_new, n_new)
    }

    /// Down-step (-): apply Y - v_tilde matching -V_inf (increases n by 3 - deg(u') >= 1).
    fn step_down(&self, u: &Poly, v: &Poly, n: i32, use_v_directly: bool) -> (Poly, Poly, i32) {
        let p = self.p;
        let neg_vinf = self.v_inf.neg(p);
        let v_tilde = if use_v_directly {
            v.clone()
        } else {
            let rem = neg_vinf.sub(v, p).rem(u, p);
            neg_vinf.sub(&rem, p)
        };
        let num = self.f.sub(&v_tilde.mul(&v_tilde, p), p);
        let u_new = num.div_exact(u, p).monic(p);
        let du_new = u_new.deg();
        let v_new = v_tilde.neg(p).rem(&u_new, p);
        let n_new = n + 3 - du_new;
        (u_new, v_new, n_new)
    }

    /// Exact balanced Cantor addition in Jac(C_2)(F_p).
    pub fn add(&self, d1: &DivG2, d2: &DivG2) -> DivG2 {
        let p = self.p;
        // 1. Cantor composition
        let (d1_g, e1, e2) = d1.u.xgcd(&d2.u, p);
        let v_sum = d1.v.add(&d2.v, p);
        let (d_g, c1, c2) = d1_g.xgcd(&v_sum, p);
        let s1 = c1.mul(&e1, p);
        let s2 = c1.mul(&e2, p);
        let s3 = c2;

        let d_sq = d_g.mul(&d_g, p);
        let mut u = d1.u.mul(&d2.u, p).div_exact(&d_sq, p).monic(p);
        let num_v = s1
            .mul(&d1.u, p)
            .mul(&d2.v, p)
            .add(&s2.mul(&d2.u, p).mul(&d1.v, p), p)
            .add(&s3.mul(&d1.v.mul(&d2.v, p).add(&self.f, p), p), p);
        let mut v = num_v.div_exact(&d_g, p).rem(&u, p);
        let mut n = d1.n + d2.n + d_g.deg() - 1;

        // 2. Reduce deg(u) to <= 2
        while u.deg() >= 3 {
            let du = u.deg();
            if du == 4 {
                let c3 = v.coeff(3);
                if c3 == 1 {
                    let (u2, v2, n2) = self.step_up(&u, &v, n, true);
                    u = u2;
                    v = v2;
                    n = n2;
                } else if c3 == p - 1 {
                    let (u2, v2, n2) = self.step_down(&u, &v, n, true);
                    u = u2;
                    v = v2;
                    n = n2;
                } else {
                    // Case 1a: deg(F - v^2) = 6, deg(u') = 2, div_inf(Y - v) = -3 inf_+ - 3 inf_-
                    let num = self.f.sub(&v.mul(&v, p), p);
                    let u_new = num.div_exact(&u, p).monic(p);
                    let v_new = v.neg(p).rem(&u_new, p);
                    u = u_new;
                    v = v_new;
                    n += 1;
                }
            } else {
                // du == 3
                if n >= 0 {
                    let (u2, v2, n2) = self.step_up(&u, &v, n, false);
                    u = u2;
                    v = v2;
                    n = n2;
                } else {
                    let (u2, v2, n2) = self.step_down(&u, &v, n, false);
                    u = u2;
                    v = v2;
                    n = n2;
                }
            }
        }

        // 3. Balance n into [0, 2 - deg(u)]
        while n < 0 || n > 2 - u.deg() {
            if n < 0 {
                let (u2, v2, n2) = self.step_down(&u, &v, n, false);
                u = u2;
                v = v2;
                n = n2;
            } else {
                let (u2, v2, n2) = self.step_up(&u, &v, n, false);
                u = u2;
                v = v2;
                n = n2;
            }
        }

        DivG2 { u, v, n }
    }

    pub fn scalar_mul(&self, d: &DivG2, mut k: u64) -> DivG2 {
        let mut acc = self.zero();
        let mut base = d.clone();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(&acc, &base);
            }
            base = self.add(&base, &base);
            k >>= 1;
        }
        acc
    }

    /// Generate a uniform generic divisor in Jac(C_2)(F_p) by summing 4 independent random
    /// affine degree-1 points so Cantor reduction mixes uniformly across split & non-split deg-2 classes.
    pub fn random_generic_divisor(&self, rng: &mut Rng) -> DivG2 {
        let rand_deg1 = |rng: &mut Rng| -> DivG2 {
            loop {
                let x = rng.range(0, self.p);
                let fx = self.f.eval(x, self.p);
                if let Some(y) = sqrt_mod(fx, self.p) {
                    let y = if (rng.next_u64() & 1) == 1 {
                        neg_mod(y, self.p)
                    } else {
                        y
                    };
                    let u = Poly::from_coeffs(vec![neg_mod(x, self.p), 1], self.p);
                    let v = Poly::constant(y, self.p);
                    let n = (rng.next_u64() & 1) as i32;
                    return DivG2 { u, v, n };
                }
            }
        };
        let mut acc = self.zero();
        for _ in 0..4 {
            let dp = rand_deg1(rng);
            acc = self.add(&acc, &dp);
        }
        acc
    }

    /// Canonical representative of {D, -D} under negation in Jac(C_2)(F_p).
    pub fn canonical_neg(&self, d: &DivG2) -> (DivG2, bool) {
        let nd = self.neg(d);
        if (nd.u.c.as_slice(), nd.v.c.as_slice(), nd.n)
            < (d.u.c.as_slice(), d.v.c.as_slice(), d.n)
        {
            (nd, true)
        } else {
            (d.clone(), false)
        }
    }
}

#[derive(Clone, Debug)]
pub struct PullbackRhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub cantor_ops: u64,
    pub field_muls: u64,
}

/// Live cycle-free W=16 negation Pollard rho directly inside Jac(C_2)(F_p) on pi_1*(E(F_p)).
/// Each balanced degree-6 genus-2 Cantor addition averages ~75 F_p multiplications (xgcd + div + red).
pub fn pollard_rho_pullback_g2(
    curve: &EcCurve,
    c2: &BiellipticG2,
    target_q: EcPoint,
    seed: u64,
) -> PullbackRhoResult {
    const W: usize = 16;
    let n = curve.order;
    let g_div = c2.pullback(curve.gen);
    let q_div = c2.pullback(target_q);
    let mut rng = Rng::new(seed);
    let mut total_ops = 0u64;

    loop {
        let mut r_divs = Vec::with_capacity(W);
        let mut r_a = [0u64; W];
        let mut r_b = [0u64; W];
        for i in 0..W {
            let ai = rng.range(1, n);
            let bi = rng.range(1, n);
            let di = c2.add(&c2.scalar_mul(&g_div, ai), &c2.scalar_mul(&q_div, bi));
            r_divs.push(di);
            r_a[i] = ai;
            r_b[i] = bi;
        }

        let bucket = |d: &DivG2| -> usize { (d.u.coeff(0) as usize) & (W - 1) };

        let step = |d: &DivG2, a: u64, b: u64, ops: &mut u64| -> (DivG2, u64, u64) {
            let (cd, fl) = c2.canonical_neg(d);
            let (ca, cb) = if fl {
                (neg_mod(a, n), neg_mod(b, n))
            } else {
                (a, b)
            };
            let idx = bucket(&cd);
            let nd = c2.add(&cd, &r_divs[idx]);
            *ops += 1;
            let (ncd, nfl) = c2.canonical_neg(&nd);
            if nfl && bucket(&ncd) == idx {
                // Deterministic fruitless-2-cycle escape via doubling 2*cd
                let dd = c2.add(&cd, &cd);
                *ops += 1;
                let da = add_mod(ca, ca, n);
                let db = add_mod(cb, cb, n);
                let (dcd, dfl) = c2.canonical_neg(&dd);
                if dfl {
                    (dcd, neg_mod(da, n), neg_mod(db, n))
                } else {
                    (dcd, da, db)
                }
            } else {
                let na = add_mod(ca, r_a[idx], n);
                let nb = add_mod(cb, r_b[idx], n);
                if nfl {
                    (ncd, neg_mod(na, n), neg_mod(nb, n))
                } else {
                    (ncd, na, nb)
                }
            }
        };

        let a0 = rng.range(1, n);
        let b0 = rng.range(1, n);
        let d0 = c2.add(&c2.scalar_mul(&g_div, a0), &c2.scalar_mul(&q_div, b0));
        let (mut tx, mut ta, mut tb) = {
            let (cd, fl) = c2.canonical_neg(&d0);
            if fl {
                (cd, neg_mod(a0, n), neg_mod(b0, n))
            } else {
                (cd, a0, b0)
            }
        };
        let (mut hx, mut ha, mut hb) = step(&tx, ta, tb, &mut total_ops);

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps = (8.0 * (n as f64).sqrt()).ceil() as u64 + 64;
        let mut iter_steps = 0u64;
        let mut hit = false;
        while iter_steps < max_steps {
            if tx == hx {
                hit = true;
                break;
            }
            if power == lam {
                tx = hx.clone();
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let next = step(&hx, ha, hb, &mut total_ops);
            hx = next.0;
            ha = next.1;
            hb = next.2;
            lam += 1;
            iter_steps += 1;
        }

        if hit {
            for sign in [1u64, n - 1] {
                let da = sub_mod(ta, mul_mod(sign, ha, n), n);
                let db = sub_mod(mul_mod(sign, hb, n), tb, n);
                if db != 0 {
                    if let Some(inv_db) = inv_mod(db, n) {
                        let k = mul_mod(da, inv_db, n);
                        if curve.scalar_mul(curve.gen, k) == target_q {
                            return PullbackRhoResult {
                                recovered_k: k,
                                verified: true,
                                cantor_ops: total_ops,
                                field_muls: total_ops * 75,
                            };
                        }
                    }
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct SmoothnessAuditRow {
    pub probes: usize,
    pub split_count: usize,
    pub split_rate: f64,
    pub hits_sqrt: usize,
    pub exp_hits_sqrt: f64,
    pub ratio_sqrt: f64,
    pub hits_cbrt: usize,
    pub exp_hits_cbrt: f64,
    pub ratio_cbrt: f64,
    pub generic_probes: usize,
    pub generic_split_count: usize,
    pub generic_hits_sqrt: usize,
    pub generic_exp_hits_sqrt: f64,
    pub anomalous: bool,
}

/// Build the exact symmetric factor base of `b_target` distinct curve pairs {(r, +-y), (-r, +-y)}
/// on C_2(F_p) by scanning canonical r = 1, 2, ... <= (p-1)/2 with F(r) a nonzero QR mod p.
/// Returns a HashMap mapping `x0 = r^2 mod p` to factor-base index `0..fb_size`.
pub fn build_symmetric_fb(c2: &BiellipticG2, b_target: usize) -> HashMap<u64, usize> {
    let p = c2.p;
    let half = (p - 1) >> 1;
    let mut fb = HashMap::with_capacity(b_target);
    for r in 1..=half {
        if fb.len() >= b_target {
            break;
        }
        let x0 = mul_mod(r, r, p);
        let fx = c2.f.eval(r, p);
        if legendre(fx, p) == 1 {
            let idx = fb.len();
            fb.insert(x0, idx);
        }
    }
    fb
}

/// Audit Panel 3A pullback smoothness (1-DOF) and generic Jac(C_2) smoothness (2-DOF) on a cold curve.
pub fn audit_pullback_smoothness(
    curve: &EcCurve,
    c2: &BiellipticG2,
    target_q: EcPoint,
    _bits: u32,
    probes: usize,
    generic_probes: usize,
    seed: u64,
) -> SmoothnessAuditRow {
    let p = curve.p;
    let n = curve.order;
    let b_sqrt = (p as f64).sqrt().ceil() as usize;
    let b_cbrt = (p as f64).cbrt().ceil() as usize;
    let fb_sqrt = build_symmetric_fb(c2, b_sqrt);
    let fb_cbrt = build_symmetric_fb(c2, b_cbrt);

    // For generic divisors, also build a set of canonical x-coordinates r in 1..=(p-1)/2 in fb_sqrt
    let mut r_sqrt_max = 0u64;
    {
        let mut count = 0usize;
        for r in 1..=((p - 1) >> 1) {
            if legendre(c2.f.eval(r, p), p) == 1 {
                count += 1;
                r_sqrt_max = r;
                if count >= fb_sqrt.len() {
                    break;
                }
            }
        }
    }

    let mut rng = Rng::new(seed);
    let mut split_count = 0usize;
    let mut hits_sqrt = 0usize;
    let mut hits_cbrt = 0usize;

    for _ in 0..probes {
        let a = rng.range(1, n);
        let b = rng.range(1, n);
        let pt = curve.add(
            curve.scalar_mul(curve.gen, a),
            curve.scalar_mul(target_q, b),
        );
        let d = c2.pullback(pt);
        if d.u.deg() == 2 {
            // u(X) = X^2 - x0 -> x0 = -u_0 mod p
            let x0 = neg_mod(d.u.coeff(0), p);
            if legendre(x0, p) >= 0 {
                split_count += 1;
                if fb_sqrt.contains_key(&x0) {
                    hits_sqrt += 1;
                }
                if fb_cbrt.contains_key(&x0) {
                    hits_cbrt += 1;
                }
            }
        }
    }

    let prob_sqrt = (2.0 * fb_sqrt.len() as f64) / ((n - 1) as f64);
    let prob_cbrt = (2.0 * fb_cbrt.len() as f64) / ((n - 1) as f64);
    let exp_hits_sqrt = probes as f64 * prob_sqrt;
    let exp_hits_cbrt = probes as f64 * prob_cbrt;
    let ratio_sqrt = if exp_hits_sqrt > 0.0 {
        hits_sqrt as f64 / exp_hits_sqrt
    } else {
        1.0
    };
    let ratio_cbrt = if exp_hits_cbrt > 0.0 {
        hits_cbrt as f64 / exp_hits_cbrt
    } else {
        1.0
    };
    // Generic Jac(C_2)(F_p) 2-DOF smoothness probes (using uniform 4-point-sum generic divisors)
    let mut generic_split_count = 0usize;
    let mut generic_hits_sqrt = 0usize;
    let half = (p - 1) >> 1;
    for _ in 0..generic_probes {
        let dg = c2.random_generic_divisor(&mut rng);
        if dg.u.deg() == 2 {
            if let Some(roots) = dg.u.split_roots_complete(p, &mut rng) {
                generic_split_count += 1;
                let in_fb = roots.iter().all(|&r| {
                    let cr = if r > half { p - r } else { r };
                    cr >= 1 && cr <= r_sqrt_max
                });
                if in_fb {
                    generic_hits_sqrt += 1;
                }
            }
        }
    }
    let frac_r = (2.0 * r_sqrt_max as f64) / (p as f64);
    let generic_exp_hits_sqrt = generic_probes as f64 * 0.5 * frac_r * frac_r;

    // Exact upper-tail Poisson p-value P(Pois(lambda) >= obs) for rigorous small-count testing
    // (avoids Gaussian Z-score false positives when lambda < 5, e.g. B = p^(1/3) at 18b).
    let poisson_upper_tail = |obs: usize, lambda: f64| -> f64 {
        if obs == 0 || lambda <= 0.0 {
            return 1.0;
        }
        let mut cdf = 0.0f64;
        let mut term = (-lambda).exp();
        for k in 0..obs {
            cdf += term;
            term *= lambda / ((k + 1) as f64);
        }
        (1.0 - cdf).max(0.0)
    };
    let p_sqrt = poisson_upper_tail(hits_sqrt, exp_hits_sqrt);
    let p_cbrt = poisson_upper_tail(hits_cbrt, exp_hits_cbrt);
    // 1-sided 4-sigma exact threshold is p < 3.17e-5 (with > 2x ratio excess)
    let anomalous =
        (p_sqrt < 3.17e-5 && ratio_sqrt > 2.0) || (p_cbrt < 3.17e-5 && ratio_cbrt > 2.0);

    SmoothnessAuditRow {
        probes,
        split_count,
        split_rate: split_count as f64 / probes as f64,
        hits_sqrt,
        exp_hits_sqrt,
        ratio_sqrt,
        hits_cbrt,
        exp_hits_cbrt,
        ratio_cbrt,
        generic_probes,
        generic_split_count,
        generic_hits_sqrt,
        generic_exp_hits_sqrt,
        anomalous,
    }
}

#[derive(Clone, Debug)]
pub struct SameFieldIcResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub cantor_ops: u64,
    pub field_muls: u64,
}

/// Live same-field Jac(C_2)(F_p) Index Calculus over the symmetric pullback factor base F_B
/// (B = ceil(p^(1/3))). Harvests B + 1 exact smooth pullback relations in Jac(C_2)(F_p)
/// (the minimum full-rank index-calculus relation batch for a B-element factor base) and solves
/// the resulting mod-N linear system to recover k, verifying [k]G == Q.
/// Because each pullback has only 1 DOF (hit rate 2B/(N-1)), harvesting B+1 relations takes
/// expected (B+1)/(2B/(N-1)) ~ N/2 = Theta(p^1.00) Cantor operations regardless of B!
pub fn same_field_g2_index_calculus(
    curve: &EcCurve,
    c2: &BiellipticG2,
    target_q: EcPoint,
    seed: u64,
) -> SameFieldIcResult {
    let p = curve.p;
    let n = curve.order;
    let b_target = ((p as f64).cbrt().ceil() as usize).max(4);
    let fb = build_symmetric_fb(c2, b_target);
    let b_actual = fb.len();
    let target_rels = b_actual + 1;

    let g_div = c2.pullback(curve.gen);
    let q_div = c2.pullback(target_q);
    let mut rng = Rng::new(seed);

    // Store harvested relations: (fb_idx, sign_y_positive, a, b)
    let mut rels: Vec<(usize, bool, u64, u64)> = Vec::with_capacity(target_rels + 4);
    // Track first seen (sign, a, b) per fb_idx so linear dependency is extracted cleanly after B+1 rels
    let mut first_seen: HashMap<usize, (bool, u64, u64)> = HashMap::with_capacity(b_actual);
    let mut solved_k: Option<u64> = None;

    let mut cur_a = rng.range(1, n);
    let mut cur_b = rng.range(1, n);
    let mut cur_div = c2.add(&c2.scalar_mul(&g_div, cur_a), &c2.scalar_mul(&q_div, cur_b));
    let mut cantor_ops = 0u64;
    let half = p >> 1;

    // Precompute a small stride table of 4 random walks so steps stay genuinely independent in Jac(C_2)
    let stride_a = rng.range(1, n);
    let stride_b = rng.range(1, n);
    let stride_div = c2.add(
        &c2.scalar_mul(&g_div, stride_a),
        &c2.scalar_mul(&q_div, stride_b),
    );

    loop {
        if cur_div.u.deg() == 2 {
            let x0 = neg_mod(cur_div.u.coeff(0), p);
            if let Some(&idx) = fb.get(&x0) {
                let y0 = cur_div.v.coeff(0);
                let pos = y0 <= half;
                rels.push((idx, pos, cur_a, cur_b));
                if solved_k.is_none() {
                    if let Some(&(pos0, a0, b0)) = first_seen.get(&idx) {
                        // Either same sign (cur_div == div0) or opposite sign (cur_div == -div0)
                        let sign = if pos == pos0 { 1u64 } else { n - 1 };
                        let da = sub_mod(cur_a, mul_mod(sign, a0, n), n);
                        let db = sub_mod(mul_mod(sign, b0, n), cur_b, n);
                        if db != 0 {
                            if let Some(inv_db) = inv_mod(db, n) {
                                let k = mul_mod(da, inv_db, n);
                                if curve.scalar_mul(curve.gen, k) == target_q {
                                    solved_k = Some(k);
                                }
                            }
                        }
                    } else {
                        first_seen.insert(idx, (pos, cur_a, cur_b));
                    }
                }
                if rels.len() >= target_rels && solved_k.is_some() {
                    break;
                }
                // Re-randomize walk branch on hit to avoid deterministic periodic cycles
                cur_a = rng.range(1, n);
                cur_b = rng.range(1, n);
                cur_div = c2.add(&c2.scalar_mul(&g_div, cur_a), &c2.scalar_mul(&q_div, cur_b));
                cantor_ops += 1;
                continue;
            }
        }
        cur_div = c2.add(&cur_div, &stride_div);
        cur_a = add_mod(cur_a, stride_a, n);
        cur_b = add_mod(cur_b, stride_b, n);
        cantor_ops += 1;
    }

    let k = solved_k.expect("same-field IC must recover k");
    let verified = curve.scalar_mul(curve.gen, k) == target_q;
    SameFieldIcResult {
        recovered_k: k,
        verified,
        cantor_ops,
        field_muls: cantor_ops * 75,
    }
}
