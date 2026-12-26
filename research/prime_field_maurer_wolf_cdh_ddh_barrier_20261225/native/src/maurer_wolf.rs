#![forbid(unsafe_code)]

use crate::oracle::OpaqueCdhOracle;
use crate::{
    count_curve_order, crt_pair, factorize_u64, find_generator_of_order, legendre, mod_add,
    mod_mul, mod_pow, mod_sub, EcCurve, EcPoint, SplitMix64,
};
use std::collections::HashMap;

/// Smooth auxiliary elliptic curve E_aux / F_N : Y^2 = X^3 - 3*X + b_aux
/// with exact cyclic smooth order M = prod q_i^{e_i} (q_max <= B).
#[derive(Clone, Debug)]
pub struct AuxCurve {
    pub curve: EcCurve, // over F_N with a = -3 mod N
    pub b_aux: u64,
    pub order: u64,
    pub factors: Vec<(u64, u32)>,
    pub lpf: u64,
    pub generator: EcPoint,
    pub search_trials: u64,
}

#[derive(Clone, Debug)]
pub struct SmoothCensus {
    pub bound_b: u64,
    pub sampled_curves: u64,
    pub smooth_curves: u64,
    pub smooth_fraction: f64,
    pub median_lpf: u64,
}

#[derive(Clone, Debug)]
pub struct MwSolveResult {
    pub k_rec: u64,
    pub verified: bool,
    pub cdh_queries: u64,
    pub ec_ops: u64,
    pub shift_d: u64,
    pub recovered_aux_m: u64,
    pub wall_ms: f64,
}

pub fn smoothness_bound(bits: u32, coeff: f64, min_bound: u64) -> u64 {
    let raw = (coeff * (bits as f64) * (bits as f64)).floor() as u64;
    raw.max(min_bound)
}

pub fn largest_prime_factor(factors: &[(u64, u32)]) -> u64 {
    factors.iter().map(|&(p, _)| p).max().unwrap_or(1)
}

/// Find a genuine B-smooth cyclic auxiliary elliptic curve E_aux / F_N: Y^2 = X^3 - 3X + b.
pub fn find_smooth_aux_curve(n: u64, bound_b: u64) -> AuxCurve {
    let a = n - (3 % n);
    let mut trials = 0u64;
    for b_aux in 1..n {
        // Check non-singular: 4*a^3 + 27*b^2 != 0 mod N
        let a3 = mod_mul(mod_mul(a, a, n), a, n);
        let b2 = mod_mul(b_aux, b_aux, n);
        let disc = mod_add(mod_mul(4, a3, n), mod_mul(27, b2, n), n);
        if disc == 0 {
            continue;
        }
        trials += 1;
        let curve = EcCurve::new(n, a, b_aux);
        let order = count_curve_order(&curve, 0xA0B0_C0D0_u64 ^ n ^ (b_aux << 16));
        let factors = factorize_u64(order);
        let lpf = largest_prime_factor(&factors);
        if lpf <= bound_b {
            if let Some(gen) = find_generator_of_order(&curve, order, &factors, 0x5151_u64 ^ b_aux) {
                return AuxCurve {
                    curve,
                    b_aux,
                    order,
                    factors,
                    lpf,
                    generator: gen,
                    search_trials: trials,
                };
            }
        }
    }
    panic!("No B-smooth cyclic auxiliary curve found over F_{n} for B={bound_b}");
}

/// Auxiliary-curve smoothness census over F_N across `n_samples` random curves.
pub fn run_aux_smooth_census(n: u64, bound_b: u64, n_samples: u64, rng: &mut SplitMix64) -> SmoothCensus {
    let mut smooth = 0u64;
    let mut lpfs = Vec::with_capacity(n_samples as usize);
    let mut done = 0u64;
    while done < n_samples {
        let a = rng.next_u64() % n;
        let b = rng.next_u64() % n;
        let a3 = mod_mul(mod_mul(a, a, n), a, n);
        let b2 = mod_mul(b, b, n);
        let disc = mod_add(mod_mul(4, a3, n), mod_mul(27, b2, n), n);
        if disc == 0 {
            continue;
        }
        let curve = EcCurve::new(n, a, b);
        let order = count_curve_order(&curve, rng.next_u64());
        let factors = factorize_u64(order);
        let lpf = largest_prime_factor(&factors);
        if lpf <= bound_b {
            smooth += 1;
        }
        lpfs.push(lpf);
        done += 1;
    }
    lpfs.sort_unstable();
    let median_lpf = lpfs[lpfs.len() / 2];
    SmoothCensus {
        bound_b,
        sampled_curves: n_samples,
        smooth_curves: smooth,
        smooth_fraction: (smooth as f64) / (n_samples as f64),
        median_lpf,
    }
}

/// Implicit Jacobian point on E_aux(F_N) where each coordinate is represented implicitly
/// as an EcPoint [u]G on the target prime-order curve E(F_p).
#[derive(Clone, Copy, Debug)]
struct ImpJac {
    x: EcPoint,
    y: EcPoint,
    z: EcPoint,
    inf: bool,
}

impl ImpJac {
    fn inf() -> Self {
        Self {
            x: EcPoint::Inf,
            y: EcPoint::Inf,
            z: EcPoint::Inf,
            inf: true,
        }
    }
}

/// Implicit F_N arithmetic engine powered strictly by E(F_p) group ops + OpaqueCdhOracle.
struct ImpField<'a> {
    curve: EcCurve,
    g: EcPoint,
    n: u64,
    oracle: &'a mut OpaqueCdhOracle,
    ec_ops: u64,
}

impl<'a> ImpField<'a> {
    fn zero(&self) -> EcPoint {
        EcPoint::Inf
    }

    fn one(&self) -> EcPoint {
        self.g
    }

    fn encode_u64(&mut self, c: u64) -> EcPoint {
        let cm = c % self.n;
        if cm == 0 {
            return EcPoint::Inf;
        }
        self.ec_ops += (64 - cm.leading_zeros()) as u64;
        self.curve.scalar_mul(self.g, cm)
    }

    fn add(&mut self, a: EcPoint, b: EcPoint) -> EcPoint {
        self.ec_ops += 1;
        self.curve.add(a, b)
    }

    fn sub(&mut self, a: EcPoint, b: EcPoint) -> EcPoint {
        self.ec_ops += 1;
        self.curve.add(a, self.curve.neg(b))
    }

    fn dbl(&mut self, a: EcPoint) -> EcPoint {
        self.ec_ops += 1;
        self.curve.add(a, a)
    }

    fn scale(&mut self, c: u64, a: EcPoint) -> EcPoint {
        let cm = c % self.n;
        if cm == 0 || a == EcPoint::Inf {
            return EcPoint::Inf;
        }
        if cm == 1 {
            return a;
        }
        self.ec_ops += (64 - cm.leading_zeros()) as u64;
        self.curve.scalar_mul(a, cm)
    }

    fn mul(&mut self, a: EcPoint, b: EcPoint) -> EcPoint {
        self.oracle.cdh(a, b)
    }

    fn sq(&mut self, a: EcPoint) -> EcPoint {
        self.oracle.cdh(a, a)
    }

    fn pow(&mut self, base: EcPoint, mut exp: u64) -> EcPoint {
        let mut res = self.one();
        let mut b = base;
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, b);
            }
            exp >>= 1;
            if exp > 0 {
                b = self.sq(b);
            }
        }
        res
    }

    /// Exact implicit multiplicative inverse via Fermat's Little Theorem: [u^(N-2)]G.
    fn inv(&mut self, a: EcPoint) -> EcPoint {
        debug_assert!(a != EcPoint::Inf, "implicit inverse of zero");
        self.pow(a, self.n - 2)
    }

    /// Implicit Montgomery batch inversion: 1 Fermat inversion + 3*(k-1) CDH multiplications.
    fn batch_inv(&mut self, xs: &[EcPoint]) -> Vec<EcPoint> {
        let k = xs.len();
        if k == 0 {
            return Vec::new();
        }
        let mut prefix = Vec::with_capacity(k);
        let mut acc = self.one();
        for &x in xs {
            acc = self.mul(acc, x);
            prefix.push(acc);
        }
        let mut inv_all = self.inv(acc);
        let mut out = vec![self.zero(); k];
        for i in (1..k).rev() {
            out[i] = self.mul(inv_all, prefix[i - 1]);
            inv_all = self.mul(inv_all, xs[i]);
        }
        out[0] = inv_all;
        out
    }

    /// Implicit square root over F_N (handles both N = 3 mod 4 and N = 1 mod 4 via
    /// implicit Tonelli-Shanks, verifying sq(y) == w implicitly).
    fn sqrt_qr(&mut self, w: EcPoint) -> EcPoint {
        let n = self.n;
        let y = if n % 4 == 3 {
            self.pow(w, (n + 1) / 4)
        } else {
            // Write n - 1 = q0 * 2^s with q0 odd.
            let mut q0 = n - 1;
            let mut s = 0u32;
            while q0 & 1 == 0 {
                q0 >>= 1;
                s += 1;
            }
            // Explicit non-residue z in F_N^*.
            let mut z = 2u64;
            while legendre(z, n) != -1 {
                z += 1;
            }
            let mut m = s;
            let mut c = mod_pow(z, q0, n);
            let mut t = self.pow(w, q0);
            let mut r = self.pow(w, q0.div_ceil(2));
            while t != self.one() {
                let mut i = 1u32;
                let mut t2 = self.sq(t);
                while t2 != self.one() {
                    t2 = self.sq(t2);
                    i += 1;
                    debug_assert!(i < m, "Tonelli-Shanks input was not a QR");
                }
                let b_exp = mod_pow(c, 1u64 << (m - i - 1), n);
                m = i;
                c = mod_mul(b_exp, b_exp, n);
                t = self.scale(c, t);
                r = self.scale(b_exp, r);
            }
            r
        };
        let check = self.sq(y);
        assert_eq!(check, w, "implicit square-root check failed");
        y
    }

    /// Implicit Jacobian doubling on E_aux: Y^2 = X^3 - 3X + b (8 CDH calls).
    fn jac_double(&mut self, p: ImpJac) -> ImpJac {
        if p.inf || p.y == self.zero() {
            return ImpJac::inf();
        }
        let delta = self.sq(p.z);
        let gamma = self.sq(p.y);
        let beta = self.mul(p.x, gamma);
        let x_minus_d = self.sub(p.x, delta);
        let x_plus_d = self.add(p.x, delta);
        let prod = self.mul(x_minus_d, x_plus_d);
        let prod2 = self.dbl(prod);
        let alpha = self.add(prod2, prod); // 3*(X - delta)*(X + delta)

        let alpha2 = self.sq(alpha);
        let beta2 = self.dbl(beta);
        let beta4 = self.dbl(beta2);
        let beta8 = self.dbl(beta4);
        let x3 = self.sub(alpha2, beta8);

        let yz = self.add(p.y, p.z);
        let yz2 = self.sq(yz);
        let t1 = self.sub(yz2, gamma);
        let z3 = self.sub(t1, delta);
        if z3 == self.zero() {
            return ImpJac::inf();
        }

        let diff = self.sub(beta4, x3);
        let a_diff = self.mul(alpha, diff);
        let gamma2 = self.sq(gamma);
        let g2_2 = self.dbl(gamma2);
        let g2_4 = self.dbl(g2_2);
        let g2_8 = self.dbl(g2_4);
        let y3 = self.sub(a_diff, g2_8);

        ImpJac {
            x: x3,
            y: y3,
            z: z3,
            inf: false,
        }
    }

    /// Implicit Jacobian general addition on E_aux (<= 16 CDH calls).
    fn jac_add(&mut self, p1: ImpJac, p2: ImpJac) -> ImpJac {
        if p1.inf {
            return p2;
        }
        if p2.inf {
            return p1;
        }
        let z1z1 = self.sq(p1.z);
        let z2z2 = self.sq(p2.z);
        let u1 = self.mul(p1.x, z2z2);
        let u2 = self.mul(p2.x, z1z1);
        let z2_3 = self.mul(p2.z, z2z2);
        let s1 = self.mul(p1.y, z2_3);
        let z1_3 = self.mul(p1.z, z1z1);
        let s2 = self.mul(p2.y, z1_3);

        let h = self.sub(u2, u1);
        let r = self.sub(s2, s1);
        if h == self.zero() {
            if r == self.zero() {
                return self.jac_double(p1);
            }
            return ImpJac::inf();
        }
        let h2 = self.sq(h);
        let h3 = self.mul(h, h2);
        let v = self.mul(u1, h2);

        let r2 = self.sq(r);
        let v2 = self.dbl(v);
        let r2_h3 = self.sub(r2, h3);
        let x3 = self.sub(r2_h3, v2);

        let v_x3 = self.sub(v, x3);
        let r_vx3 = self.mul(r, v_x3);
        let s1_h3 = self.mul(s1, h3);
        let y3 = self.sub(r_vx3, s1_h3);
        let z1z2 = self.mul(p1.z, p2.z);
        let z3 = self.mul(z1z2, h);
        if z3 == self.zero() {
            return ImpJac::inf();
        }
        ImpJac {
            x: x3,
            y: y3,
            z: z3,
            inf: false,
        }
    }

    /// Mixed addition: implicit Jacobian point + EXPLICIT affine point on E_aux (9 CDH calls).
    fn jac_add_explicit(&mut self, p1: ImpJac, p2: EcPoint) -> ImpJac {
        let (x2, y2) = match p2 {
            EcPoint::Inf => return p1,
            EcPoint::Affine(x, y) => (x, y),
        };
        if p1.inf {
            return ImpJac {
                x: self.encode_u64(x2),
                y: self.encode_u64(y2),
                z: self.one(),
                inf: false,
            };
        }
        let z1z1 = self.sq(p1.z);
        let z1_3 = self.mul(p1.z, z1z1);
        let u2 = self.scale(x2, z1z1);
        let s2 = self.scale(y2, z1_3);
        let h = self.sub(u2, p1.x);
        let r = self.sub(s2, p1.y);
        if h == self.zero() {
            if r == self.zero() {
                return self.jac_double(p1);
            }
            return ImpJac::inf();
        }
        let h2 = self.sq(h);
        let h3 = self.mul(h, h2);
        let v = self.mul(p1.x, h2);
        let r2 = self.sq(r);
        let v2 = self.dbl(v);
        let r2_h3 = self.sub(r2, h3);
        let x3 = self.sub(r2_h3, v2);
        let v_x3 = self.sub(v, x3);
        let r_vx3 = self.mul(r, v_x3);
        let p1y_h3 = self.mul(p1.y, h3);
        let y3 = self.sub(r_vx3, p1y_h3);
        let z3 = self.mul(p1.z, h);
        if z3 == self.zero() {
            return ImpJac::inf();
        }
        ImpJac {
            x: x3,
            y: y3,
            z: z3,
            inf: false,
        }
    }

    fn jac_scalar_mul(&mut self, p: ImpJac, mut k: u64) -> ImpJac {
        if k == 0 || p.inf {
            return ImpJac::inf();
        }
        let mut res = ImpJac::inf();
        let mut base = p;
        while k > 0 {
            if k & 1 == 1 {
                res = self.jac_add(res, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.jac_double(base);
            }
        }
        res
    }

    /// Solve implicit prime-order DLP: find c in [0, q) with target == [c] base_sub,
    /// using explicit baby steps + implicit mixed giant steps + implicit Montgomery batch inversion.
    fn solve_prime_dlog(&mut self, aux: &AuxCurve, target: ImpJac, base_sub: EcPoint, q: u64) -> u64 {
        if target.inf {
            return 0;
        }
        let s = (q as f64).sqrt().ceil() as u64;
        // Explicit baby steps: j -> ([x([j]base_sub)]G, [y([j]base_sub)]G). Zero CDH calls!
        let mut baby_map: HashMap<(EcPoint, EcPoint), u64> = HashMap::with_capacity((s as usize) + 2);
        let mut cur_b = EcPoint::Inf;
        for j in 0..s {
            if let EcPoint::Affine(bx, by) = cur_b {
                let ix = self.encode_u64(bx);
                let iy = self.encode_u64(by);
                baby_map.insert((ix, iy), j);
            }
            cur_b = aux.curve.add(cur_b, base_sub);
        }
        let neg_giant_exp = aux.curve.neg(aux.curve.scalar_mul(base_sub, s));
        let n_giants = q.div_ceil(s);
        let mut giants = Vec::with_capacity(n_giants as usize);
        let mut g_cur = target;
        for i in 0..n_giants {
            if g_cur.inf {
                return (i * s) % q;
            }
            giants.push((i, g_cur));
            if i + 1 < n_giants {
                g_cur = self.jac_add_explicit(g_cur, neg_giant_exp);
            }
        }
        let zs: Vec<EcPoint> = giants.iter().map(|(_, p)| p.z).collect();
        let inv_zs = self.batch_inv(&zs);
        for (idx, &(i, pt)) in giants.iter().enumerate() {
            let iz = inv_zs[idx];
            let iz2 = self.sq(iz);
            let iz3 = self.mul(iz, iz2);
            let ax = self.mul(pt.x, iz2);
            let ay = self.mul(pt.y, iz3);
            if let Some(&j) = baby_map.get(&(ax, ay)) {
                return (i * s + j) % q;
            }
        }
        panic!("Implicit BSGS failed for prime factor q={q}");
    }

    /// Solve prime-power DLP mod q^e given implicit T = [M / q^e] P_tilde.
    fn solve_prime_power_dlog(
        &mut self,
        aux: &AuxCurve,
        t_sub: ImpJac,
        q: u64,
        e: u32,
    ) -> (u64, u64) {
        let qe = q.pow(e);
        let p_qe = aux.curve.scalar_mul(aux.generator, aux.order / qe);
        let p_q = aux.curve.scalar_mul(aux.generator, aux.order / q);
        let mut m_acc = 0u64;
        let mut q_pow = 1u64;
        for r in 0..e {
            let shifted = if m_acc == 0 {
                t_sub
            } else {
                let neg_m_p = aux.curve.neg(aux.curve.scalar_mul(p_qe, m_acc));
                self.jac_add_explicit(t_sub, neg_m_p)
            };
            let mult = q.pow(e - 1 - r);
            let elem = if mult == 1 {
                shifted
            } else {
                self.jac_scalar_mul(shifted, mult)
            };
            let digit = self.solve_prime_dlog(aux, elem, p_q, q);
            m_acc += digit * q_pow;
            q_pow *= q;
        }
        (m_acc, qe)
    }

    /// Recursive product-tree Pohlig-Hellman across smooth factors of M = #E_aux(F_N).
    fn product_tree_ph(
        &mut self,
        aux: &AuxCurve,
        p_cur: ImpJac,
        factors: &[(u64, u32)],
    ) -> (u64, u64) {
        if factors.len() == 1 {
            let (q, e) = factors[0];
            return self.solve_prime_power_dlog(aux, p_cur, q, e);
        }
        let mid = factors.len() / 2;
        let left = &factors[..mid];
        let right = &factors[mid..];
        let left_prod: u64 = left.iter().map(|&(q, e)| q.pow(e)).product();
        let right_prod: u64 = right.iter().map(|&(q, e)| q.pow(e)).product();

        let p_left = self.jac_scalar_mul(p_cur, right_prod);
        let p_right = self.jac_scalar_mul(p_cur, left_prod);
        let (r1, m1) = self.product_tree_ph(aux, p_left, left);
        let (r2, m2) = self.product_tree_ph(aux, p_right, right);
        crt_pair(r1, m1, r2, m2)
    }
}

/// Live end-to-end Maurer-Wolf CDH => DLP solver on prime-order E(F_p).
/// Takes ONLY public curve (E, G, N), smooth auxiliary curve E_aux(F_N), cold target Q,
/// and an encapsulated OpaqueCdhOracle.
pub fn maurer_wolf_solve(
    curve: EcCurve,
    g: EcPoint,
    order: u64,
    aux: &AuxCurve,
    q_target: EcPoint,
    oracle: &mut OpaqueCdhOracle,
) -> MwSolveResult {
    let t0 = std::time::Instant::now();
    oracle.reset_queries();

    if q_target == EcPoint::Inf {
        return MwSolveResult {
            k_rec: 0,
            verified: true,
            cdh_queries: 0,
            ec_ops: 0,
            shift_d: 0,
            recovered_aux_m: 0,
            wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
        };
    }

    let mut imp = ImpField {
        curve,
        g,
        n: order,
        oracle,
        ec_ops: 0,
    };

    let b_imp = imp.encode_u64(aux.b_aux);
    let mut x_tilde = q_target;
    let mut shift_d = 0u64;
    let y_tilde;

    // Step 1: Shift k -> k + d until x_aux^3 - 3*x_aux + b_aux is a nonzero QR mod N.
    loop {
        let x2 = imp.sq(x_tilde);
        let x3 = imp.mul(x2, x_tilde);
        let x_dbl = imp.dbl(x_tilde);
        let three_x = imp.add(x_dbl, x_tilde);
        let x3_m3x = imp.sub(x3, three_x);
        let w = imp.add(x3_m3x, b_imp);
        if w != imp.zero() {
            let leg = imp.pow(w, (order - 1) / 2);
            if leg == imp.one() {
                // Step 2: Implicit square root y_tilde = sqrt(w).
                y_tilde = imp.sqrt_qr(w);
                break;
            }
        }
        shift_d += 1;
        x_tilde = imp.add(x_tilde, g);
    }

    // Step 3: Lift to implicit Jacobian point P_tilde = (x_tilde, y_tilde, [1]G) on E_aux(F_N).
    let p_tilde = ImpJac {
        x: x_tilde,
        y: y_tilde,
        z: imp.one(),
        inf: false,
    };

    // Step 4: Implicit product-tree Pohlig-Hellman across smooth factors of M = #E_aux(F_N).
    let (m_rec, m_mod) = imp.product_tree_ph(aux, p_tilde, &aux.factors);
    assert_eq!(m_mod, aux.order);

    // Step 5: Compute x([m_rec] P_aux) EXPLICITLY on E_aux(F_N), and recover k = (x - d) mod N.
    let p_explicit = aux.curve.scalar_mul(aux.generator, m_rec);
    let x_aux = match p_explicit {
        EcPoint::Affine(x, _) => x,
        EcPoint::Inf => panic!("Maurer-Wolf recovered point at infinity"),
    };
    let k_rec = mod_sub(x_aux, shift_d % order, order);
    let verified = curve.scalar_mul(g, k_rec) == q_target;
    let ec_ops = imp.ec_ops;
    let cdh_queries = imp.oracle.queries();

    MwSolveResult {
        k_rec,
        verified,
        cdh_queries,
        ec_ops,
        shift_d,
        recovered_aux_m: m_rec,
        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
    }
}
