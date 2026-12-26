//! Panel 1: Live Positive Control A — Exact Singular Cubic Reductions.
//!
//! 1A. Cuspidal cubic E_cusp: y^2 = x^3 over F_p (12b..24b) with exact additive isomorphism
//!     phi(x, y) = x / y mod p: O(1) DLP solve vs matched W=16 Pollard rho.
//! 1B. Split nodal cubic E_node: y^2 = x^2 (x + s^2) over F_p (16b..30b, large prime ell | p-1)
//!     with exact multiplicative isomorphism psi(x, y) = (y + s x)/(y - s x) mod p:
//!     live Waterloo rational-reconstruction F_p^* index calculus (L[1/2]) vs matched W=16 rho.

use std::collections::HashMap;
use std::time::Instant;

use crate::field::{
    first_primes, gen_prime_bits, is_prime, mod_add, mod_inv, mod_mul, mod_neg, mod_pow, mod_sub,
    ols_fit, solve_linear_mod_prime, OlsFit, OpCounter, Rng,
};

// ============================================================================
// Panel 1A: Cuspidal Cubic E_cusp : y^2 = x^3 over F_p
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CuspPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CuspCurve {
    pub p: u64,
}

impl CuspCurve {
    pub fn is_on_nonsingular(&self, pt: CuspPoint) -> bool {
        match pt {
            CuspPoint::Inf => true,
            CuspPoint::Affine(x, y) => {
                if x == 0 && y == 0 {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let rhs = mod_mul(mod_mul(x, x, self.p), x, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: CuspPoint) -> CuspPoint {
        match pt {
            CuspPoint::Inf => CuspPoint::Inf,
            CuspPoint::Affine(x, y) => CuspPoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    /// Exact chord-and-tangent addition on y^2 = x^3.
    pub fn add(&self, p1: CuspPoint, p2: CuspPoint, ops: &mut OpCounter) -> CuspPoint {
        ops.group_op();
        match (p1, p2) {
            (CuspPoint::Inf, q) => q,
            (p, CuspPoint::Inf) => p,
            (CuspPoint::Affine(x1, y1), CuspPoint::Affine(x2, y2)) => {
                let p = self.p;
                let lambda = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return CuspPoint::Inf;
                    }
                    // Tangent: lambda = 3 x1^2 / (2 y1)
                    let x1sq = mod_mul(x1, x1, p);
                    ops.mul();
                    let num = mod_mul(3 % p, x1sq, p);
                    ops.mul();
                    let den = mod_add(y1, y1, p);
                    ops.add();
                    ops.inv();
                    let inv = mod_inv(den, p).expect("nonsingular point has y != 0");
                    ops.mul();
                    mod_mul(num, inv, p)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    ops.add();
                    ops.add();
                    ops.inv();
                    let inv = mod_inv(den, p).expect("x1 != x2");
                    ops.mul();
                    mod_mul(num, inv, p)
                };
                let lam2 = mod_mul(lambda, lambda, p);
                ops.mul();
                let x3 = mod_sub(mod_sub(lam2, x1, p), x2, p);
                let dx = mod_sub(x1, x3, p);
                let y3 = mod_sub(mod_mul(lambda, dx, p), y1, p);
                ops.mul();
                CuspPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: CuspPoint, mut k: u64) -> CuspPoint {
        let mut acc = CuspPoint::Inf;
        let mut dummy = OpCounter::default();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt, &mut dummy);
            }
            pt = self.add(pt, pt, &mut dummy);
            k >>= 1;
        }
        acc
    }

    /// Exact additive isomorphism phi: E_cusp^{ns}(F_p) -> F_p^+, phi(x, y) = x / y mod p.
    pub fn phi(&self, pt: CuspPoint, ops: &mut OpCounter) -> u64 {
        match pt {
            CuspPoint::Inf => 0,
            CuspPoint::Affine(x, y) => {
                ops.inv();
                let inv = mod_inv(y, self.p).expect("nonsingular y != 0");
                ops.mul();
                mod_mul(x, inv, self.p)
            }
        }
    }

    /// Inverse isomorphism phi^{-1}(t) = (t^{-2}, t^{-3}) for t != 0, Inf for t == 0.
    pub fn phi_inv(&self, t: u64) -> CuspPoint {
        let t = t % self.p;
        if t == 0 {
            return CuspPoint::Inf;
        }
        let ti = mod_inv(t, self.p).expect("t != 0");
        let ti2 = mod_mul(ti, ti, self.p);
        let ti3 = mod_mul(ti2, ti, self.p);
        CuspPoint::Affine(ti2, ti3)
    }

    /// O(1) DLP solve on E_cusp(F_p): k = phi(Q) / phi(G) mod p = (x_Q * y_G) / (y_Q * x_G) mod p.
    pub fn solve_dlp_o1(&self, g: CuspPoint, q: CuspPoint) -> (u64, OpCounter, u64) {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let k = match (g, q) {
            (_, CuspPoint::Inf) => 0,
            (CuspPoint::Affine(xg, yg), CuspPoint::Affine(xq, yq)) => {
                // Single field inversion: k = (xq * yg) * (yq * xg)^{-1} mod p
                let num = mod_mul(xq, yg, self.p);
                let den = mod_mul(yq, xg, self.p);
                ops.mul();
                ops.mul();
                ops.inv();
                let inv = mod_inv(den, self.p).expect("nonzero generator");
                ops.mul();
                mod_mul(num, inv, self.p)
            }
            _ => unreachable!("generator cannot be Inf"),
        };
        let ns = t0.elapsed().as_nanos() as u64;
        (k, ops, ns)
    }

    /// Matched W=16 r-adding Pollard rho on E_cusp(F_p) (order p).
    pub fn solve_dlp_rho(
        &self,
        g: CuspPoint,
        q: CuspPoint,
        seed: u64,
    ) -> (u64, OpCounter, u64) {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let p = self.p;
        let mut rng = Rng::new(seed);
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_pt = [CuspPoint::Inf; 16];
        for i in 0..16 {
            step_a[i] = 1 + rng.gen_range(p - 1);
            step_b[i] = 1 + rng.gen_range(p - 1);
            let a_g = self.scalar_mul(g, step_a[i]);
            let b_q = self.scalar_mul(q, step_b[i]);
            let mut dummy = OpCounter::default();
            step_pt[i] = self.add(a_g, b_q, &mut dummy);
        }

        let mut attempt = 0u64;
        loop {
            attempt += 1;
            let mut a1 = 1 + rng.gen_range(p - 1);
            let mut b1 = 1 + rng.gen_range(p - 1);
            let mut dummy = OpCounter::default();
            let mut p1 = self.add(self.scalar_mul(g, a1), self.scalar_mul(q, b1), &mut dummy);
            let mut a2 = a1;
            let mut b2 = b1;
            let mut p2 = p1;

            let step = |pt: CuspPoint, a: u64, b: u64, ops: &mut OpCounter| -> (CuspPoint, u64, u64) {
                let idx = match pt {
                    CuspPoint::Inf => 0usize,
                    CuspPoint::Affine(x, _) => (x as usize) & 15,
                };
                let npt = self.add(pt, step_pt[idx], ops);
                let na = mod_add(a, step_a[idx], p);
                let nb = mod_add(b, step_b[idx], p);
                (npt, na, nb)
            };

            loop {
                (p1, a1, b1) = step(p1, a1, b1, &mut ops);
                (p2, a2, b2) = step(p2, a2, b2, &mut ops);
                (p2, a2, b2) = step(p2, a2, b2, &mut ops);
                if p1 == p2 {
                    let db = mod_sub(b1, b2, p);
                    if db != 0 {
                        let da = mod_sub(a2, a1, p);
                        ops.inv();
                        let inv = mod_inv(db, p).expect("p is prime");
                        ops.mul();
                        let k = mod_mul(da, inv, p);
                        let ns = t0.elapsed().as_nanos() as u64;
                        return (k, ops, ns);
                    }
                    break;
                }
            }
            if attempt > 32 {
                panic!("cusp rho exceeded restart budget");
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct CuspCurveRow {
    pub bits: u32,
    pub p: u64,
    pub hom_pairs: usize,
    pub hom_exact: usize,
    pub targets: usize,
    pub o1_verified: usize,
    pub rho_verified: usize,
    pub o1_mean_ops30: f64,
    pub rho_mean_ops30: f64,
    pub o1_mean_ns: f64,
    pub rho_mean_ns: f64,
    pub ops_speedup: f64,
    pub wall_speedup: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1ASummary {
    pub rows: Vec<CuspCurveRow>,
    pub total_hom_pairs: usize,
    pub total_hom_exact: usize,
    pub total_targets: usize,
    pub o1_verified: usize,
    pub rho_verified: usize,
    pub o1_ols: OlsFit,
    pub rho_ols: OlsFit,
    pub speedup_18b: f64,
    pub speedup_24b: f64,
}

pub fn run_panel1a(
    seed: u64,
    bit_lengths: &[u32],
    primes_per_bit: usize,
    hom_pairs_per_prime: usize,
    dlp_targets_per_prime: usize,
) -> Panel1ASummary {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::new();
    let mut xs = Vec::new();
    let mut ys_o1 = Vec::new();
    let mut ys_rho = Vec::new();

    for &bits in bit_lengths {
        let mut seen = Vec::new();
        for _ in 0..primes_per_bit {
            let p = loop {
                let cand = gen_prime_bits(&mut rng, bits);
                if !seen.contains(&cand) {
                    seen.push(cand);
                    break cand;
                }
            };
            let curve = CuspCurve { p };

            let mut hom_exact = 0usize;
            let mut dummy = OpCounter::default();
            for _ in 0..hom_pairs_per_prime {
                let u = 1 + rng.gen_range(p - 1);
                let v = 1 + rng.gen_range(p - 1);
                let pu = curve.phi_inv(u);
                let pv = curve.phi_inv(v);
                assert!(curve.is_on_nonsingular(pu) && curve.is_on_nonsingular(pv));
                let sum_pt = curve.add(pu, pv, &mut dummy);
                assert!(curve.is_on_nonsingular(sum_pt));
                let lhs = curve.phi(sum_pt, &mut dummy);
                let rhs = mod_add(curve.phi(pu, &mut dummy), curve.phi(pv, &mut dummy), p);
                if lhs == rhs {
                    hom_exact += 1;
                }
            }

            let g = curve.phi_inv(1 + rng.gen_range(p - 1));
            let mut o1_ver = 0usize;
            let mut rho_ver = 0usize;
            let mut o1_ops_sum = 0.0;
            let mut rho_ops_sum = 0.0;
            let mut o1_ns_sum = 0.0;
            let mut rho_ns_sum = 0.0;

            for ti in 0..dlp_targets_per_prime {
                let k_true = 1 + rng.gen_range(p - 1);
                let q = curve.scalar_mul(g, k_true);

                let (k_o1, ops_o1, ns_o1) = curve.solve_dlp_o1(g, q);
                if k_o1 == k_true && curve.scalar_mul(g, k_o1) == q {
                    o1_ver += 1;
                }
                o1_ops_sum += ops_o1.ops30() as f64;
                o1_ns_sum += ns_o1 as f64;

                let (k_rho, ops_rho, ns_rho) =
                    curve.solve_dlp_rho(g, q, seed ^ (p.wrapping_mul(31)) ^ (ti as u64 + 1));
                if k_rho == k_true && curve.scalar_mul(g, k_rho) == q {
                    rho_ver += 1;
                }
                rho_ops_sum += ops_rho.ops30() as f64;
                rho_ns_sum += ns_rho as f64;
            }

            let tf = dlp_targets_per_prime as f64;
            let o1_m = o1_ops_sum / tf;
            let rho_m = rho_ops_sum / tf;
            let o1_ns = (o1_ns_sum / tf).max(1.0);
            let rho_ns = (rho_ns_sum / tf).max(1.0);
            xs.push((p as f64).log2());
            ys_o1.push(o1_m.log2());
            ys_rho.push(rho_m.log2());

            rows.push(CuspCurveRow {
                bits,
                p,
                hom_pairs: hom_pairs_per_prime,
                hom_exact,
                targets: dlp_targets_per_prime,
                o1_verified: o1_ver,
                rho_verified: rho_ver,
                o1_mean_ops30: o1_m,
                rho_mean_ops30: rho_m,
                o1_mean_ns: o1_ns,
                rho_mean_ns: rho_ns,
                ops_speedup: rho_m / o1_m,
                wall_speedup: rho_ns / o1_ns,
            });
        }
    }

    let mean_speedup_at = |b: u32| -> f64 {
        let v: Vec<f64> = rows
            .iter()
            .filter(|r| r.bits == b)
            .map(|r| r.ops_speedup)
            .collect();
        if v.is_empty() {
            0.0
        } else {
            v.iter().sum::<f64>() / (v.len() as f64)
        }
    };

    Panel1ASummary {
        total_hom_pairs: rows.iter().map(|r| r.hom_pairs).sum(),
        total_hom_exact: rows.iter().map(|r| r.hom_exact).sum(),
        total_targets: rows.iter().map(|r| r.targets).sum(),
        o1_verified: rows.iter().map(|r| r.o1_verified).sum(),
        rho_verified: rows.iter().map(|r| r.rho_verified).sum(),
        o1_ols: ols_fit(&xs, &ys_o1),
        rho_ols: ols_fit(&xs, &ys_rho),
        speedup_18b: mean_speedup_at(18),
        speedup_24b: mean_speedup_at(24),
        rows,
    }
}

// ============================================================================
// Panel 1B: Split Nodal Cubic E_node : y^2 = x^2 (x + s^2) over F_p
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum NodePoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct NodeCurve {
    pub p: u64,
    pub s: u64,
    pub s2: u64,
    pub ell: u64,
}

impl NodeCurve {
    pub fn new(p: u64, s: u64, ell: u64) -> Self {
        let s = s % p;
        Self {
            p,
            s,
            s2: mod_mul(s, s, p),
            ell,
        }
    }

    pub fn is_on_nonsingular(&self, pt: NodePoint) -> bool {
        match pt {
            NodePoint::Inf => true,
            NodePoint::Affine(x, y) => {
                if x == 0 && y == 0 {
                    return false;
                }
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let rhs = mod_mul(x2, mod_add(x, self.s2, self.p), self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: NodePoint) -> NodePoint {
        match pt {
            NodePoint::Inf => NodePoint::Inf,
            NodePoint::Affine(x, y) => NodePoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    /// Exact chord-and-tangent addition on y^2 = x^3 + s^2 x^2.
    pub fn add(&self, p1: NodePoint, p2: NodePoint, ops: &mut OpCounter) -> NodePoint {
        ops.group_op();
        match (p1, p2) {
            (NodePoint::Inf, q) => q,
            (p, NodePoint::Inf) => p,
            (NodePoint::Affine(x1, y1), NodePoint::Affine(x2, y2)) => {
                let p = self.p;
                let lambda = if x1 == x2 {
                    if mod_add(y1, y2, p) == 0 {
                        return NodePoint::Inf;
                    }
                    // Tangent: lambda = (3 x1^2 + 2 s^2 x1) / (2 y1)
                    let x1sq = mod_mul(x1, x1, p);
                    ops.mul();
                    let t1 = mod_mul(3 % p, x1sq, p);
                    let t2 = mod_mul(mod_add(self.s2, self.s2, p), x1, p);
                    ops.mul();
                    ops.mul();
                    let num = mod_add(t1, t2, p);
                    let den = mod_add(y1, y1, p);
                    ops.inv();
                    let inv = mod_inv(den, p).expect("nonsingular point");
                    ops.mul();
                    mod_mul(num, inv, p)
                } else {
                    let num = mod_sub(y2, y1, p);
                    let den = mod_sub(x2, x1, p);
                    ops.inv();
                    let inv = mod_inv(den, p).expect("x1 != x2");
                    ops.mul();
                    mod_mul(num, inv, p)
                };
                let lam2 = mod_mul(lambda, lambda, p);
                ops.mul();
                let x3 = mod_sub(mod_sub(mod_sub(lam2, self.s2, p), x1, p), x2, p);
                let dx = mod_sub(x1, x3, p);
                let y3 = mod_sub(mod_mul(lambda, dx, p), y1, p);
                ops.mul();
                NodePoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut pt: NodePoint, mut k: u64) -> NodePoint {
        let mut acc = NodePoint::Inf;
        let mut dummy = OpCounter::default();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, pt, &mut dummy);
            }
            pt = self.add(pt, pt, &mut dummy);
            k >>= 1;
        }
        acc
    }

    /// Exact multiplicative isomorphism psi(x, y) = (y + s x) / (y - s x) mod p.
    pub fn psi(&self, pt: NodePoint, ops: &mut OpCounter) -> u64 {
        match pt {
            NodePoint::Inf => 1,
            NodePoint::Affine(x, y) => {
                let sx = mod_mul(self.s, x, self.p);
                ops.mul();
                let num = mod_add(y, sx, self.p);
                let den = mod_sub(y, sx, self.p);
                ops.inv();
                let inv = mod_inv(den, self.p).expect("nonsingular node point has y != s x");
                ops.mul();
                mod_mul(num, inv, self.p)
            }
        }
    }

    /// Inverse isomorphism psi^{-1}(t) = (4 s^2 t / (t - 1)^2, 4 s^3 t (t + 1) / (t - 1)^3).
    pub fn psi_inv(&self, t: u64) -> NodePoint {
        let p = self.p;
        let t = t % p;
        assert!(t != 0, "t must be in F_p^*");
        if t == 1 {
            return NodePoint::Inf;
        }
        let tm1 = mod_sub(t, 1, p);
        let inv = mod_inv(tm1, p).expect("t != 1");
        let inv2 = mod_mul(inv, inv, p);
        let inv3 = mod_mul(inv2, inv, p);
        let four_s2_t = mod_mul(mod_mul(4 % p, self.s2, p), t, p);
        let x = mod_mul(four_s2_t, inv2, p);
        let y = mod_mul(
            mod_mul(mod_mul(four_s2_t, self.s, p), mod_add(t, 1, p), p),
            inv3,
            p,
        );
        NodePoint::Affine(x, y)
    }

    /// Matched W=16 Pollard rho on E_node(F_p)[ell].
    pub fn solve_dlp_rho(
        &self,
        g: NodePoint,
        q: NodePoint,
        seed: u64,
    ) -> (u64, OpCounter, u64) {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let ell = self.ell;
        let mut rng = Rng::new(seed);
        let mut step_a = [0u64; 16];
        let mut step_b = [0u64; 16];
        let mut step_pt = [NodePoint::Inf; 16];
        for i in 0..16 {
            step_a[i] = 1 + rng.gen_range(ell - 1);
            step_b[i] = 1 + rng.gen_range(ell - 1);
            let mut dummy = OpCounter::default();
            step_pt[i] = self.add(
                self.scalar_mul(g, step_a[i]),
                self.scalar_mul(q, step_b[i]),
                &mut dummy,
            );
        }

        let mut attempt = 0u64;
        loop {
            attempt += 1;
            let mut a1 = 1 + rng.gen_range(ell - 1);
            let mut b1 = 1 + rng.gen_range(ell - 1);
            let mut dummy = OpCounter::default();
            let mut p1 = self.add(self.scalar_mul(g, a1), self.scalar_mul(q, b1), &mut dummy);
            let mut a2 = a1;
            let mut b2 = b1;
            let mut p2 = p1;

            let step = |pt: NodePoint, a: u64, b: u64, ops: &mut OpCounter| -> (NodePoint, u64, u64) {
                let idx = match pt {
                    NodePoint::Inf => 0usize,
                    NodePoint::Affine(x, _) => (x as usize) & 15,
                };
                let npt = self.add(pt, step_pt[idx], ops);
                let na = mod_add(a, step_a[idx], ell);
                let nb = mod_add(b, step_b[idx], ell);
                (npt, na, nb)
            };

            loop {
                (p1, a1, b1) = step(p1, a1, b1, &mut ops);
                (p2, a2, b2) = step(p2, a2, b2, &mut ops);
                (p2, a2, b2) = step(p2, a2, b2, &mut ops);
                if p1 == p2 {
                    let db = mod_sub(b1, b2, ell);
                    if db != 0 {
                        let da = mod_sub(a2, a1, ell);
                        ops.inv();
                        let inv = mod_inv(db, ell).expect("ell is prime");
                        ops.mul();
                        let k = mod_mul(da, inv, ell);
                        let ns = t0.elapsed().as_nanos() as u64;
                        return (k, ops, ns);
                    }
                    break;
                }
            }
            if attempt > 32 {
                panic!("node rho exceeded restart budget");
            }
        }
    }

    /// Live Waterloo rational-reconstruction F_p^* index calculus via psi: E_node -> F_p^*.
    /// Finds relations g^e == +- u / v mod p with |u|, |v| <= sqrt(p) B-smooth,
    /// raises to even cofactor c = (p - 1)/ell so (-1)^c == 1 and every prime p_i^c in <g>,
    /// solves the exact linear system mod ell, and descends the individual log h = psi(Q).
    pub fn solve_dlp_fpstar_ic(
        &self,
        g_pt: NodePoint,
        q_pt: NodePoint,
        seed: u64,
    ) -> (u64, OpCounter, u64, usize, usize) {
        let t0 = Instant::now();
        let mut ops = OpCounter::default();
        let p = self.p;
        let ell = self.ell;
        let cofactor = (p - 1) / ell;
        debug_assert!(cofactor.is_multiple_of(2) && !cofactor.is_multiple_of(ell));

        let g = self.psi(g_pt, &mut ops);
        let h = self.psi(q_pt, &mut ops);
        let bound = (p as f64).sqrt().floor() as u64;

        // L_p[1/2] factor base sizing: B ~ exp(0.45 * sqrt(ln p * ln ln p))
        let ln_p = (p as f64).ln();
        let b_size = (0.45 * (ln_p * ln_p.ln()).sqrt()).exp().round().clamp(10.0, 40.0) as usize;
        let fb = first_primes(b_size);

        let mut rng = Rng::new(seed);
        let mut rel_rows: Vec<Vec<u64>> = Vec::with_capacity(b_size + 12);
        let mut rel_rhs: Vec<u64> = Vec::with_capacity(b_size + 12);
        let mut col_hits = vec![0u32; b_size];
        let mut candidates = 0usize;

        let mut e_cur = 1 + rng.gen_range(ell - 1);
        let mut val_cur = mod_pow(g, e_cur, p);
        ops.muls += 30;

        let target_rels = b_size + 10;
        let mut rel_vec_buf = vec![0i32; b_size];
        while rel_rows.len() < target_rels || col_hits.contains(&0) {
            candidates += 1;
            val_cur = mod_mul(val_cur, g, p);
            ops.mul();
            e_cur = mod_add(e_cur, 1, ell);
            if e_cur == 0 {
                continue;
            }
            if let Some((u, v)) = rational_reconstruct(val_cur, p, bound, &mut ops) {
                rel_vec_buf.fill(0);
                if factor_over_fb(u, &fb, 1, &mut rel_vec_buf, &mut ops)
                    && factor_over_fb(v, &fb, -1, &mut rel_vec_buf, &mut ops)
                {
                    let mut row = vec![0u64; b_size];
                    let mut nonzero = false;
                    for (idx, &exp) in rel_vec_buf.iter().enumerate() {
                        if exp != 0 {
                            nonzero = true;
                            col_hits[idx] += 1;
                            row[idx] = if exp > 0 {
                                (exp as u64) % ell
                            } else {
                                mod_neg((-exp) as u64 % ell, ell)
                            };
                        }
                    }
                    if nonzero {
                        let rhs_val = mod_mul(cofactor % ell, e_cur, ell);
                        ops.mul();
                        rel_rows.push(row);
                        rel_rhs.push(rhs_val);
                    }
                }
            }
            if rel_rows.len() >= b_size + 24 {
                break;
            }
        }

        // Solve for d_i = log_g(p_i^cofactor) mod ell.
        // If rank is still short (rare), collect extra relations until solvable.
        let dlogs = loop {
            if let Some(sol) = solve_linear_mod_prime(&rel_rows, &rel_rhs, b_size, ell, &mut ops) {
                break sol;
            }
            for _ in 0..8 {
                loop {
                    candidates += 1;
                    val_cur = mod_mul(val_cur, g, p);
                    ops.mul();
                    e_cur = mod_add(e_cur, 1, ell);
                    if e_cur == 0 {
                        continue;
                    }
                    if let Some((u, v)) = rational_reconstruct(val_cur, p, bound, &mut ops) {
                        rel_vec_buf.fill(0);
                        if factor_over_fb(u, &fb, 1, &mut rel_vec_buf, &mut ops)
                            && factor_over_fb(v, &fb, -1, &mut rel_vec_buf, &mut ops)
                        {
                            let mut row = vec![0u64; b_size];
                            for (idx, &exp) in rel_vec_buf.iter().enumerate() {
                                if exp != 0 {
                                    row[idx] = if exp > 0 {
                                        (exp as u64) % ell
                                    } else {
                                        mod_neg((-exp) as u64 % ell, ell)
                                    };
                                }
                            }
                            let rhs_val = mod_mul(cofactor % ell, e_cur, ell);
                            ops.mul();
                            rel_rows.push(row);
                            rel_rhs.push(rhs_val);
                            break;
                        }
                    }
                }
            }
        };

        // Individual logarithm: find s such that h * g^s == +- u / v mod p with u, v B-smooth.
        ops.inv();
        let inv_cof = mod_inv(cofactor % ell, ell).expect("gcd(cofactor, ell) = 1");
        let mut s_cur = 1 + rng.gen_range(ell - 1);
        let mut cur = mod_mul(h, mod_pow(g, s_cur, p), p);
        ops.muls += 31;
        let k_rec = loop {
            candidates += 1;
            if let Some((u, v)) = rational_reconstruct(cur, p, bound, &mut ops) {
                rel_vec_buf.fill(0);
                if factor_over_fb(u, &fb, 1, &mut rel_vec_buf, &mut ops)
                    && factor_over_fb(v, &fb, -1, &mut rel_vec_buf, &mut ops)
                {
                    let mut sum_d = 0u64;
                    for (idx, &exp) in rel_vec_buf.iter().enumerate() {
                        if exp > 0 {
                            let term = mod_mul(exp as u64, dlogs[idx], ell);
                            ops.mul();
                            sum_d = mod_add(sum_d, term, ell);
                        } else if exp < 0 {
                            let term = mod_mul((-exp) as u64, dlogs[idx], ell);
                            ops.mul();
                            sum_d = mod_sub(sum_d, term, ell);
                        }
                    }
                    // cofactor * (k + s_cur) == sum_d mod ell
                    let ks = mod_mul(sum_d, inv_cof, ell);
                    ops.mul();
                    break mod_sub(ks, s_cur, ell);
                }
            }
            cur = mod_mul(cur, g, p);
            ops.mul();
            s_cur = mod_add(s_cur, 1, ell);
        };

        let ns = t0.elapsed().as_nanos() as u64;
        (k_rec, ops, ns, b_size, candidates)
    }
}

/// Half-Euclidean rational reconstruction: returns (|u|, |v|) with z == +- u/v mod p, 0 < u, v <= bound.
fn rational_reconstruct(z: u64, p: u64, bound: u64, ops: &mut OpCounter) -> Option<(u64, u64)> {
    let mut r0 = p as i64;
    let mut r1 = (z % p) as i64;
    let mut t0 = 0i64;
    let mut t1 = 1i64;
    let b = bound as i64;
    while r1 > b {
        let q = r0 / r1;
        let r2 = r0 - q * r1;
        let t2 = t0 - q * t1;
        r0 = r1;
        r1 = r2;
        t0 = t1;
        t1 = t2;
        ops.mul();
    }
    let u = r1.unsigned_abs();
    let v = t1.unsigned_abs();
    if u > 0 && v > 0 && v <= bound {
        Some((u, v))
    } else {
        None
    }
}

/// Factor n > 0 completely over small prime factor base `fb`, adding `sign * exp` into `exps`.
fn factor_over_fb(
    mut n: u64,
    fb: &[u64],
    sign: i32,
    exps: &mut [i32],
    ops: &mut OpCounter,
) -> bool {
    for (i, &pr) in fb.iter().enumerate() {
        if n == 1 {
            return true;
        }
        if pr * pr > n {
            // Remaining n is prime: check if it is in fb via binary search
            if let Ok(pos) = fb.binary_search(&n) {
                exps[pos] += sign;
                return true;
            }
            return false;
        }
        ops.add();
        while n.is_multiple_of(pr) {
            n /= pr;
            exps[i] += sign;
            ops.add();
        }
    }
    n == 1
}

/// Generate a prime p of `bits` bits with a large prime factor ell | (p - 1), ell >= p / 6.
pub fn gen_prime_with_large_subgroup(rng: &mut Rng, bits: u32, seen: &[u64]) -> (u64, u64) {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let ell = gen_prime_bits(rng, bits - 1);
        for &cof in &[2u64, 4, 6] {
            let p = cof.saturating_mul(ell).saturating_add(1);
            if p >= lo && p < hi && is_prime(p) && !seen.contains(&p) {
                return (p, ell);
            }
        }
    }
}

/// Find a generator of the unique order-ell subgroup in F_p^*.
pub fn find_subgroup_generator_fpstar(p: u64, ell: u64, rng: &mut Rng) -> u64 {
    let cof = (p - 1) / ell;
    loop {
        let a = 2 + rng.gen_range(p - 3);
        let g = mod_pow(a, cof, p);
        if g != 1 && mod_pow(g, ell, p) == 1 {
            return g;
        }
    }
}

#[derive(Clone, Debug)]
pub struct NodeCurveRow {
    pub bits: u32,
    pub p: u64,
    pub ell: u64,
    pub hom_pairs: usize,
    pub hom_exact: usize,
    pub targets: usize,
    pub ic_verified: usize,
    pub rho_verified: usize,
    pub fb_size: usize,
    pub ic_mean_ops30: f64,
    pub rho_mean_ops30: f64,
    pub ic_mean_ns: f64,
    pub rho_mean_ns: f64,
    pub ops_speedup: f64,
    pub wall_speedup: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1BSummary {
    pub rows: Vec<NodeCurveRow>,
    pub total_hom_pairs: usize,
    pub total_hom_exact: usize,
    pub total_targets: usize,
    pub ic_verified: usize,
    pub rho_verified: usize,
    pub ic_ols: OlsFit,
    pub rho_ols: OlsFit,
    pub ic_beats_rho_ops_26_30: usize,
    pub ic_beats_rho_wall_26_30: usize,
    pub total_26_30: usize,
    pub speedup_30b_ops: f64,
    pub speedup_30b_wall: f64,
}

pub fn run_panel1b(
    seed: u64,
    bit_lengths: &[u32],
    primes_per_bit: usize,
    hom_pairs_per_prime: usize,
    dlp_targets_per_prime: usize,
    node_s_param: u64,
) -> Panel1BSummary {
    let mut rng = Rng::new(seed);
    let mut rows = Vec::new();
    let mut xs = Vec::new();
    let mut ys_ic = Vec::new();
    let mut ys_rho = Vec::new();

    for &bits in bit_lengths {
        let mut seen = Vec::new();
        for _ in 0..primes_per_bit {
            let (p, ell) = gen_prime_with_large_subgroup(&mut rng, bits, &seen);
            seen.push(p);
            let curve = NodeCurve::new(p, node_s_param, ell);

            // Verify 100% exact multiplicative homomorphism psi(P + Q) == psi(P) * psi(Q) mod p
            let mut hom_exact = 0usize;
            let mut dummy = OpCounter::default();
            for _ in 0..hom_pairs_per_prime {
                let u = 2 + rng.gen_range(p - 2);
                let v = 2 + rng.gen_range(p - 2);
                let pu = curve.psi_inv(u);
                let pv = curve.psi_inv(v);
                assert!(curve.is_on_nonsingular(pu) && curve.is_on_nonsingular(pv));
                let sum_pt = curve.add(pu, pv, &mut dummy);
                assert!(curve.is_on_nonsingular(sum_pt));
                let lhs = curve.psi(sum_pt, &mut dummy);
                let rhs = mod_mul(curve.psi(pu, &mut dummy), curve.psi(pv, &mut dummy), p);
                if lhs == rhs {
                    hom_exact += 1;
                }
            }

            let g_val = find_subgroup_generator_fpstar(p, ell, &mut rng);
            let g_pt = curve.psi_inv(g_val);
            assert!(curve.is_on_nonsingular(g_pt));
            assert_eq!(curve.scalar_mul(g_pt, ell), NodePoint::Inf);

            let mut ic_ver = 0usize;
            let mut rho_ver = 0usize;
            let mut ic_ops_sum = 0.0;
            let mut rho_ops_sum = 0.0;
            let mut ic_ns_sum = 0.0;
            let mut rho_ns_sum = 0.0;
            let mut last_fb = 0usize;

            for ti in 0..dlp_targets_per_prime {
                let k_true = 1 + rng.gen_range(ell - 1);
                let q_pt = curve.scalar_mul(g_pt, k_true);

                let (k_ic, ops_ic, ns_ic, fb_sz, _cands) = curve.solve_dlp_fpstar_ic(
                    g_pt,
                    q_pt,
                    seed ^ (p.wrapping_mul(17)) ^ (ti as u64 + 1),
                );
                last_fb = fb_sz;
                if k_ic == k_true && curve.scalar_mul(g_pt, k_ic) == q_pt {
                    ic_ver += 1;
                }
                ic_ops_sum += ops_ic.ops30() as f64;
                ic_ns_sum += ns_ic as f64;

                let (k_rho, ops_rho, ns_rho) = curve.solve_dlp_rho(
                    g_pt,
                    q_pt,
                    seed ^ (p.wrapping_mul(53)) ^ (ti as u64 + 1),
                );
                if k_rho == k_true && curve.scalar_mul(g_pt, k_rho) == q_pt {
                    rho_ver += 1;
                }
                rho_ops_sum += ops_rho.ops30() as f64;
                rho_ns_sum += ns_rho as f64;
            }

            let tf = dlp_targets_per_prime as f64;
            let ic_m = ic_ops_sum / tf;
            let rho_m = rho_ops_sum / tf;
            let ic_ns = (ic_ns_sum / tf).max(1.0);
            let rho_ns = (rho_ns_sum / tf).max(1.0);

            xs.push((ell as f64).log2());
            ys_ic.push(ic_m.log2());
            ys_rho.push(rho_m.log2());

            rows.push(NodeCurveRow {
                bits,
                p,
                ell,
                hom_pairs: hom_pairs_per_prime,
                hom_exact,
                targets: dlp_targets_per_prime,
                ic_verified: ic_ver,
                rho_verified: rho_ver,
                fb_size: last_fb,
                ic_mean_ops30: ic_m,
                rho_mean_ops30: rho_m,
                ic_mean_ns: ic_ns,
                rho_mean_ns: rho_ns,
                ops_speedup: rho_m / ic_m,
                wall_speedup: rho_ns / ic_ns,
            });
        }
    }

    let hi_rows: Vec<&NodeCurveRow> = rows.iter().filter(|r| r.bits >= 26).collect();
    let ic_beats_ops = hi_rows.iter().filter(|r| r.ops_speedup > 1.0).count();
    let ic_beats_wall = hi_rows.iter().filter(|r| r.wall_speedup > 1.0).count();
    let rows_30: Vec<&NodeCurveRow> = rows.iter().filter(|r| r.bits == 30).collect();
    let speedup_30b_ops = if rows_30.is_empty() {
        0.0
    } else {
        rows_30.iter().map(|r| r.ops_speedup).sum::<f64>() / (rows_30.len() as f64)
    };
    let speedup_30b_wall = if rows_30.is_empty() {
        0.0
    } else {
        rows_30.iter().map(|r| r.wall_speedup).sum::<f64>() / (rows_30.len() as f64)
    };

    // Keep unused import warning away if needed
    let _ = HashMap::<u64, u64>::new();

    Panel1BSummary {
        total_hom_pairs: rows.iter().map(|r| r.hom_pairs).sum(),
        total_hom_exact: rows.iter().map(|r| r.hom_exact).sum(),
        total_targets: rows.iter().map(|r| r.targets).sum(),
        ic_verified: rows.iter().map(|r| r.ic_verified).sum(),
        rho_verified: rows.iter().map(|r| r.rho_verified).sum(),
        ic_ols: ols_fit(&xs, &ys_ic),
        rho_ols: ols_fit(&xs, &ys_rho),
        ic_beats_rho_ops_26_30: ic_beats_ops,
        ic_beats_rho_wall_26_30: ic_beats_wall,
        total_26_30: hi_rows.len(),
        speedup_30b_ops,
        speedup_30b_wall,
        rows,
    }
}
