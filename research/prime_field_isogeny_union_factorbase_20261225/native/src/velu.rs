#![forbid(unsafe_code)]

use crate::ec::{Curve, Point};
use crate::fp::{
    fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqr, fp_sqr_c, fp_sub, mod_inv,
    FieldCost, Poly,
};
use crate::rng::SplitMix64;
use std::collections::{BTreeSet, VecDeque};

/// Compute the odd-index division polynomial `psi_ell(x)` in `F_p[x]` for `ell in {3, 5, 7}`.
pub fn division_poly_odd(curve: &Curve, ell: u64) -> Poly {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f = Poly::new(vec![b, a, 0, 1], p); // x^3 + a x + b
    let four_f = f.scale(4);
    let sixteen_f2 = four_f.mul(&four_f);

    // Standard reduced division polynomials f_m(x) in F_p[x]:
    // psi_1 = 1
    // psi_2 = 2y  => f_2 = 1
    // psi_3 = 3x^4 + 6ax^2 + 12bx - a^2
    // psi_4 = 4y * (x^6 + 5ax^4 + 20bx^3 - 5a^2 x^2 - 4ab x - 8b^2 - a^3)
    //        = 2y * (2 * (...)) => f_4 = 2 * (x^6 + ...)
    let a2 = fp_sqr(a, p);
    let a3 = fp_mul(a2, a, p);
    let b2 = fp_sqr(b, p);
    let ab = fp_mul(a, b, p);

    let f1 = Poly::one(p);
    let f2 = Poly::one(p);
    let f3 = Poly::new(
        vec![fp_neg(a2, p), fp_mul(12, b, p), fp_mul(6, a, p), 0, 3],
        p,
    );
    if ell == 3 {
        return f3;
    }

    let c0 = fp_neg(fp_add(fp_mul(8, b2, p), a3, p), p);
    let c1 = fp_neg(fp_mul(4, ab, p), p);
    let c2 = fp_neg(fp_mul(5, a2, p), p);
    let c3 = fp_mul(20, b, p);
    let c4 = fp_mul(5, a, p);
    let f4 = Poly::new(vec![c0, c1, c2, c3, c4, 0, 1], p).scale(2);

    // psi_5 = psi_4 * psi_2^3 - psi_1 * psi_3^3
    //       = (2y f_4)(2y f_2)^3 - f_1 f_3^3 = 16 f^2 * f_4 * f_2^3 - f_3^3
    let f3_3 = f3.mul(&f3).mul(&f3);
    let f5 = sixteen_f2.mul(&f4).sub(&f3_3);
    if ell == 5 {
        return f5;
    }

    // psi_6 = psi_3 * (psi_5 * psi_2^2 - psi_1 * psi_4^2) / (2y)
    // Wait: (psi_6 / 2y) = f_3 * (f_5 * f_2^2 - f_1 * f_4^2) / 2? Let's use exact identity:
    // 2y * psi_{2m} = psi_m * (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2)
    // For m = 3: 2y * (2y f_6) = f_3 * (f_5 * (2y f_2)^2 - f_1 * (2y f_4)^2)
    // Divide both sides by (2y)^2 = 4 f:
    // f_6 = f_3 * (f_5 * f_2^2 - f_1 * f_4^2)  -- wait: check factor of 2!
    // Standard recurrence is: psi_{2m} = (psi_m / (2y)) * (psi_{m+2} psi_{m-1}^2 - psi_{m-2} psi_{m+1}^2).
    // Wait: with psi_2 = 2y, psi_4 = 2y * f_4 where f_4 = 2(x^6 + ...):
    // Let's check m=2: psi_4 = (psi_2 / (2y)) * (psi_4 psi_1^2 - psi_0 psi_3^2) = 1 * psi_4 (tautology).
    // For m=3: 2y * f_6 = (f_3 / (2y)) * (f_5 * (2y)^2 - 1 * (2y f_4)^2) = 2y * f_3 * (f_5 - f_4^2) -> wait: f_4 has factor 2!
    // Wait: for m = 3, psi_4 = 4y(x^6+...) = 2y * f_4 where f_4 = 2(x^6+...),
    // so psi_2^2 = 4y^2, psi_4^2 = 4y^2 * f_4^2!
    // Then psi_6 = (psi_3 / (2y)) * (psi_5 * 4y^2 - psi_1 * 4y^2 * f_4^2) = 2y * f_3 * (f_5 - f_4^2)?
    // NO! Wait: leading term of psi_m is m * x^{(m^2-1)/2} for odd m, and (m/2)*(2y)*x^{(m^2-4)/2} for even m!
    // Check leading coeff of f_4: 2 * x^6, so psi_4 = 2y * (2 x^6) = 4y x^6. Correct (4/2 * 2y = 4y)!
    // Check leading coeff of f_5: 16 * x^6 * (2 x^6) - (3 x^4)^3 = 32 x^{12} - 27 x^{12} = 5 x^{12}! Correct!
    // Check leading coeff of f_6 = f_3 * (f_5 - f_4^2)?:
    // (3 x^4) * (5 x^{12} - 4 x^{12}) = 3 x^{16}! So psi_6 = 2y * (3 x^{16}) = 6y x^{16}!
    // Wait: (6/2) * 2y * x^{(36-4)/2} = 6y x^{16}!! EXACT MATCH!
    // Now check psi_7 = psi_5 * psi_3^3 - psi_2 * psi_4^3:
    // psi_5 * psi_3^3 = f_5 * f_3^3 (leading coeff 5 * 27 = 135 x^{24})
    // psi_2 * psi_4^3 = (2y) * (2y f_4)^3 = 16 f^2 * f_4^3 (leading coeff 16 * 8 = 128 x^{24})
    // 135 - 128 = 7 x^{24}!! EXACT MATCH!!
    let f4_3 = f4.mul(&f4).mul(&f4);
    let f7 = f5.mul(&f3_3).sub(&sixteen_f2.mul(&f4_3));
    if ell == 7 {
        return f7;
    }
    let _ = (f1, f2);
    panic!("unsupported odd isogeny degree ell={ell}");
}

/// Explicit F_p-rational normalized Kohel-Velu isogeny step `psi: domain -> codomain`,
/// with optional scaling `scale_u` so that dual composition lands identically on `codomain`:
/// `(x, y) -> (N(x) / h(x)^2 / scale_u^2, y * dy_num(x) / h(x)^3 / scale_u^3)`.
#[derive(Clone, Debug)]
pub struct VeluStep {
    pub ell: u64,
    pub domain: Curve,
    pub codomain: Curve,
    pub h: Poly,      // monic kernel polynomial of degree d = (ell-1)/2
    pub h2: Poly,     // h(x)^2
    pub num_x: Poly,  // N(x) of degree ell (already scaled if scale_u != 1)
    pub num_dy: Poly, // N'(x) h(x) - 2 N(x) h'(x) (already scaled if scale_u != 1)
    pub a_raw: u64,   // raw Kohel A' before scale_u
    pub b_raw: u64,   // raw Kohel B' before scale_u
}

impl VeluStep {
    /// Build a Kohel-Velu isogeny from monic candidate kernel polynomial `h(x)` of degree `(ell-1)/2`
    /// and verify the EXACT polynomial morphism identity in `F_p[x]`.
    pub fn try_from_kernel(domain: &Curve, ell: u64, h_in: &Poly) -> Option<Self> {
        let p = domain.p;
        let d = ((ell - 1) / 2) as usize;
        let h = h_in.make_monic();
        if h.deg() != d as isize {
            return None;
        }
        // Elementary symmetric sums of roots of h(x) = x^d - s1 x^{d-1} + s2 x^{d-2} - s3 x^{d-3} + ...
        let s1 = fp_neg(h.coeff(d - 1), p);
        let s2 = if d >= 2 { h.coeff(d - 2) } else { 0 };
        let s3 = if d >= 3 { fp_neg(h.coeff(d - 3), p) } else { 0 };

        // Power sums p1, p2, p3
        let p1 = s1;
        let p2 = fp_sub(fp_sqr(s1, p), fp_mul(2, s2, p), p);
        let p3 = fp_add(
            fp_sub(fp_mul(fp_sqr(s1, p), s1, p), fp_mul(3, fp_mul(s1, s2, p), p), p),
            fp_mul(3, s3, p),
            p,
        );

        let d_u64 = d as u64;
        let v = fp_add(fp_mul(6, p2, p), fp_mul(2 * d_u64, domain.a, p), p);
        let w = fp_add(
            fp_add(fp_mul(10, p3, p), fp_mul(6, fp_mul(domain.a, p1, p), p), p),
            fp_mul(4 * d_u64, domain.b, p),
            p,
        );
        let a_prime = fp_sub(domain.a, fp_mul(5, v, p), p);
        let b_prime = fp_sub(domain.b, fp_mul(7, w, p), p);
        let codomain = Curve::from_ab_known_order(p, a_prime, b_prime, domain.n)?;

        let h_d = h.deriv();
        let h_dd = h_d.deriv();
        let h2 = h.mul(&h);
        let f = Poly::new(vec![domain.b, domain.a, 0, 1], p);
        let f_d = Poly::new(vec![domain.a, 0, 3], p);

        // N(x) = (ell*x - 2*s1)*h^2 - 2*f'(x)*h'*h + 4*f(x)*((h')^2 - h''*h)
        let lin = Poly::new(vec![fp_neg(fp_mul(2, s1, p), p), ell % p], p);
        let term1 = lin.mul(&h2);
        let term2 = f_d.scale(2).mul(&h_d).mul(&h);
        let h_bracket = h_d.mul(&h_d).sub(&h_dd.mul(&h));
        let term3 = f.scale(4).mul(&h_bracket);
        let num_x = term1.sub(&term2).add(&term3);

        // num_dy(x) = N'(x)*h(x) - 2*N(x)*h'(x)
        let num_dy = num_x.deriv().mul(&h).sub(&num_x.mul(&h_d).scale(2));

        // Exact algebraic morphism check in F_p[x]:
        // f(x) * num_dy(x)^2 == N(x)^3 + A' * N(x) * h(x)^4 + B' * h(x)^6
        let lhs = f.mul(&num_dy).mul(&num_dy);
        let h4 = h2.mul(&h2);
        let h6 = h4.mul(&h2);
        let rhs = num_x
            .mul(&num_x)
            .mul(&num_x)
            .add(&num_x.mul(&h4).scale(a_prime))
            .add(&h6.scale(b_prime));
        if lhs != rhs {
            return None;
        }

        Some(Self {
            ell,
            domain: *domain,
            codomain,
            h,
            h2,
            num_x,
            num_dy,
            a_raw: a_prime,
            b_raw: b_prime,
        })
    }

    /// Rescale codomain isomorphism `(x, y) -> (x / u^2, y / u^3)` so codomain becomes `target`.
    pub fn with_iso_scale(&self, u: u64, target: Curve) -> Self {
        let p = self.domain.p;
        let inv_u = fp_inv(u, p);
        let inv_u2 = fp_sqr(inv_u, p);
        let inv_u3 = fp_mul(inv_u2, inv_u, p);
        Self {
            ell: self.ell,
            domain: self.domain,
            codomain: target,
            h: self.h.clone(),
            h2: self.h2.clone(),
            num_x: self.num_x.scale(inv_u2),
            num_dy: self.num_dy.scale(inv_u3),
            a_raw: self.a_raw,
            b_raw: self.b_raw,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        if pt.inf {
            return Point::INF;
        }
        let p = self.domain.p;
        let hx = self.h.eval(pt.x);
        if hx == 0 {
            return Point::INF;
        }
        let inv_h = fp_inv(hx, p);
        let inv_h2 = fp_sqr(inv_h, p);
        let inv_h3 = fp_mul(inv_h2, inv_h, p);
        let nx = self.num_x.eval(pt.x);
        let dy = self.num_dy.eval(pt.x);
        let x_out = fp_mul(nx, inv_h2, p);
        let y_out = fp_mul(fp_mul(pt.y, dy, p), inv_h3, p);
        Point::affine(x_out, y_out)
    }

    /// Evaluate only the `x`-coordinate of `psi(x)`, charging exact `F_p` ops (unbatched).
    pub fn eval_x_charged(&self, x: u64, cost: &mut FieldCost) -> Option<u64> {
        let p = self.domain.p;
        let hx = self.h.eval_charged(x, cost);
        if hx == 0 {
            return None;
        }
        let h2x = fp_sqr_c(hx, p, cost);
        let inv_h2 = fp_inv_c(h2x, p, cost);
        let nx = self.num_x.eval_charged(x, cost);
        Some(fp_mul_c(nx, inv_h2, p, cost))
    }

    /// Evaluate numerator `N(x)` and denominator `h(x)^2` without inverting (for Montgomery batching).
    pub fn eval_x_num_den_charged(&self, x: u64, cost: &mut FieldCost) -> (u64, u64) {
        let p = self.domain.p;
        let hx = self.h.eval_charged(x, cost);
        let h2x = fp_sqr_c(hx, p, cost);
        let nx = self.num_x.eval_charged(x, cost);
        (nx, h2x)
    }
}

/// Find all valid F_p-rational Kohel-Velu isogenies of odd prime degree `ell in {3, 5, 7}` from `curve`.
pub fn find_velu_isogenies(curve: &Curve, ell: u64, rng: &mut SplitMix64) -> Vec<VeluStep> {
    let psi = division_poly_odd(curve, ell);
    let sqf = psi.squarefree_part();
    let d = ((ell - 1) / 2) as usize;
    let ddf = sqf.ddf_up_to(d);

    let mut deg1 = Vec::new();
    let mut deg_d = Vec::new();
    for (fac, fd) in ddf {
        if fd == 1 {
            deg1.extend(fac.edf(1, rng));
        } else if fd == d {
            deg_d.extend(fac.edf(d, rng));
        }
    }

    let mut candidates = Vec::new();
    if d == 1 {
        candidates.extend(deg1);
    } else if d == 2 {
        candidates.extend(deg_d);
        for i in 0..deg1.len() {
            for j in (i + 1)..deg1.len() {
                candidates.push(deg1[i].mul(&deg1[j]));
            }
        }
    } else if d == 3 {
        candidates.extend(deg_d);
        for i in 0..deg1.len() {
            for j in (i + 1)..deg1.len() {
                for k in (j + 1)..deg1.len() {
                    candidates.push(deg1[i].mul(&deg1[j]).mul(&deg1[k]));
                }
            }
        }
    }

    let mut out = Vec::new();
    for h in candidates {
        if let Some(step) = VeluStep::try_from_kernel(curve, ell, &h) {
            out.push(step);
        }
    }
    // Sort deterministically by codomain (j, a, b)
    out.sort_by_key(|s| (s.codomain.j, s.codomain.a, s.codomain.b));
    out
}

/// Find the exact dual isogeny `hat_psi : step.codomain -> step.domain` satisfying
/// `hat_psi(psi(P)) == [ell]P` on `step.domain`.
pub fn find_dual_isogeny(step: &VeluStep, test_pt: Point, rng: &mut SplitMix64) -> VeluStep {
    let p = step.domain.p;
    let ell = step.ell;
    let ell_mod = ell % p;
    let ell2 = fp_sqr(ell_mod, p);
    let ell4 = fp_sqr(ell2, p);
    let ell6 = fp_mul(ell4, ell2, p);
    let expected_a = fp_mul(ell4, step.domain.a, p);
    let expected_b = fp_mul(ell6, step.domain.b, p);
    let expected_pt = step.domain.scalar_mul(ell, test_pt);
    let img_pt = step.eval(test_pt);

    let cands = find_velu_isogenies(&step.codomain, ell, rng);
    for cand in cands {
        if cand.a_raw == expected_a && cand.b_raw == expected_b {
            let plus = cand.with_iso_scale(ell_mod, step.domain);
            if plus.eval(img_pt) == expected_pt {
                return plus;
            }
            let minus = cand.with_iso_scale(fp_neg(ell_mod, p), step.domain);
            if minus.eval(img_pt) == expected_pt {
                return minus;
            }
        }
    }
    panic!(
        "dual isogeny not found for ell={} on curve p={}",
        step.ell, p
    );
}

/// Composed chain of explicit F_p-rational Velu steps `psi_i: E_0 -> E_i` and its exact dual `hat_psi_i`.
#[derive(Clone, Debug)]
pub struct VeluChain {
    pub steps: Vec<VeluStep>,
    pub dual_steps: Vec<VeluStep>,
    pub domain: Curve,
    pub codomain: Curve,
    pub degree: u64,
    pub deg_inv_mod_n: u64,
}

impl VeluChain {
    pub fn identity(curve: Curve) -> Self {
        Self {
            steps: Vec::new(),
            dual_steps: Vec::new(),
            domain: curve,
            codomain: curve,
            degree: 1,
            deg_inv_mod_n: 1,
        }
    }

    pub fn from_steps(domain: Curve, steps: Vec<VeluStep>, dual_steps: Vec<VeluStep>) -> Self {
        let codomain = steps.last().map(|s| s.codomain).unwrap_or(domain);
        let degree: u64 = steps.iter().map(|s| s.ell).product();
        let deg_inv_mod_n = mod_inv(degree % domain.n, domain.n)
            .expect("degree must be coprime to prime order N");
        Self {
            steps,
            dual_steps,
            domain,
            codomain,
            degree,
            deg_inv_mod_n,
        }
    }

    pub fn eval(&self, mut pt: Point) -> Point {
        for s in &self.steps {
            pt = s.eval(pt);
        }
        pt
    }

    pub fn eval_dual(&self, mut pt: Point) -> Point {
        for s in &self.dual_steps {
            pt = s.eval(pt);
        }
        pt
    }

    /// Exact inverse `psi^{-1}(Q) = [deg^{-1} mod N] hat_psi(Q)`.
    pub fn eval_inverse(&self, q: Point) -> Point {
        if self.steps.is_empty() {
            return q;
        }
        let d_pt = self.eval_dual(q);
        self.domain.scalar_mul(self.deg_inv_mod_n, d_pt)
    }

    /// Charged unbatched x-only evaluation of the chain on `x in F_p`.
    pub fn eval_x_charged(&self, mut x: u64, cost: &mut FieldCost) -> Option<u64> {
        for s in &self.steps {
            x = s.eval_x_charged(x, cost)?;
        }
        Some(x)
    }
}

/// Evaluate `x`-coordinates of a set of non-identity chains using Montgomery batch inversion
/// across depth levels (charging exact `fmul` and `finv`).
pub fn eval_chains_x_batched_charged(
    chains: &[&VeluChain],
    x0: u64,
    p: u64,
    cost: &mut FieldCost,
) -> Vec<Option<u64>> {
    let m = chains.len();
    if m == 0 {
        return Vec::new();
    }
    let max_depth = chains.iter().map(|c| c.steps.len()).max().unwrap_or(0);
    let mut cur: Vec<Option<u64>> = vec![Some(x0); m];

    for depth in 0..max_depth {
        let mut active_idx = Vec::with_capacity(m);
        let mut nums = Vec::with_capacity(m);
        let mut dens = Vec::with_capacity(m);

        for (idx, ch) in chains.iter().enumerate() {
            if depth < ch.steps.len() {
                if let Some(x) = cur[idx] {
                    let (num, den) = ch.steps[depth].eval_x_num_den_charged(x, cost);
                    if den == 0 {
                        cur[idx] = None;
                    } else {
                        active_idx.push(idx);
                        nums.push(num);
                        dens.push(den);
                    }
                }
            }
        }

        let k = active_idx.len();
        if k == 0 {
            continue;
        }
        if k == 1 {
            let inv = fp_inv_c(dens[0], p, cost);
            cur[active_idx[0]] = Some(fp_mul_c(nums[0], inv, p, cost));
        } else {
            let mut prefix = vec![0u64; k];
            prefix[0] = dens[0];
            for i in 1..k {
                prefix[i] = fp_mul_c(prefix[i - 1], dens[i], p, cost);
            }
            let mut inv_prod = fp_inv_c(prefix[k - 1], p, cost);
            for i in (1..k).rev() {
                let inv_i = fp_mul_c(inv_prod, prefix[i - 1], p, cost);
                inv_prod = fp_mul_c(inv_prod, dens[i], p, cost);
                cur[active_idx[i]] = Some(fp_mul_c(nums[i], inv_i, p, cost));
            }
            cur[active_idx[0]] = Some(fp_mul_c(nums[0], inv_prod, p, cost));
        }
    }
    cur
}

/// Build `k_max` distinct isogenous neighbor chains `E_0, E_1, ..., E_{k_max-1}`
/// with distinct `j`-invariants via BFS over `{3, 5, 7}`-isogenies.
pub fn build_isogeny_neighborhood(
    e0: Curve,
    g0: Point,
    k_max: usize,
    allowed_primes: &[u64],
    rng: &mut SplitMix64,
) -> Option<Vec<VeluChain>> {
    let mut result = vec![VeluChain::identity(e0)];
    let mut seen_j = BTreeSet::new();
    seen_j.insert(e0.j);

    let mut queue: VecDeque<(Curve, Point, Vec<VeluStep>, Vec<VeluStep>)> = VecDeque::new();
    queue.push_back((e0, g0, Vec::new(), Vec::new()));

    while result.len() < k_max {
        let Some((cur_curve, cur_pt, steps, dual_steps)) = queue.pop_front() else {
            break;
        };
        if steps.len() >= 3 {
            continue;
        }
        for &ell in allowed_primes {
            let next_steps = find_velu_isogenies(&cur_curve, ell, rng);
            for st in next_steps {
                if seen_j.contains(&st.codomain.j) {
                    continue;
                }
                let dual = find_dual_isogeny(&st, cur_pt, rng);
                let next_pt = st.eval(cur_pt);
                let mut new_steps = steps.clone();
                new_steps.push(st);
                let mut new_duals = Vec::with_capacity(dual_steps.len() + 1);
                new_duals.push(dual);
                new_duals.extend(dual_steps.iter().cloned());

                seen_j.insert(new_steps.last().unwrap().codomain.j);
                let next_curve = new_steps.last().unwrap().codomain;
                let chain = VeluChain::from_steps(e0, new_steps.clone(), new_duals.clone());
                result.push(chain);
                if result.len() >= k_max {
                    return Some(result);
                }
                queue.push_back((next_curve, next_pt, new_steps, new_duals));
            }
        }
    }
    if result.len() >= k_max {
        Some(result)
    } else {
        None
    }
}
