//! Exact univariate polynomial arithmetic over F_p[X], elliptic division polynomials,
//! Frobenius-eigenspace kernel extraction, Kohel-Velu l-isogenies (l in {3,5,7,11}),
//! dual isogeny composition, and non-backtracking Ell_O(F_p) loop BFS.

use std::collections::{HashMap, VecDeque};

use crate::ec::{
    kronecker_disc, mod_add, mod_inv, mod_mul, mod_sqrt, mod_sub, Curve, Point,
};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub coeffs: Vec<u64>,
    pub p: u64,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self {
            coeffs: Vec::new(),
            p,
        }
    }

    pub fn constant(c: u64, p: u64) -> Self {
        let cm = c % p;
        if cm == 0 {
            Self::zero(p)
        } else {
            Self {
                coeffs: vec![cm],
                p,
            }
        }
    }

    pub fn from_coeffs(mut coeffs: Vec<u64>, p: u64) -> Self {
        for c in &mut coeffs {
            *c %= p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs, p }
    }

    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    pub fn deg(&self) -> usize {
        if self.coeffs.is_empty() {
            0
        } else {
            self.coeffs.len() - 1
        }
    }

    pub fn lead(&self) -> u64 {
        *self.coeffs.last().unwrap_or(&0)
    }

    pub fn monic(&self) -> Self {
        if self.is_zero() {
            return self.clone();
        }
        let inv = mod_inv(self.lead(), self.p).expect("nonzero lead");
        let coeffs = self
            .coeffs
            .iter()
            .map(|&c| mod_mul(c, inv, self.p))
            .collect();
        Self { coeffs, p: self.p }
    }

    pub fn sub(&self, other: &Self) -> Self {
        let p = self.p;
        let n = self.coeffs.len().max(other.coeffs.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = *self.coeffs.get(i).unwrap_or(&0);
            let b = *other.coeffs.get(i).unwrap_or(&0);
            *slot = mod_sub(a, b, p);
        }
        Self::from_coeffs(out, p)
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 || self.is_zero() {
            return Self::zero(self.p);
        }
        let coeffs = self
            .coeffs
            .iter()
            .map(|&c| mod_mul(c, s, self.p))
            .collect();
        Self::from_coeffs(coeffs, self.p)
    }

    pub fn mul(&self, other: &Self) -> Self {
        let p = self.p;
        if self.is_zero() || other.is_zero() {
            return Self::zero(p);
        }
        let mut out = vec![0u64; self.coeffs.len() + other.coeffs.len() - 1];
        for (i, &a) in self.coeffs.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in other.coeffs.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                out[i + j] = mod_add(out[i + j], mod_mul(a, b, p), p);
            }
        }
        Self::from_coeffs(out, p)
    }

    pub fn div_rem(&self, divisor: &Self) -> (Self, Self) {
        let p = self.p;
        assert!(!divisor.is_zero(), "poly division by zero");
        if self.is_zero() || self.deg() < divisor.deg() {
            return (Self::zero(p), self.clone());
        }
        let mut rem = self.coeffs.clone();
        let d_deg = divisor.deg();
        let inv_lead = mod_inv(divisor.lead(), p).expect("nonzero lead");
        let mut quot = vec![0u64; self.deg() - d_deg + 1];
        for i in (d_deg..rem.len()).rev() {
            let c = rem[i];
            if c == 0 {
                continue;
            }
            let q = mod_mul(c, inv_lead, p);
            let shift = i - d_deg;
            quot[shift] = q;
            for (j, &dc) in divisor.coeffs.iter().enumerate() {
                let sub = mod_mul(q, dc, p);
                rem[shift + j] = mod_sub(rem[shift + j], sub, p);
            }
        }
        (Self::from_coeffs(quot, p), Self::from_coeffs(rem, p))
    }

    pub fn rem(&self, divisor: &Self) -> Self {
        self.div_rem(divisor).1
    }

    pub fn gcd(&self, other: &Self) -> Self {
        let mut a = self.clone();
        let mut b = other.clone();
        while !b.is_zero() {
            let r = a.rem(&b);
            a = b;
            b = r;
        }
        a.monic()
    }

    pub fn pow_mod(&self, mut exp: u64, modulus: &Self) -> Self {
        let p = self.p;
        let mut acc = Self::constant(1, p);
        let mut base = self.rem(modulus);
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = acc.mul(&base).rem(modulus);
            }
            exp >>= 1;
            if exp > 0 {
                base = base.mul(&base).rem(modulus);
            }
        }
        acc
    }

    pub fn eval(&self, x: u64) -> u64 {
        let p = self.p;
        let mut acc = 0u64;
        for &c in self.coeffs.iter().rev() {
            acc = mod_add(mod_mul(acc, x, p), c, p);
        }
        acc
    }

    pub fn deriv(&self) -> Self {
        let p = self.p;
        if self.coeffs.len() <= 1 {
            return Self::zero(p);
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &c) in self.coeffs.iter().enumerate().skip(1) {
            out.push(mod_mul(c, (i as u64) % p, p));
        }
        Self::from_coeffs(out, p)
    }
}

/// Precompute pure-x division polynomials `psi_tilde[0..=max_n]` for short Weierstrass
/// `y^2 = x^3 + A x + B`, where `psi_n = psi_tilde[n]` (n odd) and `psi_n = 2y * psi_tilde[n]` (n even).
pub fn division_polys(curve: &Curve, max_n: usize) -> Vec<Poly> {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let f = Poly::from_coeffs(vec![b, a, 0, 1], p);
    let f2_16 = f.mul(&f).scale(16);

    let mut psi = vec![Poly::zero(p); max_n.max(5) + 1];
    psi[0] = Poly::zero(p);
    psi[1] = Poly::constant(1, p);
    psi[2] = Poly::constant(1, p);

    // psi_3 = 3 x^4 + 6 A x^2 + 12 B x - A^2
    let a2 = mod_mul(a, a, p);
    psi[3] = Poly::from_coeffs(
        vec![
            mod_sub(0, a2, p),
            mod_mul(12, b, p),
            mod_mul(6, a, p),
            0,
            3 % p,
        ],
        p,
    );

    // psi_4_tilde = 2 * (x^6 + 5 A x^4 + 20 B x^3 - 5 A^2 x^2 - 4 A B x - 8 B^2 - A^3)
    let a3 = mod_mul(a2, a, p);
    let b2 = mod_mul(b, b, p);
    let ab = mod_mul(a, b, p);
    let c0 = mod_sub(0, mod_add(mod_mul(8, b2, p), a3, p), p);
    let c1 = mod_sub(0, mod_mul(4, ab, p), p);
    let c2 = mod_sub(0, mod_mul(5, a2, p), p);
    let c3 = mod_mul(20, b, p);
    let c4 = mod_mul(5, a, p);
    psi[4] = Poly::from_coeffs(vec![c0, c1, c2, c3, c4, 0, 1], p).scale(2);

    for n in 5..=max_n {
        if n % 2 == 1 {
            let m = n / 2;
            let t1 = psi[m + 2].mul(&psi[m]).mul(&psi[m]).mul(&psi[m]);
            let t2 = psi[m - 1]
                .mul(&psi[m + 1])
                .mul(&psi[m + 1])
                .mul(&psi[m + 1]);
            if m % 2 == 1 {
                psi[n] = t1.sub(&f2_16.mul(&t2));
            } else {
                psi[n] = f2_16.mul(&t1).sub(&t2);
            }
        } else {
            let m = n / 2;
            let w1 = psi[m + 2].mul(&psi[m - 1]).mul(&psi[m - 1]);
            let w2 = psi[m - 2].mul(&psi[m + 1]).mul(&psi[m + 1]);
            psi[n] = psi[m].mul(&w1.sub(&w2));
        }
    }
    psi
}

/// Rational multiplication-by-`m` numerator/denominator polynomials for `m >= 1`:
/// `x([m]P) = nx / dx`, `y([m]P) = y * (ny / dy)`.
pub fn mult_by_m_polys(curve: &Curve, m: usize, psi: &[Poly]) -> (Poly, Poly, Poly, Poly) {
    let p = curve.p;
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);
    if m == 1 {
        let one = Poly::constant(1, p);
        return (x_poly, one.clone(), one.clone(), one);
    }
    let pm = &psi[m];
    let pm2 = pm.mul(pm);
    let pm3 = pm2.mul(pm);
    let w = psi[m + 2]
        .mul(&psi[m - 1])
        .mul(&psi[m - 1])
        .sub(&psi[m - 2].mul(&psi[m + 1]).mul(&psi[m + 1]));
    if m % 2 == 1 {
        let dx = pm2.clone();
        let nx = x_poly
            .mul(&pm2)
            .sub(&f.scale(4).mul(&psi[m + 1]).mul(&psi[m - 1]));
        let ny = w;
        let dy = pm3;
        (nx, dx, ny, dy)
    } else {
        let f4 = f.scale(4);
        let dx = f4.mul(&pm2);
        let nx = x_poly.mul(&dx).sub(&psi[m + 1].mul(&psi[m - 1]));
        let ny = w;
        let dy = f.mul(&f).scale(16).mul(&pm3);
        (nx, dx, ny, dy)
    }
}

/// Find the two distinct Frobenius eigenvalues `(lam1, lam2)` of `X^2 - t X + p = 0 (mod l)`
/// with canonical ordering `lam1 < lam2`, when `(t^2 - 4p | l) == +1`.
pub fn split_frobenius_eigenvalues(p: u64, trace_t: i64, l: u64) -> Option<(u64, u64)> {
    let disc = (trace_t as i128) * (trace_t as i128) - 4 * (p as i128);
    if kronecker_disc(disc as i64, l) != 1 {
        return None;
    }
    let disc_mod = disc.rem_euclid(l as i128) as u64;
    let sq = mod_sqrt(disc_mod, l)?;
    let t_mod = trace_t.rem_euclid(l as i64) as u64;
    let inv2 = mod_inv(2, l)?;
    let r1 = mod_mul(mod_add(t_mod, sq, l), inv2, l);
    let r2 = mod_mul(mod_sub(t_mod, sq, l), inv2, l);
    if r1 == r2 || r1 == 0 || r2 == 0 {
        return None;
    }
    if r1 < r2 {
        Some((r1, r2))
    } else {
        Some((r2, r1))
    }
}

/// Extract the exact monic F_p-rational kernel polynomial `h_K(X)` of degree `(l - 1) / 2`
/// for the Frobenius eigenspace `K_lam = {P in E[l] : pi(P) = [lam] P}`.
pub fn frobenius_kernel_poly(curve: &Curve, l: u64, lam: u64) -> Option<Poly> {
    let p = curve.p;
    let deg_expected = ((l - 1) / 2) as usize;
    let lu = l as usize;
    let psi = division_polys(curve, lu.max(7));
    let psi_l = psi[lu].monic();
    let x_poly = Poly::from_coeffs(vec![0, 1], p);
    let f = Poly::from_coeffs(vec![curve.b, curve.a, 0, 1], p);

    let (m, neg_sign) = if lam <= (l - 1) / 2 {
        (lam as usize, false)
    } else {
        ((l - lam) as usize, true)
    };
    let (nx, dx, ny, dy) = mult_by_m_polys(curve, m, &psi);

    // g1 = gcd(psi_l, X^p * dx - nx mod psi_l)
    let xp = x_poly.pow_mod(p, &psi_l);
    let eq_x = xp.mul(&dx).rem(&psi_l).sub(&nx.rem(&psi_l));
    let g1 = psi_l.gcd(&eq_x);
    if g1.deg() < deg_expected {
        return None;
    }

    // g2 = gcd(g1, f^{(p-1)/2} * dy - sign * ny mod g1)
    let fp_half = f.pow_mod((p - 1) / 2, &g1);
    let signed_ny = if neg_sign {
        Poly::zero(p).sub(&ny)
    } else {
        ny
    };
    let eq_y = fp_half.mul(&dy).rem(&g1).sub(&signed_ny.rem(&g1));
    let h = g1.gcd(&eq_y).monic();
    if h.deg() == deg_expected {
        Some(h)
    } else {
        None
    }
}

#[derive(Clone, Debug)]
pub struct VeluIsogeny {
    pub domain: Curve,
    pub codomain: Curve,
    pub degree: u64,
    pub kernel: Poly,
    pub kernel_d1: Poly,
    pub kernel_d2: Poly,
    pub kernel_d3: Poly,
    pub sigma1: u64,
}

impl VeluIsogeny {
    /// Construct Kohel-Velu odd-degree `l`-isogeny directly from monic kernel polynomial `h(X)`.
    pub fn from_kernel(domain: Curve, degree: u64, kernel: Poly) -> Self {
        let p = domain.p;
        let d = ((degree - 1) / 2) as usize;
        let h = kernel.monic();
        assert_eq!(h.deg(), d, "kernel degree mismatch");

        // h(X) = X^d - sigma1 X^{d-1} + sigma2 X^{d-2} - sigma3 X^{d-3} + ...
        let sigma1 = if d >= 1 {
            mod_sub(0, h.coeffs[d - 1], p)
        } else {
            0
        };
        let sigma2 = if d >= 2 { h.coeffs[d - 2] } else { 0 };
        let sigma3 = if d >= 3 {
            mod_sub(0, h.coeffs[d - 3], p)
        } else {
            0
        };

        let p1 = sigma1;
        let p2 = mod_sub(mod_mul(sigma1, sigma1, p), mod_mul(2, sigma2, p), p);
        let p3 = mod_add(
            mod_sub(
                mod_mul(mod_mul(sigma1, sigma1, p), sigma1, p),
                mod_mul(3, mod_mul(sigma1, sigma2, p), p),
                p,
            ),
            mod_mul(3, sigma3, p),
            p,
        );

        let d_mod = (d as u64) % p;
        // v = 6 p2 + 2 A d
        let v = mod_add(
            mod_mul(6, p2, p),
            mod_mul(2, mod_mul(domain.a, d_mod, p), p),
            p,
        );
        // w = 10 p3 + 6 A p1 + 4 B d
        let w = mod_add(
            mod_add(
                mod_mul(10, p3, p),
                mod_mul(6, mod_mul(domain.a, p1, p), p),
                p,
            ),
            mod_mul(4, mod_mul(domain.b, d_mod, p), p),
            p,
        );

        let a_prime = mod_sub(domain.a, mod_mul(5, v, p), p);
        let b_prime = mod_sub(domain.b, mod_mul(7, w, p), p);
        let codomain = Curve::new(p, a_prime, b_prime).expect("singular Velu codomain");

        let d1 = h.deriv();
        let d2 = d1.deriv();
        let d3 = d2.deriv();

        Self {
            domain,
            codomain,
            degree,
            kernel: h,
            kernel_d1: d1,
            kernel_d2: d2,
            kernel_d3: d3,
            sigma1,
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        let p = self.domain.p;
        let Point::Affine(x, y) = pt else {
            return Point::Inf;
        };
        let hv = self.kernel.eval(x);
        if hv == 0 {
            return Point::Inf;
        }
        let inv_h = mod_inv(hv, p).expect("hv != 0");
        let inv_h2 = mod_mul(inv_h, inv_h, p);
        let inv_h3 = mod_mul(inv_h2, inv_h, p);

        let hp = self.kernel_d1.eval(x);
        let hpp = self.kernel_d2.eval(x);
        let hppp = self.kernel_d3.eval(x);

        let r1 = mod_mul(hp, inv_h, p);
        // r2 = (hp^2 - h * hpp) / h^2
        let r2_num = mod_sub(mod_mul(hp, hp, p), mod_mul(hv, hpp, p), p);
        let r2 = mod_mul(r2_num, inv_h2, p);
        // r3 = (2 hp^3 - 3 h hp hpp + h^2 hppp) / h^3
        let hp3 = mod_mul(mod_mul(hp, hp, p), hp, p);
        let t1 = mod_mul(2, hp3, p);
        let t2 = mod_mul(3, mod_mul(hv, mod_mul(hp, hpp, p), p), p);
        let t3 = mod_mul(mod_mul(hv, hv, p), hppp, p);
        let r3_num = mod_add(mod_sub(t1, t2, p), t3, p);
        let r3 = mod_mul(r3_num, inv_h3, p);

        let fx = self.domain.eval_rhs(x);
        let dfx = mod_add(mod_mul(3, mod_mul(x, x, p), p), self.domain.a, p);
        let l_mod = self.degree % p;

        // x' = l*x - 2*sigma1 - 2*f'(x)*r1 + 4*f(x)*r2
        let x_prime = mod_add(
            mod_sub(
                mod_sub(mod_mul(l_mod, x, p), mod_mul(2, self.sigma1, p), p),
                mod_mul(2, mod_mul(dfx, r1, p), p),
                p,
            ),
            mod_mul(4, mod_mul(fx, r2, p), p),
            p,
        );

        // dx'/dx = l - 12*x*r1 + 6*f'(x)*r2 - 4*f(x)*r3
        let dx_prime = mod_sub(
            mod_add(
                mod_sub(l_mod, mod_mul(12, mod_mul(x, r1, p), p), p),
                mod_mul(6, mod_mul(dfx, r2, p), p),
                p,
            ),
            mod_mul(4, mod_mul(fx, r3, p), p),
            p,
        );
        let y_prime = mod_mul(y, dx_prime, p);
        Point::Affine(x_prime, y_prime)
    }
}

/// Apply one labeled horizontal isogeny step `(l, dir)` where `dir in {0, 1}` selects
/// eigenvalue `lam1` (`dir == 0`, prime ideal `l`) or `lam2` (`dir == 1`, conjugate `l^{-1}`).
pub fn labeled_velu_step(curve: Curve, trace_t: i64, l: u64, dir: u8) -> Option<VeluIsogeny> {
    let (lam1, lam2) = split_frobenius_eigenvalues(curve.p, trace_t, l)?;
    let lam = if dir == 0 { lam1 } else { lam2 };
    let h = frobenius_kernel_poly(&curve, l, lam)?;
    Some(VeluIsogeny::from_kernel(curve, l, h))
}

#[derive(Clone, Debug)]
pub struct IsogenyChain {
    pub steps: Vec<VeluIsogeny>,
    pub step_labels: Vec<(u64, u8)>, // (l, dir)
    pub degree_prod: u64,
}

impl IsogenyChain {
    pub fn codomain(&self) -> Curve {
        self.steps
            .last()
            .expect("empty chain")
            .codomain
    }

    pub fn eval(&self, mut pt: Point) -> Point {
        for s in &self.steps {
            pt = s.eval(pt);
        }
        pt
    }

    /// Build the exact dual chain `E_end -> ... -> E_start` normalized by the unique
    /// F_p-isomorphism `E_back -> E_start` so `dual(forward(P)) == [degree_prod] P`.
    pub fn eval_dual_to_start(&self, pt_on_end: Point, trace_t: i64, ref_p: Point) -> Option<Point> {
        let start_curve = self.steps[0].domain;
        let mut cur_curve = self.codomain();
        let mut cur_pt = pt_on_end;
        let mut cur_ref = self.eval(ref_p);

        for &(l, dir) in self.step_labels.iter().rev() {
            let dual_dir = 1 - dir;
            let iso = labeled_velu_step(cur_curve, trace_t, l, dual_dir)?;
            cur_pt = iso.eval(cur_pt);
            cur_ref = iso.eval(cur_ref);
            cur_curve = iso.codomain;
        }
        let u = cur_curve.isomorphism_to(&start_curve)?;
        let mapped_ref_pos = cur_curve.apply_iso(cur_ref, u);
        let expected = start_curve.mul(ref_p, self.degree_prod);
        if mapped_ref_pos == expected {
            Some(cur_curve.apply_iso(cur_pt, u))
        } else if start_curve.neg(mapped_ref_pos) == expected {
            Some(start_curve.neg(cur_curve.apply_iso(cur_pt, u)))
        } else {
            None
        }
    }
}

#[derive(Clone, Debug)]
pub struct ClosedClassGroupLoop {
    pub loop_degree: u64,
    pub bfs_nodes_visited: usize,
    pub loop_steps: Vec<VeluIsogeny>,
    pub final_iso_u: u64,
    pub final_neg: bool,
    pub mid_iso_u: u64,
    pub mid_curve_idx: usize,
}

impl ClosedClassGroupLoop {
    pub fn eval(&self, pt: Point) -> Point {
        let mut cur = pt;
        for (idx, step) in self.loop_steps.iter().enumerate() {
            if idx == self.mid_curve_idx && self.mid_iso_u != 0 {
                cur = step.domain.apply_iso(cur, self.mid_iso_u);
            }
            cur = step.eval(cur);
        }
        let end_curve = self.loop_steps.last().unwrap().codomain;
        let mapped = end_curve.apply_iso(cur, self.final_iso_u);
        if self.final_neg {
            self.loop_steps[0].domain.neg(mapped)
        } else {
            mapped
        }
    }
}

/// Non-backtracking BFS in `Ell_O(F_p)` over split primes `split_primes` to find a
/// genuine nontrivial class-group relation loop `a * b^{-1} = (alpha)` closing `E -> E`.
pub fn find_closed_classgroup_loop(
    start: Curve,
    trace_t: i64,
    split_primes: &[u64],
    max_nodes: usize,
) -> Option<ClosedClassGroupLoop> {
    let k_primes = split_primes.len();
    if k_primes == 0 {
        return None;
    }

    #[derive(Clone)]
    struct Node {
        curve: Curve,
        path: Vec<(u64, u8)>,
        exps: Vec<i32>,
    }

    let start_j = start.j_invariant();
    let mut visited: HashMap<u64, Node> = HashMap::new();
    let root = Node {
        curve: start,
        path: Vec::new(),
        exps: vec![0; k_primes],
    };
    visited.insert(start_j, root.clone());
    let mut queue = VecDeque::new();
    queue.push_back(root);

    while let Some(node) = queue.pop_front() {
        for (p_idx, &l) in split_primes.iter().enumerate() {
            for dir in 0..=1u8 {
                // Skip immediate backtracking
                if let Some(&(prev_l, prev_dir)) = node.path.last() {
                    if prev_l == l && prev_dir == 1 - dir {
                        continue;
                    }
                }
                let Some(step) = labeled_velu_step(node.curve, trace_t, l, dir) else {
                    continue;
                };
                let next_curve = step.codomain;
                let next_j = next_curve.j_invariant();
                if next_j == 0 || next_j == 1728 % start.p {
                    continue;
                }
                let mut next_path = node.path.clone();
                next_path.push((l, dir));
                let mut next_exps = node.exps.clone();
                next_exps[p_idx] += if dir == 0 { 1 } else { -1 };

                if let Some(existing) = visited.get(&next_j) {
                    // Check nontrivial net exponent vector!
                    let net: Vec<i32> = next_exps
                        .iter()
                        .zip(existing.exps.iter())
                        .map(|(&a, &b)| a - b)
                        .collect();
                    if net.iter().all(|&e| e == 0) {
                        continue;
                    }
                    // Verify F_p-isomorphism exists between next_curve and existing.curve
                    let Some(mid_u) = next_curve.isomorphism_to(&existing.curve) else {
                        continue;
                    };

                    // Assemble concrete loop: forward along `next_path`, apply `mid_u` into `existing.curve`,
                    // then dual-walk backwards along `existing.path` to `start`!
                    let mut steps = Vec::new();
                    let mut c = start;
                    let mut deg_prod: u128 = 1;
                    for &(sl, sdir) in &next_path {
                        let iso = labeled_velu_step(c, trace_t, sl, sdir)?;
                        c = iso.codomain;
                        deg_prod = deg_prod.saturating_mul(sl as u128);
                        steps.push(iso);
                    }
                    let mid_curve_idx = steps.len();
                    let mut c_back = existing.curve;
                    for &(sl, sdir) in existing.path.iter().rev() {
                        let iso = labeled_velu_step(c_back, trace_t, sl, 1 - sdir)?;
                        c_back = iso.codomain;
                        deg_prod = deg_prod.saturating_mul(sl as u128);
                        steps.push(iso);
                    }
                    let (final_u, effective_mid_u) = if existing.path.is_empty() {
                        // Returned directly to start_j!
                        let u_end = c.isomorphism_to(&start)?;
                        (u_end, 0u64)
                    } else {
                        let u_end = c_back.isomorphism_to(&start)?;
                        (u_end, mid_u)
                    };

                    return Some(ClosedClassGroupLoop {
                        loop_degree: deg_prod as u64,
                        bfs_nodes_visited: visited.len(),
                        loop_steps: steps,
                        final_iso_u: final_u,
                        final_neg: false,
                        mid_iso_u: effective_mid_u,
                        mid_curve_idx,
                    });
                }

                if visited.len() < max_nodes {
                    let next_node = Node {
                        curve: next_curve,
                        path: next_path,
                        exps: next_exps,
                    };
                    visited.insert(next_j, next_node.clone());
                    queue.push_back(next_node);
                }
            }
        }
    }
    None
}
