//! Panel 1: Exact 3-variable polynomial engine over `F_p`, resultant elimination for Jacobi
//! Quartic `v` and Hesse Cubic `u = X/Z`, exact 2D/3D Newton polytope convex-hull volumes,
//! and exact `SA-19` degree-echelon RREF certificate budgets across all 7 coordinate rows.

#![forbid(unsafe_code)]

use std::collections::{BTreeMap, BTreeSet};

use crate::models::{
    mod_add, mod_inv, mod_mul, mod_neg, mod_pow, mod_sub, EdCurve, HesseCurve, JacobiQuarticCurve,
    MontCurve, SplitMix64, WeierCurve,
};

pub type Monom3 = (usize, usize, usize);

#[derive(Clone, Debug)]
pub struct Poly3Fp {
    pub p: u64,
    pub terms: BTreeMap<Monom3, u64>,
}

#[derive(Clone, Debug)]
pub struct ModelCensusRow {
    pub model_id: &'static str,
    pub coord_deg: usize,
    pub parity_class: &'static str,
    pub multidegree: [usize; 3],
    pub total_degree: usize,
    pub monomial_count: usize,
    pub newton_2d_area: f64,
    pub newton_2d_norm_2fact: i64,
    pub newton_3d_vol: f64,
    pub newton_3d_norm_3fact: i64,
    pub sa19_degree_sequence: Vec<usize>,
    pub sa19_budget_w: usize,
    pub form_lattice_reach_theory: f64,
    pub univariate_hg_reach_theory: f64,
    pub valid_triples_tested: usize,
    pub valid_triples_vanished: usize,
    pub random_triples_tested: usize,
    pub random_triples_nonzero: usize,
}

impl Poly3Fp {
    pub fn zero(p: u64) -> Self {
        Self {
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(p: u64, c: i64) -> Self {
        let mut out = Self::zero(p);
        let v = c.rem_euclid(p as i64) as u64;
        if v != 0 {
            out.terms.insert((0, 0, 0), v);
        }
        out
    }

    pub fn var(p: u64, idx: usize) -> Self {
        let mut out = Self::zero(p);
        let m = match idx {
            0 => (1, 0, 0),
            1 => (0, 1, 0),
            2 => (0, 0, 1),
            _ => panic!("var idx out of range"),
        };
        out.terms.insert(m, 1);
        out
    }

    pub fn add_term(&mut self, m: Monom3, c: u64) {
        if c == 0 {
            return;
        }
        let e = self.terms.entry(m).or_insert(0);
        *e = mod_add(*e, c % self.p, self.p);
        if *e == 0 {
            self.terms.remove(&m);
        }
    }

    pub fn add(&self, rhs: &Self) -> Self {
        let mut out = self.clone();
        for (&m, &c) in &rhs.terms {
            out.add_term(m, c);
        }
        out
    }

    pub fn sub(&self, rhs: &Self) -> Self {
        let mut out = self.clone();
        for (&m, &c) in &rhs.terms {
            out.add_term(m, mod_neg(c, self.p));
        }
        out
    }

    pub fn scale(&self, s: u64) -> Self {
        let s = s % self.p;
        if s == 0 {
            return Self::zero(self.p);
        }
        let mut out = Self::zero(self.p);
        for (&m, &c) in &self.terms {
            let v = mod_mul(c, s, self.p);
            if v != 0 {
                out.terms.insert(m, v);
            }
        }
        out
    }

    pub fn mul(&self, rhs: &Self) -> Self {
        let mut out = Self::zero(self.p);
        for (&(a0, a1, a2), &ca) in &self.terms {
            for (&(b0, b1, b2), &cb) in &rhs.terms {
                out.add_term((a0 + b0, a1 + b1, a2 + b2), mod_mul(ca, cb, self.p));
            }
        }
        out
    }

    pub fn pow(&self, mut e: usize) -> Self {
        let mut acc = Self::constant(self.p, 1);
        let mut base = self.clone();
        while e > 0 {
            if e & 1 == 1 {
                acc = acc.mul(&base);
            }
            e >>= 1;
            if e > 0 {
                base = base.mul(&base);
            }
        }
        acc
    }

    pub fn eval(&self, z1: u64, z2: u64, z3: u64) -> u64 {
        let mut acc = 0u64;
        for (&(e1, e2, e3), &c) in &self.terms {
            let p1 = mod_pow(z1, e1 as u64, self.p);
            let p2 = mod_pow(z2, e2 as u64, self.p);
            let p3 = mod_pow(z3, e3 as u64, self.p);
            let term = mod_mul(c, mod_mul(p1, mod_mul(p2, p3, self.p), self.p), self.p);
            acc = mod_add(acc, term, self.p);
        }
        acc
    }

    pub fn multidegree(&self) -> [usize; 3] {
        let mut d = [0usize; 3];
        for &(e0, e1, e2) in self.terms.keys() {
            d[0] = d[0].max(e0);
            d[1] = d[1].max(e1);
            d[2] = d[2].max(e2);
        }
        d
    }

    pub fn total_degree(&self) -> usize {
        self.terms
            .keys()
            .map(|&(a, b, c)| a + b + c)
            .max()
            .unwrap_or(0)
    }

    /// Exact multivariate lex polynomial division `self / divisor` over `F_p` (assumes exact).
    pub fn div_exact_lex(&self, divisor: &Self) -> Self {
        assert!(!divisor.terms.is_empty(), "divide by zero Poly3Fp");
        let (&lead_m, &lead_c) = divisor.terms.iter().next_back().unwrap();
        let inv_lead = mod_inv(lead_c, self.p);
        let mut rem = self.clone();
        let mut quot = Self::zero(self.p);
        while let Some((&rm, &rc)) = rem.terms.iter().next_back() {
            assert!(
                rm.0 >= lead_m.0 && rm.1 >= lead_m.1 && rm.2 >= lead_m.2,
                "non-exact lex division at {:?} vs {:?}",
                rm,
                lead_m
            );
            let qm = (rm.0 - lead_m.0, rm.1 - lead_m.1, rm.2 - lead_m.2);
            let qc = mod_mul(rc, inv_lead, self.p);
            quot.add_term(qm, qc);
            for (&dm, &dc) in &divisor.terms {
                let tm = (dm.0 + qm.0, dm.1 + qm.1, dm.2 + qm.2);
                let tc = mod_mul(dc, qc, self.p);
                rem.add_term(tm, mod_neg(tc, self.p));
            }
        }
        quot
    }

    /// Compute the exact SA-19 degree-echelon sequence of `span{C_k(z_1, z_2)}_{k=0..deg_z3}` over `F_p`.
    pub fn sa19_degree_sequence(&self) -> (Vec<usize>, usize) {
        let d3 = self.multidegree()[2];
        let mut monoms2_set = BTreeSet::new();
        let mut coeffs: Vec<BTreeMap<(usize, usize), u64>> = vec![BTreeMap::new(); d3 + 1];
        for (&(e1, e2, e3), &c) in &self.terms {
            monoms2_set.insert((e1, e2));
            coeffs[e3].insert((e1, e2), c);
        }
        // Order 2D monomials strictly descending by (total_deg, e1, e2) so RREF pivots find
        // the exact degree-filtration basis of W = span(C_0, ..., C_{d3})!
        let mut cols: Vec<(usize, usize)> = monoms2_set.into_iter().collect();
        cols.sort_by_key(|a| std::cmp::Reverse((a.0 + a.1, a.0, a.1)));

        let nrows = d3 + 1;
        let ncols = cols.len();
        let mut mat = vec![vec![0u64; ncols]; nrows];
        for (r, cmap) in coeffs.iter().enumerate() {
            for (c_idx, m2) in cols.iter().enumerate() {
                if let Some(&v) = cmap.get(m2) {
                    mat[r][c_idx] = v;
                }
            }
        }

        let p = self.p;
        let mut piv_cols = Vec::new();
        let mut row = 0usize;
        for col in 0..ncols {
            if row >= nrows {
                break;
            }
            let Some(sel) = (row..nrows).find(|&r| mat[r][col] != 0) else {
                continue;
            };
            mat.swap(row, sel);
            let inv = mod_inv(mat[row][col], p);
            for v in &mut mat[row][col..ncols] {
                *v = mod_mul(*v, inv, p);
            }
            let piv_row_slice = mat[row].clone();
            for (r, mat_r) in mat.iter_mut().enumerate().take(nrows) {
                if r != row && mat_r[col] != 0 {
                    let factor = mat_r[col];
                    for (dst, &src) in mat_r[col..ncols].iter_mut().zip(&piv_row_slice[col..ncols])
                    {
                        *dst = mod_sub(*dst, mod_mul(factor, src, p), p);
                    }
                }
            }
            piv_cols.push(col);
            row += 1;
        }

        let mut degs: Vec<usize> = piv_cols
            .into_iter()
            .map(|c| cols[c].0 + cols[c].1)
            .collect();
        degs.sort_unstable();
        let w = degs.iter().sum();
        (degs, w)
    }
}

/// Exact 2D convex hull normalized area `2! * Area_2` for integer lattice points.
pub fn convex_hull_2d_norm_area(pts_in: &[(i64, i64)]) -> i64 {
    let mut pts: Vec<(i64, i64)> = pts_in.to_vec();
    pts.sort_unstable();
    pts.dedup();
    if pts.len() < 3 {
        return 0;
    }
    let cross =
        |o: (i64, i64), a: (i64, i64), b: (i64, i64)| (a.0 - o.0) * (b.1 - o.1) - (a.1 - o.1) * (b.0 - o.0);
    let mut lower: Vec<(i64, i64)> = Vec::new();
    for &pt in &pts {
        while lower.len() >= 2 && cross(lower[lower.len() - 2], lower[lower.len() - 1], pt) <= 0 {
            lower.pop();
        }
        lower.push(pt);
    }
    let mut upper: Vec<(i64, i64)> = Vec::new();
    for &pt in pts.iter().rev() {
        while upper.len() >= 2 && cross(upper[upper.len() - 2], upper[upper.len() - 1], pt) <= 0 {
            upper.pop();
        }
        upper.push(pt);
    }
    lower.pop();
    upper.pop();
    lower.extend(upper);
    let n = lower.len();
    let mut area2 = 0i64;
    for i in 0..n {
        let a = lower[i];
        let b = lower[(i + 1) % n];
        area2 += a.0 * b.1 - b.0 * a.1;
    }
    area2.abs()
}

/// Exact 3D convex hull normalized volume `3! * Vol_3` for small integer point clouds (`<= 200` pts).
/// Uses 100% exact `i128` symbolic perturbation (`S = 10^9`) so no floating-point precision loss can occur.
pub fn convex_hull_3d_norm_vol(pts_in: &[(i64, i64, i64)]) -> i64 {
    let mut pts: Vec<(i64, i64, i64)> = pts_in.to_vec();
    pts.sort_unstable();
    pts.dedup();
    if pts.len() < 4 {
        return 0;
    }
    const S: i128 = 1_000_000_000;
    let p_pert: Vec<[i128; 3]> = pts
        .iter()
        .enumerate()
        .map(|(i, &(x, y, z))| {
            let k = (i + 1) as i128;
            let dx = k;
            let dy = (k * k) % 9_973 + 1;
            let dz = (k * k * k) % 99_991 + 1;
            [(x as i128) * S + dx, (y as i128) * S + dy, (z as i128) * S + dz]
        })
        .collect();

    let sub3 = |a: [i128; 3], b: [i128; 3]| [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    let cross3 = |a: [i128; 3], b: [i128; 3]| {
        [
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0],
        ]
    };
    let dot3 = |a: [i128; 3], b: [i128; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

    let sub_i64 = |a: (i64, i64, i64), b: (i64, i64, i64)| (a.0 - b.0, a.1 - b.1, a.2 - b.2);
    let cross_i64 = |a: (i64, i64, i64), b: (i64, i64, i64)| {
        (
            a.1 * b.2 - a.2 * b.1,
            a.2 * b.0 - a.0 * b.2,
            a.0 * b.1 - a.1 * b.0,
        )
    };
    let dot_i64 = |a: (i64, i64, i64), b: (i64, i64, i64)| a.0 * b.0 + a.1 * b.1 + a.2 * b.2;

    // Pick 4 points that are genuinely non-coplanar in integer coordinates!
    let i0 = 0usize;
    let i1 = 1usize;
    let i2 = (2..pts.len())
        .find(|&idx| {
            let c = cross_i64(sub_i64(pts[i1], pts[i0]), sub_i64(pts[idx], pts[i0]));
            c != (0, 0, 0)
        })
        .expect("collinear 3D point set");
    let n_init_i64 = cross_i64(sub_i64(pts[i1], pts[i0]), sub_i64(pts[i2], pts[i0]));
    let i3 = (2..pts.len())
        .find(|&idx| idx != i2 && dot_i64(n_init_i64, sub_i64(pts[idx], pts[i0])) != 0)
        .expect("coplanar 3D point set");

    let n012 = cross3(sub3(p_pert[i1], p_pert[i0]), sub3(p_pert[i2], p_pert[i0]));
    let mut faces: Vec<(usize, usize, usize)> =
        if dot3(n012, sub3(p_pert[i3], p_pert[i0])) < 0 {
            vec![(i0, i1, i2), (i0, i3, i1), (i1, i3, i2), (i2, i3, i0)]
        } else {
            vec![(i0, i2, i1), (i0, i1, i3), (i1, i2, i3), (i2, i0, i3)]
        };

    for (idx, &pt) in p_pert.iter().enumerate() {
        if idx == i0 || idx == i1 || idx == i2 || idx == i3 {
            continue;
        }
        let mut vis = Vec::new();
        let mut keep = Vec::new();
        for &f in &faces {
            let (a, b, c) = (p_pert[f.0], p_pert[f.1], p_pert[f.2]);
            if dot3(cross3(sub3(b, a), sub3(c, a)), sub3(pt, a)) > 0 {
                vis.push(f);
            } else {
                keep.push(f);
            }
        }
        if vis.is_empty() {
            continue;
        }
        let mut horizon = Vec::new();
        for &(a, b, c) in &vis {
            for e in [(a, b), (b, c), (c, a)] {
                let rev_in_vis = vis
                    .iter()
                    .any(|&(x, y, z)| [(x, y), (y, z), (z, x)].contains(&(e.1, e.0)));
                if !rev_in_vis {
                    horizon.push(e);
                }
            }
        }
        faces = keep;
        for (ea, eb) in horizon {
            faces.push((ea, eb, idx));
        }
    }

    let mut vol6 = 0i64;
    for (ia, ib, ic) in faces {
        let (a, b, c) = (pts[ia], pts[ib], pts[ic]);
        vol6 += a.0 * (b.1 * c.2 - b.2 * c.1) - a.1 * (b.0 * c.2 - b.2 * c.0)
            + a.2 * (b.0 * c.1 - b.1 * c.0);
    }
    vol6.abs()
}

pub fn build_s3_weierstrass(p: u64, a_w: u64, b_w: u64) -> Poly3Fp {
    let x1 = Poly3Fp::var(p, 0);
    let x2 = Poly3Fp::var(p, 1);
    let x3 = Poly3Fp::var(p, 2);
    let a = Poly3Fp::constant(p, a_w as i64);
    let b = Poly3Fp::constant(p, b_w as i64);
    let two = Poly3Fp::constant(p, 2);
    let four = Poly3Fp::constant(p, 4);

    let t2 = x1.sub(&x2).pow(2).mul(&x3.pow(2));
    let t1 = two
        .mul(&x1.add(&x2).mul(&x1.mul(&x2).add(&a)).add(&two.mul(&b)))
        .mul(&x3);
    let t0 = x1.mul(&x2).sub(&a).pow(2).sub(&four.mul(&b).mul(&x1.add(&x2)));
    t2.sub(&t1).add(&t0)
}

pub fn build_s3_montgomery(p: u64, a_m: u64) -> Poly3Fp {
    let u1 = Poly3Fp::var(p, 0);
    let u2 = Poly3Fp::var(p, 1);
    let u3 = Poly3Fp::var(p, 2);
    let one = Poly3Fp::constant(p, 1);
    let two = Poly3Fp::constant(p, 2);
    let two_a = Poly3Fp::constant(p, ((2 * a_m) % p) as i64);

    let t2 = u1.sub(&u2).pow(2).mul(&u3.pow(2));
    let inner = u1
        .mul(&u2)
        .add(&one)
        .mul(&u1.add(&u2))
        .add(&two_a.mul(&u1).mul(&u2));
    let t1 = two.mul(&inner).mul(&u3);
    let t0 = u1.mul(&u2).sub(&one).pow(2);
    t2.sub(&t1).add(&t0)
}

pub fn build_s3_edwards(p: u64, a_ed: u64, d_ed: u64) -> Poly3Fp {
    let y1 = Poly3Fp::var(p, 0);
    let y2 = Poly3Fp::var(p, 1);
    let y3 = Poly3Fp::var(p, 2);
    let a = Poly3Fp::constant(p, a_ed as i64);
    let d = Poly3Fp::constant(p, d_ed as i64);
    let two_d_minus_a = Poly3Fp::constant(p, 2 * (d_ed as i64 - a_ed as i64));

    let y1s = y1.pow(2);
    let y2s = y2.pow(2);
    let y3s = y3.pow(2);

    let top = d.mul(&y1s).mul(&y2s).mul(&y3s);
    let pairs = d.mul(&y1s.mul(&y2s).add(&y1s.mul(&y3s)).add(&y2s.mul(&y3s)));
    let mid = two_d_minus_a.mul(&y1).mul(&y2).mul(&y3);
    let sqs = a.mul(&y1s.add(&y2s).add(&y3s));
    top.sub(&pairs).add(&mid).add(&sqs).sub(&a)
}

pub fn build_s3_jacobi_quartic_u(p: u64, e_jq: u64, d_jq: u64) -> Poly3Fp {
    let u1 = Poly3Fp::var(p, 0);
    let u2 = Poly3Fp::var(p, 1);
    let u3 = Poly3Fp::var(p, 2);
    let e = Poly3Fp::constant(p, e_jq as i64);
    let two = Poly3Fp::constant(p, 2);
    let eight_d = Poly3Fp::constant(p, 8 * (d_jq as i64));

    let u1s = u1.pow(2);
    let u2s = u2.pow(2);
    let u3s = u3.pow(2);
    let prod2 = u1s.mul(&u2s).mul(&u3s);

    let top = e.pow(2).mul(&prod2.pow(2));
    let sub1 = two.mul(&e).mul(&prod2).mul(&u1s.add(&u2s).add(&u3s));
    let mid = eight_d.mul(&prod2);
    let bot = u1s
        .pow(2)
        .add(&u2s.pow(2))
        .add(&u3s.pow(2))
        .sub(&two.mul(&u1s.mul(&u2s).add(&u1s.mul(&u3s)).add(&u2s.mul(&u3s))));
    top.sub(&sub1).add(&mid).add(&bot)
}

/// Resultant of `f(s) = sum_{i=0..df} f_i * s^i` and quadratic `e*s^2 - 2*d*s + (1 - v^2)` in `s`
/// via exact `df x 2` Sylvester determinant / companion substitution `e*s^2 = 2*d*s + (v^2 - 1)`.
fn resultant_with_quadratic_s(coeffs_s: &[Poly3Fp], e_jq: u64, d_jq: u64, v_var_idx: usize) -> Poly3Fp {
    let p = coeffs_s[0].p;
    let inv_e = mod_inv(e_jq, p);
    // Monic quadratic s^2 = alpha * s + beta where alpha = 2*d/e, beta = (v^2 - 1)/e.
    let alpha = Poly3Fp::constant(p, mod_mul(2 * d_jq % p, inv_e, p) as i64);
    let v_sq_m1 = Poly3Fp::var(p, v_var_idx)
        .pow(2)
        .sub(&Poly3Fp::constant(p, 1))
        .scale(inv_e);

    // Reduce f(s) mod (s^2 - alpha*s - beta) -> A * s + B:
    let mut a = Poly3Fp::zero(p);
    let mut b = Poly3Fp::zero(p);
    for c in coeffs_s.iter().rev() {
        // (a*s + b)*s + c = a*(alpha*s + beta) + b*s + c = (a*alpha + b)*s + (a*beta + c)
        let new_a = a.mul(&alpha).add(&b);
        let new_b = a.mul(&v_sq_m1).add(c);
        a = new_a;
        b = new_b;
    }
    // For monic g(s) = s^2 - alpha*s - beta with roots r1, r2 (r1+r2 = alpha, r1*r2 = -beta),
    // prod_i (A*r_i + B) = A^2 * (-beta) + A*B*alpha + B^2; scale by e^deg(f):
    let deg = coeffs_s.len() - 1;
    let e_pow = mod_pow(e_jq, deg as u64, p);
    let res_monic = b
        .pow(2)
        .add(&a.mul(&b).mul(&alpha))
        .sub(&a.pow(2).mul(&v_sq_m1));
    res_monic.scale(e_pow)
}

/// Build the exact `v`-only Jacobi Quartic 3-point summation polynomial `S_3^{JQ,v}(v_1, v_2, v_3)`
/// of multidegree `(8, 8, 8)`, total degree `24`, `141` monomials!
pub fn build_s3_jacobi_quartic_v(p: u64, e_jq: u64, d_jq: u64) -> Poly3Fp {
    // Represent eq_s(s1, s2; v1, v2, v3) as a 5x5 polynomial grid in (s1^i * s2^j), 0 <= i,j <= 4:
    let v1 = Poly3Fp::var(p, 0);
    let v2 = Poly3Fp::var(p, 1);
    let v3 = Poly3Fp::var(p, 2);
    let v1v2 = v1.mul(&v2);
    let e = e_jq % p;
    let d = d_jq % p;
    let e2 = mod_mul(e, e, p);

    // Helper for bivariate polynomial in (s1, s2) with Poly3Fp coefficients:
    type Grid = Vec<Vec<Poly3Fp>>;
    let zero_grid = |n1: usize, n2: usize| -> Grid {
        vec![vec![Poly3Fp::zero(p); n2]; n1]
    };
    let mul_grid = |g1: &Grid, g2: &Grid| -> Grid {
        let mut out = zero_grid(g1.len() + g2.len() - 1, g1[0].len() + g2[0].len() - 1);
        for (i1, r1) in g1.iter().enumerate() {
            for (j1, c1) in r1.iter().enumerate() {
                if c1.terms.is_empty() {
                    continue;
                }
                for (i2, r2) in g2.iter().enumerate() {
                    for (j2, c2) in r2.iter().enumerate() {
                        if c2.terms.is_empty() {
                            continue;
                        }
                        out[i1 + i2][j1 + j2] = out[i1 + i2][j1 + j2].add(&c1.mul(c2));
                    }
                }
            }
        }
        out
    };

    // L(s1, s2) = v3*(1 - e*s1*s2)^2 - (1 + e*s1*s2)*v1*v2 (deg <= 2 in s1, s2)
    let mut l_grid = zero_grid(3, 3);
    l_grid[0][0] = v3.sub(&v1v2);
    l_grid[1][1] = v3
        .scale(mod_neg(mod_mul(2, e, p), p))
        .sub(&v1v2.scale(e));
    l_grid[2][2] = v3.scale(e2);
    let l_sq = mul_grid(&l_grid, &l_grid);

    // R(s1, s2) = e*(s1 + s2) - d*(1 + e*s1*s2) (deg <= 1 in s1, s2)
    let mut r_grid = zero_grid(2, 2);
    r_grid[0][0] = Poly3Fp::constant(p, -(d as i64));
    r_grid[1][0] = Poly3Fp::constant(p, e as i64);
    r_grid[0][1] = Poly3Fp::constant(p, e as i64);
    r_grid[1][1] = Poly3Fp::constant(p, -(mod_mul(d, e, p) as i64));
    let r_sq = mul_grid(&r_grid, &r_grid);

    // eq_s = L^2 - 4 * s1 * s2 * R^2 (deg 4 in s1, deg 4 in s2)
    let mut eq_grid = l_sq;
    for (i, row) in r_sq.iter().enumerate() {
        for (j, cell) in row.iter().enumerate() {
            if !cell.terms.is_empty() {
                eq_grid[i + 1][j + 1] = eq_grid[i + 1][j + 1].sub(&cell.scale(4));
            }
        }
    }

    // Eliminate s1 for each power s2^j (j = 0..=8 after s1-resultant! Wait: resultant in s1 of deg-4
    // polynomial against quadratic in s1 doubles s2-degree from 4 to 8! So represent in s2 explicitly!):
    // Convert eq_grid into a univariate polynomial in s1 whose coefficients are polynomials in s2!
    let eval_s1_resultant_at_s2_poly = || -> Vec<Poly3Fp> {
        // Represent Poly(s2) as Vec<Poly3Fp>.
        let p_zero = || -> Vec<Poly3Fp> { vec![Poly3Fp::zero(p)] };
        let p_add = |a: &[Poly3Fp], b: &[Poly3Fp]| -> Vec<Poly3Fp> {
            let n = a.len().max(b.len());
            let mut out = vec![Poly3Fp::zero(p); n];
            for i in 0..n {
                if i < a.len() {
                    out[i] = out[i].add(&a[i]);
                }
                if i < b.len() {
                    out[i] = out[i].add(&b[i]);
                }
            }
            out
        };
        let p_sub = |a: &[Poly3Fp], b: &[Poly3Fp]| -> Vec<Poly3Fp> {
            let n = a.len().max(b.len());
            let mut out = vec![Poly3Fp::zero(p); n];
            for i in 0..n {
                if i < a.len() {
                    out[i] = out[i].add(&a[i]);
                }
                if i < b.len() {
                    out[i] = out[i].sub(&b[i]);
                }
            }
            out
        };
        let p_mul = |a: &[Poly3Fp], b: &[Poly3Fp]| -> Vec<Poly3Fp> {
            let mut out = vec![Poly3Fp::zero(p); a.len() + b.len() - 1];
            for (i, ai) in a.iter().enumerate() {
                if ai.terms.is_empty() {
                    continue;
                }
                for (j, bj) in b.iter().enumerate() {
                    if !bj.terms.is_empty() {
                        out[i + j] = out[i + j].add(&ai.mul(bj));
                    }
                }
            }
            out
        };
        let p_scale_poly = |a: &[Poly3Fp], sc: &Poly3Fp| -> Vec<Poly3Fp> {
            a.iter().map(|c| c.mul(sc)).collect()
        };

        let inv_e = mod_inv(e_jq, p);
        let alpha = Poly3Fp::constant(p, mod_mul(2 * d_jq % p, inv_e, p) as i64);
        let beta = v1.pow(2).sub(&Poly3Fp::constant(p, 1)).scale(inv_e);

        let mut a = p_zero();
        let mut b = p_zero();
        for row_s2 in eq_grid.iter().rev() {
            let new_a = p_add(&p_scale_poly(&a, &alpha), &b);
            let new_b = p_add(&p_scale_poly(&a, &beta), row_s2);
            a = new_a;
            b = new_b;
        }
        let b2 = p_mul(&b, &b);
        let ab_alpha = p_scale_poly(&p_mul(&a, &b), &alpha);
        let a2_beta = p_scale_poly(&p_mul(&a, &a), &beta);
        let res_monic = p_sub(&p_add(&b2, &ab_alpha), &a2_beta);
        let e4 = mod_pow(e_jq, 4, p);
        res_monic.into_iter().map(|c| c.scale(e4)).collect()
    };

    let rs1_in_s2 = eval_s1_resultant_at_s2_poly();
    let rs2 = resultant_with_quadratic_s(&rs1_in_s2, e_jq, d_jq, 1);

    // Divide out the extraneous (v1, v2)-only factor!
    // Look at the leading coefficient of rs2 in v3 (degree 8 in v3):
    // Since rs2 = extr(v1, v2) * S3_JQv(v1, v2, v3) where S3_JQv has multidegree (8,8,8) and
    // lead_{v3}(S3_JQv) is a constant * extr_check? Wait: let's check lead_{v3}(rs2)!
    // In eq_s, v3^2 appears ONLY with (1 - e*s1*s2)^4!
    // Resultant_{s1, s2}((1 - e*s1*s2)^4, q(s1), q(s2)) has degree (8, 8, 0) in (v1, v2), whereas
    // rs2 had factors: mult=2 of multideg (4,4,0) AND mult=1 of multideg (8,8,8)!
    // Wait: why did rs2 have mult=2 of multideg (4,4,0)? Because Resultant_{s1,s2}(1 - e*s1*s2, q1, q2)
    // has multidegree (2, 2, 0), so its 4th power has multidegree (8,8,0), of which (2,2,0)^2 = (4,4,0)
    // Wait: factor mult=2 of multideg (4,4,0) means total extraneous factor has multideg (8,8,0), while
    // S3_JQv ALSO has multideg (8,8,8), so rs2 had multideg (16, 16, 8) — meaning lead_{v3}(rs2)
    // (coefficient of v3^8 in rs2!) has multideg (16, 16, 0)? Wait: check lead_{v3}(S3_JQv)!
    // Let's compute extr(v1, v2) = gcd / resultant(1 - e*s1*s2, q1, q2)^2 directly!
    // In eq_s: at s1*s2 = 1/e, L(s1,s2) = -(2)*v1*v2 and 4*s1*s2*R^2 = (4/e)*(e*(s1+s2) - 2*d)^2,
    // which DOES NOT DEPEND ON v3! That's why Resultant_{s1,s2}(1 - e*s1*s2, q1, q2)^2 divides rs2!
    // Let's construct f_1ms = Resultant_{s1,s2}(1 - e*s1*s2, q1, q2) directly in 5 lines!
    let s2_lin = vec![
        Poly3Fp::constant(p, mod_pow(e_jq, 1, p) as i64), // wait: Resultant_{s1}(1 - e*s1*s2, e*s1^2 - 2*d*s1 + 1 - v1^2):
    ];
    let _ = s2_lin;
    // Resultant_{s1}(1 - e*s2*s1, e*s1^2 - 2*d*s1 + (1 - v1^2)):
    // Substitute s1 = 1/(e*s2): e*(1/(e*s2))^2 - 2*d/(e*s2) + (1 - v1^2) = 0
    // Multiply by e * s2^2: 1 - 2*d*s2 + e*(1 - v1^2)*s2^2!
    let c0_s2 = Poly3Fp::constant(p, 1);
    let c1_s2 = Poly3Fp::constant(p, mod_neg((2 * d_jq) % p, p) as i64);
    let c2_s2 = Poly3Fp::constant(p, e as i64).mul(&Poly3Fp::constant(p, 1).sub(&v1.pow(2)));
    let res_1ms = resultant_with_quadratic_s(&[c0_s2, c1_s2, c2_s2], e_jq, d_jq, 1);
    // res_1ms has multidegree (4, 4, 0), and its square divides rs2!
    let extr = res_1ms.pow(2);
    rs2.div_exact_lex(&extr)
}

/// Build the exact `u = X/Z` Hesse Cubic 3-point summation polynomial `S_3^{Hesse}(u_1, u_2, u_3)`
/// of multidegree `(9, 9, 9)`, total degree `18`, `88` monomials!
pub fn build_s3_hesse_cubic_u(p: u64, c_h: u64) -> Poly3Fp {
    // Eliminate w1, w2, w3 from det[[u1, w1, 1], [u2, w2, 1], [u3, w3, 1]] = 0
    // modulo w_i^3 - 3*c*u_i*w_i + (u_i^3 + 1) = 0!
    // Notice det = A1 * w1 + A2 * w2 + A3 * w3 = 0 where:
    // A1 = u2 - u3, A2 = u3 - u1, A3 = u1 - u2!
    // Even simpler algebraic formula!
    // Since w_i satisfies w_i^3 = 3*c*u_i*w_i - (u_i^3 + 1), write X_i = A_i * w_i!
    // Then X_1 + X_2 + X_3 = 0, where each X_i satisfies:
    //   X_i^3 - p_i * X_i + q_i = 0,  with p_i = 3*c*u_i*A_i^2,  q_i = (u_i^3 + 1)*A_i^3!
    // What is the resultant of X_1 + X_2 + X_3 = 0 against X_i^3 - p_i*X_i + q_i = 0 (i=1,2,3)?!
    // We can eliminate w1 directly: A1*w1 = -(A2*w2 + A3*w3), so:
    //   0 = (A1*w1)^3 - p1*(A1*w1) + q1 = -(A2*w2 + A3*w3)^3 + p1*(A2*w2 + A3*w3) + q1!
    // That is a polynomial of degree 3 in w2 and degree 3 in w3!
    // Eliminate w2 against w2^3 = 3*c*u2*w2 - (u2^3 + 1) via a 3x3 Sylvester/companion determinant
    // (giving degree 9 in w3), then eliminate w3 via a 3x3 companion determinant, and divide out
    // ((u1 - u2)*(u2 - u3)*(u3 - u1))^9!
    let u1 = Poly3Fp::var(p, 0);
    let u2 = Poly3Fp::var(p, 1);
    let u3 = Poly3Fp::var(p, 2);
    let one = Poly3Fp::constant(p, 1);
    let three_c = Poly3Fp::constant(p, ((3 * c_h) % p) as i64);

    let a1 = u2.sub(&u3);
    let a2 = u3.sub(&u1);
    let a3 = u1.sub(&u2);

    let p1 = three_c.mul(&u1).mul(&a1.pow(2));
    let q1 = u1.pow(3).add(&one).mul(&a1.pow(3));

    // Companion resultant of F(w) = sum_k f_k w^k against w^3 = alpha * w + beta:
    // Multiplication by w on basis (1, w, w^2) has 3x3 matrix M_w = [[0, 0, beta], [1, 0, alpha], [0, 1, 0]]
    // (if column-acting) or row-acting:
    //   1 * F(w)   = c0 + c1*w + c2*w^2
    //   w * F(w)   = c2*beta + (c0 + c2*alpha)*w + c1*w^2
    //   w^2 * F(w) = c1*beta + (c2*beta + c1*alpha)*w + (c0 + c2*alpha)*w^2
    // And Resultant_w(w^3 - alpha*w - beta, F(w)) = det of that exact 3x3 matrix!!
    // WAIT A SECOND: 3x3 DETERMINANT OVER Poly3Fp!! ZERO DIVISIONS, 6 PRODUCTS, INSTANTANEOUS!!

    // Represent F(w2, w3) = -(A2*w2 + A3*w3)^3 + p1*(A2*w2 + A3*w3) + q1 as 4x4 grid in (w2^i, w3^j):
    type PolyW3 = Vec<Poly3Fp>;
    let w3_add = |x: &[Poly3Fp], y: &[Poly3Fp]| -> PolyW3 {
        let n = x.len().max(y.len());
        let mut out = vec![Poly3Fp::zero(p); n];
        for i in 0..n {
            if i < x.len() {
                out[i] = out[i].add(&x[i]);
            }
            if i < y.len() {
                out[i] = out[i].add(&y[i]);
            }
        }
        out
    };
    let w3_sub = |x: &[Poly3Fp], y: &[Poly3Fp]| -> PolyW3 {
        let n = x.len().max(y.len());
        let mut out = vec![Poly3Fp::zero(p); n];
        for i in 0..n {
            if i < x.len() {
                out[i] = out[i].add(&x[i]);
            }
            if i < y.len() {
                out[i] = out[i].sub(&y[i]);
            }
        }
        out
    };
    let w3_mul = |x: &[Poly3Fp], y: &[Poly3Fp]| -> PolyW3 {
        let mut out = vec![Poly3Fp::zero(p); x.len() + y.len() - 1];
        for (i, xi) in x.iter().enumerate() {
            if xi.terms.is_empty() {
                continue;
            }
            for (j, yj) in y.iter().enumerate() {
                if !yj.terms.is_empty() {
                    out[i + j] = out[i + j].add(&xi.mul(yj));
                }
            }
        }
        out
    };
    let w3_scale = |x: &[Poly3Fp], s: &Poly3Fp| -> PolyW3 { x.iter().map(|c| c.mul(s)).collect() };

    // F(w2) coefficients in PolyW3 for w2^0, w2^1, w2^2, w2^3:
    // -(A2*w2 + A3*w3)^3 = -A2^3 w2^3 - 3*A2^2*A3*w3 * w2^2 - 3*A2*A3^2*w3^2 * w2 - A3^3*w3^3
    let z = Poly3Fp::zero(p);
    let f_w2_0: PolyW3 = vec![
        q1,
        p1.mul(&a3),
        z.clone(),
        Poly3Fp::zero(p).sub(&a3.pow(3)),
    ];
    let f_w2_1: PolyW3 = vec![
        p1.mul(&a2),
        z.clone(),
        Poly3Fp::zero(p).sub(&a2.mul(&a3.pow(2)).scale(3)),
    ];
    let f_w2_2: PolyW3 = vec![
        z.clone(),
        Poly3Fp::zero(p).sub(&a2.pow(2).mul(&a3).scale(3)),
    ];
    let f_w2_3: PolyW3 = vec![Poly3Fp::zero(p).sub(&a2.pow(3))];

    // Reduce w2^3 = alpha2 * w2 + beta2 where alpha2 = 3*c*u2, beta2 = -(u2^3 + 1):
    let alpha2 = three_c.mul(&u2);
    let beta2 = Poly3Fp::zero(p).sub(&u2.pow(3).add(&one));

    let c0 = w3_add(&f_w2_0, &w3_scale(&f_w2_3, &beta2));
    let c1 = w3_add(&f_w2_1, &w3_scale(&f_w2_3, &alpha2));
    let c2 = f_w2_2;

    // 3x3 companion matrix rows for c0 + c1*w2 + c2*w2^2:
    let m00 = c0.clone();
    let m01 = c1.clone();
    let m02 = c2.clone();

    let m10 = w3_scale(&c2, &beta2);
    let m11 = w3_add(&c0, &w3_scale(&c2, &alpha2));
    let m12 = c1.clone();

    let m20 = w3_scale(&c1, &beta2);
    let m21 = w3_add(&w3_scale(&c2, &beta2), &w3_scale(&c1, &alpha2));
    let m22 = w3_add(&c0, &w3_scale(&c2, &alpha2));

    let det2 = |a: &PolyW3, b: &PolyW3, c: &PolyW3, d: &PolyW3| -> PolyW3 {
        w3_sub(&w3_mul(a, d), &w3_mul(b, c))
    };
    let minor0 = det2(&m11, &m12, &m21, &m22);
    let minor1 = det2(&m10, &m12, &m20, &m22);
    let minor2 = det2(&m10, &m11, &m20, &m21);
    let res_w2: PolyW3 = w3_add(
        &w3_sub(&w3_mul(&m00, &minor0), &w3_mul(&m01, &minor1)),
        &w3_mul(&m02, &minor2),
    );

    // Now eliminate w3 from res_w2 (degree <= 9 in w3) against w3^3 = alpha3 * w3 + beta3:
    let alpha3 = three_c.mul(&u3);
    let beta3 = Poly3Fp::zero(p).sub(&u3.pow(3).add(&one));

    let mut d0 = Poly3Fp::zero(p);
    let mut d1 = Poly3Fp::zero(p);
    let mut d2 = Poly3Fp::zero(p);
    for coeff in res_w2.iter().rev() {
        // (d0 + d1*w3 + d2*w3^2) * w3 + coeff
        //   = (d2*beta3 + coeff) + (d0 + d2*alpha3)*w3 + d1*w3^2
        let next_d0 = d2.mul(&beta3).add(coeff);
        let next_d1 = d0.add(&d2.mul(&alpha3));
        let next_d2 = d1;
        d0 = next_d0;
        d1 = next_d1;
        d2 = next_d2;
    }

    let n00 = d0.clone();
    let n01 = d1.clone();
    let n02 = d2.clone();
    let n10 = d2.mul(&beta3);
    let n11 = d0.add(&d2.mul(&alpha3));
    let n12 = d1.clone();
    let n20 = d1.mul(&beta3);
    let n21 = d2.mul(&beta3).add(&d1.mul(&alpha3));
    let n22 = d0.add(&d2.mul(&alpha3));

    let det2_p = |a: &Poly3Fp, b: &Poly3Fp, c: &Poly3Fp, d: &Poly3Fp| -> Poly3Fp {
        a.mul(d).sub(&b.mul(c))
    };
    let res_all = n00
        .mul(&det2_p(&n11, &n12, &n21, &n22))
        .sub(&n01.mul(&det2_p(&n10, &n12, &n20, &n22)))
        .add(&n02.mul(&det2_p(&n10, &n11, &n20, &n21)));

    // Recall we multiplied det by A1^3 before eliminating w2 and w3!
    // Look: det_orig = (1/A1) * (A1*w1 + A2*w2 + A3*w3), so eliminating A1*w1 introduced A1^(3*9) / A1^9?
    // Wait: F(w2,w3) = A1^3 * Resultant_{w1}(det_orig, w1^3 - ...)!
    // Taking Resultant_{w2} (deg 3) raises scalar A1^3 to (A1^3)^3 = A1^9, and Resultant_{w3} (deg 3)
    // raises that to (A1^9)^3 = A1^27! Plus the intrinsic discriminant factor (A1 * A2 * A3)^9!
    // Wait: in F(w2,w3), A1 appeared ONLY inside p1 = 3*c*u1*A1^2 and q1 = (u1^3+1)*A1^3, whereas
    // A2*w2 + A3*w3 had NO A1! Wait: F = A1^3 * (w1^3 - 3*c*u1*w1 + u1^3 + 1)|_{w1 = -(A2*w2+A3*w3)/A1}!
    // So F = A1^3 * R_1(w2, w3) where R_1 is the true resultant in w1!
    // Wait: R_1 had denominator A1^3 cleared, so R_1 IS F! Because Resultant_{w1}(A1*w1 + S, w1^3 + ...)
    // = (-1)^3 * A1^3 * ((-S/A1)^3 - 3*c*u1*(-S/A1) + u1^3 + 1) = -S^3 + 3*c*u1*A1^2*S + A1^3*(u1^3 + 1) = F!!
    // YES!! F IS ALREADY THE EXACT SYLVESTER RESULTANT IN w1 (NO EXTRA A1 FACTOR AT ALL)!!
    // So res_all = ((u1 - u2)*(u2 - u3)*(u3 - u1))^9 * const * S3_Hesse!
    let linear_factors = [a1, a2, a3];
    let mut cleaned = res_all;
    for lf in &linear_factors {
        let lf9 = lf.pow(9);
        cleaned = cleaned.div_exact_lex(&lf9);
    }
    cleaned
}

fn summarize_poly(
    model_id: &'static str,
    coord_deg: usize,
    parity_class: &'static str,
    poly: &Poly3Fp,
    valid_triples: &[(u64, u64, u64)],
    random_triples: &[(u64, u64, u64)],
) -> ModelCensusRow {
    let mdeg = poly.multidegree();
    let tdeg = poly.total_degree();
    let mcnt = poly.terms.len();

    let pts2: Vec<(i64, i64)> = poly
        .terms
        .keys()
        .map(|&(a, b, _)| (a as i64, b as i64))
        .collect();
    let pts3: Vec<(i64, i64, i64)> = poly
        .terms
        .keys()
        .map(|&(a, b, c)| (a as i64, b as i64, c as i64))
        .collect();
    let norm2 = convex_hull_2d_norm_area(&pts2);
    let norm3 = convex_hull_3d_norm_vol(&pts3);
    let (deg_seq, w) = poly.sa19_degree_sequence();

    let vanished = valid_triples
        .iter()
        .filter(|&&(z1, z2, z3)| poly.eval(z1, z2, z3) == 0)
        .count();
    let nonzero = random_triples
        .iter()
        .filter(|&&(z1, z2, z3)| poly.eval(z1, z2, z3) != 0)
        .count();

    ModelCensusRow {
        model_id,
        coord_deg,
        parity_class,
        multidegree: mdeg,
        total_degree: tdeg,
        monomial_count: mcnt,
        newton_2d_area: (norm2 as f64) / 2.0,
        newton_2d_norm_2fact: norm2,
        newton_3d_vol: (norm3 as f64) / 6.0,
        newton_3d_norm_3fact: norm3,
        sa19_degree_sequence: deg_seq,
        sa19_budget_w: w,
        form_lattice_reach_theory: 1.0 / (w as f64),
        univariate_hg_reach_theory: 1.0 / (mdeg[2] as f64),
        valid_triples_tested: valid_triples.len(),
        valid_triples_vanished: vanished,
        random_triples_tested: random_triples.len(),
        random_triples_nonzero: nonzero,
    }
}

pub fn run_panel1_census(seed: u64) -> Vec<ModelCensusRow> {
    let mut rng = SplitMix64::new(seed);
    let p = 65519u64; // 16-bit curve prime from SEEDS.json (p = 3 mod 4)
    let ed = EdCurve::new(p, 1, 19, 16447, 4);
    let mont = MontCurve::from_edwards(&ed);
    let weier = WeierCurve::from_montgomery(&mont);

    let mut ed_valid = Vec::new();
    let mut mont_valid = Vec::new();
    let mut weier_valid = Vec::new();
    let mut rand_triples = Vec::new();

    let g_ed = ed.find_prime_order_generator();
    for _ in 0..64 {
        let k1 = rng.next_range(ed.r - 2) + 1;
        let mut k2 = rng.next_range(ed.r - 2) + 1;
        if k2 == k1 || (k1 + k2).is_multiple_of(ed.r) {
            k2 = (k1 + 3) % (ed.r - 1) + 1;
        }
        let p1_ed = ed.scalar_mul_raw(k1, g_ed);
        let p2_ed = ed.scalar_mul_raw(k2, g_ed);
        let p3_ed = ed.neg(ed.add_raw(p1_ed, p2_ed));
        ed_valid.push((p1_ed.y, p2_ed.y, p3_ed.y));

        let p1_m = mont.map_edwards_pt(p1_ed).unwrap();
        let p2_m = mont.map_edwards_pt(p2_ed).unwrap();
        let p3_m = mont.map_edwards_pt(p3_ed).unwrap();
        mont_valid.push((p1_m.0, p2_m.0, p3_m.0));

        let p1_w = weier.map_montgomery_pt(Some(p1_m), &mont).unwrap();
        let p2_w = weier.map_montgomery_pt(Some(p2_m), &mont).unwrap();
        let p3_w = weier.map_montgomery_pt(Some(p3_m), &mont).unwrap();
        weier_valid.push((p1_w.0, p2_w.0, p3_w.0));

        rand_triples.push((
            rng.next_range(p),
            rng.next_range(p),
            rng.next_range(p),
        ));
    }

    // Special b=0 Weierstrass curve: Y^2 = X^3 + X over p = 65519 (p = 3 mod 4 => supersingular 4|#E, still valid group!)
    let weier_b0 = WeierCurve {
        p,
        a: 1,
        b: 0,
        r: ed.r,
    };
    let mut wb0_pts = Vec::new();
    let mut x_scan = 2u64;
    while wb0_pts.len() < 16 && x_scan < p {
        let rhs = mod_add(mod_pow(x_scan, 3, p), x_scan, p);
        if mod_pow(rhs, (p - 1) / 2, p) == 1 {
            let y = mod_pow(rhs, (p + 1) / 4, p);
            wb0_pts.push((x_scan, y));
        }
        x_scan += 1;
    }
    let mut wb0_valid = Vec::new();
    for i in 0..64 {
        let p1 = wb0_pts[i % wb0_pts.len()];
        let p2 = wb0_pts[(i * 3 + 1) % wb0_pts.len()];
        if p1.0 == p2.0 {
            continue;
        }
        if let Some(p12) = weier_b0.add_raw(Some(p1), Some(p2)) {
            wb0_valid.push((p1.0, p2.0, p12.0));
        }
    }

    // Jacobi Quartic (p = 65519, e = 2, d = 3): v^2 = 2*u^4 - 6*u^2 + 1
    let jq = JacobiQuarticCurve { p, e: 2, d: 3 };
    let jq_pts = jq.sample_points(20);
    let mut jqu_valid = Vec::new();
    let mut jqv_valid = Vec::new();
    for i in 0..64 {
        let p1 = jq_pts[i % jq_pts.len()];
        let p2 = jq_pts[(i * 5 + 2) % jq_pts.len()];
        if let Some(p12) = jq.add(p1, p2) {
            let p3 = jq.neg(p12);
            jqu_valid.push((p1.0, p2.0, p3.0));
            jqv_valid.push((p1.1, p2.1, p3.1));
        }
    }

    // Hesse Cubic (p = 65521 = 1 mod 3, c = 2): u^3 + w^3 + 1 = 6*u*w
    let p_h = 65521u64;
    let hesse = HesseCurve { p: p_h, c: 2 };
    let h_valid = hesse.sample_collinear_u_triples(64);
    let h_rand: Vec<(u64, u64, u64)> = (0..64)
        .map(|_| {
            (
                rng.next_range(p_h),
                rng.next_range(p_h),
                rng.next_range(p_h),
            )
        })
        .collect();

    let s3_w_gen = build_s3_weierstrass(p, weier.a, weier.b);
    let s3_w_b0 = build_s3_weierstrass(p, 1, 0);
    let s3_m = build_s3_montgomery(p, mont.a);
    let s3_ed = build_s3_edwards(p, ed.a, ed.d);
    let s3_jqu = build_s3_jacobi_quartic_u(p, jq.e, jq.d);
    let s3_jqv = build_s3_jacobi_quartic_v(p, jq.e, jq.d);
    let s3_hesse = build_s3_hesse_cubic_u(p_h, hesse.c);

    vec![
        summarize_poly(
            "weierstrass_x",
            2,
            "even_deg2_2O",
            &s3_w_gen,
            &weier_valid,
            &rand_triples,
        ),
        summarize_poly(
            "weierstrass_x_b0",
            2,
            "even_deg2_b0",
            &s3_w_b0,
            &wb0_valid,
            &rand_triples,
        ),
        summarize_poly(
            "montgomery_x",
            2,
            "even_deg2_2O_T2",
            &s3_m,
            &mont_valid,
            &rand_triples,
        ),
        summarize_poly(
            "twisted_edwards_y",
            2,
            "even_deg2_order4_poles",
            &s3_ed,
            &ed_valid,
            &rand_triples,
        ),
        summarize_poly(
            "jacobi_quartic_u",
            2,
            "odd_deg2_2torsion_poles",
            &s3_jqu,
            &jqu_valid,
            &rand_triples,
        ),
        summarize_poly(
            "jacobi_quartic_v",
            4,
            "even_deg4_E2_eigen",
            &s3_jqv,
            &jqv_valid,
            &rand_triples,
        ),
        summarize_poly(
            "hesse_cubic_u",
            3,
            "deg3_3torsion_poles",
            &s3_hesse,
            &h_valid,
            &h_rand,
        ),
    ]
}
