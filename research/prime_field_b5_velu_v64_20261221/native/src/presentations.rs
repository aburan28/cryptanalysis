//! Multivariate polynomial representation, Semaev `S_3`/`S_4` decomposition systems,
//! the 5 matched factor-base presentations (`velu_chain`, `xdbl_chain`, `squaring_chain`,
//! `flat_kernel_poly`, `random_split_poly`), and the independent exact Rust algebraic oracle.

use crate::curve::{Curve, Point, VeluTower};
use crate::fp::{Fp, FpCounter, PolyFp};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PresentationKind {
    VeluChain,
    XdblChain,
    SquaringChain,
    FlatKernelPoly,
    RandomSplitPoly,
}

impl PresentationKind {
    pub const ALL: [PresentationKind; 5] = [
        PresentationKind::VeluChain,
        PresentationKind::XdblChain,
        PresentationKind::SquaringChain,
        PresentationKind::FlatKernelPoly,
        PresentationKind::RandomSplitPoly,
    ];

    pub fn slug(self) -> &'static str {
        match self {
            PresentationKind::VeluChain => "velu_chain",
            PresentationKind::XdblChain => "xdbl_chain",
            PresentationKind::SquaringChain => "squaring_chain",
            PresentationKind::FlatKernelPoly => "flat_kernel_poly",
            PresentationKind::RandomSplitPoly => "random_split_poly",
        }
    }
}

/// Sparse multivariate term: `coeff * prod_j vars[var_idx]^{exp}`.
#[derive(Debug, Clone)]
pub struct MultiTerm {
    pub coeff: u64,
    pub mono: Vec<(usize, u32)>, // sorted by var index, positive exponents only
}

#[derive(Debug, Clone, Default)]
pub struct MultiPoly {
    pub terms: Vec<MultiTerm>,
}

impl MultiPoly {
    pub fn constant(c: u64, p: u64) -> Self {
        let cm = c % p;
        if cm == 0 {
            Self { terms: Vec::new() }
        } else {
            Self {
                terms: vec![MultiTerm {
                    coeff: cm,
                    mono: Vec::new(),
                }],
            }
        }
    }

    pub fn var(idx: usize) -> Self {
        Self {
            terms: vec![MultiTerm {
                coeff: 1,
                mono: vec![(idx, 1)],
            }],
        }
    }

    fn normalize(&mut self, fp: Fp, cnt: &mut FpCounter) {
        for t in &mut self.terms {
            t.mono.sort_by_key(|&(v, _)| v);
            let mut merged: Vec<(usize, u32)> = Vec::with_capacity(t.mono.len());
            for &(v, e) in &t.mono {
                if e == 0 {
                    continue;
                }
                if let Some(last) = merged.last_mut() {
                    if last.0 == v {
                        last.1 += e;
                        continue;
                    }
                }
                merged.push((v, e));
            }
            t.mono = merged;
            t.coeff %= fp.p;
        }
        self.terms.sort_by(|a, b| a.mono.cmp(&b.mono));
        let mut out: Vec<MultiTerm> = Vec::with_capacity(self.terms.len());
        for t in self.terms.drain(..) {
            if t.coeff == 0 {
                continue;
            }
            if let Some(last) = out.last_mut() {
                if last.mono == t.mono {
                    last.coeff = fp.add(last.coeff, t.coeff, cnt);
                    continue;
                }
            }
            out.push(t);
        }
        out.retain(|t| t.coeff != 0);
        self.terms = out;
    }

    pub fn add(&self, other: &Self, fp: Fp, cnt: &mut FpCounter) -> Self {
        let mut terms = Vec::with_capacity(self.terms.len() + other.terms.len());
        terms.extend(self.terms.iter().cloned());
        terms.extend(other.terms.iter().cloned());
        let mut res = Self { terms };
        res.normalize(fp, cnt);
        res
    }

    pub fn sub(&self, other: &Self, fp: Fp, cnt: &mut FpCounter) -> Self {
        let mut terms = Vec::with_capacity(self.terms.len() + other.terms.len());
        terms.extend(self.terms.iter().cloned());
        for t in &other.terms {
            terms.push(MultiTerm {
                coeff: fp.neg(t.coeff, cnt),
                mono: t.mono.clone(),
            });
        }
        let mut res = Self { terms };
        res.normalize(fp, cnt);
        res
    }

    pub fn scale(&self, s: u64, fp: Fp, cnt: &mut FpCounter) -> Self {
        let sm = s % fp.p;
        if sm == 0 {
            return Self::default();
        }
        let terms = self
            .terms
            .iter()
            .map(|t| MultiTerm {
                coeff: fp.mul(t.coeff, sm, cnt),
                mono: t.mono.clone(),
            })
            .collect();
        let mut res = Self { terms };
        res.normalize(fp, cnt);
        res
    }

    pub fn mul(&self, other: &Self, fp: Fp, cnt: &mut FpCounter) -> Self {
        if self.terms.is_empty() || other.terms.is_empty() {
            return Self::default();
        }
        let mut terms = Vec::with_capacity(self.terms.len() * other.terms.len());
        for a in &self.terms {
            for b in &other.terms {
                let mut mono = Vec::with_capacity(a.mono.len() + b.mono.len());
                mono.extend_from_slice(&a.mono);
                mono.extend_from_slice(&b.mono);
                terms.push(MultiTerm {
                    coeff: fp.mul(a.coeff, b.coeff, cnt),
                    mono,
                });
            }
        }
        let mut res = Self { terms };
        res.normalize(fp, cnt);
        res
    }

    pub fn from_univariate(poly: &PolyFp, var_idx: usize, p: u64) -> Self {
        let mut terms = Vec::new();
        for (deg, &coef) in poly.coeffs.iter().enumerate() {
            let cm = coef % p;
            if cm == 0 {
                continue;
            }
            let mono = if deg == 0 {
                Vec::new()
            } else {
                vec![(var_idx, deg as u32)]
            };
            terms.push(MultiTerm { coeff: cm, mono });
        }
        Self { terms }
    }

    pub fn to_msolve(&self, names: &[String]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for t in &self.terms {
            if t.mono.is_empty() {
                parts.push(t.coeff.to_string());
            } else {
                let mut factors = Vec::with_capacity(t.mono.len() + 1);
                if t.coeff != 1 {
                    factors.push(t.coeff.to_string());
                }
                for &(v, e) in &t.mono {
                    if e == 1 {
                        factors.push(names[v].clone());
                    } else {
                        factors.push(format!("{}^{}", names[v], e));
                    }
                }
                parts.push(factors.join("*"));
            }
        }
        parts.join(" + ")
    }
}

#[derive(Debug, Clone)]
pub struct PolySystem {
    pub p: u64,
    pub var_names: Vec<String>,
    pub eqs: Vec<MultiPoly>,
}

impl PolySystem {
    pub fn to_msolve_input(&self) -> String {
        let mut s = String::new();
        s.push_str(&self.var_names.join(", "));
        s.push('\n');
        s.push_str(&self.p.to_string());
        s.push('\n');
        let rendered: Vec<String> = self.eqs.iter().map(|e| e.to_msolve(&self.var_names)).collect();
        s.push_str(&rendered.join(",\n"));
        s.push('\n');
        s
    }
}

/// Evaluate Semaev `S_3(x1, x2, x3)` directly in `F_p`.
pub fn eval_s3(curve: Curve, x1: u64, x2: u64, x3: u64, c: &mut FpCounter) -> u64 {
    let fp = curve.fp();
    let diff12 = fp.sub(x1, x2, c);
    let term_z2 = fp.mul(fp.sqr(diff12, c), fp.sqr(x3, c), c);

    let sum12 = fp.add(x1, x2, c);
    let prod12 = fp.mul(x1, x2, c);
    let inner = fp.add(
        fp.mul(sum12, fp.add(prod12, curve.a, c), c),
        fp.add(curve.b, curve.b, c),
        c,
    );
    let two_inner = fp.add(inner, inner, c);
    let term_z1 = fp.mul(two_inner, x3, c);

    let pm_a = fp.sub(prod12, curve.a, c);
    let four_b = fp.mul(4 % curve.p, curve.b, c);
    let term_z0 = fp.sub(fp.sqr(pm_a, c), fp.mul(four_b, sum12, c), c);

    fp.add(fp.sub(term_z2, term_z1, c), term_z0, c)
}

/// Build `S_3(X, Y, Z)` where `X`, `Y` are `MultiPoly` expressions and `Z` is either a variable or a constant.
pub fn build_s3_poly(
    curve: Curve,
    px: &MultiPoly,
    py: &MultiPoly,
    pz: &MultiPoly,
    c: &mut FpCounter,
) -> MultiPoly {
    let fp = curve.fp();
    let ca = MultiPoly::constant(curve.a, curve.p);
    let cb = MultiPoly::constant(curve.b, curve.p);

    let diff_xy = px.sub(py, fp, c);
    let diff_sq = diff_xy.mul(&diff_xy, fp, c);
    let pz_sq = pz.mul(pz, fp, c);
    let t2 = diff_sq.mul(&pz_sq, fp, c);

    let sum_xy = px.add(py, fp, c);
    let prod_xy = px.mul(py, fp, c);
    let xy_plus_a = prod_xy.add(&ca, fp, c);
    let two_b = cb.scale(2, fp, c);
    let mid = sum_xy.mul(&xy_plus_a, fp, c).add(&two_b, fp, c).scale(2, fp, c);
    let t1 = mid.mul(pz, fp, c);

    let xy_minus_a = prod_xy.sub(&ca, fp, c);
    let sq0 = xy_minus_a.mul(&xy_minus_a, fp, c);
    let four_b_sum = sum_xy.scale(fp.mul(4 % curve.p, curve.b, c), fp, c);
    let t0 = sq0.sub(&four_b_sum, fp, c);

    t2.sub(&t1, fp, c).add(&t0, fp, c)
}

/// Univariate `S_3(x1, x2, W) in F_p[W]` for fixed `x1, x2 in F_p` (used by the exact `S_4` oracle
/// and by the Arm 2 algebraic `S_3` decomposition oracle).
pub fn s3_univariate_in_third(curve: Curve, x1: u64, x2: u64, c: &mut FpCounter) -> PolyFp {
    let fp = curve.fp();
    let diff = fp.sub(x1, x2, c);
    let c2 = fp.sqr(diff, c);
    let sum12 = fp.add(x1, x2, c);
    let prod12 = fp.mul(x1, x2, c);
    let inner = fp.add(
        fp.mul(sum12, fp.add(prod12, curve.a, c), c),
        fp.add(curve.b, curve.b, c),
        c,
    );
    let c1 = fp.neg(fp.add(inner, inner, c), c);
    let pm_a = fp.sub(prod12, curve.a, c);
    let four_b = fp.mul(4 % curve.p, curve.b, c);
    let c0 = fp.sub(fp.sqr(pm_a, c), fp.mul(four_b, sum12, c), c);
    PolyFp::from_vec(vec![c0, c1, c2], curve.p)
}

/// Exact independent Rust oracle over algebraic closure `bar(F_p)`:
/// returns `(is_sat, closure_solution_count_with_w_multiplicity)`.
/// Because `base subset F_p`, every `bar(F_p)` solution has `x_1..x_m in base`, and for `m = 3`
/// (`S_3(x1, x2, w) = 0, S_3(w, x3, xR) = 0`) a tuple `(x1, x2, x3)` extends to `w in bar(F_p)`
/// iff `deg(gcd(S_3(x1, x2, W), S_3(W, x3, xR))) >= 1`!
pub fn exact_oracle_closure_count(
    curve: Curve,
    arity_m: usize,
    base: &[u64],
    x_target: u64,
    c: &mut FpCounter,
) -> (bool, u64) {
    let fp = curve.fp();
    let mut count = 0u64;
    if arity_m == 2 {
        for &x1 in base {
            for &x2 in base {
                if eval_s3(curve, x1, x2, x_target, c) == 0 {
                    count += 1;
                }
            }
        }
    } else if arity_m == 3 {
        // Precompute `f2[idx3] = S_3(W, x3, x_target)` for each `x3 in base`
        let f2s: Vec<PolyFp> = base
            .iter()
            .map(|&x3| s3_univariate_in_third(curve, x3, x_target, c))
            .collect();
        for (i1, &x1) in base.iter().enumerate() {
            for &x2 in &base[i1..] {
                let f1 = s3_univariate_in_third(curve, x1, x2, c);
                let sym_mult = if x1 == x2 { 1u64 } else { 2u64 };
                for f2 in &f2s {
                    let g = f1.gcd(f2, fp, c);
                    if let Some(d) = g.degree() {
                        if d >= 1 {
                            count += sym_mult * (d as u64);
                        }
                    }
                }
            }
        }
    } else {
        panic!("unsupported arity_m={}", arity_m);
    }
    (count > 0, count)
}

/// Construct one of the 5 matched factor-base polynomial systems on `S_3` (`arity_m = 2`)
/// or `S_4` (`arity_m = 3`), charging every polynomial construction field operation into `cnt`.
#[allow(clippy::too_many_arguments)]
pub fn build_presentation_system(
    kind: PresentationKind,
    tower: &VeluTower,
    arity_m: usize,
    k: usize,
    ck: u64,
    sq_alpha: u64,
    velu_coset: &[u64],
    rand_coset: &[u64],
    x_target: u64,
    cnt: &mut FpCounter,
) -> PolySystem {
    let curve = tower.curve;
    let fp = curve.fp();
    let p = curve.p;
    let mut names = Vec::new();
    let w_idx = if arity_m == 3 {
        names.push("w".to_string());
        Some(0usize)
    } else {
        None
    };
    let mut x_indices = Vec::with_capacity(arity_m);
    for i in 1..=arity_m {
        x_indices.push(names.len());
        names.push(format!("x{}", i));
    }

    let mut eqs = Vec::new();
    let p_target = MultiPoly::constant(x_target, p);
    if arity_m == 2 {
        let px1 = MultiPoly::var(x_indices[0]);
        let px2 = MultiPoly::var(x_indices[1]);
        eqs.push(build_s3_poly(curve, &px1, &px2, &p_target, cnt));
    } else {
        let pw = MultiPoly::var(w_idx.unwrap());
        let px1 = MultiPoly::var(x_indices[0]);
        let px2 = MultiPoly::var(x_indices[1]);
        let px3 = MultiPoly::var(x_indices[2]);
        eqs.push(build_s3_poly(curve, &px1, &px2, &pw, cnt));
        eqs.push(build_s3_poly(curve, &pw, &px3, &p_target, cnt));
    }

    match kind {
        PresentationKind::VeluChain => {
            assert!(k >= 2);
            let cx0 = MultiPoly::constant(tower.x0, p);
            for (i, &xi) in x_indices.iter().enumerate() {
                let mut u_vars = Vec::with_capacity(k - 1);
                for j in 1..k {
                    u_vars.push(names.len());
                    names.push(format!("u{}_{}", i + 1, j));
                }
                for j in 0..k {
                    let (aj, bj) = tower.steps[j];
                    let u_cur = if j == 0 {
                        MultiPoly::var(xi).sub(&cx0, fp, cnt)
                    } else {
                        MultiPoly::var(u_vars[j - 1])
                    };
                    let u_nxt = if j + 1 < k {
                        MultiPoly::var(u_vars[j])
                    } else {
                        MultiPoly::constant(ck, p)
                    };
                    // u_nxt * u_cur - (u_cur^2 + A_j * u_cur + B_j) = 0
                    let lhs = u_nxt.mul(&u_cur, fp, cnt);
                    let u_sq = u_cur.mul(&u_cur, fp, cnt);
                    let a_u = u_cur.scale(aj, fp, cnt);
                    let cbj = MultiPoly::constant(bj, p);
                    let rhs = u_sq.add(&a_u, fp, cnt).add(&cbj, fp, cnt);
                    eqs.push(lhs.sub(&rhs, fp, cnt));
                }
            }
        }
        PresentationKind::XdblChain => {
            let r = k / 2;
            let odd = !k.is_multiple_of(2);
            let scale = fp.pow_counted(4 % p, r as u64, cnt);
            let inv_scale = fp.inv(scale, cnt).expect("4^r invertible");
            let c_scaled = fp.mul(ck % p, inv_scale, cnt);

            let ca = MultiPoly::constant(curve.a, p);
            let cb = MultiPoly::constant(curve.b, p);
            let cx0 = MultiPoly::constant(tower.x0, p);

            for (i, &xi) in x_indices.iter().enumerate() {
                let num_aux = if odd { r } else { r.saturating_sub(1) };
                let mut z_vars = Vec::with_capacity(num_aux);
                for s in 1..=num_aux {
                    z_vars.push(names.len());
                    names.push(format!("z{}_{}", i + 1, s));
                }
                for s in 0..r {
                    let z_cur = if s == 0 {
                        MultiPoly::var(xi)
                    } else {
                        MultiPoly::var(z_vars[s - 1])
                    };
                    let z_nxt = if s < num_aux {
                        MultiPoly::var(z_vars[s])
                    } else {
                        // Even k terminal coordinate: z_r = x0 + 4^{-r} c_k
                        MultiPoly::constant(fp.add(tower.x0, c_scaled, cnt), p)
                    };
                    // 4 * (z_cur^3 + a * z_cur + b) * z_nxt - ((z_cur^2 - a)^2 - 8 * b * z_cur) = 0
                    let z2 = z_cur.mul(&z_cur, fp, cnt);
                    let z3 = z2.mul(&z_cur, fp, cnt);
                    let az = z_cur.scale(curve.a, fp, cnt);
                    let cubic = z3.add(&az, fp, cnt).add(&cb, fp, cnt).scale(4, fp, cnt);
                    let lhs = cubic.mul(&z_nxt, fp, cnt);

                    let z2_ma = z2.sub(&ca, fp, cnt);
                    let quart = z2_ma.mul(&z2_ma, fp, cnt);
                    let eight_b = fp.mul(8 % p, curve.b, cnt);
                    let lin = z_cur.scale(eight_b, fp, cnt);
                    let rhs = quart.sub(&lin, fp, cnt);
                    eqs.push(lhs.sub(&rhs, fp, cnt));
                }
                if odd {
                    let z_last = if r == 0 {
                        MultiPoly::var(xi)
                    } else {
                        MultiPoly::var(z_vars[r - 1])
                    };
                    let u_last = z_last.sub(&cx0, fp, cnt);
                    let (a0, b0) = tower.steps[0];
                    let lhs = u_last.scale(c_scaled, fp, cnt);
                    let rhs = u_last
                        .mul(&u_last, fp, cnt)
                        .add(&u_last.scale(a0, fp, cnt), fp, cnt)
                        .add(&MultiPoly::constant(b0, p), fp, cnt);
                    eqs.push(lhs.sub(&rhs, fp, cnt));
                }
            }
        }
        PresentationKind::SquaringChain => {
            assert!(k >= 2);
            let c_sq = fp.pow_counted(sq_alpha, 1u64 << k, cnt);
            let cc_sq = MultiPoly::constant(c_sq, p);
            for (i, &xi) in x_indices.iter().enumerate() {
                let mut q_vars = Vec::with_capacity(k - 1);
                for j in 1..k {
                    q_vars.push(names.len());
                    names.push(format!("q{}_{}", i + 1, j));
                }
                let px = MultiPoly::var(xi);
                let pq1 = MultiPoly::var(q_vars[0]);
                eqs.push(pq1.sub(&px.mul(&px, fp, cnt), fp, cnt));
                for j in 1..(k - 1) {
                    let cur = MultiPoly::var(q_vars[j - 1]);
                    let nxt = MultiPoly::var(q_vars[j]);
                    eqs.push(nxt.sub(&cur.mul(&cur, fp, cnt), fp, cnt));
                }
                let plast = MultiPoly::var(q_vars[k - 2]);
                eqs.push(plast.mul(&plast, fp, cnt).sub(&cc_sq, fp, cnt));
            }
        }
        PresentationKind::FlatKernelPoly => {
            let lv = PolyFp::from_roots(velu_coset, fp, cnt);
            for &xi in &x_indices {
                eqs.push(MultiPoly::from_univariate(&lv, xi, p));
            }
        }
        PresentationKind::RandomSplitPoly => {
            let lrand = PolyFp::from_roots(rand_coset, fp, cnt);
            for &xi in &x_indices {
                eqs.push(MultiPoly::from_univariate(&lrand, xi, p));
            }
        }
    }

    PolySystem {
        p,
        var_names: names,
        eqs,
    }
}

/// Build the multiplicative coset `V_sq = { alpha * omega_{2^k}^j : j = 0..2^k-1 }`
/// and return `(sorted_coset, on_curve_points)`.
pub fn build_squaring_coset(
    curve: Curve,
    omega64: u64,
    sq_alpha: u64,
    k: usize,
) -> (Vec<u64>, Vec<Point>) {
    let fp = curve.fp();
    let mut c = FpCounter::default();
    let step = fp.pow_counted(omega64, (64usize >> k) as u64, &mut c);
    let mut coset = Vec::with_capacity(1usize << k);
    let mut cur = 1u64;
    for _ in 0..(1usize << k) {
        coset.push(fp.mul(sq_alpha, cur, &mut c));
        cur = fp.mul(cur, step, &mut c);
    }
    coset.sort_unstable();
    coset.dedup();
    assert_eq!(coset.len(), 1usize << k, "squaring coset size mismatch");
    let on_curve: Vec<Point> = coset
        .iter()
        .filter_map(|&x| curve.lift_x(x, &mut c))
        .collect();
    (coset, on_curve)
}
