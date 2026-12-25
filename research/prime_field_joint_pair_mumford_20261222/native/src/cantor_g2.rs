//! Genus-2 Degree-5 Hyperelliptic Cantor Arithmetic (`C : y^2 = f_5(x)` over `F_p`),
//! Planted Homomorphic Genus-2 Cantor DLP Control (`[x]D_0 = D_target`),
//! and Non-Isogenous Joint-Pair Mumford Encoding `(P_1, P_2) -> D(P_1, P_2) = (u(x), v(x))`
//! Homomorphism / Mutual-Information / Correlation Probe.

use std::collections::HashMap;
use std::time::Instant;

use crate::fp_ec::{
    mod_add, Curve, Fp, OpCounters, QuadraticPairTable, Relation, SolveOutcome, SparseEchelon,
    SplitMix64,
};

/// Univariate polynomial over `F_p` stored low-to-high (`coeffs[i]` is `x^i`), trimmed so top coeff != 0.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PolyFp {
    pub coeffs: Vec<u64>,
}

impl PolyFp {
    pub fn zero() -> Self {
        Self { coeffs: Vec::new() }
    }

    pub fn one() -> Self {
        Self { coeffs: vec![1] }
    }

    pub fn from_coeffs(fp: &Fp, mut coeffs: Vec<u64>) -> Self {
        for x in &mut coeffs {
            *x %= fp.p;
        }
        while coeffs.last() == Some(&0) {
            coeffs.pop();
        }
        Self { coeffs }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.coeffs.is_empty()
    }

    #[inline]
    pub fn deg(&self) -> isize {
        (self.coeffs.len() as isize) - 1
    }

    #[inline]
    pub fn eval(&self, fp: &Fp, x: u64, c: &mut OpCounters) -> u64 {
        let mut acc = 0u64;
        for &coef in self.coeffs.iter().rev() {
            acc = fp.add(fp.mul(acc, x, c), coef);
        }
        acc
    }

    pub fn add(&self, fp: &Fp, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp.add(a, b));
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        Self { coeffs: out }
    }

    pub fn sub(&self, fp: &Fp, rhs: &Self) -> Self {
        let n = self.coeffs.len().max(rhs.coeffs.len());
        let mut out = Vec::with_capacity(n);
        for i in 0..n {
            let a = self.coeffs.get(i).copied().unwrap_or(0);
            let b = rhs.coeffs.get(i).copied().unwrap_or(0);
            out.push(fp.sub(a, b));
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        Self { coeffs: out }
    }

    pub fn neg(&self, fp: &Fp) -> Self {
        let out = self.coeffs.iter().map(|&x| fp.neg(x)).collect();
        Self { coeffs: out }
    }

    pub fn mul(&self, fp: &Fp, rhs: &Self, c: &mut OpCounters) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero();
        }
        let mut out = vec![0u64; self.coeffs.len() + rhs.coeffs.len() - 1];
        for (i, &ai) in self.coeffs.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.coeffs.iter().enumerate() {
                if bj == 0 {
                    continue;
                }
                let p = fp.mul(ai, bj, c);
                out[i + j] = fp.add(out[i + j], p);
            }
        }
        while out.last() == Some(&0) {
            out.pop();
        }
        Self { coeffs: out }
    }

    pub fn make_monic(&self, fp: &Fp, c: &mut OpCounters) -> Self {
        let Some(&lead) = self.coeffs.last() else {
            return Self::zero();
        };
        if lead == 1 {
            return self.clone();
        }
        let inv_l = fp.inv(lead, c);
        let out = self.coeffs.iter().map(|&x| fp.mul(x, inv_l, c)).collect();
        Self { coeffs: out }
    }

    pub fn divmod(&self, fp: &Fp, den: &Self, c: &mut OpCounters) -> (Self, Self) {
        assert!(!den.is_zero(), "PolyFp::divmod by zero");
        let mut rem = self.coeffs.clone();
        if rem.len() < den.coeffs.len() {
            return (Self::zero(), Self { coeffs: rem });
        }
        let lead_den = *den.coeffs.last().unwrap();
        let inv_lead = if lead_den == 1 {
            1
        } else {
            fp.inv(lead_den, c)
        };
        let mut quo = vec![0u64; rem.len() - den.coeffs.len() + 1];
        while rem.len() >= den.coeffs.len() {
            let top = *rem.last().unwrap();
            let shift = rem.len() - den.coeffs.len();
            if top != 0 {
                let q_coef = if inv_lead == 1 {
                    top
                } else {
                    fp.mul(top, inv_lead, c)
                };
                quo[shift] = q_coef;
                for (i, &di) in den.coeffs.iter().enumerate() {
                    if di != 0 {
                        let sub_v = fp.mul(q_coef, di, c);
                        rem[shift + i] = fp.sub(rem[shift + i], sub_v);
                    }
                }
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        while quo.last() == Some(&0) {
            quo.pop();
        }
        (Self { coeffs: quo }, Self { coeffs: rem })
    }

    /// Monic extended GCD returning `(g, s, t)` such that `s * a + t * b == g`.
    pub fn xgcd(fp: &Fp, a: &Self, b: &Self, c: &mut OpCounters) -> (Self, Self, Self) {
        let mut old_r = a.clone();
        let mut r = b.clone();
        let mut old_s = Self::one();
        let mut s = Self::zero();
        let mut old_t = Self::zero();
        let mut t = Self::one();

        while !r.is_zero() {
            let (quo, rem) = old_r.divmod(fp, &r, c);
            old_r = r;
            r = rem;
            let next_s = old_s.sub(fp, &quo.mul(fp, &s, c));
            old_s = s;
            s = next_s;
            let next_t = old_t.sub(fp, &quo.mul(fp, &t, c));
            old_t = t;
            t = next_t;
        }
        let lead = *old_r.coeffs.last().expect("xgcd(0, 0)");
        if lead == 1 {
            return (old_r, old_s, old_t);
        }
        let inv_l = fp.inv(lead, c);
        let scale = |poly: Self, c: &mut OpCounters| -> Self {
            let coeffs = poly.coeffs.into_iter().map(|v| fp.mul(v, inv_l, c)).collect();
            Self::from_coeffs(fp, coeffs)
        };
        (
            scale(old_r, c),
            scale(old_s, c),
            scale(old_t, c),
        )
    }

    pub fn derivative(&self, fp: &Fp) -> Self {
        if self.coeffs.len() <= 1 {
            return Self::zero();
        }
        let mut out = Vec::with_capacity(self.coeffs.len() - 1);
        for (i, &ci) in self.coeffs.iter().enumerate().skip(1) {
            let deg_i = (i as u64) % fp.p;
            out.push(fp.reduce_prod(ci * deg_i));
        }
        Self::from_coeffs(fp, out)
    }
}

/// Reduced genus-2 Mumford divisor `(u(x), v(x))` with `u` monic, `deg u <= 2`, `deg v < deg u`, `u | (v^2 - f_5)`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MumfordDivG2 {
    pub u: PolyFp,
    pub v: PolyFp,
}

impl MumfordDivG2 {
    pub fn identity() -> Self {
        Self {
            u: PolyFp::one(),
            v: PolyFp::zero(),
        }
    }

    pub fn is_identity(&self) -> bool {
        self.u.coeffs == [1] && self.v.is_zero()
    }
}

/// Degree-5 imaginary hyperelliptic curve `C : y^2 = f_5(x)` over `F_p`.
#[derive(Clone, Debug)]
pub struct HyperellipticG2 {
    pub fp: Fp,
    pub f5: PolyFp,
}

impl HyperellipticG2 {
    pub fn new(p: u64, f5_coeffs: Vec<u64>) -> Self {
        let fp = Fp::new(p);
        let f5 = PolyFp::from_coeffs(&fp, f5_coeffs);
        assert_eq!(f5.deg(), 5);
        assert_eq!(*f5.coeffs.last().unwrap(), 1);
        Self { fp, f5 }
    }

    pub fn is_smooth(&self, c: &mut OpCounters) -> bool {
        let df = self.f5.derivative(&self.fp);
        let (g, _, _) = PolyFp::xgcd(&self.fp, &self.f5, &df, c);
        g.deg() == 0
    }

    pub fn is_valid_divisor(&self, d: &MumfordDivG2) -> bool {
        let mut c = OpCounters::default();
        if d.u.is_zero() || *d.u.coeffs.last().unwrap() != 1 || d.u.deg() > 2 || d.v.deg() >= d.u.deg() {
            return false;
        }
        let v2_minus_f = d.v.mul(&self.fp, &d.v, &mut c).sub(&self.fp, &self.f5);
        let (_, rem) = v2_minus_f.divmod(&self.fp, &d.u, &mut c);
        rem.is_zero()
    }

    /// Encodes two affine points `(x1, y1), (x2, y2)` on `C(F_p)` into `(P_1 - inf) + (P_2 - inf)`.
    pub fn divisor_from_pair(
        &self,
        p1: (u64, u64),
        p2: (u64, u64),
        c: &mut OpCounters,
    ) -> MumfordDivG2 {
        let fp = &self.fp;
        let (x1, y1) = p1;
        let (x2, y2) = p2;
        if x1 == x2 {
            if fp.add(y1, y2) == 0 {
                return MumfordDivG2::identity();
            }
            // Tangent divisor at (x1, y1): u(x) = (x - x1)^2, v(x) = y1 + (f5'(x1)/(2*y1))*(x - x1)
            let df = self.f5.derivative(fp);
            let df_x1 = df.eval(fp, x1, c);
            let slope = fp.mul(df_x1, fp.inv(fp.dbl(y1), c), c);
            let u1 = fp.neg(fp.dbl(x1));
            let u0 = fp.sqr(x1, c);
            let v0 = fp.sub(y1, fp.mul(slope, x1, c));
            return MumfordDivG2 {
                u: PolyFp::from_coeffs(fp, vec![u0, u1, 1]),
                v: PolyFp::from_coeffs(fp, vec![v0, slope]),
            };
        }
        let u1 = fp.neg(fp.add(x1, x2));
        let u0 = fp.mul(x1, x2, c);
        let v1 = fp.mul(fp.sub(y1, y2), fp.inv(fp.sub(x1, x2), c), c);
        let v0 = fp.sub(y1, fp.mul(v1, x1, c));
        MumfordDivG2 {
            u: PolyFp::from_coeffs(fp, vec![u0, u1, 1]),
            v: PolyFp::from_coeffs(fp, vec![v0, v1]),
        }
    }

    /// Full Cantor composition + reduction on `Jac(C)(F_p)` (`g = 2`).
    pub fn add(&self, d1: &MumfordDivG2, d2: &MumfordDivG2, c: &mut OpCounters) -> MumfordDivG2 {
        if d1.is_identity() {
            return d2.clone();
        }
        if d2.is_identity() {
            return d1.clone();
        }
        let fp = &self.fp;
        let (g1, e1, e2) = PolyFp::xgcd(fp, &d1.u, &d2.u, c);
        let v_sum = d1.v.add(fp, &d2.v);
        let (g, c1, c2) = if v_sum.is_zero() {
            (g1, PolyFp::one(), PolyFp::zero())
        } else {
            PolyFp::xgcd(fp, &g1, &v_sum, c)
        };
        let s1 = c1.mul(fp, &e1, c);
        let s2 = c1.mul(fp, &e2, c);
        let s3 = c2;

        let (u1_g, _) = d1.u.divmod(fp, &g, c);
        let (u2_g, _) = d2.u.divmod(fp, &g, c);
        let mut u = u1_g.mul(fp, &u2_g, c);

        let t1 = s1.mul(fp, &d1.u, c).mul(fp, &d2.v, c);
        let t2 = s2.mul(fp, &d2.u, c).mul(fp, &d1.v, c);
        let v1v2_plus_f = d1.v.mul(fp, &d2.v, c).add(fp, &self.f5);
        let t3 = s3.mul(fp, &v1v2_plus_f, c);
        let num_v = t1.add(fp, &t2).add(fp, &t3);
        let (v_div_g, _) = num_v.divmod(fp, &g, c);
        let (_, mut v) = v_div_g.divmod(fp, &u, c);

        while u.deg() > 2 {
            let f_minus_v2 = self.f5.sub(fp, &v.mul(fp, &v, c));
            let (u_next, rem) = f_minus_v2.divmod(fp, &u, c);
            debug_assert!(rem.is_zero());
            u = u_next.make_monic(fp, c);
            let (_, v_next) = v.neg(fp).divmod(fp, &u, c);
            v = v_next;
        }
        u = u.make_monic(fp, c);
        MumfordDivG2 { u, v }
    }

    pub fn mul(&self, mut k: u64, base: &MumfordDivG2, c: &mut OpCounters) -> MumfordDivG2 {
        let mut acc = MumfordDivG2::identity();
        let mut cur = base.clone();
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(&acc, &cur, c);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add(&cur, &cur, c);
            }
        }
        acc
    }
}

/// Cold blind solver for the Planted Homomorphic Genus-2 Cantor Control:
/// Recovers `x mod jac_order_r` from `(D_0, D_target = [x] D_0)` on `C : y^2 = x^5 + c1*x + c0` over `F_q`.
#[allow(clippy::too_many_arguments)]
pub fn solve_planted_g2_cantor_ctrl(
    q: u64,
    c1: u64,
    c0: u64,
    jac_order_r: u64,
    fb_b: usize,
    d0: &MumfordDivG2,
    d_target: &MumfordDivG2,
    seed: u64,
) -> SolveOutcome {
    let t0 = Instant::now();
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let curve = HyperellipticG2::new(q, vec![c0, c1, 0, 0, 0, 1]);
    let fp = curve.fp;

    // 1. Build folded genus-2 factor base B_C = {(x_j, +y_j)} of size fb_b
    let mut fb_xs = Vec::with_capacity(fb_b);
    let mut fb_map: HashMap<u64, (usize, u64)> = HashMap::with_capacity(fb_b);
    let mut deg1_lookup: HashMap<u64, (usize, u64)> = HashMap::with_capacity(fb_b);
    for x in 1..q {
        let rhs = curve.f5.eval(&fp, x, &mut c);
        if rhs == 0 {
            continue;
        }
        if let Some(y) = fp.sqrt(rhs, &mut c) {
            let col = fb_xs.len();
            fb_xs.push(x);
            fb_map.insert(x, (col, y));
            deg1_lookup.insert(x, (col, y));
            if fb_xs.len() == fb_b {
                break;
            }
        }
    }
    let fb_cols = fb_xs.len();
    let pair_table = QuadraticPairTable::build(&fp, &fb_xs, &mut c);

    // 2. Cantor random-walk relation collection with deterministic cycle escape
    let mut echelon = SparseEchelon::new(jac_order_r);
    let mut trials = 0u64;
    let mut relations = 0u64;

    let reseed = |rng: &mut SplitMix64, c: &mut OpCounters| {
        let a0 = rng.next_range(1, jac_order_r);
        let b0 = rng.next_range(1, jac_order_r);
        let mut sa = rng.next_range(1, jac_order_r);
        let mut sb = rng.next_range(1, jac_order_r);
        let cur = curve.add(
            &curve.mul(a0, d0, c),
            &curve.mul(b0, d_target, c),
            c,
        );
        let step = loop {
            let sp = curve.add(
                &curve.mul(sa, d0, c),
                &curve.mul(sb, d_target, c),
                c,
            );
            if !sp.is_identity() {
                break sp;
            }
            sa = rng.next_range(1, jac_order_r);
            sb = rng.next_range(1, jac_order_r);
        };
        (a0, b0, sa, sb, cur, step)
    };

    let (mut cur_a, mut cur_b, mut step_a, mut step_b, mut cur_d, mut step_d) =
        reseed(&mut rng, &mut c);
    let mut walk_age = 0u64;
    let walk_cap = 2_048u64;

    loop {
        if walk_age >= walk_cap {
            (cur_a, cur_b, step_a, step_b, cur_d, step_d) = reseed(&mut rng, &mut c);
            walk_age = 0;
        }
        trials += 1;
        if cur_d.u.deg() == 2 {
            // u(x) = x^2 + u1*x + u0 => x1 + x2 = -u1, x1 * x2 = u0
            let sum_x = fp.neg(cur_d.u.coeffs[1]);
            let prod_x = cur_d.u.coeffs[0];
            let mut solved = None;
            pair_table.for_each_match(sum_x, prod_x, |x1, x2| {
                let &(col1, y1_fb) = fb_map.get(&x1).unwrap();
                let &(col2, y2_fb) = fb_map.get(&x2).unwrap();
                let vy1 = cur_d.v.eval(&fp, x1, &mut c);
                let vy2 = cur_d.v.eval(&fp, x2, &mut c);
                let sgn1 = if vy1 == y1_fb {
                    1i64
                } else if vy1 == fp.neg(y1_fb) {
                    -1i64
                } else {
                    return false;
                };
                let sgn2 = if vy2 == y2_fb {
                    1i64
                } else if vy2 == fp.neg(y2_fb) {
                    -1i64
                } else {
                    return false;
                };
                // [cur_a]D0 + [cur_b]D_target == sgn1*FB[col1] + sgn2*FB[col2]
                // => -sgn1*FB[col1] - sgn2*FB[col2] + cur_a + cur_b * x == 0 (mod r)
                relations += 1;
                let rel = Relation::from_signed_terms(
                    &[(col1, -sgn1), (col2, -sgn2)],
                    cur_a,
                    cur_b,
                    jac_order_r,
                );
                if let Some(x_rec) = echelon.insert(rel, &mut c) {
                    solved = Some(x_rec);
                }
                true
            });
            if let Some(x_rec) = solved {
                return SolveOutcome {
                    x: x_rec,
                    ops30: c.ops30(),
                    wall_ns: t0.elapsed().as_nanos() as u64,
                    trials,
                    smooth_hits: relations,
                    relations,
                    fb_cols,
                };
            }
        } else if cur_d.u.deg() == 1 {
            let x1 = fp.neg(cur_d.u.coeffs[0]);
            if let Some(&(col1, y1_fb)) = deg1_lookup.get(&x1) {
                let vy1 = cur_d.v.eval(&fp, x1, &mut c);
                let sgn1 = if vy1 == y1_fb { 1i64 } else { -1i64 };
                relations += 1;
                let rel =
                    Relation::from_signed_terms(&[(col1, -sgn1)], cur_a, cur_b, jac_order_r);
                if let Some(x_rec) = echelon.insert(rel, &mut c) {
                    return SolveOutcome {
                        x: x_rec,
                        ops30: c.ops30(),
                        wall_ns: t0.elapsed().as_nanos() as u64,
                        trials,
                        smooth_hits: relations,
                        relations,
                        fb_cols,
                    };
                }
            }
        }
        cur_a = mod_add(cur_a, step_a, jac_order_r);
        cur_b = mod_add(cur_b, step_b, jac_order_r);
        cur_d = curve.add(&cur_d, &step_d, &mut c);
        walk_age += 1;
    }
}

/// Metrics returned by the Non-Isogenous Joint-Pair Mumford Cantor Transport & MI Panel.
#[derive(Clone, Debug)]
pub struct NonIsoMumfordPanelRow {
    pub curve: String,
    pub stream: String,
    pub p: u64,
    pub r: u64,
    pub n_samples: usize,
    pub hom_probes: usize,
    pub hom_matches: usize,
    pub cantor_smooth_relations_tested: usize,
    pub surviving_ec_relations: usize,
    pub interp_u1_z_sigma: f64,
    pub interp_u0_z_sigma: f64,
    pub aux_u1_z_sigma: f64,
    pub aux_u0_z_sigma: f64,
    pub max_abs_z_sigma: f64,
    pub mi_plugin_bits: f64,
    pub mi_perm_null_bits: f64,
    pub excess_mi_bits: f64,
}

/// Constructs the first squarefree monic quintic `f_5(x) = f_3(x) + (x - x_G)(x - x_Q)(x^3 + s1*x + s0)`
/// (`x_G != x_Q`) so both `G = (x_G, y_G)` and `Q = (x_Q, y_Q)` lie literally on `C_{G,Q}(F_p)`.
pub fn build_interpolating_quintic(
    ec: &Curve,
    g: (u64, u64),
    q: (u64, u64),
    c: &mut OpCounters,
) -> HyperellipticG2 {
    let fp = &ec.fp;
    assert_ne!(g.0, q.0);
    let f3 = PolyFp::from_coeffs(fp, vec![ec.b, ec.a, 0, 1]);
    let quad = PolyFp::from_coeffs(
        fp,
        vec![fp.mul(g.0, q.0, c), fp.neg(fp.add(g.0, q.0)), 1],
    );
    for s1 in 1..20 {
        for s0 in 1..30 {
            let cub = PolyFp::from_coeffs(fp, vec![s0, s1, 0, 1]);
            let f5 = f3.add(fp, &quad.mul(fp, &cub, c));
            let hyp = HyperellipticG2 { fp: *fp, f5 };
            if hyp.is_smooth(c) {
                return hyp;
            }
        }
    }
    panic!("failed to construct smooth interpolating quintic");
}

fn lift_ec_point_to_g2(
    hyp: &HyperellipticG2,
    pt: (u64, u64),
    c: &mut OpCounters,
) -> Option<(u64, u64)> {
    let rhs = hyp.f5.eval(&hyp.fp, pt.0, c);
    if rhs == 0 {
        return None;
    }
    let y_can = hyp.fp.sqrt(rhs, c)?;
    let y_signed = if (y_can & 1) == (pt.1 & 1) {
        y_can
    } else {
        hyp.fp.neg(y_can)
    };
    Some((pt.0, y_signed))
}

fn pearson_z_sigma(xs: &[f64], ys: &[f64]) -> f64 {
    let n = xs.len();
    assert_eq!(n, ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let (mut num, mut dx2, mut dy2) = (0.0, 0.0, 0.0);
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        num += dx * dy;
        dx2 += dx * dx;
        dy2 += dy * dy;
    }
    if dx2 <= 1e-18 || dy2 <= 1e-18 {
        return 0.0;
    }
    let r_val = (num / (dx2 * dy2).sqrt()).clamp(-0.999_999, 0.999_999);
    r_val * ((nf - 2.0) / (1.0 - r_val * r_val)).sqrt()
}

fn binned_mi_bits_16(x_bins: &[usize], y_bins: &[usize]) -> f64 {
    let n = x_bins.len();
    assert_eq!(n, y_bins.len());
    let mut joint = [[0usize; 16]; 16];
    let mut mx = [0usize; 16];
    let mut my = [0usize; 16];
    for (&xb, &yb) in x_bins.iter().zip(y_bins.iter()) {
        joint[xb & 15][yb & 15] += 1;
        mx[xb & 15] += 1;
        my[yb & 15] += 1;
    }
    let nf = n as f64;
    let mut mi = 0.0;
    for i in 0..16 {
        if mx[i] == 0 {
            continue;
        }
        for j in 0..16 {
            let cij = joint[i][j];
            if cij == 0 {
                continue;
            }
            let p_ij = (cij as f64) / nf;
            let p_i = (mx[i] as f64) / nf;
            let p_j = (my[j] as f64) / nf;
            mi += p_ij * (p_ij / (p_i * p_j)).log2();
        }
    }
    mi
}

#[derive(Clone, Copy)]
struct LiftedEcSample {
    pt_e: (u64, u64),
    pt_c: (u64, u64),
    s_log: u64,
}

/// Runs the Non-Isogenous Joint-Pair Mumford Encoding probe on `(E / F_p, G, r)`.
#[allow(clippy::too_many_arguments)]
pub fn run_noniso_joint_pair_panel(
    curve_label: &str,
    stream_label: &str,
    ec: Curve,
    g: (u64, u64),
    r: u64,
    aux_c1: u64,
    aux_c0: u64,
    n_samples: usize,
    seed: u64,
) -> NonIsoMumfordPanelRow {
    let mut c = OpCounters::default();
    let mut rng = SplitMix64::new(seed);
    let fp = ec.fp;
    let hyp_aux = HyperellipticG2::new(fp.p, vec![aux_c0, aux_c1, 0, 0, 0, 1]);

    // Fixed liftable base point on E -> C_aux
    let mut g_aux_pt = (0u64, 0u64);
    for m in 1..r {
        if let Some(pt) = ec.mul(m, Some(g), &mut c) {
            if let Some(lifted) = lift_ec_point_to_g2(&hyp_aux, pt, &mut c) {
                g_aux_pt = lifted;
                break;
            }
        }
    }

    // 1. Direct Cantor-vs-EC homomorphism check on C_aux across n_samples liftable quadruples
    let mut liftable_ec: Vec<LiftedEcSample> = Vec::with_capacity(n_samples * 2 + 16);
    while liftable_ec.len() < n_samples * 2 + 16 {
        let s = rng.next_range(1, r);
        if let Some(pt) = ec.mul(s, Some(g), &mut c) {
            if let Some(lpt) = lift_ec_point_to_g2(&hyp_aux, pt, &mut c) {
                liftable_ec.push(LiftedEcSample {
                    pt_e: pt,
                    pt_c: lpt,
                    s_log: s,
                });
            }
        }
    }
    let mut hom_probes = 0usize;
    let mut hom_matches = 0usize;
    let mut idx_q = 0usize;
    while hom_probes < n_samples && idx_q + 3 < liftable_ec.len() {
        let p1_e = liftable_ec[idx_q].pt_e;
        let p1_c = liftable_ec[idx_q].pt_c;
        let q1_e = liftable_ec[idx_q + 1].pt_e;
        let q1_c = liftable_ec[idx_q + 1].pt_c;
        let p2_e = liftable_ec[idx_q + 2].pt_e;
        let p2_c = liftable_ec[idx_q + 2].pt_c;
        let q2_e = liftable_ec[idx_q + 3].pt_e;
        let q2_c = liftable_ec[idx_q + 3].pt_c;
        idx_q += 1;
        if p1_e.0 == q1_e.0 || p2_e.0 == q2_e.0 {
            continue;
        }
        let Some(p3_e) = ec.add(Some(p1_e), Some(p2_e), &mut c) else {
            continue;
        };
        let Some(q3_e) = ec.add(Some(q1_e), Some(q2_e), &mut c) else {
            continue;
        };
        if p3_e.0 == q3_e.0 {
            continue;
        }
        let d1 = hyp_aux.divisor_from_pair(p1_c, q1_c, &mut c);
        let d2 = hyp_aux.divisor_from_pair(p2_c, q2_c, &mut c);
        let d_cantor = hyp_aux.add(&d1, &d2, &mut c);
        let u_ec_expected = PolyFp::from_coeffs(
            &fp,
            vec![fp.mul(p3_e.0, q3_e.0, &mut c), fp.neg(fp.add(p3_e.0, q3_e.0)), 1],
        );
        hom_probes += 1;
        if d_cantor.u == u_ec_expected {
            hom_matches += 1;
        }
    }

    // 2. Test whether Cantor-smooth factor-base relations on C_aux survive on E(F_p)[r]
    // Pick 32 shared x-coordinates that are quadratic residues on BOTH E and C_aux, with known E-logs!
    let mut shared_x = Vec::with_capacity(32);
    let mut shared_e_log: HashMap<u64, u64> = HashMap::with_capacity(32);
    for sample in &liftable_ec {
        if let std::collections::hash_map::Entry::Vacant(e) = shared_e_log.entry(sample.pt_e.0) {
            shared_x.push(sample.pt_e.0);
            e.insert(sample.s_log);
            if shared_x.len() == 32 {
                break;
            }
        }
    }
    let mut cantor_smooth_relations_tested = 0usize;
    let mut surviving_ec_relations = 0usize;
    for i in 0..16.min(shared_x.len() / 2) {
        for j in (i + 1)..16.min(shared_x.len()) {
            if cantor_smooth_relations_tested >= 32 {
                break;
            }
            let x1 = shared_x[i];
            let x2 = shared_x[j];
            let y1 = fp.sqrt(hyp_aux.f5.eval(&fp, x1, &mut c), &mut c).unwrap();
            let y2 = fp.sqrt(hyp_aux.f5.eval(&fp, x2, &mut c), &mut c).unwrap();
            let d_pair = hyp_aux.divisor_from_pair((x1, y1), (x2, y2), &mut c);
            // Double d_pair in Jac(C_aux): [2]D(P_i, P_j) = D_out; check if D([2]P_i, [2]P_j) matches
            let d_dbl = hyp_aux.add(&d_pair, &d_pair, &mut c);
            let s1 = shared_e_log[&x1];
            let s2 = shared_e_log[&x2];
            let two_p1 = ec.mul(mod_add(s1, s1, r), Some(g), &mut c).unwrap();
            let two_p2 = ec.mul(mod_add(s2, s2, r), Some(g), &mut c).unwrap();
            let u_two_ec = PolyFp::from_coeffs(
                &fp,
                vec![
                    fp.mul(two_p1.0, two_p2.0, &mut c),
                    fp.neg(fp.add(two_p1.0, two_p2.0)),
                    1,
                ],
            );
            cantor_smooth_relations_tested += 1;
            if d_dbl.u == u_two_ec {
                surviving_ec_relations += 1;
            }
        }
    }

    // 3. Correlation (|z| sigma) & Mutual Information across n_samples randomized targets Q = [x]G
    let mut xs_norm = Vec::with_capacity(n_samples);
    let mut interp_u1 = Vec::with_capacity(n_samples);
    let mut interp_u0 = Vec::with_capacity(n_samples);
    let mut aux_u1 = Vec::with_capacity(n_samples);
    let mut aux_u0 = Vec::with_capacity(n_samples);
    let mut x_bins = Vec::with_capacity(n_samples);
    let mut y_bins = Vec::with_capacity(n_samples);

    let extract_u1_u0 = |d: &MumfordDivG2| -> (u64, u64) {
        let u1 = d.u.coeffs.get(1).copied().unwrap_or(0);
        let u0 = d.u.coeffs.first().copied().unwrap_or(0);
        (u1, u0)
    };

    while xs_norm.len() < n_samples {
        let x_sec = rng.next_range(2, r - 1);
        let Some(q_pt) = ec.mul(x_sec, Some(g), &mut c) else {
            continue;
        };
        if q_pt.0 == g.0 {
            continue;
        }
        // Target-interpolating quintic C_{G,Q}: D_{G,Q} -> [2]_{Cantor} D_{G,Q}
        let hyp_interp = build_interpolating_quintic(&ec, g, q_pt, &mut c);
        let d_gq = hyp_interp.divisor_from_pair(g, q_pt, &mut c);
        let d2_gq = hyp_interp.add(&d_gq, &d_gq, &mut c);
        let (iu1, iu0) = extract_u1_u0(&d2_gq);

        // Fixed target-independent quintic C_aux: first k >= 1 where [k]Q lifts to C_aux
        let mut cur_kq = Some(q_pt);
        let q_aux = loop {
            if let Some(pt) = cur_kq {
                if pt.0 != g_aux_pt.0 {
                    if let Some(lifted) = lift_ec_point_to_g2(&hyp_aux, pt, &mut c) {
                        break lifted;
                    }
                }
            }
            cur_kq = ec.add(cur_kq, Some(q_pt), &mut c);
        };
        let d_aux = hyp_aux.divisor_from_pair(g_aux_pt, q_aux, &mut c);
        let d2_aux = hyp_aux.add(&d_aux, &d_aux, &mut c);
        let (au1, au0) = extract_u1_u0(&d2_aux);

        xs_norm.push((x_sec as f64) / (r as f64));
        interp_u1.push((iu1 as f64) / (fp.p as f64));
        interp_u0.push((iu0 as f64) / (fp.p as f64));
        aux_u1.push((au1 as f64) / (fp.p as f64));
        aux_u0.push((au0 as f64) / (fp.p as f64));

        x_bins.push(((x_sec * 16) / r) as usize & 15);
        y_bins.push(((iu1 * 16) / fp.p) as usize & 15);
    }

    let z_iu1 = pearson_z_sigma(&xs_norm, &interp_u1);
    let z_iu0 = pearson_z_sigma(&xs_norm, &interp_u0);
    let z_au1 = pearson_z_sigma(&xs_norm, &aux_u1);
    let z_au0 = pearson_z_sigma(&xs_norm, &aux_u0);
    let max_abs_z_sigma = z_iu1
        .abs()
        .max(z_iu0.abs())
        .max(z_au1.abs())
        .max(z_au0.abs());

    let mi_plugin_bits = binned_mi_bits_16(&x_bins, &y_bins);
    // Matched deterministic permutation null (average over 16 independent Fisher-Yates permutations)
    let mut perm_sum = 0.0;
    let mut y_perm = y_bins.clone();
    for _ in 0..16 {
        for i in (1..y_perm.len()).rev() {
            let j = rng.next_range(0, (i + 1) as u64) as usize;
            y_perm.swap(i, j);
        }
        perm_sum += binned_mi_bits_16(&x_bins, &y_perm);
    }
    let mi_perm_null_bits = perm_sum / 16.0;
    let excess_mi_bits = mi_plugin_bits - mi_perm_null_bits;

    NonIsoMumfordPanelRow {
        curve: curve_label.to_string(),
        stream: stream_label.to_string(),
        p: fp.p,
        r,
        n_samples,
        hom_probes,
        hom_matches,
        cantor_smooth_relations_tested,
        surviving_ec_relations,
        interp_u1_z_sigma: z_iu1,
        interp_u0_z_sigma: z_iu0,
        aux_u1_z_sigma: z_au1,
        aux_u0_z_sigma: z_au0,
        max_abs_z_sigma,
        mi_plugin_bits,
        mi_perm_null_bits,
        excess_mi_bits,
    }
}
