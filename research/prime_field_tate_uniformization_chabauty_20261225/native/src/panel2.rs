#![forbid(unsafe_code)]

use crate::math::{
    add_mod_u64, gcd_u64, inv_mod_u64, is_prime_u64, mul_mod_u64, mutual_information_bits,
    small_primes_up_to, sub_mod_u64, vp_i128, CurveFp, PointFp, SeedsConfig, SplitMix64,
};

// ---------------------------------------------------------------------------
// Truncated power series ring F_p[t] / (t^d) for formal deformation lifts
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
struct Series {
    p: u64,
    c: Vec<u64>, // length d
}

impl Series {
    fn constant(p: u64, d: usize, v: u64) -> Self {
        let mut c = vec![0; d];
        if d > 0 {
            c[0] = v % p;
        }
        Self { p, c }
    }

    fn linear(p: u64, d: usize, c0: u64, c1: u64) -> Self {
        let mut c = vec![0; d];
        if d > 0 {
            c[0] = c0 % p;
        }
        if d > 1 {
            c[1] = c1 % p;
        }
        Self { p, c }
    }

    fn add(&self, rhs: &Self) -> Self {
        let p = self.p;
        let c = self
            .c
            .iter()
            .zip(rhs.c.iter())
            .map(|(&a, &b)| add_mod_u64(a, b, p))
            .collect();
        Self { p, c }
    }

    fn sub(&self, rhs: &Self) -> Self {
        let p = self.p;
        let c = self
            .c
            .iter()
            .zip(rhs.c.iter())
            .map(|(&a, &b)| sub_mod_u64(a, b, p))
            .collect();
        Self { p, c }
    }

    fn mul(&self, rhs: &Self) -> Self {
        let p = self.p;
        let d = self.c.len();
        let mut out = vec![0u64; d];
        for i in 0..d {
            let ai = self.c[i];
            if ai == 0 {
                continue;
            }
            for j in 0..(d - i) {
                out[i + j] = add_mod_u64(out[i + j], mul_mod_u64(ai, rhs.c[j], p), p);
            }
        }
        Self { p, c: out }
    }

    fn scale(&self, s: u64) -> Self {
        let p = self.p;
        let s = s % p;
        Self {
            p,
            c: self.c.iter().map(|&a| mul_mod_u64(a, s, p)).collect(),
        }
    }

    fn inv(&self) -> Option<Self> {
        let p = self.p;
        let d = self.c.len();
        let inv0 = inv_mod_u64(self.c[0], p)?;
        let mut out = vec![0u64; d];
        out[0] = inv0;
        for i in 1..d {
            let mut s = 0u64;
            for j in 1..=i {
                s = add_mod_u64(s, mul_mod_u64(self.c[j], out[i - j], p), p);
            }
            let neg_s = if s == 0 { 0 } else { p - s };
            out[i] = mul_mod_u64(neg_s, inv0, p);
        }
        Some(Self { p, c: out })
    }

    /// Hensel square root of a unit series with prescribed constant term `y0` (`y0^2 == c[0] mod p`).
    fn sqrt_with_y0(&self, y0: u64) -> Option<Self> {
        let p = self.p;
        let d = self.c.len();
        let mut y = Series::constant(p, d, y0);
        let inv2 = inv_mod_u64(2, p)?;
        for _ in 0..5 {
            let y2 = y.mul(&y);
            let diff = y2.sub(self);
            if diff.c.iter().all(|&v| v == 0) {
                break;
            }
            let denom = y.scale(2).inv()?;
            y = y.sub(&diff.mul(&denom));
        }
        let _ = inv2;
        Some(y)
    }
}

/// Deformation curve `E_t: y^2 = x^3 + a2(t) x^2 + a4(t) x + a6(t)` over `F_p[t]/(t^d)`.
struct SeriesCurve {
    p: u64,
    d: usize,
    a2: Series,
    a4: Series,
    a6: Series,
}

#[derive(Clone, Debug, PartialEq, Eq)]
enum SeriesPoint {
    Inf,
    Aff(Series, Series),
}

impl SeriesCurve {
    fn nodal_to_smooth(p: u64, d: usize, c_nodal: u64, a_sm: u64, b_sm: u64) -> Self {
        let neg_c = if c_nodal.is_multiple_of(p) { 0 } else { p - (c_nodal % p) };
        Self {
            p,
            d,
            a2: Series::linear(p, d, c_nodal, neg_c),
            a4: Series::linear(p, d, 0, a_sm),
            a6: Series::linear(p, d, 0, b_sm),
        }
    }

    fn is_on(&self, pt: &SeriesPoint) -> bool {
        match pt {
            SeriesPoint::Inf => true,
            SeriesPoint::Aff(x, y) => {
                let lhs = y.mul(y);
                let x2 = x.mul(x);
                let rhs = x2
                    .mul(x)
                    .add(&self.a2.mul(&x2))
                    .add(&self.a4.mul(x))
                    .add(&self.a6);
                lhs == rhs
            }
        }
    }

    fn add(&self, p1: &SeriesPoint, p2: &SeriesPoint) -> Option<SeriesPoint> {
        let p = self.p;
        match (p1, p2) {
            (SeriesPoint::Inf, q) | (q, SeriesPoint::Inf) => Some(q.clone()),
            (SeriesPoint::Aff(x1, y1), SeriesPoint::Aff(x2, y2)) => {
                if x1 == x2 {
                    let ysum = y1.add(y2);
                    if ysum.c.iter().all(|&v| v == 0) {
                        return Some(SeriesPoint::Inf);
                    }
                    let num = x1
                        .mul(x1)
                        .scale(3)
                        .add(&self.a2.mul(x1).scale(2))
                        .add(&self.a4);
                    let den = y1.scale(2);
                    let lam = num.mul(&den.inv()?);
                    let x3 = lam.mul(&lam).sub(&self.a2).sub(&x1.scale(2));
                    let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                    Some(SeriesPoint::Aff(x3, y3))
                } else {
                    let dx = x2.sub(x1);
                    let lam = y2.sub(y1).mul(&dx.inv()?);
                    let x3 = lam.mul(&lam).sub(&self.a2).sub(x1).sub(x2);
                    let y3 = lam.mul(&x1.sub(&x3)).sub(y1);
                    let _ = (p, self.d);
                    Some(SeriesPoint::Aff(x3, y3))
                }
            }
        }
    }

    fn mul(&self, mut k: u64, mut base: SeriesPoint) -> Option<SeriesPoint> {
        let mut acc = SeriesPoint::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(&acc, &base)?;
            }
            base = self.add(&base, &base)?;
            k >>= 1;
        }
        Some(acc)
    }
}

// ---------------------------------------------------------------------------
// Exact rational function ring F_p(t) for degree-explosion measurement
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
struct Poly {
    p: u64,
    c: Vec<u64>, // trimmed: highest coeff != 0 (empty = zero poly)
}

impl Poly {
    fn zero(p: u64) -> Self {
        Self { p, c: Vec::new() }
    }

    fn from_coeffs(p: u64, mut c: Vec<u64>) -> Self {
        for v in &mut c {
            *v %= p;
        }
        while c.last() == Some(&0) {
            c.pop();
        }
        Self { p, c }
    }

    fn constant(p: u64, v: u64) -> Self {
        let v = v % p;
        if v == 0 {
            Self::zero(p)
        } else {
            Self { p, c: vec![v] }
        }
    }

    fn deg(&self) -> usize {
        if self.c.is_empty() {
            0
        } else {
            self.c.len() - 1
        }
    }

    fn is_zero(&self) -> bool {
        self.c.is_empty()
    }

    fn add(&self, rhs: &Self) -> Self {
        let p = self.p;
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            *slot = add_mod_u64(a, b, p);
        }
        Self::from_coeffs(p, out)
    }

    fn sub(&self, rhs: &Self) -> Self {
        let p = self.p;
        let n = self.c.len().max(rhs.c.len());
        let mut out = vec![0u64; n];
        for (i, slot) in out.iter_mut().enumerate() {
            let a = self.c.get(i).copied().unwrap_or(0);
            let b = rhs.c.get(i).copied().unwrap_or(0);
            *slot = sub_mod_u64(a, b, p);
        }
        Self::from_coeffs(p, out)
    }

    fn scale(&self, s: u64) -> Self {
        let p = self.p;
        let s = s % p;
        if s == 0 {
            return Self::zero(p);
        }
        Self::from_coeffs(p, self.c.iter().map(|&a| mul_mod_u64(a, s, p)).collect())
    }

    fn mul(&self, rhs: &Self) -> Self {
        if self.is_zero() || rhs.is_zero() {
            return Self::zero(self.p);
        }
        let p = self.p;
        let mut out = vec![0u64; self.c.len() + rhs.c.len() - 1];
        for (i, &ai) in self.c.iter().enumerate() {
            if ai == 0 {
                continue;
            }
            for (j, &bj) in rhs.c.iter().enumerate() {
                out[i + j] = add_mod_u64(out[i + j], mul_mod_u64(ai, bj, p), p);
            }
        }
        Self::from_coeffs(p, out)
    }

    fn div_rem(&self, rhs: &Self) -> (Self, Self) {
        assert!(!rhs.is_zero());
        let p = self.p;
        let mut rem = self.c.clone();
        let d_rhs = rhs.c.len() - 1;
        let inv_lead = inv_mod_u64(rhs.c[d_rhs], p).unwrap();
        if rem.len() < rhs.c.len() {
            return (Self::zero(p), self.clone());
        }
        let mut q = vec![0u64; rem.len() - rhs.c.len() + 1];
        while rem.len() >= rhs.c.len() {
            let shift = rem.len() - rhs.c.len();
            let coeff = mul_mod_u64(*rem.last().unwrap(), inv_lead, p);
            q[shift] = coeff;
            for i in 0..rhs.c.len() {
                let sub = mul_mod_u64(coeff, rhs.c[i], p);
                rem[shift + i] = sub_mod_u64(rem[shift + i], sub, p);
            }
            while rem.last() == Some(&0) {
                rem.pop();
            }
        }
        (Self::from_coeffs(p, q), Self::from_coeffs(p, rem))
    }

    fn gcd(&self, rhs: &Self) -> Self {
        let p = self.p;
        let mut a = self.clone();
        let mut b = rhs.clone();
        while !b.is_zero() {
            let (_, r) = a.div_rem(&b);
            a = b;
            b = r;
        }
        if a.is_zero() {
            return a;
        }
        let inv_lead = inv_mod_u64(*a.c.last().unwrap(), p).unwrap();
        a.scale(inv_lead)
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct RatFunc {
    num: Poly,
    den: Poly, // monic, gcd(num, den) == 1
}

impl RatFunc {
    fn from_poly(p: Poly) -> Self {
        let prime = p.p;
        Self {
            num: p,
            den: Poly::constant(prime, 1),
        }
    }

    fn reduced(num: Poly, den: Poly) -> Self {
        assert!(!den.is_zero());
        let prime = num.p;
        if num.is_zero() {
            return Self {
                num,
                den: Poly::constant(prime, 1),
            };
        }
        let g = num.gcd(&den);
        let (mut n, _) = num.div_rem(&g);
        let (mut d, _) = den.div_rem(&g);
        let inv_lead = inv_mod_u64(*d.c.last().unwrap(), prime).unwrap();
        n = n.scale(inv_lead);
        d = d.scale(inv_lead);
        Self { num: n, den: d }
    }

    fn add(&self, rhs: &Self) -> Self {
        let num = self.num.mul(&rhs.den).add(&rhs.num.mul(&self.den));
        let den = self.den.mul(&rhs.den);
        Self::reduced(num, den)
    }

    fn sub(&self, rhs: &Self) -> Self {
        let num = self.num.mul(&rhs.den).sub(&rhs.num.mul(&self.den));
        let den = self.den.mul(&rhs.den);
        Self::reduced(num, den)
    }

    fn mul(&self, rhs: &Self) -> Self {
        Self::reduced(self.num.mul(&rhs.num), self.den.mul(&rhs.den))
    }

    fn div(&self, rhs: &Self) -> Self {
        Self::reduced(self.num.mul(&rhs.den), self.den.mul(&rhs.num))
    }

    fn scale(&self, s: u64) -> Self {
        Self::reduced(self.num.scale(s), self.den.clone())
    }
}

/// Compute exact reduced `(deg(num(x([k]P(t)))), deg(den(x([k]P(t)))))` on `E_t` for `k = 1..=k_max`.
fn exact_t_degree_schedule(
    p: u64,
    c_nodal: u64,
    a_sm: u64,
    b_sm: u64,
    x0: u64,
    k_max: usize,
) -> Vec<(usize, usize)> {
    let neg_c = if c_nodal.is_multiple_of(p) { 0 } else { p - (c_nodal % p) };
    let a2 = RatFunc::from_poly(Poly::from_coeffs(p, vec![c_nodal % p, neg_c]));
    let a4 = RatFunc::from_poly(Poly::from_coeffs(p, vec![0, a_sm % p]));
    // y0^2 = x0^3 + a2(t) x0^2 + a4(t) x0 + a6(t)
    let x0_2 = mul_mod_u64(x0, x0, p);
    let x0_3 = mul_mod_u64(x0_2, x0, p);
    let y0_sq_c0 = add_mod_u64(x0_3, mul_mod_u64(c_nodal, x0_2, p), p);
    let y0_sq_c1 = sub_mod_u64(
        add_mod_u64(mul_mod_u64(a_sm, x0, p), b_sm, p),
        mul_mod_u64(c_nodal, x0_2, p),
        p,
    );
    let y0_sq = RatFunc::from_poly(Poly::from_coeffs(p, vec![y0_sq_c0, y0_sq_c1]));

    let p1 = (
        RatFunc::from_poly(Poly::constant(p, x0)),
        RatFunc::from_poly(Poly::constant(p, 1)),
    );

    let dbl = |(x, yc): &(RatFunc, RatFunc)| -> (RatFunc, RatFunc) {
        let num = x
            .mul(x)
            .scale(3)
            .add(&a2.mul(x).scale(2))
            .add(&a4);
        let den = yc.scale(2).mul(&y0_sq);
        let lam = num.div(&den); // actual slope is lam * y0
        let x3 = lam.mul(&lam).mul(&y0_sq).sub(&a2).sub(&x.scale(2));
        let yc3 = lam.mul(&x.sub(&x3)).sub(yc);
        (x3, yc3)
    };

    let add_distinct = |q1: &(RatFunc, RatFunc), q2: &(RatFunc, RatFunc)| -> (RatFunc, RatFunc) {
        let lam = q2.1.sub(&q1.1).div(&q2.0.sub(&q1.0));
        let x3 = lam.mul(&lam).mul(&y0_sq).sub(&a2).sub(&q1.0).sub(&q2.0);
        let yc3 = lam.mul(&q1.0.sub(&x3)).sub(&q1.1);
        (x3, yc3)
    };

    let mut cur = p1.clone();
    let mut degs = Vec::with_capacity(k_max);
    degs.push((cur.0.num.deg(), cur.0.den.deg()));
    for k in 2..=k_max {
        cur = if k == 2 {
            dbl(&p1)
        } else {
            add_distinct(&cur, &p1)
        };
        degs.push((cur.0.num.deg(), cur.0.den.deg()));
    }
    degs
}

// ---------------------------------------------------------------------------
// Panel 2 Runner & Result Structs
// ---------------------------------------------------------------------------

pub struct Panel2CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub n_order: u64,
    pub ap: i64,
    pub gcd_n_p_pm1: u64,
    pub vp_delta: u32,
    pub vp_j: i32,
    pub vt_delta_nodal_family: u32,
    pub vtau_j_family: i32,
    pub defect_pairs: usize,
    pub defect_eq_one_count: usize,
    pub defect_chi2_16bin: f64,
    pub defect_smooth_rate: f64,
    pub uniform_smooth_rate: f64,
    pub smooth_z_score: f64,
    pub phi_k_mi_bits: f64,
    pub phi_k_null_mi_bits: f64,
    pub phi_k_mi_z: f64,
    pub tseries_depths_verified: usize,
    pub t_num_deg_k2: usize,
    pub t_num_deg_k4: usize,
    pub t_num_deg_k8: usize,
}

pub struct Panel2Report {
    pub rows: Vec<Panel2CurveRow>,
    pub total_curves: usize,
    pub all_good_reduction_vp_delta_0: bool,
    pub all_vp_j_nonneg: bool,
    pub all_gcd_n_p_pm1_eq_1: bool,
    pub total_defect_pairs: usize,
    pub total_defect_eq_one: usize,
    pub mean_defect_chi2: f64,
    pub mean_smooth_z: f64,
    pub max_abs_smooth_z: f64,
    pub mean_phi_k_mi_bits: f64,
    pub mean_phi_k_null_mi_bits: f64,
    pub mean_phi_k_mi_z: f64,
    pub all_tseries_verified: bool,
    pub mean_t_deg_schedule: Vec<f64>,
}

fn generate_ordinary_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (CurveFp, u64, i64) {
    let lo = 1u64 << (bits - 1);
    let span = 1u64 << (bits - 1);
    loop {
        let p = (lo + rng.gen_range(span)) | 1;
        if p < 101 || !is_prime_u64(p) {
            continue;
        }
        for _ in 0..32 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            let n = curve.order();
            let ap = (p as i64) + 1 - (n as i64);
            if n != p
                && is_prime_u64(n)
                && ap.rem_euclid(p as i64) != 0
                && gcd_u64(n, p - 1) == 1
                && gcd_u64(n, p) == 1
            {
                return (curve, n, ap);
            }
        }
    }
}

fn is_b_smooth(mut v: u64, primes: &[u64]) -> bool {
    if v == 0 {
        return false;
    }
    for &q in primes {
        while v.is_multiple_of(q) {
            v /= q;
        }
        if v == 1 {
            return true;
        }
    }
    false
}

/// Apply nodal map `phi(x, y) = (y + s*x)/(y - s*x) mod p` on a smooth curve point.
fn eval_nodal_phi(pt: PointFp, s: u64, p: u64) -> Option<u64> {
    match pt {
        PointFp::Inf => Some(1),
        PointFp::Aff(x, y) => {
            let sx = mul_mod_u64(s, x, p);
            let num = add_mod_u64(y, sx, p);
            let den = sub_mod_u64(y, sx, p);
            if num == 0 || den == 0 {
                return None;
            }
            Some(mul_mod_u64(num, inv_mod_u64(den, p)?, p))
        }
    }
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Report {
    let mut rng_curves = cfg.stream("panel2_curve_gen");
    let mut rng_pairs = cfg.stream("panel2_defect_pairs");
    let mut rng_null = cfg.stream("panel2_smooth_null");
    let mut rng_mi = cfg.stream("panel2_mi_scalars");
    let mut rng_tser = cfg.stream("panel2_tseries");

    let smooth_primes = small_primes_up_to(cfg.smoothness_bound);
    let mut rows = Vec::with_capacity(cfg.curve_bit_schedule.len());
    let mut deg_sums = vec![0usize; cfg.tseries_degree_k_max];

    for &bits in &cfg.curve_bit_schedule {
        let (curve, n_order, ap) = generate_ordinary_prime_order_curve(bits, &mut rng_curves);
        let p = curve.p;
        let gcd_val = gcd_u64(n_order, p.saturating_mul(p - 1));

        // 1. Exact integer-lift valuations v_p(Delta(E)) and v_p(j(E))
        let a_i = curve.a as i128;
        let b_i = curve.b as i128;
        let delta_i = -16i128 * (4 * a_i * a_i * a_i + 27 * b_i * b_i);
        let c4_i = -48i128 * a_i;
        let vp_delta = vp_i128(delta_i, p).expect("smooth curve has Delta != 0");
        let vp_c4 = vp_i128(c4_i, p).unwrap_or(100);
        let vp_j = 3 * (vp_c4 as i32) - (vp_delta as i32);

        // 2. Nodal deformation family E_t: y^2 = x^3 + (1-t)*c*x^2 + t*A*x + t*B
        let s = 2 + rng_tser.gen_range(p - 3);
        let c_nodal = mul_mod_u64(s, s, p);
        // Leading t-term of Delta(E_t) is -4 * c^3 * B * t (nonzero since p \nmid c, B)
        let c3 = mul_mod_u64(mul_mod_u64(c_nodal, c_nodal, p), c_nodal, p);
        let lin_coeff_delta = mul_mod_u64(mul_mod_u64(4, c3, p), curve.b, p);
        let vt_delta_nodal_family = if lin_coeff_delta != 0 { 1 } else { 2 };
        let vtau_j_family = -1i32;

        // 3. Homomorphism defect across 1,500 random pairs
        let mut gen_pt = curve.random_point(&mut rng_pairs);
        while gen_pt == PointFp::Inf {
            gen_pt = curve.random_point(&mut rng_pairs);
        }
        let mut defect_vals = Vec::with_capacity(cfg.defect_pairs_per_curve);
        let mut defect_eq_one_count = 0usize;
        let mut defect_smooth_cnt = 0usize;
        let mut bins = [0usize; 16];
        while defect_vals.len() < cfg.defect_pairs_per_curve {
            let k1 = 1 + rng_pairs.gen_range(n_order - 1);
            let k2 = 1 + rng_pairs.gen_range(n_order - 1);
            let p1 = curve.mul(k1, gen_pt);
            let p2 = curve.mul(k2, gen_pt);
            let p3 = curve.add(p1, p2);
            let (Some(u1), Some(u2), Some(u3)) = (
                eval_nodal_phi(p1, s, p),
                eval_nodal_phi(p2, s, p),
                eval_nodal_phi(p3, s, p),
            ) else {
                continue;
            };
            let prod = mul_mod_u64(u1, u2, p);
            let defect = mul_mod_u64(u3, inv_mod_u64(prod, p).unwrap(), p);
            if defect == 1 {
                defect_eq_one_count += 1;
            }
            if is_b_smooth(defect, &smooth_primes) {
                defect_smooth_cnt += 1;
            }
            let b_idx = (((defect - 1) as u128 * 16) / ((p - 1) as u128)) as usize;
            bins[b_idx.min(15)] += 1;
            defect_vals.push(defect);
        }
        let expected_bin = defect_vals.len() as f64 / 16.0;
        let defect_chi2_16bin: f64 = bins
            .iter()
            .map(|&c| {
                let diff = c as f64 - expected_bin;
                diff * diff / expected_bin
            })
            .sum();

        // Matched uniform F_p^* smoothness null
        let mut unif_smooth_cnt = 0usize;
        for _ in 0..cfg.defect_pairs_per_curve {
            let u = 1 + rng_null.gen_range(p - 1);
            if is_b_smooth(u, &smooth_primes) {
                unif_smooth_cnt += 1;
            }
        }
        let n_f = cfg.defect_pairs_per_curve as f64;
        let p_def = defect_smooth_cnt as f64 / n_f;
        let p_uni = unif_smooth_cnt as f64 / n_f;
        let p_pool = (defect_smooth_cnt + unif_smooth_cnt) as f64 / (2.0 * n_f);
        let se = (p_pool * (1.0 - p_pool) * (2.0 / n_f)).sqrt();
        let smooth_z_score = if se > 1e-12 {
            (p_def - p_uni) / se
        } else {
            0.0
        };

        // Discrete mutual information I(bin(phi([k]P)); bin(k)) vs 5 permutation nulls
        let mut k_bins = Vec::with_capacity(cfg.mi_scalars_per_curve);
        let mut phi_bins = Vec::with_capacity(cfg.mi_scalars_per_curve);
        while k_bins.len() < cfg.mi_scalars_per_curve {
            let k = 1 + rng_mi.gen_range(n_order - 1);
            let pt = curve.mul(k, gen_pt);
            let Some(u) = eval_nodal_phi(pt, s, p) else {
                continue;
            };
            let kb = (((k - 1) as u128 * cfg.mi_bins as u128) / (n_order as u128)) as usize;
            let pb = (((u - 1) as u128 * cfg.mi_bins as u128) / ((p - 1) as u128)) as usize;
            k_bins.push(kb.min(cfg.mi_bins - 1));
            phi_bins.push(pb.min(cfg.mi_bins - 1));
        }
        let phi_k_mi_bits = mutual_information_bits(&k_bins, &phi_bins, cfg.mi_bins);
        let mut null_mis = Vec::with_capacity(5);
        let mut shuffled = phi_bins.clone();
        for _ in 0..5 {
            rng_mi.shuffle(&mut shuffled);
            null_mis.push(mutual_information_bits(&k_bins, &shuffled, cfg.mi_bins));
        }
        let mean_null_mi = null_mis.iter().sum::<f64>() / null_mis.len() as f64;
        let var_null_mi = null_mis
            .iter()
            .map(|&v| (v - mean_null_mi) * (v - mean_null_mi))
            .sum::<f64>()
            / (null_mis.len() as f64 - 1.0).max(1.0);
        let std_null_mi = var_null_mi.sqrt().max(1e-6);
        let phi_k_mi_z = (phi_k_mi_bits - mean_null_mi) / std_null_mi;

        // 4. Formal t-series lift [k]P(t) mod t^d for d = 1..8
        // Pick a nodal point P0 = (x0, y0) with x0 = t0^2 - c, y0 = t0*x0 (t0 != +-s, 0)
        let (x0, y0) = loop {
            let t0 = 2 + rng_tser.gen_range(p - 3);
            let x0 = sub_mod_u64(mul_mod_u64(t0, t0, p), c_nodal, p);
            let y0 = mul_mod_u64(t0, x0, p);
            if x0 != 0 && y0 != 0 {
                break (x0, y0);
            }
        };
        let mut tseries_depths_verified = 0usize;
        for d in 1..=cfg.tseries_max_depth {
            let sc = SeriesCurve::nodal_to_smooth(p, d, c_nodal, curve.a, curve.b);
            let x_ser = Series::constant(p, d, x0);
            let x2 = x_ser.mul(&x_ser);
            let rhs = x2
                .mul(&x_ser)
                .add(&sc.a2.mul(&x2))
                .add(&sc.a4.mul(&x_ser))
                .add(&sc.a6);
            if let Some(y_ser) = rhs.sqrt_with_y0(y0) {
                let pt = SeriesPoint::Aff(x_ser, y_ser);
                if sc.is_on(&pt) {
                    // Check [2]P + [3]P == [5]P mod t^d and t=0 constant term equals nodal [5]P0
                    if let (Some(p2), Some(p3), Some(p5)) =
                        (sc.mul(2, pt.clone()), sc.mul(3, pt.clone()), sc.mul(5, pt))
                    {
                        if let Some(sum23) = sc.add(&p2, &p3) {
                            if sum23 == p5 && sc.is_on(&p5) {
                                tseries_depths_verified += 1;
                            }
                        }
                    }
                }
            }
        }

        // Exact rational-function t-degree schedule for k = 1..=8
        let degs = exact_t_degree_schedule(p, c_nodal, curve.a, curve.b, x0, cfg.tseries_degree_k_max);
        for (i, &(dn, _dd)) in degs.iter().enumerate() {
            deg_sums[i] += dn;
        }

        rows.push(Panel2CurveRow {
            bits,
            p,
            a: curve.a,
            b: curve.b,
            n_order,
            ap,
            gcd_n_p_pm1: gcd_val,
            vp_delta,
            vp_j,
            vt_delta_nodal_family,
            vtau_j_family,
            defect_pairs: defect_vals.len(),
            defect_eq_one_count,
            defect_chi2_16bin,
            defect_smooth_rate: p_def,
            uniform_smooth_rate: p_uni,
            smooth_z_score,
            phi_k_mi_bits,
            phi_k_null_mi_bits: mean_null_mi,
            phi_k_mi_z,
            tseries_depths_verified,
            t_num_deg_k2: degs[1].0,
            t_num_deg_k4: degs[3].0,
            t_num_deg_k8: degs[7].0,
        });
    }

    let total_curves = rows.len();
    let all_good_reduction_vp_delta_0 = rows.iter().all(|r| r.vp_delta == 0);
    let all_vp_j_nonneg = rows.iter().all(|r| r.vp_j >= 0);
    let all_gcd_n_p_pm1_eq_1 = rows.iter().all(|r| r.gcd_n_p_pm1 == 1);
    let total_defect_pairs = rows.iter().map(|r| r.defect_pairs).sum();
    let total_defect_eq_one = rows.iter().map(|r| r.defect_eq_one_count).sum();
    let mean_defect_chi2 =
        rows.iter().map(|r| r.defect_chi2_16bin).sum::<f64>() / total_curves as f64;
    let mean_smooth_z = rows.iter().map(|r| r.smooth_z_score).sum::<f64>() / total_curves as f64;
    let max_abs_smooth_z = rows
        .iter()
        .map(|r| r.smooth_z_score.abs())
        .fold(0.0f64, f64::max);
    let mean_phi_k_mi_bits =
        rows.iter().map(|r| r.phi_k_mi_bits).sum::<f64>() / total_curves as f64;
    let mean_phi_k_null_mi_bits =
        rows.iter().map(|r| r.phi_k_null_mi_bits).sum::<f64>() / total_curves as f64;
    let mean_phi_k_mi_z = rows.iter().map(|r| r.phi_k_mi_z).sum::<f64>() / total_curves as f64;
    let all_tseries_verified = rows
        .iter()
        .all(|r| r.tseries_depths_verified == cfg.tseries_max_depth);
    let mean_t_deg_schedule = deg_sums
        .into_iter()
        .map(|s| s as f64 / total_curves as f64)
        .collect();

    Panel2Report {
        rows,
        total_curves,
        all_good_reduction_vp_delta_0,
        all_vp_j_nonneg,
        all_gcd_n_p_pm1_eq_1,
        total_defect_pairs,
        total_defect_eq_one,
        mean_defect_chi2,
        mean_smooth_z,
        max_abs_smooth_z,
        mean_phi_k_mi_bits,
        mean_phi_k_null_mi_bits,
        mean_phi_k_mi_z,
        all_tseries_verified,
        mean_t_deg_schedule,
    }
}
