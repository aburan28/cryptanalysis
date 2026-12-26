//! Panel 3: Kapranov Tropicalization `Trop(S_3)` & `Trop(S_4)` Under Mod-`p` Wraparound
//! vs Characteristic-0 `E(Q)` Rational-Relation Positive Controls.

use std::collections::BTreeMap;

use crate::bigint::{BigInt, BigRat};
use crate::ecc::{generate_prime_order_curve, CurveFp, CurveQ, PointFp, PointQ, SplitMix64};

/// Exact 13 integer monomials of S_3(x_1, x_2, x_3) for short Weierstrass y^2 = x^3 + A x + B:
///   x1^2 x2^2 + x1^2 x3^2 + x2^2 x3^2
///   - 2 x1^2 x2 x3 - 2 x1 x2^2 x3 - 2 x1 x2 x3^2
///   - 2 A (x1 x2 + x1 x3 + x2 x3)
///   - 4 B (x1 + x2 + x3) + A^2.
pub fn s3_monomials_i128(a: i128, b: i128, x1: i128, x2: i128, x3: i128) -> [i128; 13] {
    let x1_2 = x1 * x1;
    let x2_2 = x2 * x2;
    let x3_2 = x3 * x3;
    [
        x1_2 * x2_2,
        x1_2 * x3_2,
        x2_2 * x3_2,
        -2 * x1_2 * x2 * x3,
        -2 * x1 * x2_2 * x3,
        -2 * x1 * x2 * x3_2,
        -2 * a * x1 * x2,
        -2 * a * x1 * x3,
        -2 * a * x2 * x3,
        -4 * b * x1,
        -4 * b * x2,
        -4 * b * x3,
        a * a,
    ]
}

pub fn s3_monomials_rat(a: i64, b: i64, x1: &BigRat, x2: &BigRat, x3: &BigRat) -> [BigRat; 13] {
    let x1_2 = x1.mul(x1);
    let x2_2 = x2.mul(x2);
    let x3_2 = x3.mul(x3);
    let m2 = BigRat::from_i64(-2);
    let m2a = BigRat::from_i64(-2 * a);
    let m4b = BigRat::from_i64(-4 * b);
    let a2 = BigRat::from_i64(a * a);
    [
        x1_2.mul(&x2_2),
        x1_2.mul(&x3_2),
        x2_2.mul(&x3_2),
        m2.mul(&x1_2).mul(x2).mul(x3),
        m2.mul(x1).mul(&x2_2).mul(x3),
        m2.mul(x1).mul(x2).mul(&x3_2),
        m2a.mul(x1).mul(x2),
        m2a.mul(x1).mul(x3),
        m2a.mul(x2).mul(x3),
        m4b.mul(x1),
        m4b.mul(x2),
        m4b.mul(x3),
        a2,
    ]
}

/// Sparse 4-variable integer polynomial `sum c_e * x1^e0 x2^e1 x3^e2 x4^e3`.
#[derive(Clone, Debug)]
pub struct Poly4 {
    pub terms: BTreeMap<[u8; 4], BigInt>,
}

impl Poly4 {
    pub fn zero() -> Self {
        Self {
            terms: BTreeMap::new(),
        }
    }

    pub fn add_term(&mut self, exp: [u8; 4], coeff: BigInt) {
        if coeff.is_zero() {
            return;
        }
        let entry = self.terms.entry(exp).or_insert_with(BigInt::zero);
        *entry = entry.add(&coeff);
        if entry.is_zero() {
            self.terms.remove(&exp);
        }
    }

    pub fn sub(&self, o: &Self) -> Self {
        let mut out = self.clone();
        for (&e, c) in &o.terms {
            out.add_term(e, c.neg());
        }
        out
    }

    pub fn mul(&self, o: &Self) -> Self {
        let mut out = Self::zero();
        for (&e1, c1) in &self.terms {
            for (&e2, c2) in &o.terms {
                let exp = [e1[0] + e2[0], e1[1] + e2[1], e1[2] + e2[2], e1[3] + e2[3]];
                out.add_term(exp, c1.mul(c2));
            }
        }
        out
    }

    /// Build exact S_4(x1, x2, x3, x4) = Res_z(S_3(x1, x2, z), S_3(x3, x4, z)) over Z
    /// for short Weierstrass y^2 = x^3 + a*x + b.
    pub fn build_s4(a: i64, b: i64) -> Self {
        let ab = BigInt::from_i64(a);
        let bb = BigInt::from_i64(b);
        // Helper to build quadratic coefficients (c2, c1, c0) of S_3(x_i, x_j, z)
        // c2 = (xi - xj)^2 = xi^2 - 2 xi xj + xj^2
        // c1 = -2((xi + xj)(xi xj + a) + 2b) = -2 xi^2 xj - 2 xi xj^2 - 2a xi - 2a xj - 4b
        // c0 = (xi xj - a)^2 - 4b(xi + xj) = xi^2 xj^2 - 2a xi xj - 4b xi - 4b xj + a^2
        let make_quad = |i: usize, j: usize| -> (Poly4, Poly4, Poly4) {
            let mut c2 = Poly4::zero();
            let mut e = [0u8; 4];
            e[i] = 2;
            c2.add_term(e, BigInt::one());
            e = [0; 4];
            e[i] = 1;
            e[j] = 1;
            c2.add_term(e, BigInt::from_i64(-2));
            e = [0; 4];
            e[j] = 2;
            c2.add_term(e, BigInt::one());

            let mut c1 = Poly4::zero();
            e = [0; 4];
            e[i] = 2;
            e[j] = 1;
            c1.add_term(e, BigInt::from_i64(-2));
            e = [0; 4];
            e[i] = 1;
            e[j] = 2;
            c1.add_term(e, BigInt::from_i64(-2));
            e = [0; 4];
            e[i] = 1;
            c1.add_term(e, ab.mul(&BigInt::from_i64(-2)));
            e = [0; 4];
            e[j] = 1;
            c1.add_term(e, ab.mul(&BigInt::from_i64(-2)));
            c1.add_term([0; 4], bb.mul(&BigInt::from_i64(-4)));

            let mut c0 = Poly4::zero();
            e = [0; 4];
            e[i] = 2;
            e[j] = 2;
            c0.add_term(e, BigInt::one());
            e = [0; 4];
            e[i] = 1;
            e[j] = 1;
            c0.add_term(e, ab.mul(&BigInt::from_i64(-2)));
            e = [0; 4];
            e[i] = 1;
            c0.add_term(e, bb.mul(&BigInt::from_i64(-4)));
            e = [0; 4];
            e[j] = 1;
            c0.add_term(e, bb.mul(&BigInt::from_i64(-4)));
            c0.add_term([0; 4], ab.mul(&ab));

            (c2, c1, c0)
        };

        let (c2, c1, c0) = make_quad(0, 1);
        let (d2, d1, d0) = make_quad(2, 3);
        let m1 = c2.mul(&d0).sub(&c0.mul(&d2));
        let m2 = c2.mul(&d1).sub(&c1.mul(&d2));
        let m3 = c1.mul(&d0).sub(&c0.mul(&d1));
        m1.mul(&m1).sub(&m2.mul(&m3))
    }

    pub fn eval_monomials_big(&self, xs: &[u64; 4]) -> Vec<BigInt> {
        let mut xp: [[BigInt; 5]; 4] = std::array::from_fn(|_| {
            std::array::from_fn(|_| BigInt::one())
        });
        for i in 0..4 {
            let x = BigInt::from_u64(xs[i]);
            xp[i][1] = x.clone();
            xp[i][2] = x.mul(&x);
            xp[i][3] = xp[i][2].mul(&x);
            xp[i][4] = xp[i][2].mul(&xp[i][2]);
        }
        let mut vals = Vec::with_capacity(self.terms.len());
        for (&e, coeff) in &self.terms {
            let mut v = coeff.clone();
            for i in 0..4 {
                if e[i] > 0 {
                    v = v.mul(&xp[i][e[i] as usize]);
                }
            }
            vals.push(v);
        }
        vals
    }

    pub fn eval_monomials_rat(&self, xs: &[&BigRat; 4]) -> Vec<BigRat> {
        let mut xp = [
            vec![BigRat::from_i64(1); 5],
            vec![BigRat::from_i64(1); 5],
            vec![BigRat::from_i64(1); 5],
            vec![BigRat::from_i64(1); 5],
        ];
        for i in 0..4 {
            xp[i][1] = xs[i].clone();
            xp[i][2] = xs[i].mul(xs[i]);
            xp[i][3] = xp[i][2].mul(xs[i]);
            xp[i][4] = xp[i][2].mul(&xp[i][2]);
        }
        let mut vals = Vec::with_capacity(self.terms.len());
        for (&e, coeff) in &self.terms {
            let mut v = BigRat::new(coeff.clone(), BigInt::one());
            for i in 0..4 {
                if e[i] > 0 {
                    v = v.mul(&xp[i][e[i] as usize]);
                }
            }
            vals.push(v);
        }
        vals
    }
}

#[inline]
fn v_ell_i128(mut x: i128, ell: i128) -> i32 {
    x = x.abs();
    let mut v = 0i32;
    while x % ell == 0 {
        v += 1;
        x /= ell;
    }
    v
}

/// Kapranov non-Archimedean corner check: returns `true` iff the minimum ell-adic valuation
/// among nonzero monomials is attained at least twice (`t_min >= 2`).
fn kapranov_hit_i128(mons: &[i128], ell: u32) -> bool {
    let mut min_v = i32::MAX;
    let mut count = 0usize;
    let el = ell as i128;
    for &m in mons {
        if m == 0 {
            continue;
        }
        let v = v_ell_i128(m, el);
        if v < min_v {
            min_v = v;
            count = 1;
        } else if v == min_v {
            count += 1;
        }
    }
    count >= 2
}

fn kapranov_hit_big(mons: &[BigInt], ell: u32) -> bool {
    let mut min_v = i32::MAX;
    let mut count = 0usize;
    for m in mons {
        if m.is_zero() {
            continue;
        }
        let v = m.v_ell(ell);
        if v < min_v {
            min_v = v;
            count = 1;
        } else if v == min_v {
            count += 1;
        }
    }
    count >= 2
}

fn kapranov_hit_rat(mons: &[BigRat], ell: u32) -> bool {
    let mut min_v = i32::MAX;
    let mut count = 0usize;
    for m in mons {
        if m.is_zero() {
            continue;
        }
        let v = m.v_ell(ell);
        if v < min_v {
            min_v = v;
            count = 1;
        } else if v == min_v {
            count += 1;
        }
    }
    count >= 2
}

/// Archimedean amoeba checks on monomial magnitudes:
/// 1. `triangle_ok`: `|m_(1)| <= sum_{j>=2} |m_(j)|` (necessary for exact sum == 0)
/// 2. `near_tie`: `|m_(2)| / |m_(1)| >= 0.5` (log-tropical corner `|v_inf(m1) - v_inf(m2)| <= log 2`)
fn archimedean_checks_f64(mags: &[f64]) -> (bool, bool) {
    let mut max1 = 0.0f64;
    let mut max2 = 0.0f64;
    let mut total = 0.0f64;
    for &x in mags {
        total += x;
        if x >= max1 {
            max2 = max1;
            max1 = x;
        } else if x > max2 {
            max2 = x;
        }
    }
    let triangle_ok = max1 <= (total - max1) * (1.0 + 1e-12);
    let near_tie = max1 > 0.0 && (max2 / max1) >= 0.5;
    (triangle_ok, near_tie)
}

#[derive(Clone, Debug)]
pub struct TwoPropStat {
    pub label: String,
    pub n_gen: usize,
    pub hits_gen: usize,
    pub n_rand: usize,
    pub hits_rand: usize,
    pub rate_gen: f64,
    pub rate_rand: f64,
    pub z_score: f64,
    pub chi2: f64,
}

impl TwoPropStat {
    pub fn compute(label: impl Into<String>, hits_gen: usize, n_gen: usize, hits_rand: usize, n_rand: usize) -> Self {
        let rg = (hits_gen as f64) / (n_gen as f64);
        let rr = (hits_rand as f64) / (n_rand as f64);
        let p_pool = ((hits_gen + hits_rand) as f64) / ((n_gen + n_rand) as f64);
        let se = (p_pool * (1.0 - p_pool) * (1.0 / (n_gen as f64) + 1.0 / (n_rand as f64))).sqrt();
        let z = if se > 1e-15 { (rg - rr) / se } else { 0.0 };
        Self {
            label: label.into(),
            n_gen,
            hits_gen,
            n_rand,
            hits_rand,
            rate_gen: rg,
            rate_rand: rr,
            z_score: z,
            chi2: z * z,
        }
    }
}

#[derive(Clone, Debug)]
pub struct EqPositiveControlResult {
    pub curve_name: String,
    pub s3_triples: usize,
    pub s3_exact_zero: usize,
    pub s3_kapranov_hits: Vec<(u32, usize)>,
    pub s3_rand_triples: usize,
    pub s3_rand_kapranov_hits: Vec<(u32, usize)>,
    pub s4_quads: usize,
    pub s4_exact_zero: usize,
    pub s4_kapranov_hits: Vec<(u32, usize)>,
    pub s4_rand_quads: usize,
    pub s4_rand_kapranov_hits: Vec<(u32, usize)>,
}

#[derive(Clone, Debug)]
pub struct CurveTropicalSummary {
    pub curve_idx: usize,
    pub bits: u32,
    pub p: u64,
    pub order: u64,
    pub s3_gen_tested: usize,
    pub s3_mod_p_zero: usize,
    pub s3_mean_logp_quotient: f64,
    pub s4_gen_tested: usize,
    pub s4_mod_p_zero: usize,
    pub s4_num_monomials: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub eq_controls: Vec<EqPositiveControlResult>,
    pub curves: Vec<CurveTropicalSummary>,
    pub s3_stats: Vec<TwoPropStat>,
    pub s4_stats: Vec<TwoPropStat>,
    pub total_s3_genuine: usize,
    pub total_s3_random: usize,
    pub total_s4_genuine: usize,
    pub total_s4_random: usize,
    pub mean_s3_logp_quotient: f64,
}

fn generate_eq_point_pool(curve: &CurveQ, gens: &[PointQ]) -> Vec<PointQ> {
    let mut pool = Vec::new();
    let add_if_compact = |pool: &mut Vec<PointQ>, pt: PointQ| {
        if let PointQ::Aff(ref x, ref y) = pt {
            if x.num.bit_len() <= 48 && x.den.bit_len() <= 48 && y.num.bit_len() <= 72 && !pool.contains(&pt) {
                assert!(curve.is_on_curve(&pt));
                pool.push(pt);
            }
        }
    };
    for g in gens {
        add_if_compact(&mut pool, g.clone());
        add_if_compact(&mut pool, curve.neg(g));
    }
    // Expand by pairwise sums and differences for 2 rounds
    for _ in 0..2 {
        let cur = pool.clone();
        for i in 0..cur.len() {
            for j in i..cur.len() {
                if pool.len() >= 48 {
                    return pool;
                }
                let s = curve.add(&cur[i], &cur[j]);
                add_if_compact(&mut pool, s);
            }
        }
    }
    pool
}

fn run_eq_positive_controls(
    ell_primes: &[u32],
    s3_per_curve: usize,
    s4_per_curve: usize,
    rng: &mut SplitMix64,
) -> Vec<EqPositiveControlResult> {
    let specs: Vec<(CurveQ, Vec<PointQ>)> = vec![
        (
            CurveQ {
                name: "E_Q: y^2 = x^3 - 7x + 10",
                a: -7,
                b: 10,
            },
            vec![
                PointQ::Aff(BigRat::from_i64(1), BigRat::from_i64(2)),
                PointQ::Aff(BigRat::from_i64(2), BigRat::from_i64(2)),
                PointQ::Aff(BigRat::from_i64(-2), BigRat::from_i64(4)),
            ],
        ),
        (
            CurveQ {
                name: "E_Q: y^2 = x^3 + 17",
                a: 0,
                b: 17,
            },
            vec![
                PointQ::Aff(BigRat::from_i64(-2), BigRat::from_i64(3)),
                PointQ::Aff(BigRat::from_i64(-1), BigRat::from_i64(4)),
                PointQ::Aff(BigRat::from_i64(2), BigRat::from_i64(5)),
            ],
        ),
        (
            CurveQ {
                name: "E_Q: y^2 = x^3 - 4x + 4",
                a: -4,
                b: 4,
            },
            vec![
                PointQ::Aff(BigRat::from_i64(0), BigRat::from_i64(2)),
                PointQ::Aff(BigRat::from_i64(2), BigRat::from_i64(2)),
                PointQ::Aff(BigRat::from_i64(1), BigRat::from_i64(1)),
            ],
        ),
    ];

    let mut out = Vec::new();
    for (curve, gens) in specs {
        let pool = generate_eq_point_pool(&curve, &gens);
        assert!(pool.len() >= 20, "need rich rational point pool on {}", curve.name);
        let s4_poly = Poly4::build_s4(curve.a, curve.b);

        let mut s3_zero = 0usize;
        let mut s3_hits = vec![0usize; ell_primes.len()];
        let mut s3_rand_hits = vec![0usize; ell_primes.len()];

        // Genuine S_3 triples: P1 + P2 = P3
        let mut gen_s3 = 0usize;
        while gen_s3 < s3_per_curve {
            let p1 = &pool[rng.gen_range(pool.len() as u64) as usize];
            let p2 = &pool[rng.gen_range(pool.len() as u64) as usize];
            let p3 = curve.add(p1, p2);
            if let (PointQ::Aff(x1, _), PointQ::Aff(x2, _), PointQ::Aff(x3, _)) = (p1, p2, &p3) {
                if x1 == x2 || x1 == x3 || x2 == x3 {
                    continue;
                }
                let mons = s3_monomials_rat(curve.a, curve.b, x1, x2, x3);
                let mut sum = BigRat::zero();
                for m in &mons {
                    sum = sum.add(m);
                }
                assert!(sum.is_zero(), "char-0 S_3 must vanish identically on E(Q)");
                s3_zero += 1;
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_rat(&mons, ell) {
                        s3_hits[li] += 1;
                    }
                }
                gen_s3 += 1;
            }
        }

        // Random non-relation S_3 triples from same pool
        let mut rand_s3 = 0usize;
        while rand_s3 < s3_per_curve {
            let p1 = &pool[rng.gen_range(pool.len() as u64) as usize];
            let p2 = &pool[rng.gen_range(pool.len() as u64) as usize];
            let p3 = &pool[rng.gen_range(pool.len() as u64) as usize];
            if let (PointQ::Aff(x1, _), PointQ::Aff(x2, _), PointQ::Aff(x3, _)) = (p1, p2, p3) {
                if x1 == x2 || x1 == x3 || x2 == x3 {
                    continue;
                }
                let mons = s3_monomials_rat(curve.a, curve.b, x1, x2, x3);
                let mut sum = BigRat::zero();
                for m in &mons {
                    sum = sum.add(m);
                }
                if sum.is_zero() {
                    continue;
                }
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_rat(&mons, ell) {
                        s3_rand_hits[li] += 1;
                    }
                }
                rand_s3 += 1;
            }
        }

        // Genuine S_4 quadruples: P1 + P2 + P3 = P4 (use small subset of pool for speed)
        let small_n = pool.len().min(16);
        let mut s4_zero = 0usize;
        let mut s4_hits = vec![0usize; ell_primes.len()];
        let mut s4_rand_hits = vec![0usize; ell_primes.len()];
        let mut gen_s4 = 0usize;
        while gen_s4 < s4_per_curve {
            let p1 = &pool[rng.gen_range(small_n as u64) as usize];
            let p2 = &pool[rng.gen_range(small_n as u64) as usize];
            let p3 = &pool[rng.gen_range(small_n as u64) as usize];
            let p4 = curve.add(&curve.add(p1, p2), p3);
            if let (
                PointQ::Aff(x1, _),
                PointQ::Aff(x2, _),
                PointQ::Aff(x3, _),
                PointQ::Aff(x4, _),
            ) = (p1, p2, p3, &p4)
            {
                if x4.num.bit_len() > 48 || x4.den.bit_len() > 48 {
                    continue;
                }
                if x1 == x2 || x1 == x3 || x1 == x4 || x2 == x3 || x2 == x4 || x3 == x4 {
                    continue;
                }
                let mons = s4_poly.eval_monomials_rat(&[x1, x2, x3, x4]);
                let mut sum = BigRat::zero();
                for m in &mons {
                    sum = sum.add(m);
                }
                assert!(sum.is_zero(), "char-0 S_4 must vanish identically on E(Q)");
                s4_zero += 1;
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_rat(&mons, ell) {
                        s4_hits[li] += 1;
                    }
                }
                gen_s4 += 1;
            }
        }

        let mut rand_s4 = 0usize;
        while rand_s4 < s4_per_curve {
            let p1 = &pool[rng.gen_range(small_n as u64) as usize];
            let p2 = &pool[rng.gen_range(small_n as u64) as usize];
            let p3 = &pool[rng.gen_range(small_n as u64) as usize];
            let p4 = &pool[rng.gen_range(small_n as u64) as usize];
            if let (
                PointQ::Aff(x1, _),
                PointQ::Aff(x2, _),
                PointQ::Aff(x3, _),
                PointQ::Aff(x4, _),
            ) = (p1, p2, p3, p4)
            {
                if x1 == x2 || x1 == x3 || x1 == x4 || x2 == x3 || x2 == x4 || x3 == x4 {
                    continue;
                }
                let mons = s4_poly.eval_monomials_rat(&[x1, x2, x3, x4]);
                let mut sum = BigRat::zero();
                for m in &mons {
                    sum = sum.add(m);
                }
                if sum.is_zero() {
                    continue;
                }
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_rat(&mons, ell) {
                        s4_rand_hits[li] += 1;
                    }
                }
                rand_s4 += 1;
            }
        }

        for li in 0..ell_primes.len() {
            assert_eq!(s3_hits[li], s3_per_curve, "E(Q) S_3 must hit Kapranov 100%");
            assert_eq!(s4_hits[li], s4_per_curve, "E(Q) S_4 must hit Kapranov 100%");
        }

        out.push(EqPositiveControlResult {
            curve_name: curve.name.to_string(),
            s3_triples: s3_per_curve,
            s3_exact_zero: s3_zero,
            s3_kapranov_hits: ell_primes
                .iter()
                .copied()
                .zip(s3_hits)
                .collect(),
            s3_rand_triples: s3_per_curve,
            s3_rand_kapranov_hits: ell_primes
                .iter()
                .copied()
                .zip(s3_rand_hits)
                .collect(),
            s4_quads: s4_per_curve,
            s4_exact_zero: s4_zero,
            s4_kapranov_hits: ell_primes
                .iter()
                .copied()
                .zip(s4_hits)
                .collect(),
            s4_rand_quads: s4_per_curve,
            s4_rand_kapranov_hits: ell_primes
                .iter()
                .copied()
                .zip(s4_rand_hits)
                .collect(),
        });
    }
    out
}

fn random_point(curve: &CurveFp, rng: &mut SplitMix64) -> PointFp {
    let k = 1 + rng.gen_range(curve.order - 1);
    curve.mul(curve.gen, k)
}

#[derive(Clone, Debug)]
pub struct Panel3Config<'a> {
    pub stream_curves: u64,
    pub stream_s3: u64,
    pub stream_s4: u64,
    pub stream_eq: u64,
    pub bit_schedule: &'a [u32],
    pub s3_per_curve: usize,
    pub s4_per_curve: usize,
    pub ell_primes: &'a [u32],
    pub eq_s3_per_curve: usize,
    pub eq_s4_per_curve: usize,
}

pub fn run_panel3(cfg: &Panel3Config<'_>) -> Panel3Result {
    let mut rng_c = SplitMix64::new(cfg.stream_curves);
    let mut rng_s3 = SplitMix64::new(cfg.stream_s3);
    let mut rng_s4 = SplitMix64::new(cfg.stream_s4);
    let mut rng_eq = SplitMix64::new(cfg.stream_eq);
    let bit_schedule = cfg.bit_schedule;
    let s3_per_curve = cfg.s3_per_curve;
    let s4_per_curve = cfg.s4_per_curve;
    let ell_primes = cfg.ell_primes;
    let eq_s3_per_curve = cfg.eq_s3_per_curve;
    let eq_s4_per_curve = cfg.eq_s4_per_curve;

    let eq_controls =
        run_eq_positive_controls(ell_primes, eq_s3_per_curve, eq_s4_per_curve, &mut rng_eq);

    // Pooled counters: ell_primes + [arch_triangle, arch_near_tie]
    let n_ell = ell_primes.len();
    let mut s3_gen_ell = vec![0usize; n_ell];
    let mut s3_rand_ell = vec![0usize; n_ell];
    let mut s3_gen_tri = 0usize;
    let mut s3_rand_tri = 0usize;
    let mut s3_gen_tie = 0usize;
    let mut s3_rand_tie = 0usize;

    let mut s4_gen_ell = vec![0usize; n_ell];
    let mut s4_rand_ell = vec![0usize; n_ell];
    let mut s4_gen_tri = 0usize;
    let mut s4_rand_tri = 0usize;
    let mut s4_gen_tie = 0usize;
    let mut s4_rand_tie = 0usize;

    let mut curves_out = Vec::new();
    let mut total_s3_logp_q = 0.0f64;
    let mut total_s3_q_count = 0usize;

    for (c_idx, &bits) in bit_schedule.iter().enumerate() {
        let curve = generate_prime_order_curve(bits, &mut rng_c);
        let p_i128 = curve.p as i128;
        let a_i128 = curve.a as i128;
        let b_i128 = curve.b as i128;
        let p_big = BigInt::from_u64(curve.p);
        let log_p = (curve.p as f64).ln();

        // Build exact S_4 polynomial for this curve
        let s4_poly = Poly4::build_s4(curve.a as i64, curve.b as i64);

        // S_3 genuine triples: P1 + P2 = Q
        let mut s3_zero_ok = 0usize;
        let mut curve_logp_q = 0.0f64;
        let mut curve_q_n = 0usize;
        let mut done_gen = 0usize;
        while done_gen < s3_per_curve {
            let p1 = random_point(&curve, &mut rng_s3);
            let p2 = random_point(&curve, &mut rng_s3);
            let pq = curve.add(p1, p2);
            if let (PointFp::Aff(x1, _), PointFp::Aff(x2, _), PointFp::Aff(xq, _)) = (p1, p2, pq) {
                if x1 == x2 || x1 == xq || x2 == xq {
                    continue;
                }
                let mons = s3_monomials_i128(a_i128, b_i128, x1 as i128, x2 as i128, xq as i128);
                let sum: i128 = mons.iter().sum();
                assert_eq!(sum.rem_euclid(p_i128), 0, "S_3 must vanish mod p");
                s3_zero_ok += 1;
                let q_abs = (sum / p_i128).unsigned_abs();
                if q_abs > 0 {
                    let lpq = (q_abs as f64).ln() / log_p;
                    curve_logp_q += lpq;
                    curve_q_n += 1;
                    total_s3_logp_q += lpq;
                    total_s3_q_count += 1;
                }
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_i128(&mons, ell) {
                        s3_gen_ell[li] += 1;
                    }
                }
                let mags: [f64; 13] = mons.map(|v| (v.unsigned_abs()) as f64);
                let (tri, tie) = archimedean_checks_f64(&mags);
                if tri {
                    s3_gen_tri += 1;
                }
                if tie {
                    s3_gen_tie += 1;
                }
                done_gen += 1;
            }
        }

        // S_3 matched random non-relation triples drawn from exact E(F_p) point marginal
        let mut done_rand = 0usize;
        while done_rand < s3_per_curve {
            let p1 = random_point(&curve, &mut rng_s3);
            let p2 = random_point(&curve, &mut rng_s3);
            let p3 = random_point(&curve, &mut rng_s3);
            if let (PointFp::Aff(x1, _), PointFp::Aff(x2, _), PointFp::Aff(x3, _)) = (p1, p2, p3) {
                if x1 == x2 || x1 == x3 || x2 == x3 {
                    continue;
                }
                let mons = s3_monomials_i128(a_i128, b_i128, x1 as i128, x2 as i128, x3 as i128);
                let sum: i128 = mons.iter().sum();
                if sum.rem_euclid(p_i128) == 0 {
                    continue;
                }
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_i128(&mons, ell) {
                        s3_rand_ell[li] += 1;
                    }
                }
                let mags: [f64; 13] = mons.map(|v| (v.unsigned_abs()) as f64);
                let (tri, tie) = archimedean_checks_f64(&mags);
                if tri {
                    s3_rand_tri += 1;
                }
                if tie {
                    s3_rand_tie += 1;
                }
                done_rand += 1;
            }
        }

        // S_4 genuine quadruples: P1 + P2 + P3 = Q
        let mut s4_zero_ok = 0usize;
        let mut done_s4_gen = 0usize;
        while done_s4_gen < s4_per_curve {
            let p1 = random_point(&curve, &mut rng_s4);
            let p2 = random_point(&curve, &mut rng_s4);
            let p3 = random_point(&curve, &mut rng_s4);
            let pq = curve.add(curve.add(p1, p2), p3);
            if let (
                PointFp::Aff(x1, _),
                PointFp::Aff(x2, _),
                PointFp::Aff(x3, _),
                PointFp::Aff(xq, _),
            ) = (p1, p2, p3, pq)
            {
                if x1 == x2 || x1 == x3 || x1 == xq || x2 == x3 || x2 == xq || x3 == xq {
                    continue;
                }
                let mons = s4_poly.eval_monomials_big(&[x1, x2, x3, xq]);
                let mut sum = BigInt::zero();
                for m in &mons {
                    sum = sum.add(m);
                }
                assert!(
                    sum.rem_euclid(&p_big).is_zero(),
                    "S_4 must vanish mod p on genuine 4-relation"
                );
                s4_zero_ok += 1;
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_big(&mons, ell) {
                        s4_gen_ell[li] += 1;
                    }
                }
                let mags: Vec<f64> = mons.iter().map(|m| m.to_f64_abs()).collect();
                let (tri, tie) = archimedean_checks_f64(&mags);
                if tri {
                    s4_gen_tri += 1;
                }
                if tie {
                    s4_gen_tie += 1;
                }
                done_s4_gen += 1;
            }
        }

        // S_4 matched random non-relation quadruples
        let mut done_s4_rand = 0usize;
        while done_s4_rand < s4_per_curve {
            let p1 = random_point(&curve, &mut rng_s4);
            let p2 = random_point(&curve, &mut rng_s4);
            let p3 = random_point(&curve, &mut rng_s4);
            let p4 = random_point(&curve, &mut rng_s4);
            if let (
                PointFp::Aff(x1, _),
                PointFp::Aff(x2, _),
                PointFp::Aff(x3, _),
                PointFp::Aff(x4, _),
            ) = (p1, p2, p3, p4)
            {
                if x1 == x2 || x1 == x3 || x1 == x4 || x2 == x3 || x2 == x4 || x3 == x4 {
                    continue;
                }
                let mons = s4_poly.eval_monomials_big(&[x1, x2, x3, x4]);
                let mut sum = BigInt::zero();
                for m in &mons {
                    sum = sum.add(m);
                }
                if sum.rem_euclid(&p_big).is_zero() {
                    continue;
                }
                for (li, &ell) in ell_primes.iter().enumerate() {
                    if kapranov_hit_big(&mons, ell) {
                        s4_rand_ell[li] += 1;
                    }
                }
                let mags: Vec<f64> = mons.iter().map(|m| m.to_f64_abs()).collect();
                let (tri, tie) = archimedean_checks_f64(&mags);
                if tri {
                    s4_rand_tri += 1;
                }
                if tie {
                    s4_rand_tie += 1;
                }
                done_s4_rand += 1;
            }
        }

        curves_out.push(CurveTropicalSummary {
            curve_idx: c_idx,
            bits,
            p: curve.p,
            order: curve.order,
            s3_gen_tested: s3_per_curve,
            s3_mod_p_zero: s3_zero_ok,
            s3_mean_logp_quotient: curve_logp_q / (curve_q_n.max(1) as f64),
            s4_gen_tested: s4_per_curve,
            s4_mod_p_zero: s4_zero_ok,
            s4_num_monomials: s4_poly.terms.len(),
        });
    }

    let tot_s3 = bit_schedule.len() * s3_per_curve;
    let tot_s4 = bit_schedule.len() * s4_per_curve;

    let mut s3_stats = Vec::new();
    let mut s4_stats = Vec::new();
    for (li, &ell) in ell_primes.iter().enumerate() {
        s3_stats.push(TwoPropStat::compute(
            format!("ell={ell}"),
            s3_gen_ell[li],
            tot_s3,
            s3_rand_ell[li],
            tot_s3,
        ));
        s4_stats.push(TwoPropStat::compute(
            format!("ell={ell}"),
            s4_gen_ell[li],
            tot_s4,
            s4_rand_ell[li],
            tot_s4,
        ));
    }
    s3_stats.push(TwoPropStat::compute(
        "arch_triangle",
        s3_gen_tri,
        tot_s3,
        s3_rand_tri,
        tot_s3,
    ));
    s3_stats.push(TwoPropStat::compute(
        "arch_near_tie",
        s3_gen_tie,
        tot_s3,
        s3_rand_tie,
        tot_s3,
    ));
    s4_stats.push(TwoPropStat::compute(
        "arch_triangle",
        s4_gen_tri,
        tot_s4,
        s4_rand_tri,
        tot_s4,
    ));
    s4_stats.push(TwoPropStat::compute(
        "arch_near_tie",
        s4_gen_tie,
        tot_s4,
        s4_rand_tie,
        tot_s4,
    ));

    Panel3Result {
        eq_controls,
        curves: curves_out,
        s3_stats,
        s4_stats,
        total_s3_genuine: tot_s3,
        total_s3_random: tot_s3,
        total_s4_genuine: tot_s4,
        total_s4_random: tot_s4,
        mean_s3_logp_quotient: total_s3_logp_q / (total_s3_q_count.max(1) as f64),
    }
}
