use crate::fp::{fp_add, fp_inv, fp_mul, fp_neg, fp_sub, legendre_symbol, FpCounter, SplitMix64};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order_r: u64,
    pub gen_g: Point,
    pub two_b: u64,
    pub four_b: u64,
}

impl Curve {
    pub fn new(p: u64, a: u64, b: u64, order_r: u64, gx: u64, gy: u64) -> Self {
        let mut dummy = FpCounter::default();
        let two_b = fp_add(b % p, b % p, p, &mut dummy);
        let four_b = fp_add(two_b, two_b, p, &mut dummy);
        let c = Self {
            p,
            a: a % p,
            b: b % p,
            order_r,
            gen_g: Point::Affine {
                x: gx % p,
                y: gy % p,
            },
            two_b,
            four_b,
        };
        assert!(c.is_nonsingular(), "curve must be nonsingular");
        assert!(c.is_on_curve(c.gen_g), "generator must lie on curve");
        c
    }

    pub fn frozen_panel() -> [Self; 3] {
        [
            Self::new(65_537, 1, 154, 65_167, 5, 15_572),
            Self::new(131_101, 1, 27, 131_113, 2, 18_908),
            Self::new(262_147, 1, 6, 262_111, 2, 4),
        ]
    }

    pub fn is_nonsingular(&self) -> bool {
        let mut ctr = FpCounter::default();
        let a2 = fp_mul(self.a, self.a, self.p, &mut ctr);
        let a3 = fp_mul(a2, self.a, self.p, &mut ctr);
        let b2 = fp_mul(self.b, self.b, self.p, &mut ctr);
        let t1 = fp_mul(4 % self.p, a3, self.p, &mut ctr);
        let t2 = fp_mul(27 % self.p, b2, self.p, &mut ctr);
        fp_add(t1, t2, self.p, &mut ctr) != 0
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                let mut ctr = FpCounter::default();
                let lhs = fp_mul(y, y, self.p, &mut ctr);
                let x2 = fp_mul(x, x, self.p, &mut ctr);
                let x3 = fp_mul(x2, x, self.p, &mut ctr);
                let ax = fp_mul(self.a, x, self.p, &mut ctr);
                let rhs = fp_add(fp_add(x3, ax, self.p, &mut ctr), self.b, self.p, &mut ctr);
                lhs == rhs
            }
        }
    }

    pub fn count_points_legendre(&self) -> u64 {
        let mut count = 1u64;
        for x in 0..self.p {
            let x2 = ((u128::from(x) * u128::from(x)) % u128::from(self.p)) as u64;
            let x3 = ((u128::from(x2) * u128::from(x)) % u128::from(self.p)) as u64;
            let ax = ((u128::from(self.a) * u128::from(x)) % u128::from(self.p)) as u64;
            let rhs = (x3 + ax + self.b) % self.p;
            let ls = legendre_symbol(rhs, self.p);
            if ls == 0 {
                count += 1;
            } else if ls == 1 {
                count += 2;
            }
        }
        count
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                let mut ctr = FpCounter::default();
                Point::Affine {
                    x,
                    y: fp_neg(y, self.p, &mut ctr),
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                let mut ctr = FpCounter::default();
                if x1 == x2 {
                    if fp_add(y1, y2, self.p, &mut ctr) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = fp_mul(x1, x1, self.p, &mut ctr);
                    let num = fp_add(
                        fp_mul(3 % self.p, x1_sq, self.p, &mut ctr),
                        self.a,
                        self.p,
                        &mut ctr,
                    );
                    let den = fp_add(y1, y1, self.p, &mut ctr);
                    let inv_den = fp_inv(den, self.p, &mut ctr).expect("2y1 != 0");
                    let lam = fp_mul(num, inv_den, self.p, &mut ctr);
                    let lam2 = fp_mul(lam, lam, self.p, &mut ctr);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p, &mut ctr), x2, self.p, &mut ctr);
                    let y3 = fp_sub(
                        fp_mul(lam, fp_sub(x1, x3, self.p, &mut ctr), self.p, &mut ctr),
                        y1,
                        self.p,
                        &mut ctr,
                    );
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = fp_sub(y2, y1, self.p, &mut ctr);
                    let den = fp_sub(x2, x1, self.p, &mut ctr);
                    let inv_den = fp_inv(den, self.p, &mut ctr).expect("x2 != x1");
                    let lam = fp_mul(num, inv_den, self.p, &mut ctr);
                    let lam2 = fp_mul(lam, lam, self.p, &mut ctr);
                    let x3 = fp_sub(fp_sub(lam2, x1, self.p, &mut ctr), x2, self.p, &mut ctr);
                    let y3 = fp_sub(
                        fp_mul(lam, fp_sub(x1, x3, self.p, &mut ctr), self.p, &mut ctr),
                        y1,
                        self.p,
                        &mut ctr,
                    );
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Infinity;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Computes `(A, B, C)` coefficients of `f_3(u, v, Z) = A Z^2 + B Z + C`
    /// charging exact `5` multiplications and `7` additions/subtractions.
    #[inline]
    pub fn semaev3_quad_coeffs(&self, u: u64, v: u64, ctr: &mut FpCounter) -> (u64, u64, u64) {
        let p = self.p;
        let diff = fp_sub(u, v, p, ctr);
        let cap_a = fp_mul(diff, diff, p, ctr);
        let sum = fp_add(u, v, p, ctr);
        let prod = fp_mul(u, v, p, ctr);
        let prod_plus_a = fp_add(prod, self.a, p, ctr);
        let inner = fp_add(fp_mul(sum, prod_plus_a, p, ctr), self.two_b, p, ctr);
        let two_inner = fp_add(inner, inner, p, ctr);
        let cap_b = fp_neg(two_inner, p, ctr);
        let prod_minus_a = fp_sub(prod, self.a, p, ctr);
        let sq = fp_mul(prod_minus_a, prod_minus_a, p, ctr);
        let four_b_sum = fp_mul(self.four_b, sum, p, ctr);
        let cap_c = fp_sub(sq, four_b_sum, p, ctr);
        (cap_a, cap_b, cap_c)
    }

    /// Evaluates Semaev `f_3(x_1, x_2, x_3)` over `F_p`.
    pub fn semaev3_eval(&self, x1: u64, x2: u64, x3: u64, ctr: &mut FpCounter) -> u64 {
        let (a, b, c) = self.semaev3_quad_coeffs(x1, x2, ctr);
        let p = self.p;
        let x3_sq = fp_mul(x3, x3, p, ctr);
        let t1 = fp_mul(a, x3_sq, p, ctr);
        let t2 = fp_mul(b, x3, p, ctr);
        fp_add(fp_add(t1, t2, p, ctr), c, p, ctr)
    }

    /// Evaluates the 4-argument `m = 3` Semaev resultant
    /// `S_3^(4)(x_1, x_2, x_3, x_R) = Res_Z(f_3(x_1, x_2, Z), f_3(x_3, x_R, Z))`
    /// charging exact `18` multiplications and `18` additions/subtractions (`36` `F_p` ops).
    #[inline]
    pub fn semaev4_eval(&self, x1: u64, x2: u64, x3: u64, xr: u64, ctr: &mut FpCounter) -> u64 {
        let (a1, b1, c1) = self.semaev3_quad_coeffs(x1, x2, ctr);
        let (a2, b2, c2) = self.semaev3_quad_coeffs(x3, xr, ctr);
        let p = self.p;
        let a1c2 = fp_mul(a1, c2, p, ctr);
        let a2c1 = fp_mul(a2, c1, p, ctr);
        let dac = fp_sub(a1c2, a2c1, p, ctr);

        let a1b2 = fp_mul(a1, b2, p, ctr);
        let a2b1 = fp_mul(a2, b1, p, ctr);
        let dab = fp_sub(a1b2, a2b1, p, ctr);

        let b1c2 = fp_mul(b1, c2, p, ctr);
        let b2c1 = fp_mul(b2, c1, p, ctr);
        let dbc = fp_sub(b1c2, b2c1, p, ctr);

        let sq = fp_mul(dac, dac, p, ctr);
        let pr = fp_mul(dab, dbc, p, ctr);
        fp_sub(sq, pr, p, ctr)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FbMode {
    General,
    Stride,
}

impl FbMode {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::General => "general_fb",
            Self::Stride => "stride_fb",
        }
    }

    pub fn id(self) -> u64 {
        match self {
            Self::General => 1,
            Self::Stride => 2,
        }
    }
}

#[derive(Clone, Debug)]
pub struct FactorBase {
    pub mode: FbMode,
    pub points: Vec<Point>,
    pub xs: Vec<u64>,
    pub scalars: Vec<u64>,
}

pub fn build_factor_base(curve: &Curve, b_size: usize, mode: FbMode, root_seed: u64) -> FactorBase {
    let half_r = (curve.order_r - 1) / 2;
    match mode {
        FbMode::General => {
            let mut rng =
                SplitMix64::from_domain(root_seed, &[101, curve.p, b_size as u64, mode.id()]);
            let mut points = Vec::with_capacity(b_size);
            let mut xs = Vec::with_capacity(b_size);
            let mut scalars = Vec::with_capacity(b_size);
            while points.len() < b_size {
                let s = 1 + rng.next_range(half_r);
                let pt = curve.scalar_mul(s, curve.gen_g);
                if let Point::Affine { x, .. } = pt {
                    if !xs.contains(&x) {
                        points.push(pt);
                        xs.push(x);
                        scalars.push(s);
                    }
                }
            }
            FactorBase {
                mode,
                points,
                xs,
                scalars,
            }
        }
        FbMode::Stride => {
            let mut rng =
                SplitMix64::from_domain(root_seed, &[102, curve.p, b_size as u64, mode.id()]);
            loop {
                let s0 = 1 + rng.next_range(curve.order_r - 1);
                let stride = 1 + rng.next_range(half_r);
                let mut points = Vec::with_capacity(b_size);
                let mut xs = Vec::with_capacity(b_size);
                let mut scalars = Vec::with_capacity(b_size);
                let mut ok = true;
                for j in 0..b_size {
                    let s = (s0 + (j as u64) * stride) % curve.order_r;
                    if s == 0 {
                        ok = false;
                        break;
                    }
                    let pt = curve.scalar_mul(s, curve.gen_g);
                    match pt {
                        Point::Infinity => {
                            ok = false;
                            break;
                        }
                        Point::Affine { x, .. } => {
                            if xs.contains(&x) {
                                ok = false;
                                break;
                            }
                            points.push(pt);
                            xs.push(x);
                            scalars.push(s);
                        }
                    }
                }
                if ok {
                    return FactorBase {
                        mode,
                        points,
                        xs,
                        scalars,
                    };
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct TargetInstance {
    pub x_r: u64,
    pub planted_sat: bool,
    pub planted_witness: Option<(usize, usize, usize)>,
}

#[derive(Clone, Debug)]
pub struct DirectEnumResult {
    pub is_sat: bool,
    pub first_witness: Option<(usize, usize, usize)>,
    pub decomposing_triples: usize,
    pub first_hit_ops: u64,
    pub full_enum_ops: u64,
    pub cached_full_enum_ops: u64,
}

/// Exact `C(B + 2, 3)` algebraic `S_3` evaluation reference.
pub fn direct_semaev_enum(curve: &Curve, fb: &FactorBase, x_r: u64) -> DirectEnumResult {
    let b = fb.xs.len();
    let mut full_ctr = FpCounter::default();
    let mut first_hit_ops = None;
    let mut first_witness = None;
    let mut decomposing_triples = 0usize;

    for i0 in 0..b {
        for i1 in i0..b {
            for i2 in i1..b {
                let val =
                    curve.semaev4_eval(fb.xs[i0], fb.xs[i1], fb.xs[i2], x_r, &mut full_ctr);
                if val == 0 {
                    decomposing_triples += 1;
                    if first_witness.is_none() {
                        first_witness = Some((i0, i1, i2));
                        first_hit_ops = Some(full_ctr.total_ops());
                    }
                }
            }
        }
    }

    // Also compute cached-(i2, x_r) exact F_p operations for transparency.
    let mut cached_ctr = FpCounter::default();
    let mut xr_quads = Vec::with_capacity(b);
    for &x2 in &fb.xs {
        xr_quads.push(curve.semaev3_quad_coeffs(x2, x_r, &mut cached_ctr));
    }
    let p = curve.p;
    for i0 in 0..b {
        for i1 in i0..b {
            let (a1, b1, c1) = curve.semaev3_quad_coeffs(fb.xs[i0], fb.xs[i1], &mut cached_ctr);
            for &(a2, b2, c2) in xr_quads.iter().skip(i1) {
                let dac = fp_sub(
                    fp_mul(a1, c2, p, &mut cached_ctr),
                    fp_mul(a2, c1, p, &mut cached_ctr),
                    p,
                    &mut cached_ctr,
                );
                let dab = fp_sub(
                    fp_mul(a1, b2, p, &mut cached_ctr),
                    fp_mul(a2, b1, p, &mut cached_ctr),
                    p,
                    &mut cached_ctr,
                );
                let dbc = fp_sub(
                    fp_mul(b1, c2, p, &mut cached_ctr),
                    fp_mul(b2, c1, p, &mut cached_ctr),
                    p,
                    &mut cached_ctr,
                );
                let _ = fp_sub(
                    fp_mul(dac, dac, p, &mut cached_ctr),
                    fp_mul(dab, dbc, p, &mut cached_ctr),
                    p,
                    &mut cached_ctr,
                );
            }
        }
    }

    let full_ops = full_ctr.total_ops();
    DirectEnumResult {
        is_sat: first_witness.is_some(),
        first_witness,
        decomposing_triples,
        first_hit_ops: first_hit_ops.unwrap_or(full_ops),
        full_enum_ops: full_ops,
        cached_full_enum_ops: cached_ctr.total_ops(),
    }
}

pub fn sample_planted_sat_targets(
    curve: &Curve,
    fb: &FactorBase,
    count: usize,
    root_seed: u64,
    stream_tag: u64,
) -> Vec<TargetInstance> {
    let b = fb.points.len() as u64;
    let mut rng = SplitMix64::from_domain(
        root_seed,
        &[stream_tag, curve.p, b, fb.mode.id()],
    );
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let i0 = rng.next_range(b) as usize;
        let i1 = rng.next_range(b) as usize;
        let i2 = rng.next_range(b) as usize;
        let signs = rng.next_u64();
        let p0 = if (signs & 1) == 0 {
            fb.points[i0]
        } else {
            curve.neg(fb.points[i0])
        };
        let p1 = if (signs & 2) == 0 {
            fb.points[i1]
        } else {
            curve.neg(fb.points[i1])
        };
        let p2 = if (signs & 4) == 0 {
            fb.points[i2]
        } else {
            curve.neg(fb.points[i2])
        };
        let sum = curve.add(curve.add(p0, p1), p2);
        if let Point::Affine { x, .. } = sum {
            out.push(TargetInstance {
                x_r: x,
                planted_sat: true,
                planted_witness: Some((i0, i1, i2)),
            });
        }
    }
    out
}

pub fn sample_random_unsat_targets(
    curve: &Curve,
    fb: &FactorBase,
    count: usize,
    root_seed: u64,
    stream_tag: u64,
) -> Vec<TargetInstance> {
    let b = fb.points.len() as u64;
    let mut rng = SplitMix64::from_domain(
        root_seed,
        &[stream_tag, curve.p, b, fb.mode.id()],
    );
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let u = 1 + rng.next_range(curve.order_r - 1);
        let pt = curve.scalar_mul(u, curve.gen_g);
        if let Point::Affine { x, .. } = pt {
            let enum_res = direct_semaev_enum(curve, fb, x);
            if !enum_res.is_sat {
                out.push(TargetInstance {
                    x_r: x,
                    planted_sat: false,
                    planted_witness: None,
                });
            }
        }
    }
    out
}
