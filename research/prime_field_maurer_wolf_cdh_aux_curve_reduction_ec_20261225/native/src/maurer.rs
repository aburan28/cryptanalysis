use crate::ec::{
    crt_all, factorize, isqrt_u64, legendre, mod_add, mod_inv, mod_mul, mod_pow, mod_sqrt,
    mod_sub, AuxCurve, Curve, Point,
};
use std::collections::HashMap;

/// Pure black-box Computational Diffie-Hellman (CDH) oracle interface.
/// The Maurer-Wolf solver interacts with secrets ONLY through this trait.
pub trait CdhOracle {
    fn cdh(&mut self, p: Point, q: Point) -> Point;
    fn query_count(&self) -> u64;
}

/// Pure black-box Squaring Diffie-Hellman (SQDH) oracle interface.
pub trait SqdhOracle {
    fn sqdh(&mut self, p: Point) -> Point;
    fn query_count(&self) -> u64;
}

/// Ideal black-box CDH oracle for Positive Controls (Panels 1 & 2).
/// Internal BSGS table is strictly private; solvers can ONLY call `cdh(P, Q)`.
pub struct IdealCdhOracle {
    curve: Curve,
    g: Point,
    n: u64,
    step: u64,
    baby: HashMap<Point, u64>,
    giant_neg: Point,
    queries: u64,
}

impl IdealCdhOracle {
    pub fn new(curve: Curve, g: Point, n: u64) -> Self {
        let step = isqrt_u64(n) + 1;
        let mut baby = HashMap::with_capacity(step as usize + 1);
        let mut cur = Point::Infinity;
        for j in 0..step {
            baby.insert(cur, j);
            cur = curve.add(cur, g);
        }
        let giant_neg = curve.neg(cur);
        Self {
            curve,
            g,
            n,
            step,
            baby,
            giant_neg,
            queries: 0,
        }
    }

    fn internal_dlog(&self, pt: Point) -> u64 {
        let mut gamma = pt;
        for i in 0..=self.step + 1 {
            if let Some(&j) = self.baby.get(&gamma) {
                let k = (i * self.step + j) % self.n;
                if self.curve.mul(k, self.g) == pt {
                    return k;
                }
            }
            gamma = self.curve.add(gamma, self.giant_neg);
        }
        unreachable!("point must lie in <G>");
    }
}

impl CdhOracle for IdealCdhOracle {
    fn cdh(&mut self, p: Point, q: Point) -> Point {
        self.queries += 1;
        let a = self.internal_dlog(p);
        let b = self.internal_dlog(q);
        let prod = mod_mul(a, b, self.n);
        self.curve.mul(prod, self.g)
    }

    fn query_count(&self) -> u64 {
        self.queries
    }
}

/// Ideal black-box SQDH oracle for Panel 2A polarization verification.
pub struct IdealSqdhOracle {
    inner: IdealCdhOracle,
    sq_queries: u64,
}

impl IdealSqdhOracle {
    pub fn new(curve: Curve, g: Point, n: u64) -> Self {
        Self {
            inner: IdealCdhOracle::new(curve, g, n),
            sq_queries: 0,
        }
    }
}

impl SqdhOracle for IdealSqdhOracle {
    fn sqdh(&mut self, p: Point) -> Point {
        self.sq_queries += 1;
        self.inner.cdh(p, p)
    }

    fn query_count(&self) -> u64 {
        self.sq_queries
    }
}

/// Exact 3-call polarization reduction: `CDH(A, B) = [2^{-1} mod N](SQDH(A + B) - SQDH(A) - SQDH(B))`.
pub fn cdh_from_sqdh(
    curve: Curve,
    n: u64,
    p: Point,
    q: Point,
    oracle: &mut impl SqdhOracle,
) -> Point {
    let sum_pt = curve.add(p, q);
    let sq_sum = oracle.sqdh(sum_pt);
    let sq_p = oracle.sqdh(p);
    let sq_q = oracle.sqdh(q);
    let diff = curve.add(curve.add(sq_sum, curve.neg(sq_p)), curve.neg(sq_q));
    let two_inv = n.div_ceil(2);
    curve.mul(two_inv, diff)
}

/// Cold coordinate-only proxy implementing `CdhOracle` with ZERO secret oracle access.
/// Maps visible `(x(P), x(Q))` deterministically to a curve point via `x_p * x_q mod p`.
pub struct ColdCoordCdhProxy {
    curve: Curve,
    queries: u64,
}

impl ColdCoordCdhProxy {
    pub fn new(curve: Curve) -> Self {
        Self { curve, queries: 0 }
    }
}

impl CdhOracle for ColdCoordCdhProxy {
    fn cdh(&mut self, p: Point, q: Point) -> Point {
        self.queries += 1;
        let (x1, x2) = match (p, q) {
            (Point::Affine(x1, _), Point::Affine(x2, _)) => (x1, x2),
            _ => return Point::Infinity,
        };
        let base_x = mod_mul(x1, x2, self.curve.p);
        for d in 0..32u64 {
            let x = mod_add(base_x, d, self.curve.p);
            let x2 = mod_mul(x, x, self.curve.p);
            let x3 = mod_mul(x2, x, self.curve.p);
            let rhs = mod_add(
                mod_add(x3, mod_mul(self.curve.a, x, self.curve.p), self.curve.p),
                self.curve.b,
                self.curve.p,
            );
            if let Some(y) = mod_sqrt(rhs, self.curve.p) {
                return Point::Affine(x, y);
            }
        }
        Point::Infinity
    }

    fn query_count(&self) -> u64 {
        self.queries
    }
}

/// Implicit scalar `s in F_N` represented exclusively by `[s]G in E(F_p)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ImpScalar(pub Point);

/// Implicit arithmetic engine over `F_N` using ONLY `E(F_p)` ops + black-box `CdhOracle`.
pub struct ImpField<'a, O: CdhOracle> {
    pub curve: Curve,
    pub g: Point,
    pub n: u64,
    pub oracle: &'a mut O,
}

impl<'a, O: CdhOracle> ImpField<'a, O> {
    pub fn zero(&self) -> ImpScalar {
        ImpScalar(Point::Infinity)
    }

    pub fn one(&self) -> ImpScalar {
        ImpScalar(self.g)
    }

    pub fn constant(&self, c: u64) -> ImpScalar {
        ImpScalar(self.curve.mul(c % self.n, self.g))
    }

    pub fn add(&self, a: ImpScalar, b: ImpScalar) -> ImpScalar {
        ImpScalar(self.curve.add(a.0, b.0))
    }

    pub fn sub(&self, a: ImpScalar, b: ImpScalar) -> ImpScalar {
        ImpScalar(self.curve.add(a.0, self.curve.neg(b.0)))
    }

    pub fn scale(&self, c: u64, a: ImpScalar) -> ImpScalar {
        ImpScalar(self.curve.mul(c % self.n, a.0))
    }

    pub fn mul(&mut self, a: ImpScalar, b: ImpScalar) -> ImpScalar {
        if a.0 == Point::Infinity || b.0 == Point::Infinity {
            return self.zero();
        }
        if a.0 == self.g {
            return b;
        }
        if b.0 == self.g {
            return a;
        }
        ImpScalar(self.oracle.cdh(a.0, b.0))
    }

    pub fn sq(&mut self, a: ImpScalar) -> ImpScalar {
        self.mul(a, a)
    }

    pub fn pow(&mut self, mut base: ImpScalar, mut exp: u64) -> ImpScalar {
        let mut res = self.one();
        while exp > 0 {
            if exp & 1 == 1 {
                res = self.mul(res, base);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sq(base);
            }
        }
        res
    }

    pub fn inv(&mut self, a: ImpScalar) -> Option<ImpScalar> {
        if a.0 == Point::Infinity {
            return None;
        }
        Some(self.pow(a, self.n - 2))
    }

    /// Implicit Euler criterion: returns `true` iff `a` is a non-zero QR mod `N`.
    pub fn is_qr(&mut self, a: ImpScalar) -> bool {
        if a.0 == Point::Infinity {
            return false;
        }
        self.pow(a, (self.n - 1) / 2) == self.one()
    }

    /// Implicit square root mod `N` using ONLY `CdhOracle` calls.
    /// Uses direct `(N+1)/4` when `N == 3 mod 4` and implicit Tonelli-Shanks when `N == 1 mod 4`.
    pub fn sqrt(&mut self, a: ImpScalar) -> Option<ImpScalar> {
        if a.0 == Point::Infinity {
            return Some(self.zero());
        }
        if !self.is_qr(a) {
            return None;
        }
        if self.n % 4 == 3 {
            let r = self.pow(a, (self.n + 1) / 4);
            return if self.sq(r) == a { Some(r) } else { None };
        }
        // Implicit Tonelli-Shanks for N == 1 mod 4
        let mut q = self.n - 1;
        let mut s = 0u32;
        while q & 1 == 0 {
            q >>= 1;
            s += 1;
        }
        let mut z = 2u64;
        while legendre(z, self.n) != -1 {
            z += 1;
        }
        let mut m = s;
        let mut c = self.constant(mod_pow(z, q, self.n));
        let mut t = self.pow(a, q);
        let mut r = self.pow(a, q.div_ceil(2));
        let mut guard = 0u32;
        while t != self.one() {
            guard += 1;
            if guard > s + 2 {
                return None;
            }
            let mut i = 1u32;
            let mut tt = self.sq(t);
            while tt != self.one() {
                if i >= m {
                    return None;
                }
                tt = self.sq(tt);
                i += 1;
            }
            let b = self.pow(c, 1u64 << (m - i - 1));
            m = i;
            c = self.sq(b);
            t = self.mul(t, c);
            r = self.mul(r, b);
        }
        if self.sq(r) == a {
            Some(r)
        } else {
            None
        }
    }
}

/// Implicit point on `E_aux(F_N)` in Jacobian projective coordinates `(X : Y : Z)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImpJacPoint {
    Infinity,
    Jac {
        x: ImpScalar,
        y: ImpScalar,
        z: ImpScalar,
    },
}

/// Implicit point on `E_aux(F_N)` in affine coordinates `(x, y)`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ImpAffinePoint {
    Infinity,
    Affine { x: ImpScalar, y: ImpScalar },
}

fn imp_jac_double<O: CdhOracle>(
    f: &mut ImpField<'_, O>,
    aux_a: u64,
    pt: ImpJacPoint,
) -> ImpJacPoint {
    let (x1, y1, z1) = match pt {
        ImpJacPoint::Infinity => return ImpJacPoint::Infinity,
        ImpJacPoint::Jac { x, y, z } => (x, y, z),
    };
    if y1 == f.zero() || z1 == f.zero() {
        return ImpJacPoint::Infinity;
    }
    let y1_2 = f.sq(y1);
    let xy2 = f.mul(x1, y1_2);
    let s = f.scale(4, xy2);
    let x1_2 = f.sq(x1);
    let z1_2 = f.sq(z1);
    let z1_4 = f.sq(z1_2);
    let m = f.add(f.scale(3, x1_2), f.scale(aux_a, z1_4));
    let m2 = f.sq(m);
    let x3 = f.sub(m2, f.scale(2, s));
    let y1_4 = f.sq(y1_2);
    let s_minus_x3 = f.sub(s, x3);
    let m_diff = f.mul(m, s_minus_x3);
    let y3 = f.sub(m_diff, f.scale(8, y1_4));
    let yz = f.mul(y1, z1);
    let z3 = f.scale(2, yz);
    ImpJacPoint::Jac {
        x: x3,
        y: y3,
        z: z3,
    }
}

fn imp_jac_add<O: CdhOracle>(
    f: &mut ImpField<'_, O>,
    aux_a: u64,
    p1: ImpJacPoint,
    p2: ImpJacPoint,
) -> ImpJacPoint {
    let (x1, y1, z1) = match p1 {
        ImpJacPoint::Infinity => return p2,
        ImpJacPoint::Jac { x, y, z } => (x, y, z),
    };
    let (x2, y2, z2) = match p2 {
        ImpJacPoint::Infinity => return p1,
        ImpJacPoint::Jac { x, y, z } => (x, y, z),
    };
    let z1_2 = f.sq(z1);
    let z2_2 = f.sq(z2);
    let z1_3 = f.mul(z1_2, z1);
    let z2_3 = f.mul(z2_2, z2);
    let u1 = f.mul(x1, z2_2);
    let u2 = f.mul(x2, z1_2);
    let s1 = f.mul(y1, z2_3);
    let s2 = f.mul(y2, z1_3);
    if u1 == u2 {
        if s1 == s2 {
            return imp_jac_double(f, aux_a, p1);
        }
        return ImpJacPoint::Infinity;
    }
    let h = f.sub(u2, u1);
    let r = f.sub(s2, s1);
    let h2 = f.sq(h);
    let h3 = f.mul(h2, h);
    let u1_h2 = f.mul(u1, h2);
    let r2 = f.sq(r);
    let x3 = f.sub(f.sub(r2, h3), f.scale(2, u1_h2));
    let diff = f.sub(u1_h2, x3);
    let r_diff = f.mul(r, diff);
    let s1_h3 = f.mul(s1, h3);
    let y3 = f.sub(r_diff, s1_h3);
    let z1_z2 = f.mul(z1, z2);
    let z3 = f.mul(h, z1_z2);
    ImpJacPoint::Jac {
        x: x3,
        y: y3,
        z: z3,
    }
}

fn imp_jac_mul<O: CdhOracle>(
    f: &mut ImpField<'_, O>,
    aux_a: u64,
    mut k: u64,
    mut pt: ImpJacPoint,
) -> ImpJacPoint {
    let mut acc = ImpJacPoint::Infinity;
    while k > 0 {
        if k & 1 == 1 {
            acc = imp_jac_add(f, aux_a, acc, pt);
        }
        k >>= 1;
        if k > 0 {
            pt = imp_jac_double(f, aux_a, pt);
        }
    }
    acc
}

fn imp_jac_to_affine<O: CdhOracle>(f: &mut ImpField<'_, O>, pt: ImpJacPoint) -> Option<ImpAffinePoint> {
    match pt {
        ImpJacPoint::Infinity => Some(ImpAffinePoint::Infinity),
        ImpJacPoint::Jac { x, y, z } => {
            let z_inv = f.inv(z)?;
            let z_inv2 = f.sq(z_inv);
            let z_inv3 = f.mul(z_inv2, z_inv);
            let ax = f.mul(x, z_inv2);
            let ay = f.mul(y, z_inv3);
            Some(ImpAffinePoint::Affine { x: ax, y: ay })
        }
    }
}

fn embed_explicit_aux_point<O: CdhOracle>(f: &ImpField<'_, O>, pt: Point) -> ImpAffinePoint {
    match pt {
        Point::Infinity => ImpAffinePoint::Infinity,
        Point::Affine(x, y) => ImpAffinePoint::Affine {
            x: f.constant(x),
            y: f.constant(y),
        },
    }
}

fn embed_explicit_aux_jac<O: CdhOracle>(f: &ImpField<'_, O>, pt: Point) -> ImpJacPoint {
    match pt {
        Point::Infinity => ImpJacPoint::Infinity,
        Point::Affine(x, y) => ImpJacPoint::Jac {
            x: f.constant(x),
            y: f.constant(y),
            z: f.one(),
        },
    }
}

#[derive(Clone, Debug)]
pub struct MaurerAuxSolveResult {
    pub solved: bool,
    pub k_recovered: Option<u64>,
    pub shift_c: u64,
    pub cdh_queries: u64,
}

/// Live Maurer-Wolf `CDH`-oracle `->` `ECDLP` reduction over a cyclic smooth auxiliary curve `E_aux(F_N)`.
/// Receives ZERO access to `k`; interacts with the target solely through `q_target` and `oracle`.
pub fn maurer_wolf_solve_aux_curve<O: CdhOracle>(
    curve: Curve,
    g: Point,
    n: u64,
    q_target: Point,
    aux: &AuxCurve,
    oracle: &mut O,
    max_shifts: u64,
) -> MaurerAuxSolveResult {
    let q_start = oracle.query_count();
    if q_target == Point::Infinity {
        return MaurerAuxSolveResult {
            solved: true,
            k_recovered: Some(0),
            shift_c: 0,
            cdh_queries: 0,
        };
    }

    let mut f = ImpField {
        curve,
        g,
        n,
        oracle,
    };

    // Step 1: Implicit lift of `k + c` to `E_aux(F_N): Y^2 = X^3 + A*X + B`
    let mut lifted: Option<(ImpJacPoint, u64)> = None;
    let aux_a = aux.curve.a;
    let aux_b_imp = f.constant(aux.curve.b);
    for c in 0..max_shifts {
        let x_imp = f.add(ImpScalar(q_target), f.constant(c));
        let x2 = f.sq(x_imp);
        let x3 = f.mul(x2, x_imp);
        let rhs = f.add(f.add(x3, f.scale(aux_a, x_imp)), aux_b_imp);
        if rhs == f.zero() {
            lifted = Some((
                ImpJacPoint::Jac {
                    x: x_imp,
                    y: f.zero(),
                    z: f.one(),
                },
                c,
            ));
            break;
        }
        if let Some(y_imp) = f.sqrt(rhs) {
            lifted = Some((
                ImpJacPoint::Jac {
                    x: x_imp,
                    y: y_imp,
                    z: f.one(),
                },
                c,
            ));
            break;
        }
    }

    let (u_imp, shift_c) = match lifted {
        Some(v) => v,
        None => {
            return MaurerAuxSolveResult {
                solved: false,
                k_recovered: None,
                shift_c: max_shifts,
                cdh_queries: f.oracle.query_count() - q_start,
            };
        }
    };

    // Step 2: Implicit Pohlig-Hellman on cyclic smooth `E_aux(F_N)`
    let mut residues = Vec::with_capacity(aux.factors.len());
    for &(q, e) in &aux.factors {
        let qe = q.pow(e);
        let m_qe = aux.order / qe;
        // Precompute explicit baby steps [d]((M/q) * P_aux) -> ZERO CDH queries!
        let h_exp = aux.curve.mul(aux.order / q, aux.generator);
        let mut baby = Vec::with_capacity(q as usize);
        let mut cur_exp = Point::Infinity;
        for _ in 0..q {
            baby.push(embed_explicit_aux_point(&f, cur_exp));
            cur_exp = aux.curve.add(cur_exp, h_exp);
        }

        let mut r_imp = imp_jac_mul(&mut f, aux_a, m_qe, u_imp);
        let g_qe_exp = aux.curve.mul(m_qe, aux.generator);
        let mut u_qe = 0u64;
        let mut q_pow = 1u64;

        for j in 0..e {
            let mult = q.pow(e - 1 - j);
            let t_jac = imp_jac_mul(&mut f, aux_a, mult, r_imp);
            let t_aff = match imp_jac_to_affine(&mut f, t_jac) {
                Some(a) => a,
                None => {
                    return MaurerAuxSolveResult {
                        solved: false,
                        k_recovered: None,
                        shift_c,
                        cdh_queries: f.oracle.query_count() - q_start,
                    };
                }
            };
            let dj = match baby.iter().position(|&bp| bp == t_aff) {
                Some(idx) => idx as u64,
                None => {
                    return MaurerAuxSolveResult {
                        solved: false,
                        k_recovered: None,
                        shift_c,
                        cdh_queries: f.oracle.query_count() - q_start,
                    };
                }
            };
            u_qe += dj * q_pow;
            if dj != 0 && j + 1 < e {
                let sub_exp = aux.curve.neg(aux.curve.mul(dj * q_pow, g_qe_exp));
                let sub_jac = embed_explicit_aux_jac(&f, sub_exp);
                r_imp = imp_jac_add(&mut f, aux_a, r_imp, sub_jac);
            }
            q_pow *= q;
        }
        residues.push((u_qe, qe));
    }

    // Step 3: CRT -> explicit `[u]P_aux` on `E_aux(F_N)` -> recover `k = x([u]P_aux) - c mod N`
    let (u_rec, _) = crt_all(&residues);
    let p_rec = aux.curve.mul(u_rec, aux.generator);
    let cdh_queries = f.oracle.query_count() - q_start;
    if let Point::Affine(x_rec, _) = p_rec {
        let k_rec = mod_sub(x_rec, shift_c % n, n);
        if curve.mul(k_rec, g) == q_target {
            return MaurerAuxSolveResult {
                solved: true,
                k_recovered: Some(k_rec),
                shift_c,
                cdh_queries,
            };
        }
    }
    MaurerAuxSolveResult {
        solved: false,
        k_recovered: None,
        shift_c,
        cdh_queries,
    }
}

#[derive(Clone, Debug)]
pub struct MaurerMultSolveResult {
    pub solved: bool,
    pub k_recovered: Option<u64>,
    pub cdh_queries: u64,
}

/// Panel 2B: Direct multiplicative `F_N^*` Maurer / den Boer reduction when `N - 1` is `B`-smooth.
/// Receives ZERO access to `k`; uses ONLY black-box `CdhOracle`.
pub fn maurer_direct_mult_solve<O: CdhOracle>(
    curve: Curve,
    g: Point,
    n: u64,
    q_target: Point,
    prim_root: u64,
    oracle: &mut O,
) -> MaurerMultSolveResult {
    let q_start = oracle.query_count();
    if q_target == Point::Infinity {
        return MaurerMultSolveResult {
            solved: true,
            k_recovered: Some(0),
            cdh_queries: 0,
        };
    }
    let factors = factorize(n - 1);
    let mut f = ImpField {
        curve,
        g,
        n,
        oracle,
    };
    let k_imp = ImpScalar(q_target);
    let mut residues = Vec::with_capacity(factors.len());

    for &(q, e) in &factors {
        let qe = q.pow(e);
        let m_qe = (n - 1) / qe;
        // Precompute explicit order-q roots in F_N^* embedded as [r]G -> ZERO CDH queries!
        let h_root = mod_pow(prim_root, (n - 1) / q, n);
        let mut baby = Vec::with_capacity(q as usize);
        let mut cur = 1u64;
        for _ in 0..q {
            baby.push(f.constant(cur));
            cur = mod_mul(cur, h_root, n);
        }

        let mut r_imp = f.pow(k_imp, m_qe);
        let g_qe = mod_pow(prim_root, m_qe, n);
        let g_qe_inv = mod_inv(g_qe, n).expect("primitive root invertible");
        let mut e_qe = 0u64;
        let mut q_pow = 1u64;
        for j in 0..e {
            let mult = q.pow(e - 1 - j);
            let t_imp = f.pow(r_imp, mult);
            let dj = match baby.iter().position(|&bp| bp == t_imp) {
                Some(idx) => idx as u64,
                None => {
                    return MaurerMultSolveResult {
                        solved: false,
                        k_recovered: None,
                        cdh_queries: f.oracle.query_count() - q_start,
                    };
                }
            };
            e_qe += dj * q_pow;
            if dj != 0 && j + 1 < e {
                // Multiplying an implicit scalar by an EXPLICIT constant is FREE (0 CDH queries)!
                let factor_inv = mod_pow(g_qe_inv, dj * q_pow, n);
                r_imp = f.scale(factor_inv, r_imp);
            }
            q_pow *= q;
        }
        residues.push((e_qe, qe));
    }

    let (e_rec, _) = crt_all(&residues);
    let k_rec = mod_pow(prim_root, e_rec, n);
    let cdh_queries = f.oracle.query_count() - q_start;
    let ok = curve.mul(k_rec, g) == q_target;
    MaurerMultSolveResult {
        solved: ok,
        k_recovered: if ok { Some(k_rec) } else { None },
        cdh_queries,
    }
}
