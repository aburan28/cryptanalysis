#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveSpec {
    pub bits: u32,
    pub ell: u64,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
    pub order: u64,
    pub tx: u64,
    pub ty: u64,
    pub gx: u64,
    pub gy: u64,
}

/// Ordinary j != 0, 1728 prime-order subgroup curves with exact order ell * r.
pub const CURVES: &[CurveSpec] = &[
    CurveSpec { bits: 16, ell: 2, p: 131071, a: 34027, b: 113793, r: 65327, order: 130654, tx: 42956, ty: 0, gx: 29340, gy: 24030 },
    CurveSpec { bits: 16, ell: 3, p: 196643, a: 26642, b: 73176, r: 65449, order: 196347, tx: 101611, ty: 185359, gx: 134608, gy: 34150 },
    CurveSpec { bits: 18, ell: 2, p: 524287, a: 301826, b: 482051, r: 261983, order: 523966, tx: 217704, ty: 0, gx: 412433, gy: 211516 },
    CurveSpec { bits: 18, ell: 3, p: 786431, a: 90219, b: 360981, r: 261917, order: 785751, tx: 432869, ty: 22670, gx: 9095, gy: 322781 },
    CurveSpec { bits: 20, ell: 2, p: 2097211, a: 2064230, b: 1244059, r: 1047419, order: 2094838, tx: 382446, ty: 0, gx: 820856, gy: 1676093 },
    CurveSpec { bits: 20, ell: 3, p: 3145739, a: 2237982, b: 2019151, r: 1047647, order: 3142941, tx: 832559, ty: 1101292, gx: 918455, gy: 69263 },
    CurveSpec { bits: 22, ell: 2, p: 8388619, a: 8197214, b: 698029, r: 4193087, order: 8386174, tx: 8027317, ty: 0, gx: 7057992, gy: 2663579 },
    CurveSpec { bits: 22, ell: 3, p: 12582919, a: 2279742, b: 9528177, r: 4192547, order: 12577641, tx: 5350260, ty: 6476935, gx: 9046937, gy: 4032149 },
];

pub const BRANCHES: usize = 16;

#[inline]
pub fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
pub fn mix_x(x: u64) -> u64 {
    let mut z = x.wrapping_add(0x9e37_79b9_7f4a_7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    z ^ (z >> 31)
}

#[inline]
pub fn add_mod(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
pub fn sub_mod(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}

#[inline]
pub fn mul_mod(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

#[inline]
pub fn mul_mod_counted(a: u64, b: u64, m: u64, muls: &mut u64) -> u64 {
    *muls += 1;
    mul_mod(a, b, m)
}

pub fn inv_mod(a: u64, m: u64) -> Option<u64> {
    if a == 0 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    if r != 1 {
        return None;
    }
    if t < 0 {
        t += m as i128;
    }
    Some(t as u64)
}

/// Inversion charging a constant 12 F_p mul-equivalents for cross-arm accounting.
#[inline]
pub fn inv_mod_counted(a: u64, m: u64, muls: &mut u64) -> Option<u64> {
    *muls += 12;
    inv_mod(a, m)
}

pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut i = 5u64;
    while i * i <= n {
        if n.is_multiple_of(i) || n.is_multiple_of(i + 2) {
            return false;
        }
        i += 6;
    }
    true
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub r: u64,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Infinity => true,
            Point::Affine { x, y } => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        let num = mul_mod(4, a3, self.p);
        let den = add_mod(num, mul_mod(27, b2, self.p), self.p);
        let inv = inv_mod(den, self.p).expect("nonsingular curve");
        mul_mod(1728 % self.p, mul_mod(num, inv, self.p), self.p)
    }

    pub fn is_nonsingular(&self) -> bool {
        let a3 = mul_mod(mul_mod(self.a, self.a, self.p), self.a, self.p);
        let b2 = mul_mod(self.b, self.b, self.p);
        add_mod(mul_mod(4, a3, self.p), mul_mod(27, b2, self.p), self.p) != 0
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut dummy = 0u64;
        self.add_counted(p1, p2, &mut dummy)
    }

    pub fn add_counted(&self, p1: Point, p2: Point, muls: &mut u64) -> Point {
        let m = self.p;
        match (p1, p2) {
            (Point::Infinity, q) => q,
            (p, Point::Infinity) => p,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if add_mod(y1, y2, m) == 0 {
                        return Point::Infinity;
                    }
                    let x1_sq = mul_mod_counted(x1, x1, m, muls);
                    let num = add_mod(mul_mod_counted(3, x1_sq, m, muls), self.a, m);
                    let den = add_mod(y1, y1, m);
                    let Some(inv) = inv_mod_counted(den, m, muls) else {
                        return Point::Infinity;
                    };
                    let lam = mul_mod_counted(num, inv, m, muls);
                    let lam2 = mul_mod_counted(lam, lam, m, muls);
                    let x3 = sub_mod(lam2, add_mod(x1, x1, m), m);
                    let y3 = sub_mod(mul_mod_counted(lam, sub_mod(x1, x3, m), m, muls), y1, m);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = sub_mod(y2, y1, m);
                    let den = sub_mod(x2, x1, m);
                    let Some(inv) = inv_mod_counted(den, m, muls) else {
                        return Point::Infinity;
                    };
                    let lam = mul_mod_counted(num, inv, m, muls);
                    let lam2 = mul_mod_counted(lam, lam, m, muls);
                    let x3 = sub_mod(lam2, add_mod(x1, x2, m), m);
                    let y3 = sub_mod(mul_mod_counted(lam, sub_mod(x1, x3, m), m, muls), y1, m);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn mul(&self, mut base: Point, mut k: u64) -> Point {
        let mut acc = Point::Infinity;
        while k != 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k != 0 {
                base = self.add(base, base);
            }
        }
        acc
    }

    /// Canonicalize P under negation equivalence P ~ -P. Returns (canonical_point, negated).
    #[inline]
    pub fn canonicalize(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Infinity => (Point::Infinity, false),
            Point::Affine { x, y } => {
                let ny = if y == 0 { 0 } else { self.p - y };
                if ny < y {
                    (Point::Affine { x, y: ny }, true)
                } else {
                    (Point::Affine { x, y }, false)
                }
            }
        }
    }
}

/// Vélu ell-isogeny phi: E -> E' = E / <T> for ell in {2, 3}.
#[derive(Clone, Copy, Debug)]
pub struct VeluIso {
    pub ell: u64,
    pub tx: u64,
    pub ty: u64,
    pub v: u64,
    pub u: u64,
    pub codomain: Curve,
}

impl VeluIso {
    pub fn new(domain: &Curve, ell: u64, tx: u64, ty: u64) -> Self {
        let p = domain.p;
        let t_pt = Point::Affine { x: tx, y: ty };
        assert!(domain.is_on_curve(t_pt), "kernel point T must lie on E");
        assert!(
            matches!(domain.mul(t_pt, ell), Point::Infinity),
            "T must have order dividing ell"
        );
        if ell == 2 {
            assert_eq!(ty, 0, "2-torsion point must have y = 0");
            let x2 = mul_mod(tx, tx, p);
            let v = add_mod(mul_mod(3, x2, p), domain.a, p);
            let w = mul_mod(tx, v, p);
            let a_prime = sub_mod(domain.a, mul_mod(5, v, p), p);
            let b_prime = sub_mod(domain.b, mul_mod(7, w, p), p);
            let codomain = Curve { p, a: a_prime, b: b_prime, r: domain.r };
            assert!(codomain.is_nonsingular(), "codomain E' must be nonsingular");
            VeluIso { ell, tx, ty, v, u: 0, codomain }
        } else if ell == 3 {
            assert_ne!(ty, 0, "3-torsion point must have y != 0");
            let x2 = mul_mod(tx, tx, p);
            let gx = add_mod(mul_mod(3, x2, p), domain.a, p);
            let v = add_mod(gx, gx, p);
            let u = mul_mod(4, mul_mod(ty, ty, p), p);
            let w = add_mod(u, mul_mod(tx, v, p), p);
            let a_prime = sub_mod(domain.a, mul_mod(5, v, p), p);
            let b_prime = sub_mod(domain.b, mul_mod(7, w, p), p);
            let codomain = Curve { p, a: a_prime, b: b_prime, r: domain.r };
            assert!(codomain.is_nonsingular(), "codomain E' must be nonsingular");
            VeluIso { ell, tx, ty, v, u, codomain }
        } else {
            panic!("only ell in {{2, 3}} supported");
        }
    }

    pub fn eval(&self, pt: Point) -> Point {
        let mut dummy_muls = 0u64;
        let mut dummy_evals = 0u64;
        self.eval_counted(pt, &mut dummy_muls, &mut dummy_evals)
    }

    pub fn eval_counted(&self, pt: Point, muls: &mut u64, velu_evals: &mut u64) -> Point {
        *velu_evals += 1;
        let p = self.codomain.p;
        match pt {
            Point::Infinity => Point::Infinity,
            Point::Affine { x, y } => {
                if x == self.tx {
                    return Point::Infinity;
                }
                let d = sub_mod(x, self.tx, p);
                let Some(d_inv) = inv_mod_counted(d, p, muls) else {
                    return Point::Infinity;
                };
                let d_inv2 = mul_mod_counted(d_inv, d_inv, p, muls);
                if self.ell == 2 {
                    let xp = add_mod(x, mul_mod_counted(self.v, d_inv, p, muls), p);
                    let factor = sub_mod(1, mul_mod_counted(self.v, d_inv2, p, muls), p);
                    let yp = mul_mod_counted(y, factor, p, muls);
                    Point::Affine { x: xp, y: yp }
                } else {
                    let d_inv3 = mul_mod_counted(d_inv2, d_inv, p, muls);
                    let xp = add_mod(
                        add_mod(x, mul_mod_counted(self.v, d_inv, p, muls), p),
                        mul_mod_counted(self.u, d_inv2, p, muls),
                        p,
                    );
                    let two_u = add_mod(self.u, self.u, p);
                    let factor = sub_mod(
                        sub_mod(1, mul_mod_counted(self.v, d_inv2, p, muls), p),
                        mul_mod_counted(two_u, d_inv3, p, muls),
                        p,
                    );
                    let yp = mul_mod_counted(y, factor, p, muls);
                    Point::Affine { x: xp, y: yp }
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct SolveStats {
    pub recovered_x: u64,
    pub verified: bool,
    pub steps: u64,
    pub velu_evals: u64,
    pub field_muls: u64,
    pub wall_ns: u64,
    pub dp_inserts: u64,
}

#[derive(Clone, Copy)]
struct Branch {
    pt: Point,
    a: u64,
    b: u64,
}

fn build_branches(curve: &Curve, g: Point, q: Point, seed: u64) -> [Branch; BRANCHES] {
    let mut rng = seed ^ 0x517c_c1b7_2722_0a95;
    let mut out = [Branch { pt: Point::Infinity, a: 0, b: 0 }; BRANCHES];
    for entry in &mut out {
        let a = 1 + (splitmix64(&mut rng) % (curve.r - 1));
        let b = 1 + (splitmix64(&mut rng) % (curve.r - 1));
        let pt = curve.add(curve.mul(g, a), curve.mul(q, b));
        *entry = Branch { pt, a, b };
    }
    out
}

fn build_branches_counted(
    curve: &Curve,
    g: Point,
    q: Point,
    seed: u64,
) -> [Branch; BRANCHES] {
    build_branches(curve, g, q, seed)
}

#[inline]
fn try_recover(a1: u64, b1: u64, a2: u64, b2: u64, r: u64) -> Option<u64> {
    let db = sub_mod(b2, b1, r);
    if db == 0 {
        return None;
    }
    let da = sub_mod(a1, a2, r);
    let inv = inv_mod(db, r)?;
    Some(mul_mod(da, inv, r))
}

#[inline]
fn canonical_step(
    curve: &Curve,
    branches: &[Branch; BRANCHES],
    pt: Point,
    a: u64,
    b: u64,
    muls: &mut u64,
) -> (Point, u64, u64) {
    let r = curve.r;
    let idx = match pt {
        Point::Infinity => 0,
        Point::Affine { x, .. } => (mix_x(x) as usize) & (BRANCHES - 1),
    };
    let br = branches[idx];
    let next_pt = curve.add_counted(pt, br.pt, muls);
    let next_a = add_mod(a, br.a, r);
    let next_b = add_mod(b, br.b, r);
    let (canon_pt, negated) = curve.canonicalize(next_pt);
    if negated {
        (canon_pt, if next_a == 0 { 0 } else { r - next_a }, if next_b == 0 { 0 } else { r - next_b })
    } else {
        (canon_pt, next_a, next_b)
    }
}

#[inline]
fn is_dp(pt: Point, dp_mask: u64) -> Option<u64> {
    match pt {
        Point::Infinity => None,
        Point::Affine { x, .. } => {
            if (x & dp_mask) == 0 {
                Some(x)
            } else {
                None
            }
        }
    }
}

fn fresh_start(curve: &Curve, g: Point, q: Point, rng: &mut u64, muls: &mut u64) -> (Point, u64, u64) {
    let r = curve.r;
    let a = 1 + (splitmix64(rng) % (r - 1));
    let b = 1 + (splitmix64(rng) % (r - 1));
    let pt = curve.add_counted(curve.mul(g, a), curve.mul(q, b), muls);
    let (canon_pt, negated) = curve.canonicalize(pt);
    if negated {
        (canon_pt, r - a, r - b)
    } else {
        (canon_pt, a, b)
    }
}

fn run_single_curve_rho(
    curve: &Curve,
    g: Point,
    q: Point,
    dp_bits: u32,
    walk_seed: u64,
    muls: &mut u64,
) -> (u64, u64, u64) {
    let r = curve.r;
    let dp_mask = (1u64 << dp_bits) - 1;
    let branches = build_branches_counted(curve, g, q, walk_seed);
    let mut rng = walk_seed ^ 0xa5a5_5a5a_dead_beef;
    let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(128);
    let (mut pt, mut a, mut b) = fresh_start(curve, g, q, &mut rng, muls);
    let mut steps = 0u64;
    let mut dp_inserts = 0u64;
    let mut since_dp = 0u64;
    let max_since_dp = (1u64 << (dp_bits + 4)).max(256);
    let mut recent_x = [u64::MAX; 8];
    let mut recent_pos = 0usize;

    loop {
        let (npt, na, nb) = canonical_step(curve, &branches, pt, a, b, muls);
        pt = npt;
        a = na;
        b = nb;
        steps += 1;
        since_dp += 1;

        let cur_x = match pt {
            Point::Infinity => None,
            Point::Affine { x, .. } => Some(x),
        };
        let in_short_cycle = cur_x.map(|x| recent_x.contains(&x)).unwrap_or(true);
        if in_short_cycle || since_dp >= max_since_dp {
            let (rpt, ra, rb) = fresh_start(curve, g, q, &mut rng, muls);
            pt = rpt;
            a = ra;
            b = rb;
            since_dp = 0;
            recent_x = [u64::MAX; 8];
            recent_pos = 0;
            continue;
        }
        if let Some(x) = cur_x {
            recent_x[recent_pos] = x;
            recent_pos = (recent_pos + 1) & 7;
        }

        if let Some(x) = is_dp(pt, dp_mask) {
            since_dp = 0;
            if let Some(&(a2, b2)) = table.get(&x) {
                if let Some(cand) = try_recover(a, b, a2, b2, r) {
                    if curve.mul(g, cand) == q {
                        return (cand, steps, dp_inserts);
                    }
                }
                let (rpt, ra, rb) = fresh_start(curve, g, q, &mut rng, muls);
                pt = rpt;
                a = ra;
                b = rb;
                recent_x = [u64::MAX; 8];
                recent_pos = 0;
            } else {
                table.insert(x, (a, b));
                dp_inserts += 1;
            }
        }
    }
}

/// Arm 1: Single-curve W=16 negation-equivalent Pollard rho on E.
pub fn solve_rho_neg_single(
    curve: &Curve,
    g: Point,
    q: Point,
    dp_bits: u32,
    walk_seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut muls = 0u64;
    let (cand, steps, dp_inserts) = run_single_curve_rho(curve, g, q, dp_bits, walk_seed, &mut muls);
    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = curve.mul(g, cand) == q;
    SolveStats {
        recovered_x: cand,
        verified,
        steps,
        velu_evals: 0,
        field_muls: muls,
        wall_ns,
        dp_inserts,
    }
}

/// Arm 2: Transport (G, Q) -> (phi(G), phi(Q)) once via Velu, then run single-curve rho on E'.
pub fn solve_rho_velu_transport_only(
    domain: &Curve,
    iso: &VeluIso,
    g: Point,
    q: Point,
    dp_bits: u32,
    walk_seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let mut muls = 0u64;
    let mut velu_evals = 0u64;
    let g_prime = iso.eval_counted(g, &mut muls, &mut velu_evals);
    let q_prime = iso.eval_counted(q, &mut muls, &mut velu_evals);
    let (cand, steps, dp_inserts) =
        run_single_curve_rho(&iso.codomain, g_prime, q_prime, dp_bits, walk_seed, &mut muls);
    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = domain.mul(g, cand) == q;
    SolveStats {
        recovered_x: cand,
        verified,
        steps,
        velu_evals,
        field_muls: muls,
        wall_ns,
        dp_inserts,
    }
}

/// Arm 3: Alternating dual-curve walk on E and E' with cross-curve phi mapping into a shared E' DP table.
pub fn solve_rho_iso_dual_walk(
    domain: &Curve,
    iso: &VeluIso,
    g: Point,
    q: Point,
    dp_bits: u32,
    walk_seed: u64,
) -> SolveStats {
    let t0 = Instant::now();
    let r = domain.r;
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut muls = 0u64;
    let mut velu_evals = 0u64;

    let g_prime = iso.eval_counted(g, &mut muls, &mut velu_evals);
    let q_prime = iso.eval_counted(q, &mut muls, &mut velu_evals);
    let branches_e = build_branches_counted(domain, g, q, walk_seed);
    let branches_ep = build_branches_counted(&iso.codomain, g_prime, q_prime, walk_seed ^ 0x1357_9bdf_2468_ace0);

    let mut rng_e = walk_seed ^ 0xa5a5_5a5a_dead_beef;
    let mut rng_ep = walk_seed ^ 0x5a5a_a5a5_cafe_babe;
    let (mut pe, mut ae, mut be) = fresh_start(domain, g, q, &mut rng_e, &mut muls);
    let (mut pep, mut aep, mut bep) = fresh_start(&iso.codomain, g_prime, q_prime, &mut rng_ep, &mut muls);

    let mut table: HashMap<u64, (u64, u64)> = HashMap::with_capacity(128);
    let mut steps = 0u64;
    let mut dp_inserts = 0u64;
    let mut since_dp_e = 0u64;
    let mut since_dp_ep = 0u64;
    let max_since_dp = (1u64 << (dp_bits + 4)).max(256);
    let mut recent_e = [u64::MAX; 8];
    let mut pos_e = 0usize;
    let mut recent_ep = [u64::MAX; 8];
    let mut pos_ep = 0usize;

    let recovered = loop {
        let on_e = (steps & 1) == 0;
        steps += 1;

        if on_e {
            let (npt, na, nb) = canonical_step(domain, &branches_e, pe, ae, be, &mut muls);
            pe = npt;
            ae = na;
            be = nb;
            since_dp_e += 1;

            let cur_x = match pe {
                Point::Infinity => None,
                Point::Affine { x, .. } => Some(x),
            };
            let in_short_cycle = cur_x.map(|x| recent_e.contains(&x)).unwrap_or(true);
            if in_short_cycle || since_dp_e >= max_since_dp {
                let (rpt, ra, rb) = fresh_start(domain, g, q, &mut rng_e, &mut muls);
                pe = rpt;
                ae = ra;
                be = rb;
                since_dp_e = 0;
                recent_e = [u64::MAX; 8];
                pos_e = 0;
                continue;
            }
            if let Some(x) = cur_x {
                recent_e[pos_e] = x;
                pos_e = (pos_e + 1) & 7;
            }

            // Evaluate Velu map phi(P) into E' for shared DP table check (full cost charged).
            let mapped = iso.eval_counted(pe, &mut muls, &mut velu_evals);
            let (canon_m, neg_m) = iso.codomain.canonicalize(mapped);
            let (ma, mb) = if neg_m {
                (if ae == 0 { 0 } else { r - ae }, if be == 0 { 0 } else { r - be })
            } else {
                (ae, be)
            };

            if let Some(x) = is_dp(canon_m, dp_mask) {
                since_dp_e = 0;
                if let Some(&(a2, b2)) = table.get(&x) {
                    if let Some(cand) = try_recover(ma, mb, a2, b2, r) {
                        if domain.mul(g, cand) == q {
                            break cand;
                        }
                    }
                    let (rpt, ra, rb) = fresh_start(domain, g, q, &mut rng_e, &mut muls);
                    pe = rpt;
                    ae = ra;
                    be = rb;
                    recent_e = [u64::MAX; 8];
                    pos_e = 0;
                } else {
                    table.insert(x, (ma, mb));
                    dp_inserts += 1;
                }
            }
        } else {
            let (npt, na, nb) = canonical_step(&iso.codomain, &branches_ep, pep, aep, bep, &mut muls);
            pep = npt;
            aep = na;
            bep = nb;
            since_dp_ep += 1;

            let cur_x = match pep {
                Point::Infinity => None,
                Point::Affine { x, .. } => Some(x),
            };
            let in_short_cycle = cur_x.map(|x| recent_ep.contains(&x)).unwrap_or(true);
            if in_short_cycle || since_dp_ep >= max_since_dp {
                let (rpt, ra, rb) = fresh_start(&iso.codomain, g_prime, q_prime, &mut rng_ep, &mut muls);
                pep = rpt;
                aep = ra;
                bep = rb;
                since_dp_ep = 0;
                recent_ep = [u64::MAX; 8];
                pos_ep = 0;
                continue;
            }
            if let Some(x) = cur_x {
                recent_ep[pos_ep] = x;
                pos_ep = (pos_ep + 1) & 7;
            }

            if let Some(x) = is_dp(pep, dp_mask) {
                since_dp_ep = 0;
                if let Some(&(a2, b2)) = table.get(&x) {
                    if let Some(cand) = try_recover(aep, bep, a2, b2, r) {
                        if domain.mul(g, cand) == q {
                            break cand;
                        }
                    }
                    let (rpt, ra, rb) = fresh_start(&iso.codomain, g_prime, q_prime, &mut rng_ep, &mut muls);
                    pep = rpt;
                    aep = ra;
                    bep = rb;
                    recent_ep = [u64::MAX; 8];
                    pos_ep = 0;
                } else {
                    table.insert(x, (aep, bep));
                    dp_inserts += 1;
                }
            }
        }
    };

    let wall_ns = t0.elapsed().as_nanos() as u64;
    let verified = domain.mul(g, recovered) == q;
    SolveStats {
        recovered_x: recovered,
        verified,
        steps,
        velu_evals,
        field_muls: muls,
        wall_ns,
        dp_inserts,
    }
}

pub fn dp_bits_for_size(bits: u32) -> u32 {
    match bits {
        16 => 4,
        18 => 5,
        20 => 6,
        22 => 7,
        _ => (bits / 2).saturating_sub(4),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_curves_and_velu_isogenies_valid() {
        for spec in CURVES {
            assert!(is_prime(spec.p), "p must be prime");
            assert!(is_prime(spec.r), "r must be prime");
            assert_eq!(spec.order, spec.ell * spec.r);
            let curve = Curve { p: spec.p, a: spec.a, b: spec.b, r: spec.r };
            assert!(curve.is_nonsingular());
            assert_ne!(curve.a, 0, "j != 1728");
            assert_ne!(curve.b, 0, "j != 0");
            let j = curve.j_invariant();
            assert_ne!(j, 0);
            assert_ne!(j, 1728 % spec.p);

            // Ordinary check: trace t = p + 1 - order not divisible by p
            let t = (spec.p as i128) + 1 - (spec.order as i128);
            assert_ne!(t % (spec.p as i128), 0);

            let t_pt = Point::Affine { x: spec.tx, y: spec.ty };
            assert!(curve.is_on_curve(t_pt));
            assert_eq!(curve.mul(t_pt, spec.ell), Point::Infinity);

            let g = Point::Affine { x: spec.gx, y: spec.gy };
            assert!(curve.is_on_curve(g));
            assert_ne!(g, Point::Infinity);
            assert_eq!(curve.mul(g, spec.r), Point::Infinity);

            // Velu codomain and homomorphism checks
            let iso = VeluIso::new(&curve, spec.ell, spec.tx, spec.ty);
            assert_ne!(iso.codomain.j_invariant(), 0);
            assert_ne!(iso.codomain.j_invariant(), 1728 % spec.p);
            assert_eq!(iso.eval(t_pt), Point::Infinity);

            let gp = iso.eval(g);
            assert!(iso.codomain.is_on_curve(gp));
            assert_ne!(gp, Point::Infinity);
            assert_eq!(iso.codomain.mul(gp, spec.r), Point::Infinity);

            // Homomorphism: phi([k1]G + [k2]G) == phi([k1]G) + phi([k2]G) and phi([k]G) == [k]phi(G)
            for &k in &[2u64, 7, 19, 103, 997] {
                let kg = curve.mul(g, k);
                assert_eq!(iso.eval(kg), iso.codomain.mul(gp, k));
            }
            let p1 = curve.mul(g, 13);
            let p2 = curve.mul(g, 29);
            assert_eq!(iso.eval(curve.add(p1, p2)), iso.codomain.add(iso.eval(p1), iso.eval(p2)));
        }
    }

    #[test]
    fn all_three_arms_recover_exact_dlp() {
        for spec in &CURVES[..2] {
            let curve = Curve { p: spec.p, a: spec.a, b: spec.b, r: spec.r };
            let iso = VeluIso::new(&curve, spec.ell, spec.tx, spec.ty);
            let g = Point::Affine { x: spec.gx, y: spec.gy };
            let dp_bits = dp_bits_for_size(spec.bits);
            for (i, &secret) in [17u64, 1234, 42019].iter().enumerate() {
                let q = curve.mul(g, secret % spec.r);
                let seed = 0x1111_2222_3333_4444u64 ^ (i as u64) ^ (spec.r << 1);
                let s1 = solve_rho_neg_single(&curve, g, q, dp_bits, seed);
                let s2 = solve_rho_velu_transport_only(&curve, &iso, g, q, dp_bits, seed);
                let s3 = solve_rho_iso_dual_walk(&curve, &iso, g, q, dp_bits, seed);
                assert!(s1.verified && s1.recovered_x == secret % spec.r);
                assert!(s2.verified && s2.recovered_x == secret % spec.r);
                assert!(s3.verified && s3.recovered_x == secret % spec.r);
                assert_eq!(s1.velu_evals, 0);
                assert_eq!(s2.velu_evals, 2);
                assert!(s3.velu_evals >= 2);
            }
        }
    }
}
