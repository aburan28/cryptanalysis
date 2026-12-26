//! Classical modular polynomials Phi_2, Phi_3, Phi_5 over F_p, explicit Velu
//! 2-, 3-, and 5-isogenies (kernel-polynomial formulation), complete ell-isogeny
//! volcano mapper, small-|D| CM curve & endomorphism constructor, and 2D
//! Gauss-Lagrange / Cornacchia-Babai short-vector scalar decomposition.

use std::collections::{HashMap, VecDeque};

use crate::ec::{Curve, Point};
use crate::field::{
    decimal_mod_p, find_linear_and_quadratic_factors, find_roots_fp, fundamental_discriminant,
    is_prime_u64, isqrt_u64, mod_add, mod_i128, mod_inv, mod_mul, mod_neg, mod_pow, mod_sqrt,
    mod_sub, valuation_u64, Poly, SplitMix64,
};

// ============================================================================
// Exact Classical Modular Polynomials Phi_2, Phi_3, Phi_5 over Z -> F_p
// Derived and verified exact from the q-expansion of j(q) = E_4(q)^3 / Delta(q).
// Format: X^{ell+1} + Y^{ell+1} - X^ell Y^ell + sum_{(i,j)} c_{i,j} * S_{i,j}(X,Y)
// where S_{i,j}(X,Y) = X^i Y^j if i == j else X^i Y^j + X^j Y^i.
// ============================================================================

const PHI2_TERMS: &[(usize, usize, &str)] = &[
    (0, 0, "-157464000000000"),
    (0, 1, "8748000000"),
    (0, 2, "-162000"),
    (1, 1, "40773375"),
    (1, 2, "1488"),
];

const PHI3_TERMS: &[(usize, usize, &str)] = &[
    (0, 1, "1855425871872000000000"),
    (0, 2, "452984832000000"),
    (0, 3, "36864000"),
    (1, 1, "-770845966336000000"),
    (1, 2, "8900222976000"),
    (1, 3, "-1069956"),
    (2, 2, "2587918086"),
    (2, 3, "2232"),
];

const PHI5_TERMS: &[(usize, usize, &str)] = &[
    (0, 0, "141359947154721358697753474691071362751004672000"),
    (0, 1, "53274330803424425450420160273356509151232000"),
    (0, 2, "6692500042627997708487149415015068467200"),
    (0, 3, "280244777828439527804321565297868800"),
    (0, 4, "1284733132841424456253440"),
    (0, 5, "1963211489280"),
    (1, 1, "-264073457076620596259715790247978782949376"),
    (1, 2, "36554736583949629295706472332656640000"),
    (1, 3, "-192457934618928299655108231168000"),
    (1, 4, "128541798906828816384000"),
    (1, 5, "-246683410950"),
    (2, 2, "5110941777552418083110765199360000"),
    (2, 3, "26898488858380731577417728000"),
    (2, 4, "383083609779811215375"),
    (2, 5, "2028551200"),
    (3, 3, "-441206965512914835246100"),
    (3, 4, "107878928185336800"),
    (3, 5, "-4550940"),
    (4, 4, "1665999364600"),
    (4, 5, "3720"),
];

fn phi_terms(ell: u64) -> &'static [(usize, usize, &'static str)] {
    match ell {
        2 => PHI2_TERMS,
        3 => PHI3_TERMS,
        5 => PHI5_TERMS,
        _ => panic!("unsupported modular polynomial ell={ell}"),
    }
}

/// Evaluate Phi_ell(x, y) mod p for ell in {2, 3, 5}.
pub fn phi_ell_eval(ell: u64, x: u64, y: u64, p: u64) -> u64 {
    let e = ell as usize;
    let mut xp = vec![1u64; e + 2];
    let mut yp = vec![1u64; e + 2];
    for k in 1..=(e + 1) {
        xp[k] = mod_mul(xp[k - 1], x, p);
        yp[k] = mod_mul(yp[k - 1], y, p);
    }
    let mut acc = mod_sub(
        mod_add(xp[e + 1], yp[e + 1], p),
        mod_mul(xp[e], yp[e], p),
        p,
    );
    for &(i, j, s) in phi_terms(ell) {
        let c = decimal_mod_p(s, p);
        let mut term = mod_mul(xp[i], yp[j], p);
        if i != j {
            term = mod_add(term, mod_mul(xp[j], yp[i], p), p);
        }
        acc = mod_add(acc, mod_mul(c, term, p), p);
    }
    acc
}

/// Return the univariate polynomial Phi_ell(j_x, Y) in F_p[Y] of degree ell + 1.
pub fn phi_ell_poly_y(ell: u64, j_x: u64, p: u64) -> Poly {
    let e = ell as usize;
    let mut xp = vec![1u64; e + 2];
    for k in 1..=(e + 1) {
        xp[k] = mod_mul(xp[k - 1], j_x, p);
    }
    let mut coeffs = vec![0u64; e + 2];
    // X^{e+1} * Y^0 + 1 * Y^{e+1} - X^e * Y^e
    coeffs[0] = mod_add(coeffs[0], xp[e + 1], p);
    coeffs[e + 1] = mod_add(coeffs[e + 1], 1, p);
    coeffs[e] = mod_sub(coeffs[e], xp[e], p);
    for &(i, j, s) in phi_terms(ell) {
        let c = decimal_mod_p(s, p);
        coeffs[j] = mod_add(coeffs[j], mod_mul(c, xp[i], p), p);
        if i != j {
            coeffs[i] = mod_add(coeffs[i], mod_mul(c, xp[j], p), p);
        }
    }
    Poly::from_coeffs(coeffs, p)
}

/// Return all F_p-roots of Phi_ell(j_x, Y) with their exact algebraic multiplicities.
pub fn phi_ell_roots_with_mult(ell: u64, j_x: u64, p: u64) -> Vec<(u64, u32)> {
    let f = phi_ell_poly_y(ell, j_x, p);
    let distinct = find_roots_fp(&f, p);
    let mut rem = f.monic(p);
    let mut out = Vec::with_capacity(distinct.len());
    for r in distinct {
        let lin = Poly::from_coeffs(vec![mod_neg(r, p), 1], p);
        let mut mult = 0u32;
        loop {
            let (q, m) = rem.div_rem(&lin, p);
            if m.is_zero() {
                mult += 1;
                rem = q.monic(p);
            } else {
                break;
            }
        }
        out.push((r, mult));
    }
    out
}

// ============================================================================
// Explicit Velu 2-isogeny and Kernel-Polynomial Odd-Degree (3, 5) Isogenies
// ============================================================================

#[derive(Clone, Debug)]
pub struct Velu2Map {
    pub p: u64,
    pub x0: u64,
    pub t: u64,
    pub codomain: Curve,
}

impl Velu2Map {
    pub fn build(curve: Curve, x0: u64) -> Self {
        let p = curve.p;
        let t = mod_add(mod_mul(3, mod_mul(x0, x0, p), p), curve.a, p);
        let w = mod_mul(x0, t, p);
        let a2 = mod_sub(curve.a, mod_mul(5, t, p), p);
        let b2 = mod_sub(curve.b, mod_mul(7, w, p), p);
        let codomain = Curve::new(p, a2, b2).expect("valid 2-isogeny codomain");
        Self { p, x0, t, codomain }
    }

    pub fn eval(&self, pt: Point) -> Point {
        if pt.inf || pt.x == self.x0 {
            return Point::INF;
        }
        let p = self.p;
        let dx = mod_sub(pt.x, self.x0, p);
        let inv_dx = mod_inv(dx, p).unwrap();
        let inv_dx2 = mod_mul(inv_dx, inv_dx, p);
        let nx = mod_add(pt.x, mod_mul(self.t, inv_dx, p), p);
        let scale = mod_sub(1, mod_mul(self.t, inv_dx2, p), p);
        let ny = mod_mul(pt.y, scale, p);
        Point::affine(nx, ny)
    }

    /// Cost in field-op equivalents (ops30: 1 inv = 30 mul, plus 4 muls).
    pub fn ops30_cost(&self) -> u64 {
        34
    }
}

#[derive(Clone, Debug)]
pub struct VeluOddMap {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub d: u64,
    pub s1: u64,
    pub h: Poly,
    pub hp: Poly,
    pub hpp: Poly,
    pub hppp: Poly,
    pub codomain: Curve,
}

impl VeluOddMap {
    /// Build an odd-degree ell = 2*d + 1 isogeny from monic kernel polynomial h(x) of degree d.
    pub fn build(curve: Curve, h_in: &Poly) -> Option<Self> {
        let p = curve.p;
        let h = h_in.monic(p);
        let d = h.deg();
        if d < 1 {
            return None;
        }
        let du = d as usize;
        let s1 = mod_neg(h.c[du - 1], p);
        let s2 = if du >= 2 { h.c[du - 2] } else { 0 };
        let s3 = if du >= 3 { mod_neg(h.c[du - 3], p) } else { 0 };
        let p1 = s1;
        let p2 = mod_sub(mod_mul(s1, s1, p), mod_mul(2, s2, p), p);
        let s1_3 = mod_mul(mod_mul(s1, s1, p), s1, p);
        let p3 = mod_add(
            mod_sub(s1_3, mod_mul(3, mod_mul(s1, s2, p), p), p),
            mod_mul(3, s3, p),
            p,
        );
        let v = mod_add(mod_mul(6, p2, p), mod_mul(2 * (du as u64), curve.a, p), p);
        let w = mod_add(
            mod_add(mod_mul(10, p3, p), mod_mul(6, mod_mul(curve.a, p1, p), p), p),
            mod_mul(4 * (du as u64), curve.b, p),
            p,
        );
        let a2 = mod_sub(curve.a, mod_mul(5, v, p), p);
        let b2 = mod_sub(curve.b, mod_mul(7, w, p), p);
        let codomain = Curve::new(p, a2, b2)?;
        let hp = h.deriv(p);
        let hpp = hp.deriv(p);
        let hppp = hpp.deriv(p);
        Some(Self {
            p,
            a: curve.a,
            b: curve.b,
            d: du as u64,
            s1,
            h,
            hp,
            hpp,
            hppp,
            codomain,
        })
    }

    pub fn eval(&self, pt: Point) -> Point {
        if pt.inf {
            return Point::INF;
        }
        let p = self.p;
        let x = pt.x;
        let hx = self.h.eval(x, p);
        if hx == 0 {
            return Point::INF;
        }
        let hpx = self.hp.eval(x, p);
        let hppx = self.hpp.eval(x, p);
        let hpppx = self.hppp.eval(x, p);
        let ih = mod_inv(hx, p).unwrap();
        let ih2 = mod_mul(ih, ih, p);
        let ih3 = mod_mul(ih2, ih, p);
        let q1 = mod_mul(hpx, ih, p);
        let q2 = mod_mul(
            mod_sub(mod_mul(hpx, hpx, p), mod_mul(hx, hppx, p), p),
            ih2,
            p,
        );
        let t1 = mod_mul(3, mod_mul(hx, mod_mul(hpx, hppx, p), p), p);
        let t2 = mod_mul(mod_mul(hx, hx, p), hpppx, p);
        let t3 = mod_mul(2, mod_mul(mod_mul(hpx, hpx, p), hpx, p), p);
        let dq2 = mod_mul(mod_sub(mod_sub(t1, t2, p), t3, p), ih3, p);

        let x2 = mod_mul(x, x, p);
        let f = mod_add(
            mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p),
            self.b,
            p,
        );
        let fp = mod_add(mod_mul(3, x2, p), self.a, p);
        let ell = (2 * self.d + 1) % p;

        let nx = mod_add(
            mod_sub(
                mod_sub(mod_mul(ell, x, p), mod_mul(2, self.s1, p), p),
                mod_mul(2, mod_mul(fp, q1, p), p),
                p,
            ),
            mod_mul(4, mod_mul(f, q2, p), p),
            p,
        );
        let dx = mod_add(
            mod_add(
                mod_sub(ell, mod_mul(12, mod_mul(x, q1, p), p), p),
                mod_mul(6, mod_mul(fp, q2, p), p),
                p,
            ),
            mod_mul(4, mod_mul(f, dq2, p), p),
            p,
        );
        let ny = mod_mul(pt.y, dx, p);
        Point::affine(nx, ny)
    }

    pub fn ops30_cost(&self) -> u64 {
        30 + 18 + 4 * self.d
    }
}

/// Find all F_p-rational 5-isogeny kernel polynomials (monic degree 2 dividing psi_5(x))
/// that define genuine group homomorphisms to a valid elliptic curve.
pub fn find_velu5_isogenies(curve: Curve, sample_pts: &[Point]) -> Vec<VeluOddMap> {
    let p = curve.p;
    let psi5 = curve.psi_5();
    let (roots, quads) = find_linear_and_quadratic_factors(&psi5, p);
    let mut candidates: Vec<Poly> = quads;
    // Also pair linear roots (x1, x2) into (x - x1)(x - x2)
    for i in 0..roots.len() {
        for j in (i + 1)..roots.len() {
            let x1 = roots[i];
            let x2 = roots[j];
            let c0 = mod_mul(x1, x2, p);
            let c1 = mod_neg(mod_add(x1, x2, p), p);
            candidates.push(Poly::from_coeffs(vec![c0, c1, 1], p));
        }
    }
    let j0 = curve.j_invariant();
    let mut valid = Vec::new();
    for h in candidates {
        let Some(map) = VeluOddMap::build(curve, &h) else {
            continue;
        };
        let mut ok = true;
        for &pt in sample_pts {
            let q = map.eval(pt);
            if !map.codomain.is_on_curve(q) {
                ok = false;
                break;
            }
        }
        if ok && sample_pts.len() >= 2 {
            let p1 = sample_pts[0];
            let p2 = sample_pts[1];
            let lhs = map.eval(curve.add(p1, p2));
            let rhs = map.codomain.add(map.eval(p1), map.eval(p2));
            if lhs != rhs {
                ok = false;
            }
        }
        if ok && phi_ell_eval(5, j0, map.codomain.j_invariant(), p) == 0 {
            valid.push(map);
        }
    }
    valid
}

// ============================================================================
// Complete ell-Isogeny Volcano Mapper (purely via Phi_ell roots in F_p)
// ============================================================================

#[derive(Clone, Debug)]
pub struct VolcanoSummary {
    pub p: u64,
    pub ell: u64,
    pub start_j: u64,
    pub curve_order: u64,
    pub trace: i64,
    pub conductor: u64,
    pub abs_d_k: u64,
    pub theoretical_height: u32,
    pub empirical_height: u32,
    pub total_nodes: usize,
    pub crater_nodes: usize,
    pub floor_nodes: usize,
    pub interior_nodes: usize,
    pub all_phi_verified: bool,
}

/// Map the complete ordinary ell-isogeny volcano containing j0 via exact roots of Phi_ell.
/// Requires the volcano component not to touch j in {0, 1728}.
pub fn map_volcano(
    p: u64,
    j0: u64,
    ell: u64,
    curve_order: u64,
    trace: i64,
    conductor: u64,
    abs_d_k: u64,
) -> Option<VolcanoSummary> {
    let j1728 = 1728 % p;
    let mut adj: HashMap<u64, Vec<u64>> = HashMap::new();
    let mut deg_mult: HashMap<u64, u32> = HashMap::new();
    let mut queue = VecDeque::new();
    queue.push_back(j0);
    let mut all_phi_verified = true;

    while let Some(u) = queue.pop_front() {
        if adj.contains_key(&u) {
            continue;
        }
        if u == 0 || u == j1728 {
            return None;
        }
        let roots = phi_ell_roots_with_mult(ell, u, p);
        let mut total_m = 0u32;
        let mut neighbors = Vec::new();
        for (v, mult) in roots {
            if phi_ell_eval(ell, u, v, p) != 0 {
                all_phi_verified = false;
            }
            total_m += mult;
            if v != u {
                neighbors.push(v);
                if !adj.contains_key(&v) {
                    queue.push_back(v);
                }
            }
        }
        adj.insert(u, neighbors);
        deg_mult.insert(u, total_m);
        if adj.len() > 2048 {
            return None;
        }
    }

    let total_nodes = adj.len();
    let floor_list: Vec<u64> = deg_mult
        .iter()
        .filter_map(|(&v, &m)| if m == 1 { Some(v) } else { None })
        .collect();

    let (empirical_height, crater_nodes, floor_nodes, interior_nodes) = if floor_list.is_empty() {
        (0u32, total_nodes, 0usize, 0usize)
    } else {
        // Multi-source BFS from all floor nodes (deg_mult == 1).
        let mut dist: HashMap<u64, u32> = HashMap::with_capacity(total_nodes);
        let mut bfs = VecDeque::new();
        for &f in &floor_list {
            dist.insert(f, 0);
            bfs.push_back(f);
        }
        while let Some(u) = bfs.pop_front() {
            let du = dist[&u];
            if let Some(nbs) = adj.get(&u) {
                for &v in nbs {
                    if let std::collections::hash_map::Entry::Vacant(e) = dist.entry(v) {
                        e.insert(du + 1);
                        bfs.push_back(v);
                    }
                }
            }
        }
        let max_d = dist.values().copied().max().unwrap_or(0);
        let c_cnt = dist.values().filter(|&&d| d == max_d).count();
        let f_cnt = floor_list.len();
        let i_cnt = total_nodes.saturating_sub(c_cnt + f_cnt);
        (max_d, c_cnt, f_cnt, i_cnt)
    };

    let theoretical_height = valuation_u64(conductor, ell);
    Some(VolcanoSummary {
        p,
        ell,
        start_j: j0,
        curve_order,
        trace,
        conductor,
        abs_d_k,
        theoretical_height,
        empirical_height,
        total_nodes,
        crater_nodes,
        floor_nodes,
        interior_nodes,
        all_phi_verified,
    })
}

// ============================================================================
// Small-|D| CM Curves (|D| in {3, 4, 7, 8, 11, 15, 19}), Explicit Endomorphisms,
// Eigenvalue Recovery, and 2D Gauss-Lagrange / Cornacchia-Babai Decomposition
// ============================================================================

/// Evaluate the Hilbert class polynomial H_D(j) mod p for |D| in {3, 4, 7, 8, 11, 15, 19}.
pub fn hilbert_class_eval(d_abs: u64, j: u64, p: u64) -> u64 {
    match d_abs {
        3 => j % p,
        4 => mod_sub(j, 1728 % p, p),
        7 => mod_add(j, 3375 % p, p),
        8 => mod_sub(j, 8000 % p, p),
        11 => mod_add(j, 32768 % p, p),
        15 => {
            // H_{-15}(X) = X^2 + 191025 X - 121287375
            let j2 = mod_mul(j, j, p);
            let t1 = mod_mul(191_025 % p, j, p);
            let t0 = 121_287_375 % p;
            mod_sub(mod_add(j2, t1, p), t0, p)
        }
        19 => mod_add(j, 884_736 % p, p),
        _ => panic!("unsupported small |D| = {d_abs}"),
    }
}

/// Return all F_p-roots of H_D(X) = 0 for |D| in {3, 4, 7, 8, 11, 15, 19}.
pub fn hilbert_class_roots(d_abs: u64, p: u64) -> Vec<u64> {
    match d_abs {
        3 => vec![0],
        4 => vec![1728 % p],
        7 => vec![mod_neg(3375 % p, p)],
        8 => vec![8000 % p],
        11 => vec![mod_neg(32768 % p, p)],
        15 => {
            // Roots of X^2 + 191025 X - 121287375 = 0:
            // discriminant = 5 * 85995^2
            let Some(s5) = mod_sqrt(5 % p, p) else {
                return Vec::new();
            };
            let sq = mod_mul(85_995 % p, s5, p);
            let inv2 = mod_inv(2, p).unwrap();
            let neg_b = mod_neg(191_025 % p, p);
            let r1 = mod_mul(mod_add(neg_b, sq, p), inv2, p);
            let r2 = mod_mul(mod_sub(neg_b, sq, p), inv2, p);
            if r1 == r2 {
                vec![r1]
            } else {
                vec![r1, r2]
            }
        }
        19 => vec![mod_neg(884_736 % p, p)],
        _ => panic!("unsupported small |D| = {d_abs}"),
    }
}

/// Compute isomorphism scale (u2_inv, u3_inv) mapping E': y^2 = x^3 + A'x + B'
/// back to E: y^2 = x^3 + Ax + B (same j != 0, 1728), returning both signs (+u, -u).
fn iso_back_scales(src: Curve, dst: Curve) -> Option<[(u64, u64); 2]> {
    let p = src.p;
    // src is E' (codomain of Velu), dst is E.
    // A' = u^4 A, B' = u^6 B => u^2 = (A * B') / (A' * B)
    let num = mod_mul(dst.a, src.b, p);
    let den = mod_mul(src.a, dst.b, p);
    let u2 = mod_mul(num, mod_inv(den, p)?, p);
    let u = mod_sqrt(u2, p)?;
    let u_inv = mod_inv(u, p)?;
    let u2_inv = mod_mul(u_inv, u_inv, p);
    let u3_inv = mod_mul(u2_inv, u_inv, p);
    let neg_u3_inv = mod_neg(u3_inv, p);
    Some([(u2_inv, u3_inv), (u2_inv, neg_u3_inv)])
}

#[derive(Clone, Debug)]
pub enum EndoMap {
    /// |D| = 3: (x, y) -> (zeta3 * x, y), deg = 1, tr = -1.
    AutZeta3 { p: u64, zeta3: u64 },
    /// |D| = 4: (x, y) -> (-x, i_root * y), deg = 1, tr = 0.
    AutI { p: u64, i_root: u64 },
    /// |D| in {7, 8}: Velu 2-isogeny followed by F_p-iso back to E, deg = 2.
    Velu2Endo {
        map: Velu2Map,
        u2_inv: u64,
        u3_inv: u64,
    },
    /// |D| in {11, 19}: Velu 3- or 5-isogeny followed by F_p-iso back to E, deg in {3, 5}.
    VeluOddEndo {
        map: VeluOddMap,
        u2_inv: u64,
        u3_inv: u64,
    },
    /// |D| = 15: Composition of two Velu 2-isogenies E(j1)->E'(j2)->E''(j1) + iso, deg = 4.
    Velu2ChainEndo {
        map1: Velu2Map,
        map2: Velu2Map,
        u2_inv: u64,
        u3_inv: u64,
    },
}

impl EndoMap {
    pub fn eval(&self, pt: Point) -> Point {
        if pt.inf {
            return Point::INF;
        }
        match self {
            Self::AutZeta3 { p, zeta3 } => Point::affine(mod_mul(*zeta3, pt.x, *p), pt.y),
            Self::AutI { p, i_root } => {
                Point::affine(mod_neg(pt.x, *p), mod_mul(*i_root, pt.y, *p))
            }
            Self::Velu2Endo {
                map,
                u2_inv,
                u3_inv,
            } => {
                let q = map.eval(pt);
                if q.inf {
                    Point::INF
                } else {
                    Point::affine(mod_mul(q.x, *u2_inv, map.p), mod_mul(q.y, *u3_inv, map.p))
                }
            }
            Self::VeluOddEndo {
                map,
                u2_inv,
                u3_inv,
            } => {
                let q = map.eval(pt);
                if q.inf {
                    Point::INF
                } else {
                    Point::affine(mod_mul(q.x, *u2_inv, map.p), mod_mul(q.y, *u3_inv, map.p))
                }
            }
            Self::Velu2ChainEndo {
                map1,
                map2,
                u2_inv,
                u3_inv,
            } => {
                let q1 = map1.eval(pt);
                let q2 = map2.eval(q1);
                if q2.inf {
                    Point::INF
                } else {
                    Point::affine(
                        mod_mul(q2.x, *u2_inv, map1.p),
                        mod_mul(q2.y, *u3_inv, map1.p),
                    )
                }
            }
        }
    }

    pub fn ops30_cost(&self) -> u64 {
        match self {
            Self::AutZeta3 { .. } | Self::AutI { .. } => 1,
            Self::Velu2Endo { map, .. } => map.ops30_cost() + 2,
            Self::VeluOddEndo { map, .. } => map.ops30_cost() + 2,
            Self::Velu2ChainEndo { map1, map2, .. } => map1.ops30_cost() + map2.ops30_cost() + 2,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Babai2D {
    pub n: i128,
    pub lambda: i128,
    pub v1: (i128, i128),
    pub v2: (i128, i128),
    pub det: i128,
    pub bound_k1: u64,
    pub bound_k2: u64,
}

impl Babai2D {
    /// Exact 2D Gauss-Lagrange reduction on L = {(a,b) : a + b*lambda == 0 mod N}.
    pub fn new(n_u64: u64, lambda_u64: u64) -> Self {
        let n = i128::from(n_u64);
        let lambda = i128::from(lambda_u64);
        let mut v1 = (n, 0i128);
        let mut v2 = (-lambda, 1i128);
        let norm2 = |v: (i128, i128)| -> i128 { v.0 * v.0 + v.1 * v.1 };
        let round_div = |num: i128, den: i128| -> i128 {
            if num >= 0 {
                (num + den / 2) / den
            } else {
                -((-num + den / 2) / den)
            }
        };
        for _ in 0..128 {
            if norm2(v2) < norm2(v1) {
                std::mem::swap(&mut v1, &mut v2);
            }
            let n1 = norm2(v1);
            let dot = v1.0 * v2.0 + v1.1 * v2.1;
            let mu = round_div(dot, n1);
            if mu == 0 {
                break;
            }
            v2 = (v2.0 - mu * v1.0, v2.1 - mu * v1.1);
        }
        let det = v1.0 * v2.1 - v1.1 * v2.0;
        debug_assert!(det.abs() == n);
        let bound_k1 = ((v1.0.abs() + v2.0.abs()) / 2 + 1) as u64;
        let bound_k2 = ((v1.1.abs() + v2.1.abs()) / 2 + 1) as u64;
        Self {
            n,
            lambda,
            v1,
            v2,
            det,
            bound_k1,
            bound_k2,
        }
    }

    /// Decompose k in [0, N-1] into (k1, k2) with k1 + k2*lambda == k (mod N)
    /// and |k1| <= bound_k1, |k2| <= bound_k2 (both O(sqrt(N))).
    pub fn decompose(&self, k_u64: u64) -> (i128, i128) {
        let k = i128::from(k_u64 % (self.n as u64));
        // Solve c1 * v1 + c2 * v2 = (k, 0):
        // c1 = (k * v2.1) / det, c2 = (-k * v1.1) / det
        let round_div_signed = |num: i128, den: i128| -> i128 {
            let (num, den) = if den < 0 { (-num, -den) } else { (num, den) };
            if num >= 0 {
                (num + den / 2) / den
            } else {
                -((-num + den / 2) / den)
            }
        };
        let c1 = round_div_signed(k * self.v2.1, self.det);
        let c2 = round_div_signed(-k * self.v1.1, self.det);
        let k1 = k - c1 * self.v1.0 - c2 * self.v2.0;
        let k2 = -c1 * self.v1.1 - c2 * self.v2.1;
        (k1, k2)
    }
}

#[derive(Clone, Debug)]
pub struct CmCurve {
    pub d_abs: u64,
    pub bits: u32,
    pub curve: Curve,
    pub j: u64,
    pub full_order: u64,
    pub cofactor: u64,
    pub n: u64,
    pub trace: i64,
    pub g: Point,
    pub endo: EndoMap,
    pub endo_deg: u64,
    pub endo_tr: i64,
    pub lambda: u64,
    pub babai: Babai2D,
}

/// Exact minimal cofactor forced by congruence obstruction for |D| in {3, 4, 7, 8, 11, 15, 19}.
pub fn minimal_cofactor(d_abs: u64) -> u64 {
    match d_abs {
        3 | 11 | 19 => 1,
        4 | 8 => 2,
        7 | 15 => 4,
        _ => panic!("unsupported |D|={d_abs}"),
    }
}

/// Canonical generator trace and degree in O_K \ Z for |D| in {3, 4, 7, 8, 11, 15, 19}.
pub fn endo_char_poly(d_abs: u64) -> (i64, u64) {
    match d_abs {
        3 => (-1, 1), // zeta_3^2 + zeta_3 + 1 = 0 => tr = -1, deg = 1
        4 => (0, 1),  // i^2 + 1 = 0 => tr = 0, deg = 1
        7 => (1, 2),  // w^2 - w + 2 = 0
        8 => (0, 2),  // sqrt(-2)^2 + 2 = 0
        11 => (1, 3), // w^2 - w + 3 = 0
        15 => (1, 4), // w^2 - w + 4 = 0
        19 => (1, 5), // w^2 - w + 5 = 0
        _ => panic!("unsupported |D|={d_abs}"),
    }
}

/// Find the two eigenvalues lambda mod N solving lambda^2 - tr*lambda + deg == 0 (mod N).
fn eigen_roots_mod_n(tr: i64, deg: u64, n: u64) -> Vec<u64> {
    // Discriminant = tr^2 - 4*deg = -|D| (mod N)
    let disc = mod_i128(i128::from(tr) * i128::from(tr) - 4 * i128::from(deg), n);
    let Some(sq) = mod_sqrt(disc, n) else {
        return Vec::new();
    };
    let inv2 = mod_inv(2, n).unwrap();
    let tr_m = mod_i128(i128::from(tr), n);
    let r1 = mod_mul(mod_add(tr_m, sq, n), inv2, n);
    let r2 = mod_mul(mod_sub(tr_m, sq, n), inv2, n);
    if r1 == r2 {
        vec![r1]
    } else {
        vec![r1, r2]
    }
}

/// Build an explicit CM curve E(F_p) with fundamental discriminant -|D| (|D| in
/// {3, 4, 7, 8, 11, 15, 19}), prime subgroup order N of exact `bits` bit-length,
/// minimal forced cofactor c, explicit endomorphism phi, verified eigenvalue lambda,
/// and 2D Babai decomposition.
pub fn build_cm_curve(d_abs: u64, bits: u32, rng: &mut SplitMix64) -> CmCurve {
    let cofactor = minimal_cofactor(d_abs);
    let (endo_tr, endo_deg) = endo_char_poly(d_abs);
    let n_lo = 1u64 << (bits - 1);
    let n_hi = (1u64 << bits) - 1;
    let p_target_lo = cofactor.saturating_mul(n_lo);
    let p_target_hi = cofactor.saturating_mul(n_hi);
    let t_max = 2 * isqrt_u64(p_target_hi) + 2;
    let v_max = (2 * isqrt_u64(p_target_hi / d_abs)) + 2;

    for _attempt in 0..2_000_000 {
        let (t_u, v_u) = match d_abs {
            3 | 11 | 19 => {
                // 4p = t^2 + |D|*v^2 with t, v odd => 4p == 4 (mod 8), cofactor 1
                let t = 2 * rng.gen_range(t_max / 2).max(1) + 1;
                let v = 2 * rng.gen_range(v_max / 2).max(1) + 1;
                (t, v)
            }
            4 => {
                // p = a^2 + v^2: a even, v odd => p == 1 (mod 4), #E = (a-1)^2 + v^2 == 2 (mod 4), cofactor 2
                let a = 2 * rng.gen_range((t_max / 4).max(2)).max(1);
                let v = 2 * rng.gen_range((v_max / 2).max(2)) + 1;
                (2 * a, v)
            }
            8 => {
                // p = a^2 + 2*v^2: a odd, v odd => p == 3 (mod 8), #E = (a-1)^2 + 2*v^2 == 2 (mod 4), cofactor 2
                let a = 2 * rng.gen_range((t_max / 4).max(2)) + 1;
                let v = 2 * rng.gen_range((v_max / 2).max(2)) + 1;
                (2 * a, v)
            }
            7 | 15 => {
                // p = a^2 + |D|*b^2: a, b opposite parity, cofactor 4
                let a = rng.gen_range((t_max / 2).max(2)).max(1);
                let b = rng.gen_range((v_max / 2).max(2)).max(1);
                (2 * a, 2 * b)
            }
            _ => unreachable!(),
        };
        let four_p = u128::from(t_u) * u128::from(t_u) + u128::from(d_abs) * u128::from(v_u) * u128::from(v_u);
        if four_p % 4 != 0 {
            continue;
        }
        let p_128 = four_p / 4;
        if p_128 < u128::from(p_target_lo.saturating_sub(2 * isqrt_u64(p_target_lo)))
            || p_128 > u128::from(p_target_hi + 2 * isqrt_u64(p_target_hi))
        {
            continue;
        }
        let p = p_128 as u64;
        if p <= 100 || !is_prime_u64(p) {
            continue;
        }
        // Check fundamental discriminant of 4p - t^2 equals d_abs with conductor = 1 (or tiny for smooth construction)
        // Actually we want End(E) = O_K, which requires v = 1 (for odd) or v = 2? No!
        // 4p - t^2 = |D| * v^2 ALWAYS has fundamental discriminant -|D| (since |D| is fundamental!)
        // and the surface of the volcano has End(E) = O_K (roots of H_D(j) = 0 mod p)!
        // Test both signs of t: +t_u and -t_u.
        let mut chosen = None;
        for sign in [1i64, -1i64] {
            let t_signed = sign * (t_u as i64);
            let order_i = (p as i64) + 1 - t_signed;
            if order_i <= 0 {
                continue;
            }
            let full_order = order_i as u64;
            if !full_order.is_multiple_of(cofactor) {
                continue;
            }
            let n = full_order / cofactor;
            if n < n_lo || n > n_hi || !is_prime_u64(n) {
                continue;
            }
            // Extra check: avoid N | p or N == 2,3,5
            if n <= 7 || n == p {
                continue;
            }
            chosen = Some((t_signed, full_order, n));
            break;
        }
        let Some((trace, full_order, n)) = chosen else {
            continue;
        };

        // Ensure roots of H_D(X) exist mod p
        let j_roots = hilbert_class_roots(d_abs, p);
        if j_roots.is_empty() {
            continue;
        }
        let j = j_roots[0];
        if hilbert_class_eval(d_abs, j, p) != 0 {
            continue;
        }

        // Find the right twist of j with exact order == full_order
        let Some(curve) = find_curve_with_j_and_order(p, j, full_order, rng) else {
            continue;
        };

        // Find a generator G of the prime-order subgroup of order N
        let mut g = Point::INF;
        for _ in 0..64 {
            let pt = curve.random_point(rng);
            let cand = curve.mul(cofactor, pt);
            if !cand.inf && curve.mul(n, cand).inf {
                g = cand;
                break;
            }
        }
        if g.inf {
            continue;
        }

        // Construct explicit endomorphism phi and verify exact eigenvalue lambda mod N!
        let eigs = eigen_roots_mod_n(endo_tr, endo_deg, n);
        if eigs.is_empty() {
            continue;
        }
        if let Some((endo, lambda)) = construct_verified_endo(d_abs, curve, g, n, &eigs, rng) {
            let babai = Babai2D::new(n, lambda);
            return CmCurve {
                d_abs,
                bits,
                curve,
                j,
                full_order,
                cofactor,
                n,
                trace,
                g,
                endo,
                endo_deg,
                endo_tr,
                lambda,
                babai,
            };
        }
    }
    panic!("failed to construct CM curve for |D|={d_abs}, bits={bits}");
}

fn find_curve_with_j_and_order(
    p: u64,
    j: u64,
    target_order: u64,
    rng: &mut SplitMix64,
) -> Option<Curve> {
    let j1728 = 1728 % p;
    let candidates: Vec<Curve> = if j == 0 {
        // Cover all 6 sextic twist classes y^2 = x^3 + b (powers of a generator mod p)
        let mut g_prim = 2u64;
        while mod_pow(g_prim, (p - 1) / 2, p) == 1
            || (p % 3 == 1 && mod_pow(g_prim, (p - 1) / 3, p) == 1)
        {
            g_prim += 1;
        }
        let mut cs = Vec::with_capacity(6);
        let mut cur = 1u64;
        for _ in 0..6 {
            if let Some(c) = Curve::new(p, 0, cur) {
                cs.push(c);
            }
            cur = mod_mul(cur, g_prim, p);
        }
        cs
    } else if j == j1728 {
        // Cover all 4 quartic twist classes y^2 = x^3 + a*x
        let mut g_prim = 2u64;
        while mod_pow(g_prim, (p - 1) / 2, p) == 1 {
            g_prim += 1;
        }
        let mut cs = Vec::with_capacity(4);
        let mut cur = 1u64;
        for _ in 0..4 {
            if let Some(c) = Curve::new(p, cur, 0) {
                cs.push(c);
            }
            cur = mod_mul(cur, g_prim, p);
        }
        cs
    } else {
        let base = Curve::from_j(p, j);
        vec![base, base.quadratic_twist()]
    };

    for c in candidates {
        // Fast probabilistic filter: 3 random points must be killed by target_order
        let mut ok = true;
        for _ in 0..3 {
            let pt = c.random_point(rng);
            if !c.mul(target_order, pt).inf {
                ok = false;
                break;
            }
        }
        if ok && c.count_points_bsgs() == target_order {
            return Some(c);
        }
    }
    None
}

fn construct_verified_endo(
    d_abs: u64,
    curve: Curve,
    g: Point,
    _n: u64,
    eigs: &[u64],
    rng: &mut SplitMix64,
) -> Option<(EndoMap, u64)> {
    let p = curve.p;
    let j0 = curve.j_invariant();

    let check_match = |endo: &EndoMap| -> Option<u64> {
        let pg = endo.eval(g);
        if pg.inf || !curve.is_on_curve(pg) {
            return None;
        }
        eigs.iter().find(|&&lam| curve.mul(lam, g) == pg).copied()
    };

    match d_abs {
        3 => {
            // Find primitive cube root of unity zeta3 in F_p^* (p == 1 mod 3)
            if p % 3 != 1 {
                return None;
            }
            for base in 2..p {
                let z = mod_pow(base, (p - 1) / 3, p);
                if z != 1 {
                    let endo = EndoMap::AutZeta3 { p, zeta3: z };
                    if let Some(lam) = check_match(&endo) {
                        return Some((endo, lam));
                    }
                }
            }
            None
        }
        4 => {
            // Find sqrt(-1) in F_p (p == 1 mod 4)
            let i_root = mod_sqrt(p - 1, p)?;
            let endo = EndoMap::AutI { p, i_root };
            if let Some(lam) = check_match(&endo) {
                return Some((endo, lam));
            }
            None
        }
        7 | 8 => {
            // Degree-2 Velu endomorphism from F_p-root of x^3 + a*x + b
            let roots = find_roots_fp(&curve.cubic_poly(), p);
            for x0 in roots {
                let map = Velu2Map::build(curve, x0);
                if map.codomain.j_invariant() != j0 {
                    continue;
                }
                let Some(scales) = iso_back_scales(map.codomain, curve) else {
                    continue;
                };
                for (u2_inv, u3_inv) in scales {
                    let endo = EndoMap::Velu2Endo {
                        map: map.clone(),
                        u2_inv,
                        u3_inv,
                    };
                    if let Some(lam) = check_match(&endo) {
                        return Some((endo, lam));
                    }
                }
            }
            None
        }
        11 => {
            // Degree-3 Velu endomorphism from F_p-root of psi_3(x)
            let roots = find_roots_fp(&curve.psi_3(), p);
            for x0 in roots {
                let h = Poly::from_coeffs(vec![mod_neg(x0, p), 1], p);
                let Some(map) = VeluOddMap::build(curve, &h) else {
                    continue;
                };
                if map.codomain.j_invariant() != j0 {
                    continue;
                }
                let Some(scales) = iso_back_scales(map.codomain, curve) else {
                    continue;
                };
                for (u2_inv, u3_inv) in scales {
                    let endo = EndoMap::VeluOddEndo {
                        map: map.clone(),
                        u2_inv,
                        u3_inv,
                    };
                    if let Some(lam) = check_match(&endo) {
                        return Some((endo, lam));
                    }
                }
            }
            None
        }
        15 => {
            // Degree-4 endomorphism: composition of two Velu 2-isogenies
            // E(j1) --(2-isog)--> E'(j2) --(2-isog)--> E''(j1), not equal to [+-2]
            let j_roots = hilbert_class_roots(15, p);
            if j_roots.len() != 2 {
                return None;
            }
            let j_other = if j_roots[0] == j0 {
                j_roots[1]
            } else {
                j_roots[0]
            };
            let roots1 = find_roots_fp(&curve.cubic_poly(), p);
            for x1 in roots1 {
                let map1 = Velu2Map::build(curve, x1);
                if map1.codomain.j_invariant() != j_other {
                    continue;
                }
                let roots2 = find_roots_fp(&map1.codomain.cubic_poly(), p);
                for x2 in roots2 {
                    let map2 = Velu2Map::build(map1.codomain, x2);
                    if map2.codomain.j_invariant() != j0 {
                        continue;
                    }
                    let Some(scales) = iso_back_scales(map2.codomain, curve) else {
                        continue;
                    };
                    for (u2_inv, u3_inv) in scales {
                        let endo = EndoMap::Velu2ChainEndo {
                            map1: map1.clone(),
                            map2: map2.clone(),
                            u2_inv,
                            u3_inv,
                        };
                        if let Some(lam) = check_match(&endo) {
                            return Some((endo, lam));
                        }
                    }
                }
            }
            None
        }
        19 => {
            // Degree-5 Velu endomorphism from degree-2 factor of psi_5(x)
            let sample_pts = vec![g, curve.double(g), curve.random_point(rng)];
            let maps = find_velu5_isogenies(curve, &sample_pts);
            for map in maps {
                if map.codomain.j_invariant() != j0 {
                    continue;
                }
                let Some(scales) = iso_back_scales(map.codomain, curve) else {
                    continue;
                };
                for (u2_inv, u3_inv) in scales {
                    let endo = EndoMap::VeluOddEndo {
                        map: map.clone(),
                        u2_inv,
                        u3_inv,
                    };
                    if let Some(lam) = check_match(&endo) {
                        return Some((endo, lam));
                    }
                }
            }
            None
        }
        _ => None,
    }
}

/// Construct a deterministic ordinary curve E(F_p) whose Frobenius discriminant
/// 4p - t^2 = f^2 * |d_K| has exact ell-adic conductor valuation v_ell(f) == target_h,
/// avoiding j in {0, 1728}, for Panel 1B complete volcano mapping.
pub fn build_volcano_curve(
    ell: u64,
    target_h: u32,
    rng: &mut SplitMix64,
) -> (Curve, u64, i64, u64, u64) {
    // Pick a small fundamental discriminant -|d_K| != -3, -4 with small class number
    // so the complete volcano is compact (< 150 nodes) yet has exact height target_h!
    // Specifically |d_K| in {7, 8, 11, 19, 23, 31, 43} (all have tiny class number 1..3).
    const D_POOL: [u64; 7] = [7, 8, 11, 19, 23, 31, 43];
    let ell_pow = ell.pow(target_h);
    for _ in 0..500_000 {
        let d_abs = D_POOL[(rng.next_u64() as usize) % D_POOL.len()];
        // Choose conductor f = ell^target_h * m with gcd(m, ell) == 1
        let m = 1 + rng.gen_range(5);
        if m.is_multiple_of(ell) {
            continue;
        }
        let f_try = ell_pow * m;
        // 4p = t^2 + f^2 * |d_K| => choose t with same parity as f*d_abs
        let t_base = 10 + rng.gen_range(800);
        let t_u = if (f_try * d_abs) % 2 == 1 {
            2 * t_base + 1
        } else {
            2 * t_base
        };
        let four_p = u128::from(t_u) * u128::from(t_u)
            + u128::from(f_try) * u128::from(f_try) * u128::from(d_abs);
        if four_p % 4 != 0 {
            continue;
        }
        let p_128 = four_p / 4;
        if !(4096..=(1u128 << 18)).contains(&p_128) {
            continue;
        }
        let p = p_128 as u64;
        if !is_prime_u64(p) {
            continue;
        }
        let delta_abs = 4 * p - t_u * t_u;
        let (f_exact, dk_exact) = fundamental_discriminant(delta_abs);
        if valuation_u64(f_exact, ell) != target_h {
            continue;
        }
        // Find a concrete curve E(F_p) with exact order p + 1 - t_u (or p + 1 + t_u)!
        // Using roots of H_{d_abs} for small class number 1 gives a surface curve directly!
        let j_surface = match d_abs {
            7 => Some(mod_neg(3375 % p, p)),
            8 => Some(8000 % p),
            11 => Some(mod_neg(32768 % p, p)),
            19 => Some(mod_neg(884_736 % p, p)),
            43 => Some(mod_neg(884_736_000 % p, p)),
            _ => None,
        };
        let Some(j0) = j_surface else {
            continue;
        };
        if j0 == 0 || j0 == 1728 % p {
            continue;
        }
        let c0 = Curve::from_j(p, j0);
        let n0 = c0.count_points_bsgs();
        let t0 = (p as i64) + 1 - (n0 as i64);
        if t0.unsigned_abs() != t_u {
            continue;
        }
        // Verify volcano does not touch j in {0, 1728} and stays compact
        if map_volcano(p, j0, ell, n0, t0, f_exact, dk_exact).is_some() {
            return (c0, n0, t0, f_exact, dk_exact);
        }
    }
    panic!("failed to construct volcano curve for ell={ell}, h={target_h}");
}

/// Generate a random prime-order ordinary curve E(F_p) with p of exact `bits` bit-length.
pub fn sample_random_prime_order_curve(
    bits: u32,
    rng: &mut SplitMix64,
) -> (Curve, u64, i64, Point) {
    let lo = 1u64 << (bits - 1);
    let hi = (1u64 << bits) - 1;
    let span = hi - lo + 1;
    for _ in 0..500_000 {
        let cand_p = (lo + rng.gen_range(span)) | 1;
        if cand_p <= 11 || !is_prime_u64(cand_p) {
            continue;
        }
        let a = 1 + rng.gen_range(cand_p - 1);
        let b = 1 + rng.gen_range(cand_p - 1);
        let Some(curve) = Curve::new(cand_p, a, b) else {
            continue;
        };
        let n = curve.count_points_bsgs();
        let t = (cand_p as i64) + 1 - (n as i64);
        if t == 0 || n == cand_p || !is_prime_u64(n) {
            continue;
        }
        if n < lo || n > hi {
            continue;
        }
        let mut g = Point::INF;
        for _ in 0..16 {
            let pt = curve.random_point(rng);
            if !pt.inf && curve.mul(n, pt).inf {
                g = pt;
                break;
            }
        }
        if !g.inf {
            return (curve, n, t, g);
        }
    }
    panic!("failed to sample random prime-order curve at {bits}b");
}
