#![forbid(unsafe_code)]

use std::collections::HashSet;
use std::env;
use std::fmt::Write as FmtWrite;
use std::fs;
use std::path::Path;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG
// ---------------------------------------------------------------------------
#[derive(Clone, Debug)]
struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    fn gen_range(&mut self, upper: usize) -> usize {
        debug_assert!(upper > 0);
        let u = upper as u64;
        let threshold = u.wrapping_neg() % u;
        loop {
            let r = self.next_u64();
            if r >= threshold {
                return (r % u) as usize;
            }
        }
    }

    fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range(i + 1);
            slice.swap(i, j);
        }
    }
}

// ---------------------------------------------------------------------------
// Prime field arithmetic mod p (p < 2^31)
// ---------------------------------------------------------------------------
#[inline]
fn f_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn f_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn f_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}

#[inline]
fn f_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

fn f_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = f_mul(acc, base, p);
        }
        base = f_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

fn f_inv(a: u64, p: u64) -> u64 {
    assert!(!a.is_multiple_of(p), "division by zero mod {p}");
    f_pow(a, p - 2, p)
}

fn f_sqrt(a: u64, p: u64) -> Option<u64> {
    let a = a % p;
    if a == 0 {
        return Some(0);
    }
    if f_pow(a, (p - 1) / 2, p) != 1 {
        return None;
    }
    (1..p).find(|&y| f_mul(y, y, p) == a)
}

// ---------------------------------------------------------------------------
// Short Weierstrass curve E(F_p): y^2 = x^3 + a*x + b
// ---------------------------------------------------------------------------
#[derive(Clone, Copy, Debug)]
struct CurveSpec {
    label: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    kind: &'static str,
}

const CURVES: [CurveSpec; 5] = [
    CurveSpec { label: "ord-101", p: 101, a: 1, b: 46, r: 109, kind: "ordinary" },
    CurveSpec { label: "ord-257", p: 257, a: 1, b: 7, r: 281, kind: "ordinary" },
    CurveSpec { label: "ord-509", p: 509, a: 1, b: 17, r: 503, kind: "ordinary" },
    CurveSpec { label: "ord-1009", p: 1009, a: 1, b: 14, r: 1013, kind: "ordinary" },
    CurveSpec { label: "anom-257", p: 257, a: 1, b: 99, r: 257, kind: "anomalous" },
];

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
enum Point {
    Inf,
    Affine(u64, u64),
}

fn ec_on_curve(pt: Point, c: &CurveSpec) -> bool {
    match pt {
        Point::Inf => true,
        Point::Affine(x, y) => {
            let p = c.p;
            let lhs = f_mul(y, y, p);
            let x2 = f_mul(x, x, p);
            let x3 = f_mul(x2, x, p);
            let rhs = f_add(f_add(x3, f_mul(c.a, x, p), p), c.b % p, p);
            lhs == rhs
        }
    }
}

fn ec_add(p1: Point, p2: Point, c: &CurveSpec) -> Point {
    let p = c.p;
    match (p1, p2) {
        (Point::Inf, q) | (q, Point::Inf) => q,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 {
                if f_add(y1, y2, p) == 0 {
                    return Point::Inf;
                }
                let num = f_add(f_mul(3, f_mul(x1, x1, p), p), c.a % p, p);
                let den = f_mul(2, y1, p);
                let lam = f_mul(num, f_inv(den, p), p);
                let x3 = f_sub(f_mul(lam, lam, p), f_add(x1, x2, p), p);
                let y3 = f_sub(f_mul(lam, f_sub(x1, x3, p), p), y1, p);
                Point::Affine(x3, y3)
            } else {
                let num = f_sub(y2, y1, p);
                let den = f_sub(x2, x1, p);
                let lam = f_mul(num, f_inv(den, p), p);
                let x3 = f_sub(f_mul(lam, lam, p), f_add(x1, x2, p), p);
                let y3 = f_sub(f_mul(lam, f_sub(x1, x3, p), p), y1, p);
                Point::Affine(x3, y3)
            }
        }
    }
}

fn find_generator(c: &CurveSpec) -> Point {
    let p = c.p;
    for x in 0..p {
        let x2 = f_mul(x, x, p);
        let rhs = f_add(f_add(f_mul(x2, x, p), f_mul(c.a, x, p), p), c.b % p, p);
        if let Some(y) = f_sqrt(rhs, p) {
            let y_min = y.min(f_neg(y, p));
            return Point::Affine(x, y_min);
        }
    }
    panic!("no affine point found on {}", c.label);
}

/// Returns table[k] = (x_k, y_k) for k = 1..=r-1 (0-indexed: index k-1 holds k*G).
fn generate_points(c: &CurveSpec) -> (Point, Vec<(u64, u64)>) {
    let g = find_generator(c);
    let mut cur = g;
    let mut pts = Vec::with_capacity((c.r - 1) as usize);
    let mut seen = HashSet::with_capacity((c.r - 1) as usize);
    for _k in 1..c.r {
        assert!(ec_on_curve(cur, c), "point off curve on {}", c.label);
        match cur {
            Point::Inf => panic!("premature infinity on {}", c.label),
            Point::Affine(x, y) => {
                assert!(seen.insert((x, y)), "duplicate point on {}", c.label);
                pts.push((x, y));
            }
        }
        cur = ec_add(cur, g, c);
    }
    assert_eq!(cur, Point::Inf, "r*G != O on {}", c.label);
    (g, pts)
}

// ---------------------------------------------------------------------------
// Exact univariate Newton interpolation over F_p
// ---------------------------------------------------------------------------
/// Returns coefficients [c0, c1, ..., c_{n-1}] in monomial basis, verified at all points.
fn interpolate_monomial(xs: &[u64], ys: &[u64], p: u64) -> Vec<u64> {
    let n = xs.len();
    assert_eq!(n, ys.len());
    if n == 0 {
        return vec![];
    }
    let mut dd = ys.to_vec();
    for j in 1..n {
        for i in (j..n).rev() {
            let num = f_sub(dd[i], dd[i - 1], p);
            let den = f_sub(xs[i], xs[i - j], p);
            dd[i] = f_mul(num, f_inv(den, p), p);
        }
    }
    // Expand Newton form dd[0] + dd[1](x-x0) + ... into monomial basis
    let mut poly = vec![0u64; n];
    poly[0] = dd[n - 1];
    for i in (0..n - 1).rev() {
        let neg_xi = f_neg(xs[i], p);
        for j in (1..n).rev() {
            poly[j] = f_add(poly[j - 1], f_mul(poly[j], neg_xi, p), p);
        }
        poly[0] = f_add(f_mul(poly[0], neg_xi, p), dd[i], p);
    }
    poly
}

fn eval_poly(poly: &[u64], x: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in poly.iter().rev() {
        acc = f_add(f_mul(acc, x, p), c, p);
    }
    acc
}

/// Degree of polynomial; returns -1 for the identically zero polynomial.
fn poly_deg(poly: &[u64]) -> i64 {
    for (i, &c) in poly.iter().enumerate().rev() {
        if c != 0 {
            return i as i64;
        }
    }
    -1
}

fn poly_nnz(poly: &[u64]) -> usize {
    poly.iter().filter(|&&c| c != 0).count()
}

#[derive(Clone, Debug)]
struct BivInterpResult {
    deg_a: i64,
    deg_b: i64,
    d_rr: i64,
    d_affine: i64,
    nnz: usize,
}

/// Exact bivariate interpolation in F_p[x, y]/(y^2 - x^3 - a*x - b)
/// via even/odd decomposition f(x, y) = A(x) + y*B(x).
fn bivariate_interp(pts: &[(u64, u64)], vals: &[u64], p: u64) -> BivInterpResult {
    let n = pts.len();
    assert!(n.is_multiple_of(2), "expected odd prime group order r");
    assert_eq!(n, vals.len());
    let m = n / 2;
    let inv2 = f_inv(2, p);

    let mut xs = Vec::with_capacity(m);
    let mut v_even = Vec::with_capacity(m);
    let mut v_odd = Vec::with_capacity(m);

    for k in 0..m {
        let neg_k = n - 1 - k; // corresponds to scalar r - (k+1)
        let (x, y) = pts[k];
        let (nx, ny) = pts[neg_k];
        assert_eq!(x, nx, "x(kG) != x(-kG)");
        assert_eq!(f_add(y, ny, p), 0, "y(kG) != -y(-kG)");
        assert_ne!(y, 0, "2-torsion point encountered");

        let vk = vals[k] % p;
        let vnk = vals[neg_k] % p;
        let even = f_mul(f_add(vk, vnk, p), inv2, p);
        let odd_num = f_mul(f_sub(vk, vnk, p), inv2, p);
        let odd = f_mul(odd_num, f_inv(y, p), p);

        xs.push(x);
        v_even.push(even);
        v_odd.push(odd);
    }

    let poly_a = interpolate_monomial(&xs, &v_even, p);
    let poly_b = interpolate_monomial(&xs, &v_odd, p);

    // Exact round-trip verification on all r - 1 affine points
    for (idx, &(x, y)) in pts.iter().enumerate() {
        let got = f_add(eval_poly(&poly_a, x, p), f_mul(y, eval_poly(&poly_b, x, p), p), p);
        assert_eq!(got, vals[idx] % p, "bivariate interpolation mismatch at idx={idx}");
    }

    let deg_a = poly_deg(&poly_a);
    let deg_b = poly_deg(&poly_b);
    let pole_a = if deg_a >= 0 { 2 * deg_a } else { -1 };
    let pole_b = if deg_b >= 0 { 2 * deg_b + 3 } else { -1 };
    let d_rr = if pole_a < 0 && pole_b < 0 {
        0
    } else {
        pole_a.max(pole_b)
    };
    let aff_a = if deg_a >= 0 { deg_a } else { 0 };
    let aff_b = if deg_b >= 0 { deg_b + 1 } else { 0 };
    let d_affine = aff_a.max(aff_b);
    let nnz = poly_nnz(&poly_a) + poly_nnz(&poly_b);

    BivInterpResult { deg_a, deg_b, d_rr, d_affine, nnz }
}

// ---------------------------------------------------------------------------
// Exact Gaussian elimination rank over F_p
// ---------------------------------------------------------------------------
fn matrix_rank_mod_p(rows: &[Vec<u64>], ncols: usize, p: u64) -> usize {
    if rows.is_empty() || ncols == 0 {
        return 0;
    }
    let mut mat: Vec<Vec<u64>> = rows.to_vec();
    let nrows = mat.len();
    let mut rank = 0usize;
    for col in 0..ncols {
        let mut pivot = None;
        for (r, row) in mat.iter().enumerate().skip(rank) {
            if row[col] != 0 {
                pivot = Some(r);
                break;
            }
        }
        let Some(piv_row) = pivot else {
            continue;
        };
        mat.swap(rank, piv_row);
        let inv_piv = f_inv(mat[rank][col], p);
        for v in mat[rank].iter_mut().skip(col) {
            *v = f_mul(*v, inv_piv, p);
        }
        for r in 0..nrows {
            if r == rank {
                continue;
            }
            let factor = mat[r][col];
            if factor != 0 {
                let piv_copy = mat[rank][col..].to_vec();
                for (dst, &src) in mat[r][col..].iter_mut().zip(piv_copy.iter()) {
                    *dst = f_sub(*dst, f_mul(factor, src, p), p);
                }
            }
        }
        rank += 1;
        if rank == ncols {
            break;
        }
    }
    rank
}

// ---------------------------------------------------------------------------
// Exact Weierstrass basis annihilator count for D = 1..16
// ---------------------------------------------------------------------------
fn annihilator_dim(pts: &[(u64, u64)], support: &[usize], d: usize, p: u64) -> (usize, usize) {
    // Monomials x^i (2*i <= d) and x^i*y (2*i + 3 <= d)
    let mut basis: Vec<(usize, bool)> = Vec::new();
    let mut i = 0usize;
    while 2 * i <= d {
        basis.push((i, false));
        i += 1;
    }
    let mut j = 0usize;
    while 2 * j + 3 <= d {
        basis.push((j, true));
        j += 1;
    }
    let ncols = basis.len();
    let mut rows = Vec::with_capacity(support.len());
    for &idx in support {
        let (x, y) = pts[idx];
        let mut xpow = vec![1u64; d / 2 + 2];
        for t in 1..xpow.len() {
            xpow[t] = f_mul(xpow[t - 1], x, p);
        }
        let mut row = Vec::with_capacity(ncols);
        for &(deg_x, has_y) in &basis {
            let v = if has_y { f_mul(xpow[deg_x], y, p) } else { xpow[deg_x] };
            row.push(v);
        }
        rows.push(row);
    }
    let rank = matrix_rank_mod_p(&rows, ncols, p);
    (ncols, ncols - rank)
}

// ---------------------------------------------------------------------------
// Monomial linear-independence rank along random k-query traces
// ---------------------------------------------------------------------------
fn joint_monomials(d: usize) -> Vec<(usize, usize, usize)> {
    let mut out = Vec::new();
    for total in 0..=d {
        for j in 0..=1usize {
            if j > total {
                continue;
            }
            let rem = total - j;
            for i in 0..=rem {
                let l = rem - i;
                out.push((i, j, l));
            }
        }
    }
    out
}

fn eval_joint_rank_deficiency(
    samples: &[(u64, u64, u64)], // (x, y, k_val_mod_p)
    monos: &[(usize, usize, usize)],
    p: u64,
) -> usize {
    let max_d = monos.iter().map(|&(i, _, l)| i.max(l)).max().unwrap_or(0);
    let mut rows = Vec::with_capacity(samples.len());
    for &(x, y, k) in samples {
        let mut xp = vec![1u64; max_d + 1];
        let mut kp = vec![1u64; max_d + 1];
        for t in 1..=max_d {
            xp[t] = f_mul(xp[t - 1], x, p);
            kp[t] = f_mul(kp[t - 1], k, p);
        }
        let mut row = Vec::with_capacity(monos.len());
        for &(i, j, l) in monos {
            let mut v = f_mul(xp[i], kp[l], p);
            if j == 1 {
                v = f_mul(v, y, p);
            }
            row.push(v);
        }
        rows.push(row);
    }
    let rank = matrix_rank_mod_p(&rows, monos.len(), p);
    monos.len() - rank
}

fn curve_only_monomials(d: usize) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    for total in 0..=d {
        for j in 0..=1usize {
            if j > total {
                continue;
            }
            out.push((total - j, j));
        }
    }
    out
}

fn eval_curve_only_rank_deficiency(
    pts: &[(u64, u64)],
    monos: &[(usize, usize)],
    p: u64,
) -> usize {
    let max_x = monos.iter().map(|&(i, _)| i).max().unwrap_or(0);
    let mut rows = Vec::with_capacity(pts.len());
    for &(x, y) in pts {
        let mut xp = vec![1u64; max_x + 1];
        for t in 1..=max_x {
            xp[t] = f_mul(xp[t - 1], x, p);
        }
        let mut row = Vec::with_capacity(monos.len());
        for &(i, j) in monos {
            let v = if j == 1 { f_mul(xp[i], y, p) } else { xp[i] };
            row.push(v);
        }
        rows.push(row);
    }
    let rank = matrix_rank_mod_p(&rows, monos.len(), p);
    monos.len() - rank
}

// ---------------------------------------------------------------------------
// Exact 2D Gauss reduction and 3D LLL reduction
// ---------------------------------------------------------------------------
fn round_div_i128(num: i128, den: i128) -> i128 {
    assert!(den > 0);
    if num >= 0 {
        (num + den / 2) / den
    } else {
        -((-num + den / 2) / den)
    }
}

fn gauss_2d_shortest_norm(x: u64, k: u64, p: u64) -> f64 {
    let x_mod = x % p;
    let k_mod = k % p;
    if x_mod == 0 && k_mod == 0 {
        return 1.0;
    }
    // Lattice {(u, v) : u*x + v*k == 0 (mod p)}
    let (mut b0, mut b1): ([i128; 2], [i128; 2]) = if x_mod != 0 {
        let c = f_mul(f_neg(k_mod, p), f_inv(x_mod, p), p) as i128;
        ([p as i128, 0], [c, 1])
    } else {
        // k_mod != 0, u arbitrary -> (1, 0) has norm 1
        return 1.0;
    };

    let dot = |u: [i128; 2], v: [i128; 2]| u[0] * v[0] + u[1] * v[1];
    loop {
        if dot(b1, b1) < dot(b0, b0) {
            std::mem::swap(&mut b0, &mut b1);
        }
        let n0 = dot(b0, b0);
        if n0 == 0 {
            break;
        }
        let mu = round_div_i128(dot(b0, b1), n0);
        if mu == 0 {
            break;
        }
        let cand = [b1[0] - mu * b0[0], b1[1] - mu * b0[1]];
        if dot(cand, cand) >= dot(b1, b1) {
            break;
        }
        b1 = cand;
    }
    let best = dot(b0, b0).min(dot(b1, b1));
    (best as f64).sqrt()
}

fn lll_3d_shortest_norm(x: u64, y: u64, k: u64, p: u64) -> f64 {
    let x_mod = x % p;
    let y_mod = y % p;
    let k_mod = k % p;
    let mut b: [[i128; 3]; 3] = if x_mod != 0 {
        let inv_x = f_inv(x_mod, p);
        let c1 = f_mul(f_neg(y_mod, p), inv_x, p) as i128;
        let c2 = f_mul(f_neg(k_mod, p), inv_x, p) as i128;
        [[p as i128, 0, 0], [c1, 1, 0], [c2, 0, 1]]
    } else {
        // (1, 0, 0) is already a nonzero vector in the lattice of norm 1
        return 1.0;
    };

    let delta = 0.99_f64;
    let dot3_f = |u: [f64; 3], v: [f64; 3]| u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
    let to_f = |u: [i128; 3]| [u[0] as f64, u[1] as f64, u[2] as f64];

    let gram_schmidt = |basis: &[[i128; 3]; 3]| -> ([[f64; 3]; 3], [[f64; 3]; 3], [f64; 3]) {
        let mut ortho = [[0.0_f64; 3]; 3];
        let mut mu = [[0.0_f64; 3]; 3];
        let mut norms = [0.0_f64; 3];
        for i in 0..3 {
            let bi = to_f(basis[i]);
            let mut v = bi;
            for j in 0..i {
                if norms[j] > 0.0 {
                    mu[i][j] = dot3_f(bi, ortho[j]) / norms[j];
                    for t in 0..3 {
                        v[t] -= mu[i][j] * ortho[j][t];
                    }
                }
            }
            ortho[i] = v;
            norms[i] = dot3_f(v, v);
        }
        (ortho, mu, norms)
    };

    let mut idx = 1usize;
    let mut iters = 0usize;
    while idx < 3 && iters < 10_000 {
        iters += 1;
        let (_ortho, mut mu, _norms) = gram_schmidt(&b);
        for j in (0..idx).rev() {
            if mu[idx][j].abs() > 0.5 {
                let q = mu[idx][j].round() as i128;
                let bj = b[j];
                for (dst, src) in b[idx].iter_mut().zip(bj.iter()) {
                    *dst -= q * src;
                }
                let (_o2, m2, _n2) = gram_schmidt(&b);
                mu = m2;
            }
        }
        let (_o3, m3, n3) = gram_schmidt(&b);
        if n3[idx] >= (delta - m3[idx][idx - 1] * m3[idx][idx - 1]) * n3[idx - 1] {
            idx += 1;
        } else {
            b.swap(idx, idx - 1);
            if idx > 1 {
                idx -= 1;
            }
        }
    }

    // Small-box enumeration around reduced basis for exact shortest nonzero vector
    let mut best_sq: Option<i128> = None;
    for c0 in -2i128..=2 {
        for c1 in -2i128..=2 {
            for c2 in -2i128..=2 {
                if c0 == 0 && c1 == 0 && c2 == 0 {
                    continue;
                }
                let v0 = c0 * b[0][0] + c1 * b[1][0] + c2 * b[2][0];
                let v1 = c0 * b[0][1] + c1 * b[1][1] + c2 * b[2][1];
                let v2 = c0 * b[0][2] + c1 * b[1][2] + c2 * b[2][2];
                let sq = v0 * v0 + v1 * v1 + v2 * v2;
                if best_sq.is_none_or(|cur| sq < cur) {
                    best_sq = Some(sq);
                }
            }
        }
    }
    (best_sq.unwrap() as f64).sqrt()
}

// ---------------------------------------------------------------------------
// Summary statistics
// ---------------------------------------------------------------------------
fn mean_std(xs: &[f64]) -> (f64, f64) {
    if xs.is_empty() {
        return (0.0, 0.0);
    }
    let m = xs.iter().sum::<f64>() / xs.len() as f64;
    if xs.len() < 2 {
        return (m, 0.0);
    }
    let var = xs.iter().map(|&v| (v - m) * (v - m)).sum::<f64>() / (xs.len() as f64 - 1.0);
    (m, var.sqrt())
}

fn z_score_against_null(sample_mean: f64, null_mean: f64, null_std: f64, n_sample: usize) -> f64 {
    if null_std == 0.0 {
        return if (sample_mean - null_mean).abs() < 1e-12 { 0.0 } else { f64::INFINITY * (sample_mean - null_mean).signum() };
    }
    (sample_mean - null_mean) / (null_std / (n_sample as f64).sqrt())
}

// ---------------------------------------------------------------------------
// Main runner -> emits JSON results
// ---------------------------------------------------------------------------
fn run_all(out_path: &Path) {
    let mut rng_interp_null = SplitMix64::new(0x4c4f_5744_4547_3031);
    let mut rng_trace_curve = SplitMix64::new(0x4c4f_5744_4547_3032);
    let mut rng_trace_null = SplitMix64::new(0x4c4f_5744_4547_3033);
    let mut rng_lat_sample = SplitMix64::new(0x4c4f_5744_4547_3034);
    let mut rng_lat_null = SplitMix64::new(0x4c4f_5744_4547_3035);

    let trace_trials = 30usize;
    let lat_samples = 100usize;
    let deg_ranks = [1usize, 2, 4, 8];

    let mut f1_triggered = false;
    let mut f2_primes: HashSet<u64> = HashSet::new();

    let mut json = String::new();
    writeln!(json, "{{").unwrap();
    writeln!(json, "  \"experiment_id\": \"LOWDEG-QUERY-LOWER-BOUND-20261222\",").unwrap();
    writeln!(json, "  \"trace_trials\": {trace_trials},").unwrap();
    writeln!(json, "  \"lattice_samples\": {lat_samples},").unwrap();
    writeln!(json, "  \"curves\": [").unwrap();

    for (ci, curve) in CURVES.iter().enumerate() {
        let p = curve.p;
        let r = curve.r;
        let n = (r - 1) as usize;
        let m = n / 2;
        let (gen, pts) = generate_points(curve);
        let (gx, gy) = match gen {
            Point::Affine(x, y) => (x, y),
            Point::Inf => unreachable!(),
        };

        // --- 1. Bivariate interpolation degrees ---
        let vals_k: Vec<u64> = (1..r).map(|k| k % p).collect();
        let vals_mod2: Vec<u64> = (1..r).map(|k| k % 2).collect();
        let vals_mod3: Vec<u64> = (1..r).map(|k| k % 3).collect();
        let vals_half: Vec<u64> = (1..r).map(|k| if k * 2 < r { 1 } else { 0 }).collect();

        let mut perm_vals: Vec<u64> = (1..r).map(|k| k % p).collect();
        rng_interp_null.shuffle(&mut perm_vals);

        let biv_k = bivariate_interp(&pts, &vals_k, p);
        let biv_mod2 = bivariate_interp(&pts, &vals_mod2, p);
        let biv_mod3 = bivariate_interp(&pts, &vals_mod3, p);
        let biv_half = bivariate_interp(&pts, &vals_half, p);
        let biv_null = bivariate_interp(&pts, &perm_vals, p);

        if curve.kind == "ordinary" {
            let thresh = (r as i64) / 2;
            if biv_k.d_rr < thresh
                || biv_mod2.d_rr < thresh
                || biv_mod3.d_rr < thresh
                || biv_half.d_rr < thresh
            {
                f1_triggered = true;
            }
        }

        // --- 1b. Univariate interpolation on m = (r-1)/2 distinct x-coordinates ---
        let xs_uni: Vec<u64> = (0..m).map(|i| pts[i].0).collect();
        let u_k: Vec<u64> = (0..m).map(|i| ((i as u64) + 1) % p).collect();
        let u_mod2: Vec<u64> = (0..m).map(|i| ((i as u64) + 1) % 2).collect();
        let u_mod3: Vec<u64> = (0..m).map(|i| ((i as u64) + 1) % 3).collect();
        let u_half: Vec<u64> = (0..m).map(|i| if ((i as u64) + 1) * 4 < r { 1 } else { 0 }).collect();
        let mut u_null = u_k.clone();
        rng_interp_null.shuffle(&mut u_null);

        let deg_u_k = poly_deg(&interpolate_monomial(&xs_uni, &u_k, p));
        let deg_u_mod2 = poly_deg(&interpolate_monomial(&xs_uni, &u_mod2, p));
        let deg_u_mod3 = poly_deg(&interpolate_monomial(&xs_uni, &u_mod3, p));
        let deg_u_half = poly_deg(&interpolate_monomial(&xs_uni, &u_half, p));
        let deg_u_null = poly_deg(&interpolate_monomial(&xs_uni, &u_null, p));

        // --- 1c. Annihilator scan D = 1..16 ---
        let sup_mod2_0: Vec<usize> = (0..n).filter(|&i| (i as u64 + 1).is_multiple_of(2)).collect();
        let sup_mod2_1: Vec<usize> = (0..n).filter(|&i| (i as u64 + 1) % 2 == 1).collect();
        let sup_half_0: Vec<usize> = (0..n).filter(|&i| (i as u64 + 1) * 2 >= r).collect();
        let sup_half_1: Vec<usize> = (0..n).filter(|&i| (i as u64 + 1) * 2 < r).collect();

        let mut max_annih_dim = 0usize;
        for d in 1..=16usize {
            for sup in [&sup_mod2_0, &sup_mod2_1, &sup_half_0, &sup_half_1] {
                let (_nc, adim) = annihilator_dim(&pts, sup, d, p);
                if adim > max_annih_dim {
                    max_annih_dim = adim;
                }
            }
        }

        // --- 2. Monomial rank traces ---
        writeln!(json, "    {{").unwrap();
        writeln!(json, "      \"label\": \"{}\",", curve.label).unwrap();
        writeln!(json, "      \"p\": {p}, \"a\": {}, \"b\": {}, \"r\": {r}, \"kind\": \"{}\",", curve.a, curve.b, curve.kind).unwrap();
        writeln!(json, "      \"generator\": [{gx}, {gy}],").unwrap();
        writeln!(json, "      \"bivariate_interp\": {{").unwrap();
        for (name, res, comma) in [
            ("k", &biv_k, ","),
            ("k_mod_2", &biv_mod2, ","),
            ("k_mod_3", &biv_mod3, ","),
            ("half", &biv_half, ","),
            ("null_perm", &biv_null, ""),
        ] {
            writeln!(
                json,
                "        \"{name}\": {{\"deg_a\": {}, \"deg_b\": {}, \"d_rr\": {}, \"d_affine\": {}, \"nnz\": {}}}{comma}",
                res.deg_a, res.deg_b, res.d_rr, res.d_affine, res.nnz
            )
            .unwrap();
        }
        writeln!(json, "      }},").unwrap();
        writeln!(
            json,
            "      \"univariate_interp\": {{\"m\": {m}, \"k\": {deg_u_k}, \"k_mod_2\": {deg_u_mod2}, \"k_mod_3\": {deg_u_mod3}, \"half\": {deg_u_half}, \"null_perm\": {deg_u_null}}},",
        )
        .unwrap();
        writeln!(json, "      \"annihilator_d1_16_max_dim\": {max_annih_dim},").unwrap();

        writeln!(json, "      \"monomial_traces\": [").unwrap();
        for (di, &d) in deg_ranks.iter().enumerate() {
            let monos = joint_monomials(d);
            let curve_monos = curve_only_monomials(d);
            let t_rows = n.min((2 * monos.len()).max(64));

            let mut curve_defs = Vec::with_capacity(trace_trials);
            let mut null_defs = Vec::with_capacity(trace_trials);
            let mut curve_only_defs = Vec::with_capacity(trace_trials);
            let mut planted_def = 0usize;

            for trial in 0..trace_trials {
                let mut order: Vec<usize> = (0..n).collect();
                rng_trace_curve.shuffle(&mut order);
                order.truncate(t_rows);

                let c_samples: Vec<(u64, u64, u64)> = order
                    .iter()
                    .map(|&idx| (pts[idx].0, pts[idx].1, (idx as u64 + 1) % p))
                    .collect();
                curve_defs.push(eval_joint_rank_deficiency(&c_samples, &monos, p) as f64);

                let c_pts: Vec<(u64, u64)> = order.iter().map(|&idx| pts[idx]).collect();
                curve_only_defs.push(eval_curve_only_rank_deficiency(&c_pts, &curve_monos, p) as f64);

                let mut perm_k: Vec<u64> = (1..r).map(|k| k % p).collect();
                rng_trace_null.shuffle(&mut perm_k);
                let n_samples: Vec<(u64, u64, u64)> = order
                    .iter()
                    .map(|&idx| (pts[idx].0, pts[idx].1, perm_k[idx]))
                    .collect();
                null_defs.push(eval_joint_rank_deficiency(&n_samples, &monos, p) as f64);

                if trial == 0 {
                    let p_samples: Vec<(u64, u64, u64)> = order
                        .iter()
                        .map(|&idx| {
                            let x = pts[idx].0;
                            let y = pts[idx].1;
                            let k_planted = if d == 1 {
                                x
                            } else {
                                f_add(f_add(f_mul(x, x, p), f_mul(3, x, p), p), 1, p)
                            };
                            (x, y, k_planted)
                        })
                        .collect();
                    planted_def = eval_joint_rank_deficiency(&p_samples, &monos, p);
                }
            }

            let (cm, _cs) = mean_std(&curve_defs);
            let (nm, ns) = mean_std(&null_defs);
            let (com, _cos) = mean_std(&curve_only_defs);
            let z = z_score_against_null(cm, nm, ns, trace_trials);

            if curve.kind == "ordinary" && d <= 4 && z.abs() >= 4.0 {
                f2_primes.insert(p);
            }

            let comma = if di + 1 < deg_ranks.len() { "," } else { "" };
            writeln!(
                json,
                "        {{\"d\": {d}, \"ncols\": {}, \"rows\": {t_rows}, \"curve_def_mean\": {cm:.6}, \"null_def_mean\": {nm:.6}, \"null_def_std\": {ns:.6}, \"z\": {z:.6}, \"curve_only_ncols\": {}, \"curve_only_def_mean\": {com:.6}, \"planted_def\": {planted_def}}}{comma}",
                monos.len(),
                curve_monos.len(),
            )
            .unwrap();
        }
        writeln!(json, "      ],").unwrap();

        // --- 3. Lattice short-vector leakage (2D Gauss & 3D LLL) ---
        let mut order: Vec<usize> = (0..n).collect();
        rng_lat_sample.shuffle(&mut order);
        let sample_idx = &order[..lat_samples.min(n)];

        let mut perm_all: Vec<u64> = (1..r).collect();
        rng_lat_null.shuffle(&mut perm_all);

        let sqrt_p = (p as f64).sqrt();
        let cbrt_p = (p as f64).cbrt();

        let mut d2_curve = Vec::with_capacity(sample_idx.len());
        let mut d2_null = Vec::with_capacity(sample_idx.len());
        let mut d2_planted = Vec::with_capacity(sample_idx.len());
        let mut d3_curve = Vec::with_capacity(sample_idx.len());
        let mut d3_null = Vec::with_capacity(sample_idx.len());
        let mut d3_planted = Vec::with_capacity(sample_idx.len());

        for &idx in sample_idx {
            let (x, y) = pts[idx];
            let k = idx as u64 + 1;
            let kn = perm_all[idx];

            d2_curve.push(gauss_2d_shortest_norm(x, k, p) / sqrt_p);
            d2_null.push(gauss_2d_shortest_norm(x, kn, p) / sqrt_p);
            d2_planted.push(gauss_2d_shortest_norm(x, x, p) / sqrt_p);

            d3_curve.push(lll_3d_shortest_norm(x, y, k, p) / cbrt_p);
            d3_null.push(lll_3d_shortest_norm(x, y, kn, p) / cbrt_p);
            d3_planted.push(lll_3d_shortest_norm(x, y, x, p) / cbrt_p);
        }

        let (m2c, s2c) = mean_std(&d2_curve);
        let (m2n, s2n) = mean_std(&d2_null);
        let (m2p, _s2p) = mean_std(&d2_planted);
        let z2 = z_score_against_null(m2c, m2n, s2n, sample_idx.len());
        let z2p = z_score_against_null(m2p, m2n, s2n, sample_idx.len());

        let (m3c, s3c) = mean_std(&d3_curve);
        let (m3n, s3n) = mean_std(&d3_null);
        let (m3p, _s3p) = mean_std(&d3_planted);
        let z3 = z_score_against_null(m3c, m3n, s3n, sample_idx.len());
        let z3p = z_score_against_null(m3p, m3n, s3n, sample_idx.len());

        writeln!(json, "      \"lattice\": {{").unwrap();
        writeln!(
            json,
            "        \"d2_gauss\": {{\"curve_mean\": {m2c:.6}, \"curve_std\": {s2c:.6}, \"null_mean\": {m2n:.6}, \"null_std\": {s2n:.6}, \"z_curve\": {z2:.6}, \"planted_mean\": {m2p:.6}, \"z_planted\": {z2p:.6}}},"
        )
        .unwrap();
        writeln!(
            json,
            "        \"d3_lll\": {{\"curve_mean\": {m3c:.6}, \"curve_std\": {s3c:.6}, \"null_mean\": {m3n:.6}, \"null_std\": {s3n:.6}, \"z_curve\": {z3:.6}, \"planted_mean\": {m3p:.6}, \"z_planted\": {z3p:.6}}}"
        )
        .unwrap();
        writeln!(json, "      }}").unwrap();

        let comma = if ci + 1 < CURVES.len() { "," } else { "" };
        writeln!(json, "    }}{comma}").unwrap();
    }

    let f2_triggered = f2_primes.len() >= 2;
    let falsified = f1_triggered || f2_triggered;
    writeln!(json, "  ],").unwrap();
    writeln!(
        json,
        "  \"falsifier\": {{\"f1_low_d_interp\": {f1_triggered}, \"f2_low_d_trace_primes\": {}, \"f2_triggered\": {f2_triggered}, \"falsified\": {falsified}}}",
        f2_primes.len()
    )
    .unwrap();
    writeln!(json, "}}").unwrap();

    fs::write(out_path, json).expect("failed to write results json");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_path = if let Some(pos) = args.iter().position(|a| a == "--out") {
        Path::new(&args[pos + 1]).to_path_buf()
    } else {
        Path::new("results.json").to_path_buf()
    };
    run_all(&out_path);
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_curves_prime_order_and_generator() {
        for c in &CURVES {
            let (_g, pts) = generate_points(c);
            assert_eq!(pts.len(), (c.r - 1) as usize);
        }
    }

    #[test]
    fn test_field_inverse_and_interp() {
        let p = 101u64;
        for a in 1..p {
            assert_eq!(f_mul(a, f_inv(a, p), p), 1);
        }
        let xs = [2u64, 5, 11, 29, 77];
        let ys: Vec<u64> = xs.iter().map(|&x| (3 * x * x + 7 * x + 13) % p).collect();
        let poly = interpolate_monomial(&xs, &ys, p);
        assert_eq!(poly_deg(&poly), 2);
        for (&x, &y) in xs.iter().zip(ys.iter()) {
            assert_eq!(eval_poly(&poly, x, p), y);
        }
    }

    #[test]
    fn test_matrix_rank() {
        let p = 101u64;
        let id = vec![vec![1, 0, 0], vec![0, 1, 0], vec![0, 0, 1]];
        assert_eq!(matrix_rank_mod_p(&id, 3, p), 3);
        let dep = vec![vec![1, 2, 3], vec![2, 4, 6], vec![0, 1, 1]];
        assert_eq!(matrix_rank_mod_p(&dep, 3, p), 2);
    }

    #[test]
    fn test_gauss_and_lll_planted_short_vector() {
        let p = 1009u64;
        let n2 = gauss_2d_shortest_norm(123, 123, p);
        assert!((n2 - 2.0_f64.sqrt()).abs() < 1e-9, "got {n2}");
        let n3 = lll_3d_shortest_norm(123, 456, 123, p);
        assert!((n3 - 2.0_f64.sqrt()).abs() < 1e-9, "got {n3}");
    }

    #[test]
    fn test_anomalous_even_part_vanishes() {
        let c = &CURVES[4]; // anom-257
        assert_eq!(c.p, c.r);
        let (_g, pts) = generate_points(c);
        let vals_k: Vec<u64> = (1..c.r).map(|k| k % c.p).collect();
        let res = bivariate_interp(&pts, &vals_k, c.p);
        assert_eq!(res.deg_a, -1, "even part A(x) must vanish identically for r = p");
        assert!(res.d_rr > (c.r as i64) / 2);
    }
}
