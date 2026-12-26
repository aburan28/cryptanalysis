#![forbid(unsafe_code)]

use std::collections::BTreeSet;
use std::env;
use std::fs;
use std::process;

const ROOT_SEED: u64 = 2026122003;
const PRIMES: [u64; 2] = [2689, 6529];
const DEPTHS: [usize; 3] = [3, 4, 5];
const DEGREES: [usize; 4] = [2, 3, 4, 5];
const SEEDS_PER_CELL: usize = 2;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Presentation {
    Kummer,
    Coset,
    DenseT0,
    MapImage,
    Dickson,
    Random,
}

impl Presentation {
    const ALL: [Presentation; 6] = [
        Presentation::Kummer,
        Presentation::Coset,
        Presentation::DenseT0,
        Presentation::MapImage,
        Presentation::Dickson,
        Presentation::Random,
    ];

    fn as_str(self) -> &'static str {
        match self {
            Presentation::Kummer => "kummer",
            Presentation::Coset => "coset",
            Presentation::DenseT0 => "dense_t0",
            Presentation::MapImage => "map_image",
            Presentation::Dickson => "dickson",
            Presentation::Random => "random",
        }
    }

    fn from_str(s: &str) -> Option<Self> {
        match s {
            "kummer" => Some(Presentation::Kummer),
            "coset" => Some(Presentation::Coset),
            "dense_t0" => Some(Presentation::DenseT0),
            "map_image" => Some(Presentation::MapImage),
            "dickson" => Some(Presentation::Dickson),
            "random" => Some(Presentation::Random),
            _ => None,
        }
    }

    fn is_tower(self) -> bool {
        matches!(
            self,
            Presentation::Kummer
                | Presentation::Coset
                | Presentation::MapImage
                | Presentation::Dickson
        )
    }

    fn eff_s3_degree(self) -> usize {
        if self.is_tower() {
            2
        } else {
            4
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct Fp {
    p: u64,
}

impl Fp {
    fn new(p: u64) -> Self {
        assert!(is_prime(p) && p > 3, "p must be a prime > 3, got {p}");
        Self { p }
    }

    #[inline]
    fn add(self, a: u64, b: u64) -> u64 {
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    fn sub(self, a: u64, b: u64) -> u64 {
        if a >= b {
            a - b
        } else {
            a + self.p - b
        }
    }

    #[inline]
    fn neg(self, a: u64) -> u64 {
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    fn mul(self, a: u64, b: u64) -> u64 {
        ((u128::from(a) * u128::from(b)) % u128::from(self.p)) as u64
    }

    fn pow(self, mut a: u64, mut e: u64) -> u64 {
        let mut r = 1u64;
        a %= self.p;
        while e > 0 {
            if e & 1 == 1 {
                r = self.mul(r, a);
            }
            a = self.mul(a, a);
            e >>= 1;
        }
        r
    }

    fn inv(self, a: u64) -> u64 {
        assert!(!a.is_multiple_of(self.p), "division by zero mod {}", self.p);
        self.pow(a, self.p - 2)
    }

    fn is_square(self, a: u64) -> bool {
        let a = a % self.p;
        if a == 0 {
            return true;
        }
        self.pow(a, (self.p - 1) / 2) == 1
    }

    fn primitive_root(self) -> u64 {
        let phi = self.p - 1;
        let mut factors = Vec::new();
        let mut rem = phi;
        let mut d = 2u64;
        while d * d <= rem {
            if rem.is_multiple_of(d) {
                factors.push(d);
                while rem.is_multiple_of(d) {
                    rem /= d;
                }
            }
            d += 1;
        }
        if rem > 1 {
            factors.push(rem);
        }
        'outer: for g in 2..self.p {
            for &q in &factors {
                if self.pow(g, phi / q) == 1 {
                    continue 'outer;
                }
            }
            return g;
        }
        unreachable!("prime field always has a primitive root")
    }
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = 5u64;
    while d * d <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = x;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

#[derive(Clone, Copy, Debug)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
}

fn curve_order(fp: Fp, a: u64, b: u64) -> u64 {
    let mut count = 1u64; // point at infinity
    for x in 0..fp.p {
        let x2 = fp.mul(x, x);
        let x3 = fp.mul(x2, x);
        let rhs = fp.add(fp.add(x3, fp.mul(a, x)), b);
        if rhs == 0 {
            count += 1;
        } else if fp.is_square(rhs) {
            count += 2;
        }
    }
    count
}

fn select_curve(p: u64) -> Curve {
    let fp = Fp::new(p);
    let a = 3u64;
    for b in 1..p {
        let a3 = fp.mul(fp.mul(a, a), a);
        let b2 = fp.mul(b, b);
        let disc = fp.add(fp.mul(4, a3), fp.mul(27, b2));
        if disc == 0 {
            continue;
        }
        // a = 3 != 0 and b >= 1 != 0 => j != 0 and j != 1728 automatically when p > 3
        let n = curve_order(fp, a, b);
        if n != p && is_prime(n) {
            return Curve { p, a, b, order: n };
        }
    }
    panic!("no ordinary prime-order curve y^2 = x^3 + 3x + b found over F_{p}");
}

fn select_target_x(curve: Curve, t: usize, seed_idx: usize) -> u64 {
    let fp = Fp::new(curve.p);
    let mut state = splitmix64(
        ROOT_SEED
            ^ curve.p.wrapping_mul(0x517C_C1B7_2722_0A95)
            ^ ((t as u64) << 16)
            ^ (seed_idx as u64),
    );
    loop {
        state = splitmix64(state);
        let x = 1 + (state % (curve.p - 1));
        let rhs = fp.add(
            fp.add(fp.mul(fp.mul(x, x), x), fp.mul(curve.a, x)),
            curve.b,
        );
        if rhs != 0 && fp.is_square(rhs) {
            return x;
        }
    }
}

/// Raw Semaev S_3(x1, x2, xr) for y^2 = x^3 + a*x + b.
fn s3_raw(fp: Fp, a: u64, b: u64, x1: u64, x2: u64, xr: u64) -> u64 {
    let diff = fp.sub(x1, x2);
    let diff2 = fp.mul(diff, diff);
    let xr2 = fp.mul(xr, xr);
    let t1 = fp.mul(diff2, xr2);

    let sum = fp.add(x1, x2);
    let prod = fp.mul(x1, x2);
    let inner = fp.add(fp.mul(sum, fp.add(prod, a)), fp.mul(2, b));
    let t2 = fp.mul(fp.mul(2, inner), xr);

    let prod_sub_a = fp.sub(prod, a);
    let t3 = fp.mul(prod_sub_a, prod_sub_a);
    let t4 = fp.mul(fp.mul(4, b), sum);

    fp.sub(fp.add(fp.sub(t1, t2), t3), t4)
}

/// Reduced Semaev S_3_red where x_i^2 = y_{i,1} + step_const (0 for Kummer/Coset, 2 for Dickson).
#[allow(clippy::too_many_arguments)]
fn s3_reduced_tower(
    fp: Fp,
    a: u64,
    b: u64,
    xr: u64,
    y10: u64,
    y11: u64,
    y20: u64,
    y21: u64,
    step_const: u64,
) -> u64 {
    let x1_sq = fp.add(y11, step_const);
    let x2_sq = fp.add(y21, step_const);
    let xr2 = fp.mul(xr, xr);
    let two_xr = fp.mul(2, xr);
    let four_b = fp.mul(4, b);

    // x1^2 x2^2 - 2 xr (x1^2 x2 + x1 x2^2) + xr^2 (x1^2 + x2^2)
    // - (2 xr^2 + 2 a) x1 x2 - (2 a xr + 4 b) (x1 + x2) + (a^2 - 4 b xr)
    let mut acc = fp.mul(x1_sq, x2_sq);
    let cross = fp.add(fp.mul(x1_sq, y20), fp.mul(y10, x2_sq));
    acc = fp.sub(acc, fp.mul(two_xr, cross));
    acc = fp.add(acc, fp.mul(xr2, fp.add(x1_sq, x2_sq)));
    let c11 = fp.add(fp.mul(2, xr2), fp.mul(2, a));
    acc = fp.sub(acc, fp.mul(c11, fp.mul(y10, y20)));
    let clin = fp.add(fp.mul(two_xr, a), four_b);
    acc = fp.sub(acc, fp.mul(clin, fp.add(y10, y20)));
    let c0 = fp.sub(fp.mul(a, a), fp.mul(four_b, xr));
    fp.add(acc, c0)
}

/// Cleared-denominator reduced Semaev polynomial for map_image:
/// x_i = (alpha * u_{i,0} + beta) / (u_{i,0} + delta), with u_{i,0}^2 = u_{i,1}.
#[allow(clippy::too_many_arguments)]
fn s3_reduced_map_image(
    fp: Fp,
    a: u64,
    b: u64,
    xr: u64,
    alpha: u64,
    beta: u64,
    delta: u64,
    u10: u64,
    u11: u64,
    u20: u64,
    u21: u64,
) -> u64 {
    // Express N_i = alpha*u_{i,0} + beta, D_i = u_{i,0} + delta,
    // and their squares reduced via u_{i,0}^2 -> u_{i,1}:
    // N_i^2 = alpha^2 * u_{i,1} + 2*alpha*beta*u_{i,0} + beta^2
    // D_i^2 = u_{i,1} + 2*delta*u_{i,0} + delta^2
    // N_i*D_i = alpha*u_{i,1} + (alpha*delta + beta)*u_{i,0} + beta*delta
    let n1_sq = fp.add(
        fp.add(fp.mul(fp.mul(alpha, alpha), u11), fp.mul(fp.mul(2, fp.mul(alpha, beta)), u10)),
        fp.mul(beta, beta),
    );
    let n2_sq = fp.add(
        fp.add(fp.mul(fp.mul(alpha, alpha), u21), fp.mul(fp.mul(2, fp.mul(alpha, beta)), u20)),
        fp.mul(beta, beta),
    );
    let d1_sq = fp.add(
        fp.add(u11, fp.mul(fp.mul(2, delta), u10)),
        fp.mul(delta, delta),
    );
    let d2_sq = fp.add(
        fp.add(u21, fp.mul(fp.mul(2, delta), u20)),
        fp.mul(delta, delta),
    );
    let ad_plus_b = fp.add(fp.mul(alpha, delta), beta);
    let bd = fp.mul(beta, delta);
    let n1_d1 = fp.add(fp.add(fp.mul(alpha, u11), fp.mul(ad_plus_b, u10)), bd);
    let n2_d2 = fp.add(fp.add(fp.mul(alpha, u21), fp.mul(ad_plus_b, u20)), bd);

    let xr2 = fp.mul(xr, xr);
    let two_xr = fp.mul(2, xr);
    let four_b = fp.mul(4, b);
    let c11 = fp.add(fp.mul(2, xr2), fp.mul(2, a));
    let clin = fp.add(fp.mul(two_xr, a), four_b);
    let c0 = fp.sub(fp.mul(a, a), fp.mul(four_b, xr));

    let mut acc = fp.mul(n1_sq, n2_sq);
    let cross = fp.add(fp.mul(n1_sq, n2_d2), fp.mul(n1_d1, n2_sq));
    acc = fp.sub(acc, fp.mul(two_xr, cross));
    let sq_sum = fp.add(fp.mul(n1_sq, d2_sq), fp.mul(d1_sq, n2_sq));
    acc = fp.add(acc, fp.mul(xr2, sq_sum));
    acc = fp.sub(acc, fp.mul(c11, fp.mul(n1_d1, n2_d2)));
    let lin_sum = fp.add(fp.mul(n1_d1, d2_sq), fp.mul(d1_sq, n2_d2));
    acc = fp.sub(acc, fp.mul(clin, lin_sum));
    acc = fp.add(acc, fp.mul(c0, fp.mul(d1_sq, d2_sq)));
    acc
}

struct ClosureSystem {
    n_vars: usize,
    max_exps_unlimited_mask: Vec<bool>, // true if variable has NO step-square rewrite (top var or dense/random)
    points: Vec<Vec<u64>>,              // Z_cl points, each length n_vars
    s3_vals: Vec<u64>,                  // S_3_eff(q) for each q in Z_cl
    eff_degree: usize,
    identity_violations: usize,
    distinct_v_size: usize,
    s3_zero_count: usize,
}

fn build_closure_system(
    pres: Presentation,
    curve: Curve,
    xr: u64,
    t: usize,
    seed_idx: usize,
) -> ClosureSystem {
    let fp = Fp::new(curve.p);
    let g = fp.primitive_root();
    let v_size = 1usize << t;
    assert_eq!(
        (curve.p - 1) % (4 * v_size as u64),
        0,
        "4 * 2^t must divide p - 1"
    );

    // Deterministic Mobius parameters for map_image
    let alpha = 5u64 % curve.p;
    let beta = 7u64 % curve.p;
    // Choose delta so -delta is not in mu_{2^t} and alpha*delta != beta
    let omega = fp.pow(g, (curve.p - 1) / (v_size as u64));
    let mut mu_set = BTreeSet::new();
    let mut cur = 1u64;
    for _ in 0..v_size {
        mu_set.insert(cur);
        cur = fp.mul(cur, omega);
    }
    let mut delta = 2u64;
    while mu_set.contains(&fp.neg(delta)) || fp.mul(alpha, delta) == beta {
        delta += 1;
    }

    // Build 1D lifted factor base points: each element is (tower_coords, x_coord)
    let mut one_d: Vec<(Vec<u64>, u64)> = Vec::with_capacity(v_size);
    let mut step_violations = 0usize;

    match pres {
        Presentation::Kummer => {
            let mut u = 1u64;
            for _ in 0..v_size {
                let mut coords = Vec::with_capacity(t);
                let mut val = u;
                for _ in 0..t {
                    coords.push(val);
                    val = fp.mul(val, val);
                }
                // Check step equations and closing equation
                for j in 0..t.saturating_sub(1) {
                    if fp.mul(coords[j], coords[j]) != coords[j + 1] {
                        step_violations += 1;
                    }
                }
                if fp.mul(coords[t - 1], coords[t - 1]) != 1 {
                    step_violations += 1;
                }
                one_d.push((coords, u));
                u = fp.mul(u, omega);
            }
        }
        Presentation::Coset => {
            let shift = g; // primitive root => shift^{2^t} != 1
            let gamma = fp.pow(shift, v_size as u64);
            assert_ne!(gamma, 1, "coset shift must be non-trivial");
            let mut u = 1u64;
            for _ in 0..v_size {
                let x = fp.mul(shift, u);
                let mut coords = Vec::with_capacity(t);
                let mut val = x;
                for _ in 0..t {
                    coords.push(val);
                    val = fp.mul(val, val);
                }
                for j in 0..t.saturating_sub(1) {
                    if fp.mul(coords[j], coords[j]) != coords[j + 1] {
                        step_violations += 1;
                    }
                }
                if fp.mul(coords[t - 1], coords[t - 1]) != gamma {
                    step_violations += 1;
                }
                one_d.push((coords, x));
                u = fp.mul(u, omega);
            }
        }
        Presentation::Dickson => {
            // u^{2^{t+1}} = -1 => u has order 2^{t+2}; y_0 = u + u^{-1} takes 2^t distinct values
            let ord = 4 * v_size as u64;
            let zeta = fp.pow(g, (curve.p - 1) / ord);
            // Odd powers of zeta satisfy u^{2^{t+1}} = -1; take k = 1, 3, ..., 2*v_size - 1
            let mut seen_x = BTreeSet::new();
            for k in 0..v_size {
                let exp = (2 * k + 1) as u64;
                let u = fp.pow(zeta, exp);
                let y0 = fp.add(u, fp.inv(u));
                if !seen_x.insert(y0) {
                    step_violations += 1;
                }
                let mut coords = Vec::with_capacity(t);
                let mut val = y0;
                for _ in 0..t {
                    coords.push(val);
                    val = fp.sub(fp.mul(val, val), 2);
                }
                for j in 0..t.saturating_sub(1) {
                    if fp.sub(fp.mul(coords[j], coords[j]), 2) != coords[j + 1] {
                        step_violations += 1;
                    }
                }
                if fp.mul(coords[t - 1], coords[t - 1]) != 2 {
                    step_violations += 1;
                }
                one_d.push((coords, y0));
            }
        }
        Presentation::MapImage => {
            let mut u = 1u64;
            for _ in 0..v_size {
                let mut coords = Vec::with_capacity(t);
                let mut val = u;
                for _ in 0..t {
                    coords.push(val);
                    val = fp.mul(val, val);
                }
                for j in 0..t.saturating_sub(1) {
                    if fp.mul(coords[j], coords[j]) != coords[j + 1] {
                        step_violations += 1;
                    }
                }
                if fp.mul(coords[t - 1], coords[t - 1]) != 1 {
                    step_violations += 1;
                }
                let x = fp.mul(fp.add(fp.mul(alpha, u), beta), fp.inv(fp.add(u, delta)));
                one_d.push((coords, x));
                u = fp.mul(u, omega);
            }
        }
        Presentation::DenseT0 => {
            let mut u = 1u64;
            for _ in 0..v_size {
                one_d.push((vec![u], u));
                u = fp.mul(u, omega);
            }
        }
        Presentation::Random => {
            let mut state = splitmix64(
                ROOT_SEED
                    ^ 0xA5A5_5A5A_1234_5678
                    ^ curve.p.wrapping_mul(0x9E37_79B9)
                    ^ ((t as u64) << 8)
                    ^ (seed_idx as u64),
            );
            let mut chosen = BTreeSet::new();
            while chosen.len() < v_size {
                state = splitmix64(state);
                let x = state % curve.p;
                if chosen.insert(x) {
                    one_d.push((vec![x], x));
                }
            }
        }
    }

    let distinct_x: BTreeSet<u64> = one_d.iter().map(|(_, x)| *x).collect();
    let distinct_v_size = distinct_x.len();
    if distinct_v_size != v_size {
        step_violations += 1;
    }

    let half_vars = one_d[0].0.len();
    let n_vars = 2 * half_vars;
    let mut max_exps_unlimited_mask = vec![false; n_vars];
    if pres.is_tower() {
        // Only the top tower variables y_{1,t-1} and y_{2,t-1} have no step rewrite
        max_exps_unlimited_mask[half_vars - 1] = true;
        max_exps_unlimited_mask[n_vars - 1] = true;
    } else {
        // DenseT0 and Random have no step rewrites at all
        max_exps_unlimited_mask.fill(true);
    }

    let mut points = Vec::with_capacity(v_size * v_size);
    let mut s3_vals = Vec::with_capacity(v_size * v_size);
    let mut identity_violations = step_violations;
    let mut s3_zero_count = 0usize;

    for (c1, x1) in &one_d {
        for (c2, x2) in &one_d {
            let mut pt = Vec::with_capacity(n_vars);
            pt.extend_from_slice(c1);
            pt.extend_from_slice(c2);

            let raw = s3_raw(fp, curve.a, curve.b, *x1, *x2, xr);
            let eff = match pres {
                Presentation::Kummer | Presentation::Coset => {
                    s3_reduced_tower(fp, curve.a, curve.b, xr, c1[0], c1[1], c2[0], c2[1], 0)
                }
                Presentation::Dickson => {
                    s3_reduced_tower(fp, curve.a, curve.b, xr, c1[0], c1[1], c2[0], c2[1], 2)
                }
                Presentation::MapImage => {
                    let val = s3_reduced_map_image(
                        fp, curve.a, curve.b, xr, alpha, beta, delta, c1[0], c1[1], c2[0], c2[1],
                    );
                    let d1 = fp.add(c1[0], delta);
                    let d2 = fp.add(c2[0], delta);
                    let expected = fp.mul(fp.mul(fp.mul(d1, d1), fp.mul(d2, d2)), raw);
                    if val != expected {
                        identity_violations += 1;
                    }
                    val
                }
                Presentation::DenseT0 | Presentation::Random => raw,
            };

            if pres != Presentation::MapImage && eff != raw {
                identity_violations += 1;
            }
            if eff == 0 {
                s3_zero_count += 1;
            }
            points.push(pt);
            s3_vals.push(eff);
        }
    }

    ClosureSystem {
        n_vars,
        max_exps_unlimited_mask,
        points,
        s3_vals,
        eff_degree: pres.eff_s3_degree(),
        identity_violations,
        distinct_v_size,
        s3_zero_count,
    }
}

/// Enumerate all normal-form exponent vectors of total degree <= max_deg.
fn enumerate_monomials(unlimited_mask: &[bool], max_deg: usize) -> Vec<Vec<usize>> {
    let n = unlimited_mask.len();
    let mut out = Vec::new();
    let mut cur = vec![0usize; n];
    fn rec(
        idx: usize,
        rem_deg: usize,
        unlimited_mask: &[bool],
        cur: &mut [usize],
        out: &mut Vec<Vec<usize>>,
    ) {
        if idx == unlimited_mask.len() {
            out.push(cur.to_vec());
            return;
        }
        let limit = if unlimited_mask[idx] {
            rem_deg
        } else {
            rem_deg.min(1)
        };
        for e in 0..=limit {
            cur[idx] = e;
            rec(idx + 1, rem_deg - e, unlimited_mask, cur, out);
        }
        cur[idx] = 0;
    }
    rec(0, max_deg, unlimited_mask, &mut cur, &mut out);
    out
}

/// Exact RREF over F_p; returns (rank, nonzero reduced basis rows).
fn rref_basis(fp: Fp, mut mat: Vec<Vec<u64>>, ncols: usize) -> (usize, Vec<Vec<u64>>) {
    let nrows = mat.len();
    let mut pivot_row = 0usize;
    for col in 0..ncols {
        if pivot_row >= nrows {
            break;
        }
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r) = found else {
            continue;
        };
        mat.swap(pivot_row, r);
        let inv = fp.inv(mat[pivot_row][col]);
        for v in &mut mat[pivot_row][col..ncols] {
            *v = fp.mul(*v, inv);
        }
        let piv_slice = mat[pivot_row].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == pivot_row {
                continue;
            }
            let factor = row[col];
            if factor != 0 {
                for c in col..ncols {
                    let prod = fp.mul(factor, piv_slice[c]);
                    row[c] = fp.sub(row[c], prod);
                }
            }
        }
        pivot_row += 1;
    }
    mat.truncate(pivot_row);
    (pivot_row, mat)
}

#[derive(Clone, Debug)]
struct CellMetrics {
    presentation: String,
    p: u64,
    t: usize,
    d: usize,
    seed_idx: usize,
    n_vars: usize,
    num_rows: usize,
    num_cols: usize,
    rank: usize,
    kernel_dim: usize,
    expanded_rank: usize,
    rank_gain: usize,
    is_closed: bool,
    identity_violations: usize,
    s3_zero_count: usize,
}

fn evaluate_degree(
    label: &str,
    fp: Fp,
    sys: &ClosureSystem,
    t: usize,
    d: usize,
    seed_idx: usize,
) -> CellMetrics {
    let num_cols = sys.points.len();
    if d < sys.eff_degree {
        return CellMetrics {
            presentation: label.to_string(),
            p: fp.p,
            t,
            d,
            seed_idx,
            n_vars: sys.n_vars,
            num_rows: 0,
            num_cols,
            rank: 0,
            kernel_dim: 0,
            expanded_rank: 0,
            rank_gain: 0,
            is_closed: false,
            identity_violations: sys.identity_violations,
            s3_zero_count: sys.s3_zero_count,
        };
    }

    let deg_limit = d - sys.eff_degree;
    let monos = enumerate_monomials(&sys.max_exps_unlimited_mask, deg_limit);
    let num_rows = monos.len();

    let mut mat = Vec::with_capacity(num_rows);
    for exps in &monos {
        let mut row = Vec::with_capacity(num_cols);
        for (q_idx, pt) in sys.points.iter().enumerate() {
            let mut val = sys.s3_vals[q_idx];
            if val != 0 {
                for (var_idx, &e) in exps.iter().enumerate() {
                    if e == 1 {
                        val = fp.mul(val, pt[var_idx]);
                    } else if e > 1 {
                        val = fp.mul(val, fp.pow(pt[var_idx], e as u64));
                    }
                }
            }
            row.push(val);
        }
        mat.push(row);
    }

    let (rank, basis) = rref_basis(fp, mat, num_cols);
    let kernel_dim = num_rows - rank;

    let mut expanded = Vec::with_capacity(rank * (1 + sys.n_vars));
    expanded.extend(basis.iter().cloned());
    for var_idx in 0..sys.n_vars {
        for brow in &basis {
            let mut prod_row = Vec::with_capacity(num_cols);
            for (q_idx, &v) in brow.iter().enumerate() {
                prod_row.push(fp.mul(v, sys.points[q_idx][var_idx]));
            }
            expanded.push(prod_row);
        }
    }
    let (expanded_rank, _) = rref_basis(fp, expanded, num_cols);
    let rank_gain = expanded_rank - rank;
    let is_closed = rank > 0 && rank_gain == 0;

    CellMetrics {
        presentation: label.to_string(),
        p: fp.p,
        t,
        d,
        seed_idx,
        n_vars: sys.n_vars,
        num_rows,
        num_cols,
        rank,
        kernel_dim,
        expanded_rank,
        rank_gain,
        is_closed,
        identity_violations: sys.identity_violations,
        s3_zero_count: sys.s3_zero_count,
    }
}

/// Positive control A: dense_t0 at t = 0 (|V| = 1, |Z_cl| = 1).
fn positive_control_dense_t0(curve: Curve, xr: u64) -> Vec<CellMetrics> {
    let fp = Fp::new(curve.p);
    let v = 1u64;
    let s3v = s3_raw(fp, curve.a, curve.b, v, v, xr);
    assert_ne!(s3v, 0, "positive control target must not vanish on (1, 1)");
    let sys = ClosureSystem {
        n_vars: 2,
        max_exps_unlimited_mask: vec![true, true],
        points: vec![vec![v, v]],
        s3_vals: vec![s3v],
        eff_degree: 4,
        identity_violations: 0,
        distinct_v_size: 1,
        s3_zero_count: 0,
    };
    DEGREES
        .iter()
        .map(|&d| evaluate_degree("pos_ctrl_dense_t0", fp, &sys, 0, d, 0))
        .collect()
}

/// Positive control B: kummer at t = 1 (|V| = 2, |Z_cl| = 4) with non-vanishing degree-2 generator.
fn positive_control_kummer_t1(curve: Curve) -> Vec<CellMetrics> {
    let fp = Fp::new(curve.p);
    let vals = [1u64, fp.neg(1)];
    let mut points = Vec::new();
    let mut s3_vals = Vec::new();
    for &x1 in &vals {
        for &x2 in &vals {
            points.push(vec![x1, x2]);
            // Generic degree-2 polynomial 7 + 3 x1 + 5 x2 + 11 x1 x2, nonzero on all 4 points
            let g = fp.add(
                fp.add(7, fp.mul(3, x1)),
                fp.add(fp.mul(5, x2), fp.mul(11, fp.mul(x1, x2))),
            );
            assert_ne!(g, 0);
            s3_vals.push(g);
        }
    }
    let sys = ClosureSystem {
        n_vars: 2,
        max_exps_unlimited_mask: vec![true, true],
        points,
        s3_vals,
        eff_degree: 2,
        identity_violations: 0,
        distinct_v_size: 2,
        s3_zero_count: 0,
    };
    DEGREES
        .iter()
        .map(|&d| evaluate_degree("pos_ctrl_kummer_t1", fp, &sys, 1, d, 0))
        .collect()
}

/// Null-polynomial control: random degree-2 polynomial on Kummer closure points.
fn null_control_kummer(curve: Curve, t: usize, seed_idx: usize) -> Vec<CellMetrics> {
    let fp = Fp::new(curve.p);
    let mut sys = build_closure_system(Presentation::Kummer, curve, 1, t, seed_idx);
    let mut state = splitmix64(ROOT_SEED ^ 0xDEAD_BEEF ^ curve.p ^ ((t as u64) << 8) ^ seed_idx as u64);
    let mut coeff = || {
        state = splitmix64(state);
        1 + (state % (curve.p - 1))
    };
    let c0 = coeff();
    let c1 = coeff();
    let c2 = coeff();
    let c3 = coeff();
    let c4 = coeff();
    let c5 = coeff();
    let c6 = coeff();
    let c7 = coeff();
    let c8 = coeff();
    let half = sys.n_vars / 2;
    let mut zeros = 0usize;
    for (idx, pt) in sys.points.iter().enumerate() {
        let (y10, y11, y20, y21) = (pt[0], pt[1], pt[half], pt[half + 1]);
        let mut acc = c0;
        acc = fp.add(acc, fp.mul(c1, y10));
        acc = fp.add(acc, fp.mul(c2, y11));
        acc = fp.add(acc, fp.mul(c3, y20));
        acc = fp.add(acc, fp.mul(c4, y21));
        acc = fp.add(acc, fp.mul(c5, fp.mul(y10, y20)));
        acc = fp.add(acc, fp.mul(c6, fp.mul(y11, y20)));
        acc = fp.add(acc, fp.mul(c7, fp.mul(y10, y21)));
        acc = fp.add(acc, fp.mul(c8, fp.mul(y11, y21)));
        if acc == 0 {
            zeros += 1;
        }
        sys.s3_vals[idx] = acc;
    }
    sys.s3_zero_count = zeros;
    DEGREES
        .iter()
        .map(|&d| evaluate_degree("null_ctrl_kummer", fp, &sys, t, d, seed_idx))
        .collect()
}

fn cell_to_json(c: &CellMetrics) -> String {
    format!(
        "{{\"presentation\":\"{}\",\"p\":{},\"t\":{},\"D\":{},\"seed_idx\":{},\"n_vars\":{},\"num_rows\":{},\"num_cols\":{},\"rank\":{},\"kernel_dim\":{},\"expanded_rank\":{},\"rank_gain\":{},\"is_closed\":{},\"identity_violations\":{},\"s3_zero_count\":{}}}",
        c.presentation,
        c.p,
        c.t,
        c.d,
        c.seed_idx,
        c.n_vars,
        c.num_rows,
        c.num_cols,
        c.rank,
        c.kernel_dim,
        c.expanded_rank,
        c.rank_gain,
        c.is_closed,
        c.identity_violations,
        c.s3_zero_count
    )
}

fn run_otto_arm(arm: &str, seed: usize) {
    // Seeds 1..=4 map deterministically to (p, seed_idx):
    // 1 -> (2689, 0), 2 -> (2689, 1), 3 -> (6529, 0), 4 -> (6529, 1)
    let (p, seed_idx) = match seed {
        1 => (2689u64, 0usize),
        2 => (2689u64, 1usize),
        3 => (6529u64, 0usize),
        4 => (6529u64, 1usize),
        _ => (2689u64, seed % 2),
    };
    let curve = select_curve(p);
    let t = 5usize;
    let xr = select_target_x(curve, t, seed_idx);
    let fp = Fp::new(p);

    let pres = if arm == "aa_control" {
        Presentation::DenseT0
    } else {
        Presentation::from_str(arm).unwrap_or_else(|| {
            eprintln!("unknown arm: {arm}");
            process::exit(2);
        })
    };
    let effective_seed_idx = if arm == "aa_control" {
        (seed_idx + 1) % 2
    } else {
        seed_idx
    };
    let xr_eff = select_target_x(curve, t, effective_seed_idx);
    let sys = build_closure_system(pres, curve, xr_eff, t, effective_seed_idx);
    let _ = xr;
    let c3 = evaluate_degree(arm, fp, &sys, t, 3, effective_seed_idx);
    let c4 = evaluate_degree(arm, fp, &sys, t, 4, effective_seed_idx);
    let c5 = evaluate_degree(arm, fp, &sys, t, 5, effective_seed_idx);
    let closed_by_d3 = usize::from(c3.is_closed);
    let closed_by_d5 = usize::from(c3.is_closed || c4.is_closed || c5.is_closed);
    println!(
        "{{\"rank_d5\":{},\"kernel_dim_d5\":{},\"rank_gain_d5\":{},\"closed_by_d3\":{},\"closed_by_d5\":{},\"identity_violations\":{}}}",
        c5.rank, c5.kernel_dim, c5.rank_gain, closed_by_d3, closed_by_d5, sys.identity_violations
    );
}

fn run_full_sweep(out_path: Option<&str>) {
    let mut curves_json = Vec::new();
    let mut cells = Vec::new();
    let mut controls = Vec::new();
    let mut falsifier_fired = false;

    for &p in &PRIMES {
        let curve = select_curve(p);
        curves_json.push(format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"order\":{}}}",
            curve.p, curve.a, curve.b, curve.order
        ));

        // Positive controls
        let xr_ctrl = select_target_x(curve, 0, 0);
        controls.extend(positive_control_dense_t0(curve, xr_ctrl));
        controls.extend(positive_control_kummer_t1(curve));

        for &t in &DEPTHS {
            for seed_idx in 0..SEEDS_PER_CELL {
                let xr = select_target_x(curve, t, seed_idx);
                for &pres in &Presentation::ALL {
                    let sys = build_closure_system(pres, curve, xr, t, seed_idx);
                    assert_eq!(sys.distinct_v_size, 1 << t);
                    for &d in &DEGREES {
                        let m = evaluate_degree(pres.as_str(), Fp::new(p), &sys, t, d, seed_idx);
                        if pres.is_tower() && t == 5 && d <= 3 && m.is_closed {
                            falsifier_fired = true;
                        }
                        cells.push(m);
                    }
                }
                controls.extend(null_control_kummer(curve, t, seed_idx));
            }
        }
    }

    let total_identity_violations: usize = cells
        .iter()
        .chain(controls.iter())
        .map(|c| c.identity_violations)
        .sum();
    let pos_dense_closed_d4 = controls
        .iter()
        .filter(|c| c.presentation == "pos_ctrl_dense_t0" && c.d == 4)
        .all(|c| c.is_closed);
    let pos_kummer_closed_d4 = controls
        .iter()
        .filter(|c| c.presentation == "pos_ctrl_kummer_t1" && c.d == 4)
        .all(|c| c.is_closed);
    let kummer_dickson_t5_nonclosed = cells
        .iter()
        .filter(|c| (c.presentation == "kummer" || c.presentation == "dickson") && c.t == 5)
        .all(|c| !c.is_closed);

    let cells_str = cells.iter().map(cell_to_json).collect::<Vec<_>>().join(",\n    ");
    let ctrls_str = controls
        .iter()
        .map(cell_to_json)
        .collect::<Vec<_>>()
        .join(",\n    ");

    let json = format!(
        "{{\n  \"study_id\": \"SYN-S3-20261220\",\n  \"curves\": [{}],\n  \"summary\": {{\n    \"total_cells\": {},\n    \"total_control_cells\": {},\n    \"total_identity_violations\": {},\n    \"pos_ctrl_dense_t0_closed_at_d4\": {},\n    \"pos_ctrl_kummer_t1_closed_at_d4\": {},\n    \"kummer_dickson_t5_nonclosed_through_d5\": {},\n    \"falsifier_fired\": {}\n  }},\n  \"cells\": [\n    {}\n  ],\n  \"controls\": [\n    {}\n  ]\n}}\n",
        curves_json.join(", "),
        cells.len(),
        controls.len(),
        total_identity_violations,
        pos_dense_closed_d4,
        pos_kummer_closed_d4,
        kummer_dickson_t5_nonclosed,
        falsifier_fired,
        cells_str,
        ctrls_str
    );

    if let Some(path) = out_path {
        fs::write(path, &json).expect("failed to write output json");
    } else {
        print!("{json}");
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() >= 2 && args[1] == "--otto-arm" {
        let arm = args.get(2).expect("--otto-arm requires arm name");
        let seed_pos = args
            .iter()
            .position(|a| a == "--seed")
            .expect("--otto-arm requires --seed <n>");
        let seed: usize = args
            .get(seed_pos + 1)
            .expect("missing seed value")
            .parse()
            .expect("seed must be an integer");
        run_otto_arm(arm, seed);
        return;
    }

    let mut out_path: Option<String> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" {
            out_path = Some(args.get(i + 1).expect("--out requires path").clone());
            i += 2;
        } else if args[i] == "--full-sweep" {
            i += 1;
        } else {
            eprintln!("unknown argument: {}", args[i]);
            process::exit(2);
        }
    }
    run_full_sweep(out_path.as_deref());
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn primes_divisible_by_128() {
        for &p in &PRIMES {
            assert!(is_prime(p));
            assert_eq!((p - 1) % 128, 0);
        }
    }

    #[test]
    fn curves_are_ordinary_prime_order() {
        for &p in &PRIMES {
            let c = select_curve(p);
            assert!(is_prime(c.order));
            assert_ne!(c.order, p);
            assert_eq!(c.a, 3);
            assert!(c.b >= 1);
        }
    }

    #[test]
    fn closure_systems_have_zero_identity_violations() {
        let curve = select_curve(2689);
        let xr = select_target_x(curve, 3, 0);
        for &pres in &Presentation::ALL {
            let sys = build_closure_system(pres, curve, xr, 3, 0);
            assert_eq!(sys.distinct_v_size, 8, "{}", pres.as_str());
            assert_eq!(sys.points.len(), 64, "{}", pres.as_str());
            assert_eq!(sys.identity_violations, 0, "{}", pres.as_str());
        }
    }

    #[test]
    fn positive_controls_close_at_d4() {
        for &p in &PRIMES {
            let curve = select_curve(p);
            let xr = select_target_x(curve, 0, 0);
            let dense_ctrl = positive_control_dense_t0(curve, xr);
            assert!(!dense_ctrl[0].is_closed); // D=2
            assert!(!dense_ctrl[1].is_closed); // D=3
            assert!(dense_ctrl[2].is_closed); // D=4
            assert_eq!(dense_ctrl[2].rank, 1);
            assert_eq!(dense_ctrl[2].rank_gain, 0);

            let kummer_ctrl = positive_control_kummer_t1(curve);
            assert!(!kummer_ctrl[0].is_closed); // D=2
            assert!(!kummer_ctrl[1].is_closed); // D=3
            assert!(kummer_ctrl[2].is_closed); // D=4
            assert_eq!(kummer_ctrl[2].rank, 4);
            assert_eq!(kummer_ctrl[2].rank_gain, 0);
        }
    }

    #[test]
    fn basis_expansion_matches_full_row_expansion() {
        let curve = select_curve(2689);
        let fp = Fp::new(2689);
        let xr = select_target_x(curve, 3, 0);
        let sys = build_closure_system(Presentation::Kummer, curve, xr, 3, 0);
        let m = evaluate_degree("kummer", fp, &sys, 3, 4, 0);

        // Recompute expanded rank directly from unreduced M_D rows
        let monos = enumerate_monomials(&sys.max_exps_unlimited_mask, 2);
        let num_cols = sys.points.len();
        let mut raw_rows = Vec::new();
        for exps in &monos {
            let mut row = Vec::with_capacity(num_cols);
            for (q_idx, pt) in sys.points.iter().enumerate() {
                let mut val = sys.s3_vals[q_idx];
                for (var_idx, &e) in exps.iter().enumerate() {
                    if e > 0 {
                        val = fp.mul(val, fp.pow(pt[var_idx], e as u64));
                    }
                }
                row.push(val);
            }
            raw_rows.push(row);
        }
        let mut full_exp = raw_rows.clone();
        for var_idx in 0..sys.n_vars {
            for r in &raw_rows {
                full_exp.push(
                    r.iter()
                        .enumerate()
                        .map(|(q, &v)| fp.mul(v, sys.points[q][var_idx]))
                        .collect(),
                );
            }
        }
        let (full_exp_rank, _) = rref_basis(fp, full_exp, num_cols);
        assert_eq!(m.expanded_rank, full_exp_rank);
        assert_eq!(m.kernel_dim, 2); // y_{1,2}^2 = 1 and y_{2,2}^2 = 1
    }

    #[test]
    fn rref_rank_known_matrix() {
        let fp = Fp::new(2689);
        let mat = vec![vec![1, 2, 3], vec![2, 4, 6], vec![0, 1, 5]];
        let (r, _) = rref_basis(fp, mat, 3);
        assert_eq!(r, 2);
    }
}
