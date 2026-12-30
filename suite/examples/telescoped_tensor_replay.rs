//! Configuration, convolution, and tensor controls for the Frobenius audit.
//!
//! Exact ranks use rational or modular arithmetic. Fourier diagnostics use
//! explicitly labelled f64 approximations and are never treated as proofs.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{One, Zero};
use std::collections::HashMap;

const SCHEMA: &str = "telescoped-tensor-replay/v1";
const MOD: i64 = 2_147_483_647;

type Point = Option<(i64, i64)>;

fn add(p: i64, a: i64, x: Point, y: Point) -> Point {
    if x.is_none() { return y; }
    if y.is_none() { return x; }
    let (x1, y1) = x.unwrap();
    let (x2, y2) = y.unwrap();
    if x1 == x2 && (y1 + y2).rem_euclid(p) == 0 { return None; }
    let lambda = if x == y {
        if y1 == 0 { return None; }
        (3 * x1 * x1 + a).rem_euclid(p) * mod_inv((2 * y1).rem_euclid(p), p) % p
    } else {
        (y2 - y1).rem_euclid(p) * mod_inv((x2 - x1).rem_euclid(p), p) % p
    };
    let x3 = (lambda * lambda - x1 - x2).rem_euclid(p);
    Some((x3, (lambda * (x1 - x3) - y1).rem_euclid(p)))
}

fn neg(p: i64, x: Point) -> Point { x.map(|(u, v)| (u, (-v).rem_euclid(p))) }
fn sub(p: i64, a: i64, x: Point, y: Point) -> Point { add(p, a, x, neg(p, y)) }

fn points(p: i64) -> Vec<Point> {
    let mut out = vec![None];
    for x in 0..p {
        for y in 0..p {
            if (y * y - x * x * x - x - 1).rem_euclid(p) == 0 { out.push(Some((x, y))); }
        }
    }
    out
}

fn mod_pow(mut a: i64, mut e: i64, m: i64) -> i64 {
    let mut r = 1i64;
    while e > 0 {
        if e & 1 == 1 { r = ((r as i128 * a as i128) % m as i128) as i64; }
        a = ((a as i128 * a as i128) % m as i128) as i64;
        e >>= 1;
    }
    r
}

fn mod_inv(a: i64, m: i64) -> i64 { mod_pow(a, m - 2, m) }

fn mod_rank(matrix: &[Vec<i64>], modulus: i64) -> usize {
    if matrix.is_empty() || matrix[0].is_empty() { return 0; }
    let mut a = matrix.iter().map(|r| r.iter().map(|&x| x.rem_euclid(modulus)).collect::<Vec<_>>()).collect::<Vec<_>>();
    let (n, m) = (a.len(), a[0].len());
    let mut rank = 0;
    for c in 0..m {
        let Some(pivot) = (rank..n).find(|&i| a[i][c] != 0) else { continue; };
        if pivot != rank { a.swap(rank, pivot); }
        let inv = mod_inv(a[rank][c], modulus);
        for j in c..m { a[rank][j] = ((a[rank][j] as i128 * inv as i128) % modulus as i128) as i64; }
        for i in rank + 1..n {
            let factor = a[i][c];
            if factor != 0 {
                for j in c..m {
                    a[i][j] = (a[i][j] as i128 - factor as i128 * a[rank][j] as i128).rem_euclid(modulus as i128) as i64;
                }
            }
        }
        rank += 1;
        if rank == n { break; }
    }
    rank
}

fn rational_rank(matrix: &[Vec<i64>]) -> usize {
    if matrix.is_empty() || matrix[0].is_empty() { return 0; }
    let mut a = matrix.iter().map(|r| r.iter().map(|&x| BigRational::from_integer(BigInt::from(x))).collect::<Vec<_>>()).collect::<Vec<_>>();
    let (n, m) = (a.len(), a[0].len());
    let mut rank = 0;
    for c in 0..m {
        let Some(pivot) = (rank..n).find(|&i| !a[i][c].is_zero()) else { continue; };
        if pivot != rank { a.swap(rank, pivot); }
        let inv = BigRational::one() / a[rank][c].clone();
        for j in c..m { a[rank][j] = a[rank][j].clone() * inv.clone(); }
        for i in rank + 1..n {
            if !a[i][c].is_zero() {
                let factor = a[i][c].clone();
                for j in c..m {
                    a[i][j] = a[i][j].clone() - factor.clone() * a[rank][j].clone();
                }
            }
        }
        rank += 1;
        if rank == n { break; }
    }
    rank
}

fn configuration2(p: i64, r: Point, x_bound: i64) -> Vec<Vec<i64>> {
    let e = points(p);
    let mut c = vec![vec![0; x_bound as usize]; x_bound as usize];
    for &point in &e {
        if point.is_none() || point == r { continue; }
        let u = point.unwrap().0;
        let v = sub(p, 1, r, point).unwrap().0;
        if u < x_bound && v < x_bound { c[u as usize][v as usize] += 1; }
    }
    c
}

#[derive(Clone, Copy, Debug, Default)]
struct Complex { re: f64, im: f64 }
impl Complex {
    fn add(self, z: Self) -> Self { Self { re: self.re + z.re, im: self.im + z.im } }
    fn sub(self, z: Self) -> Self { Self { re: self.re - z.re, im: self.im - z.im } }
    fn mul(self, z: Self) -> Self { Self { re: self.re * z.re - self.im * z.im, im: self.re * z.im + self.im * z.re } }
    fn scale(self, k: f64) -> Self { Self { re: self.re * k, im: self.im * k } }
    fn abs(self) -> f64 { self.re.hypot(self.im) }
    fn abs2(self) -> f64 { self.re * self.re + self.im * self.im }
}
fn root(n: i64, k: i64) -> Complex {
    let t = 2.0 * std::f64::consts::PI * (k.rem_euclid(n) as f64) / n as f64;
    Complex { re: t.cos(), im: t.sin() }
}

fn box_case(p: i64, x: i64) {
    let r = Some((0, 1));
    let c = configuration2(p, r, p);
    let direct: i64 = c.iter().take(x as usize).flat_map(|row| row.iter().take(x as usize)).sum();
    let mut m = vec![vec![Complex::default(); p as usize]; p as usize];
    for s in 0..p {
        for t in 0..p {
            let mut z = Complex::default();
            for (u, row) in c.iter().enumerate() {
                for (v, &count) in row.iter().enumerate() {
                    if count != 0 { z = z.add(root(p, s * u as i64 + t * v as i64).scale(count as f64)); }
                }
            }
            m[s as usize][t as usize] = z;
        }
    }
    let mut coeff = Vec::new();
    for s in 0..p {
        let mut z = Complex::default();
        for v in 0..x { z = z.add(root(p, -s * v)); }
        coeff.push(z.scale(1.0 / p as f64));
    }
    let mut approx = Complex::default();
    for s in 0..p {
        for t in 0..p { approx = approx.add(coeff[s as usize].mul(m[s as usize][t as usize]).mul(coeff[t as usize])); }
    }
    let error = approx.sub(Complex { re: direct as f64, im: 0.0 }).abs();
    assert!(error < 1e-8);
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"box_fourier\",\"p\":{p},\"X\":{x},\"direct\":{direct},\"fourier_real\":{},\"abs_error\":{error}}}", approx.re);
}

fn rank2_case(p: i64) {
    let c = configuration2(p, Some((0, 1)), p);
    let frobenius_sq: i64 = c.iter().flat_map(|r| r.iter()).map(|&x| x * x).sum();
    let max_row = c.iter().map(|r| r.iter().sum::<i64>()).max().unwrap();
    let max_col = (0..p as usize).map(|j| c.iter().map(|r| r[j]).sum::<i64>()).max().unwrap();
    assert!(max_row <= 2 && max_col <= 2);
    let rank = rational_rank(&c);
    assert!(4 * rank as i64 >= frobenius_sq);
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"rank2\",\"p\":{p},\"exact_rank\":{rank},\"frobenius_sq\":{frobenius_sq},\"schur_upper\":2,\"rank_lower_bound_check\":\"pass\"}}");
}

fn configuration4(p: i64, r: Point, x_bound: i64) -> (Vec<Vec<i64>>, usize) {
    let e = points(p);
    let xs = (0..x_bound).filter(|&x| e.iter().any(|q| q.is_some() && q.unwrap().0 == x)).collect::<Vec<_>>();
    let n = xs.len();
    let mut index = vec![usize::MAX; x_bound as usize];
    for (i, &x) in xs.iter().enumerate() { index[x as usize] = i; }
    let affine = e.iter().copied().filter(|q| q.is_some() && q.unwrap().0 < x_bound).collect::<Vec<_>>();
    let mut a = vec![vec![0i64; n * n]; n * n];
    for &p1 in &affine {
        for &p2 in &affine {
            let s = add(p, 1, p1, p2);
            for &p3 in &affine {
                let total = add(p, 1, s, p3);
                let p4 = sub(p, 1, r, total);
                if p4.is_none() || p4.unwrap().0 >= x_bound { continue; }
                let row = index[p1.unwrap().0 as usize] * n + index[p2.unwrap().0 as usize];
                let col = index[p3.unwrap().0 as usize] * n + index[p4.unwrap().0 as usize];
                a[row][col] += 1;
            }
        }
    }
    (a, n)
}

fn tensor4_case(p: i64, exact: bool) {
    let (a, n) = configuration4(p, Some((0, 1)), p);
    let entries: i64 = a.iter().flat_map(|r| r.iter()).sum();
    if exact {
        let rank = rational_rank(&a);
        println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"tensor4\",\"p\":{p},\"x_support\":{n},\"entries\":{entries},\"exact_rank\":{rank}}}");
    } else {
        let rows = (0..a.len()).step_by((a.len() / 128).max(1)).take(128).collect::<Vec<_>>();
        let cols = (0..a[0].len()).step_by((a[0].len() / 128).max(1)).take(128).collect::<Vec<_>>();
        let minor = rows.iter().map(|&i| cols.iter().map(|&j| a[i][j]).collect::<Vec<_>>()).collect::<Vec<_>>();
        let rank = mod_rank(&minor, MOD);
        println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"tensor4_minor\",\"p\":{p},\"x_support\":{n},\"entries\":{entries},\"minor_rank\":{rank},\"minor_shape\":[128,128]}}");
    }
}

fn sampled_columns(cols: usize, want: usize) -> Vec<usize> {
    let mut v = (0..cols).collect::<Vec<_>>();
    let mut state = 20_261_230u64;
    for i in (1..v.len()).rev() {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let j = state as usize % (i + 1);
        v.swap(i, j);
    }
    v.truncate(want.min(cols));
    v.sort_unstable();
    v
}

fn target_span_exact(p: i64, x: i64) {
    let e = points(p);
    let mut tensors = Vec::new();
    for &r in &e {
        if r.is_some() { tensors.push(configuration4(p, r, x).0.into_iter().flatten().collect::<Vec<_>>()); }
    }
    let n = tensors.len();
    let mut gram = vec![vec![0i64; n]; n];
    for i in 0..n {
        for j in 0..=i {
            let z = tensors[i].iter().zip(&tensors[j]).map(|(&a, &b)| a * b).sum();
            gram[i][j] = z;
            gram[j][i] = z;
        }
    }
    let rank = rational_rank(&gram);
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"target_span\",\"p\":{p},\"X\":{x},\"targets\":{n},\"exact_span_rank\":{rank}}}");
}

fn target_span_minor(p: i64, x: i64) {
    let e = points(p);
    let full_x = (0..p).filter(|&u| e.iter().any(|q| q.is_some() && q.unwrap().0 == u)).count();
    let first = configuration4(p, Some((0, 1)), x).0;
    let cols = sampled_columns(first.len() * first[0].len(), 128);
    let mut minor = Vec::new();
    for &r in &e {
        if r.is_none() { continue; }
        let a = configuration4(p, r, x).0.into_iter().flatten().collect::<Vec<_>>();
        minor.push(cols.iter().map(|&j| a[j]).collect::<Vec<_>>());
    }
    let rank = mod_rank(&minor, MOD);
    assert!(rank <= full_x);
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"target_span_minor\",\"p\":{p},\"X\":{x},\"targets\":{},\"minor_rank\":{rank},\"kummer_upper\":{full_x},\"saturates\":{}}}", minor.len(), rank == full_x);
}

fn cyclic_logs(e: &[Point], p: i64) -> Option<(Point, HashMap<Point, usize>)> {
    let n = e.len();
    for &g in e {
        if g.is_none() { continue; }
        let mut logs = HashMap::new();
        logs.insert(None, 0);
        let mut current = None;
        for k in 1..=n {
            current = add(p, 1, current, g);
            if logs.contains_key(&current) { break; }
            logs.insert(current, k);
        }
        if logs.len() == n && current.is_none() { return Some((g, logs)); }
    }
    None
}

fn dual_case(p: i64) {
    let e = points(p);
    let n = e.len();
    let Some((g, logs)) = cyclic_logs(&e, p) else {
        println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"dual\",\"p\":{p},\"cyclic\":false}}");
        return;
    };
    let mut k_values = Vec::new();
    for &r in &e {
        let mut z = Complex::default();
        for &point in &e {
            if point.is_none() || point == r { continue; }
            let u = point.unwrap().0;
            let v = sub(p, 1, r, point).unwrap().0;
            z = z.add(root(p, u + v));
        }
        k_values.push(z);
    }
    let mut a = Vec::new();
    for j in 0..n {
        let mut z = Complex::default();
        for (i, &r) in e.iter().enumerate() {
            z = z.add(k_values[i].mul(root(n as i64, (j * logs[&r]) as i64)));
        }
        a.push(z);
    }
    let scale = a.iter().map(|z| z.abs()).fold(0.0f64, f64::max);
    let support = a.iter().filter(|z| z.abs() > 1e-8 * scale).count();
    let parseval_lhs: f64 = a.iter().map(|z| z.abs2()).sum::<f64>() / n as f64;
    let parseval_rhs: f64 = k_values.iter().map(|z| z.abs2()).sum();
    let parseval_error = (parseval_lhs - parseval_rhs).abs() / (1.0 + parseval_rhs);
    assert!(parseval_error < 1e-8);
    let mean = a[1..].iter().map(|z| z.abs()).sum::<f64>() / (n - 1) as f64;
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"dual\",\"p\":{p},\"order\":{n},\"cyclic\":true,\"generator\":{g:?},\"support\":{support},\"parseval_relative_error\":{parseval_error},\"nontrivial_abs_mean\":{mean}}}");
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rank_bound_and_tensor_control() {
        let c = configuration2(43, Some((0, 1)), 43);
        let f: i64 = c.iter().flat_map(|r| r.iter()).map(|&x| x * x).sum();
        let rank = rational_rank(&c);
        assert_eq!(rank, 16);
        assert!(4 * rank as i64 >= f);
        let (a, n) = configuration4(43, Some((0, 1)), 43);
        assert_eq!(n, 17);
        // Includes the P1+P2+P3=O stratum, for which P4=R.
        assert_eq!(a.iter().flat_map(|r| r.iter()).sum::<i64>(), 34_880);
        assert_eq!(rational_rank(&a), 18);
    }

    #[test]
    fn fourier_and_minor_controls() {
        box_case(43, 21);
        let e = points(43);
        let n = e.len();
        let (_, logs) = cyclic_logs(&e, 43).unwrap();
        assert_eq!(logs.len(), n);
        target_span_minor(101, 12);
    }
}

fn main() {
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"start\",\"f64_diagnostics\":\"box Fourier and dual support only\"}}");
    for &p in &[43, 61, 101] {
        for &x in &[p / 8, p / 4, p / 2] { box_case(p, x); }
    }
    for &p in &[43, 61, 101, 151, 251] { rank2_case(p); }
    tensor4_case(43, true);
    tensor4_case(61, true);
    tensor4_case(101, false);
    target_span_exact(43, 43);
    target_span_exact(61, 61);
    target_span_exact(43, 21);
    target_span_exact(61, 30);
    for &x in &[50, 25, 12] { target_span_minor(101, x); }
    for &p in &[43, 61, 101, 151, 251] { dual_case(p); }
    println!("{{\"schema\":\"{SCHEMA}\",\"kind\":\"complete\",\"status\":\"pass\"}}");
}
