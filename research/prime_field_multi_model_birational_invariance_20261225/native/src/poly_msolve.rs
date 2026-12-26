//! Zero-dependency sparse multivariate polynomials over F_p, exact algebraic m=2
//! point-decomposition systems across 5 elliptic curve models (Short Weierstrass,
//! Montgomery, Twisted Edwards, Jacobi Quartic, Hessian), and live `msolve 0.11.0`
//! F4 execution with strict wall-clock timeouts.

use crate::fp::{mod_add, mod_inv, mod_mul, mod_neg, mod_sub};
#[cfg(test)]
use crate::fp::mod_pow;
use crate::models::{
    EPoint, EdwardsCurve, HPoint, HessianCurve, JPoint, JacobiCurve, MontgomeryCurve, WPoint,
    WeierstrassCurve,
};
#[cfg(test)]
use crate::models::MPoint;
use std::collections::{BTreeMap, HashSet};
use std::fs;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};
use std::thread;
use std::time::{Duration, Instant};

static TMP_COUNTER: AtomicU64 = AtomicU64::new(0);

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MPoly {
    pub nvars: usize,
    pub p: u64,
    pub terms: BTreeMap<Vec<u8>, u64>,
}

impl MPoly {
    pub fn zero(nvars: usize, p: u64) -> Self {
        Self {
            nvars,
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(nvars: usize, p: u64, c: u64) -> Self {
        let mut poly = Self::zero(nvars, p);
        let c = c % p;
        if c != 0 {
            poly.terms.insert(vec![0u8; nvars], c);
        }
        poly
    }

    pub fn var(nvars: usize, p: u64, idx: usize) -> Self {
        let mut poly = Self::zero(nvars, p);
        let mut e = vec![0u8; nvars];
        e[idx] = 1;
        poly.terms.insert(e, 1);
        poly
    }

    pub fn add(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        debug_assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (k, &v) in &other.terms {
            let e = out.terms.entry(k.clone()).or_insert(0);
            *e = mod_add(*e, v, self.p);
            if *e == 0 {
                out.terms.remove(k);
            }
        }
        out
    }

    pub fn sub(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        debug_assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (k, &v) in &other.terms {
            let e = out.terms.entry(k.clone()).or_insert(0);
            *e = mod_sub(*e, v, self.p);
            if *e == 0 {
                out.terms.remove(k);
            }
        }
        out
    }

    pub fn scale(&self, c: u64) -> Self {
        let c = c % self.p;
        if c == 0 {
            return Self::zero(self.nvars, self.p);
        }
        let mut out = Self::zero(self.nvars, self.p);
        for (k, &v) in &self.terms {
            let nv = mod_mul(v, c, self.p);
            if nv != 0 {
                out.terms.insert(k.clone(), nv);
            }
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        debug_assert_eq!(self.nvars, other.nvars);
        debug_assert_eq!(self.p, other.p);
        let mut out = Self::zero(self.nvars, self.p);
        for (k1, &v1) in &self.terms {
            for (k2, &v2) in &other.terms {
                let mut k = vec![0u8; self.nvars];
                for i in 0..self.nvars {
                    k[i] = k1[i] + k2[i];
                }
                let prod = mod_mul(v1, v2, self.p);
                let e = out.terms.entry(k).or_insert(0);
                *e = mod_add(*e, prod, self.p);
            }
        }
        out.terms.retain(|_, v| *v != 0);
        out
    }

    pub fn pow(&self, mut exp: u32) -> Self {
        let mut res = Self::constant(self.nvars, self.p, 1);
        let mut base = self.clone();
        while exp > 0 {
            if exp & 1 == 1 {
                res = res.mul(&base);
            }
            base = base.mul(&base);
            exp >>= 1;
        }
        res
    }

    #[cfg(test)]
    pub fn eval(&self, vals: &[u64]) -> u64 {
        let mut acc = 0u64;
        for (exp, &c) in &self.terms {
            let mut term = c;
            for (i, &e) in exp.iter().enumerate() {
                if e > 0 {
                    term = mod_mul(term, mod_pow(vals[i], u64::from(e), self.p), self.p);
                }
            }
            acc = mod_add(acc, term, self.p);
        }
        acc
    }

    pub fn to_msolve_string(&self, var_names: &[&str]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (exp, &c) in &self.terms {
            let mut factors = Vec::new();
            let is_const = exp.iter().all(|&e| e == 0);
            if c != 1 || is_const {
                factors.push(c.to_string());
            }
            for (i, &e) in exp.iter().enumerate() {
                if e == 1 {
                    factors.push(var_names[i].to_string());
                } else if e > 1 {
                    factors.push(format!("{}^{}", var_names[i], e));
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join(" + ")
    }
}

pub fn poly_from_roots(nvars: usize, p: u64, var_poly: &MPoly, roots: &[u64]) -> MPoly {
    let mut res = MPoly::constant(nvars, p, 1);
    for &r in roots {
        res = res.mul(&var_poly.sub(&MPoly::constant(nvars, p, r)));
    }
    res
}

pub fn lagrange_interp(nvars: usize, p: u64, x_poly: &MPoly, xs: &[u64], ys: &[u64]) -> MPoly {
    let mut res = MPoly::zero(nvars, p);
    for i in 0..xs.len() {
        let mut num = MPoly::constant(nvars, p, ys[i]);
        let mut den = 1u64;
        for j in 0..xs.len() {
            if i == j {
                continue;
            }
            num = num.mul(&x_poly.sub(&MPoly::constant(nvars, p, xs[j])));
            den = mod_mul(den, mod_sub(xs[i], xs[j], p), p);
        }
        let inv_den = mod_inv(den, p).expect("distinct interpolation nodes");
        res = res.add(&num.scale(inv_den));
    }
    res
}

// ---------------------------------------------------------------------------
// 5 Algebraic Curve-Model m=2 Point-Decomposition Polynomial Systems
// ---------------------------------------------------------------------------

/// 1. Short Weierstrass S_3(x1, x2, xQ) = 0, P_B(x1) = 0, P_B(x2) = 0 (2 vars).
pub fn build_weierstrass_m2(
    curve: WeierstrassCurve,
    fb_x: &[u64],
    xq: u64,
) -> (Vec<&'static str>, Vec<MPoly>) {
    let p = curve.p;
    let x1 = MPoly::var(2, p, 0);
    let x2 = MPoly::var(2, p, 1);
    let a = MPoly::constant(2, p, curve.a);
    let b = MPoly::constant(2, p, curve.b);
    let xq_c = MPoly::constant(2, p, xq);
    let x1_m_x2 = x1.sub(&x2);
    let x1_p_x2 = x1.add(&x2);
    let x1x2 = x1.mul(&x2);
    let t1 = x1_m_x2.pow(2).mul(&xq_c.pow(2));
    let t2 = x1_p_x2
        .mul(&x1x2.add(&a))
        .add(&b.scale(2))
        .scale(mod_neg(2, p))
        .mul(&xq_c);
    let t3 = x1x2.sub(&a).pow(2).sub(&x1_p_x2.mul(&b).scale(4));
    let s3 = t1.add(&t2).add(&t3);
    let pb1 = poly_from_roots(2, p, &x1, fb_x);
    let pb2 = poly_from_roots(2, p, &x2, fb_x);
    (vec!["x1", "x2"], vec![s3, pb1, pb2])
}

/// 2. Montgomery x-only S_3^{Mont}(u1, u2, uQ) = 0, P_B(u1) = 0, P_B(u2) = 0 (2 vars).
pub fn build_montgomery_m2(
    curve: MontgomeryCurve,
    fb_u: &[u64],
    uq: u64,
) -> (Vec<&'static str>, Vec<MPoly>) {
    let p = curve.p;
    let u1 = MPoly::var(2, p, 0);
    let u2 = MPoly::var(2, p, 1);
    let one = MPoly::constant(2, p, 1);
    let uq_c = MPoly::constant(2, p, uq);
    let u1_m_u2 = u1.sub(&u2);
    let u1_p_u2 = u1.add(&u2);
    let u1u2 = u1.mul(&u2);
    let t1 = u1_m_u2.pow(2).mul(&uq_c.pow(2));
    let mid = u1_p_u2
        .mul(&u1u2.add(&one))
        .add(&u1u2.scale(mod_mul(2, curve.a, p)));
    let t2 = mid.scale(mod_neg(2, p)).mul(&uq_c);
    let t3 = u1u2.sub(&one).pow(2);
    let s3m = t1.add(&t2).add(&t3);
    let pb1 = poly_from_roots(2, p, &u1, fb_u);
    let pb2 = poly_from_roots(2, p, &u2, fb_u);
    (vec!["u1", "u2"], vec![s3m, pb1, pb2])
}

/// 3. Twisted Edwards complete addition (x1,y1) + (x2,y2) = (xQ, yQ) (4 vars).
pub fn build_edwards_m2(
    curve: EdwardsCurve,
    fb_y: &[u64],
    q: EPoint,
) -> (Vec<&'static str>, Vec<MPoly>) {
    let p = curve.p;
    let x1 = MPoly::var(4, p, 0);
    let y1 = MPoly::var(4, p, 1);
    let x2 = MPoly::var(4, p, 2);
    let y2 = MPoly::var(4, p, 3);
    let one = MPoly::constant(4, p, 1);
    let dxxyy = x1.mul(&x2).mul(&y1).mul(&y2).scale(curve.d);
    let f1 = x1
        .mul(&y2)
        .add(&y1.mul(&x2))
        .sub(&one.add(&dxxyy).scale(q.x));
    let f2 = y1
        .mul(&y2)
        .sub(&x1.mul(&x2).scale(curve.a))
        .sub(&one.sub(&dxxyy).scale(q.y));
    let c1 = x1
        .pow(2)
        .scale(curve.a)
        .add(&y1.pow(2))
        .sub(&one)
        .sub(&x1.pow(2).mul(&y1.pow(2)).scale(curve.d));
    let c2 = x2
        .pow(2)
        .scale(curve.a)
        .add(&y2.pow(2))
        .sub(&one)
        .sub(&x2.pow(2).mul(&y2.pow(2)).scale(curve.d));
    let pb1 = poly_from_roots(4, p, &y1, fb_y);
    let pb2 = poly_from_roots(4, p, &y2, fb_y);
    (vec!["x1", "y1", "x2", "y2"], vec![f1, f2, c1, c2, pb1, pb2])
}

/// 4. Jacobi Quartic addition (t1,w1) + (t2,w2) = (tQ, wQ) with exact B_+/_- Lagrange
///    branch constraint w_i = R_B(t_i^2) (4 vars).
pub fn build_jacobi_m2(
    curve: JacobiCurve,
    fb_pts: &[JPoint],
    q: JPoint,
) -> (Vec<&'static str>, Vec<MPoly>) {
    let p = curve.p;
    let t1 = MPoly::var(4, p, 0);
    let w1 = MPoly::var(4, p, 1);
    let t2 = MPoly::var(4, p, 2);
    let w2 = MPoly::var(4, p, 3);
    let one = MPoly::constant(4, p, 1);
    let t1_2 = t1.pow(2);
    let t2_2 = t2.pow(2);
    let prod2 = t1_2.mul(&t2_2);
    let one_m = one.sub(&prod2);
    let one_p = one.add(&prod2);
    let f1 = t1.mul(&w2).add(&t2.mul(&w1)).sub(&one_m.scale(q.t));
    let two_a = mod_mul(2, curve.a_j, p);
    let f2 = one_p
        .mul(&w1.mul(&w2).add(&t1.mul(&t2).scale(two_a)))
        .add(&t1.mul(&t2).mul(&t1_2.add(&t2_2)).scale(2))
        .sub(&one_m.pow(2).scale(q.w));
    let c1 = w1
        .pow(2)
        .sub(&t1.pow(4))
        .sub(&t1_2.scale(two_a))
        .sub(&one);
    let c2 = w2
        .pow(2)
        .sub(&t2.pow(4))
        .sub(&t2_2.scale(two_a))
        .sub(&one);
    let t2_vals: Vec<u64> = fb_pts.iter().map(|pt| mod_mul(pt.t, pt.t, p)).collect();
    let w_vals: Vec<u64> = fb_pts.iter().map(|pt| pt.w).collect();
    let pt1 = poly_from_roots(4, p, &t1_2, &t2_vals);
    let pt2 = poly_from_roots(4, p, &t2_2, &t2_vals);
    let r1 = w1.sub(&lagrange_interp(4, p, &t1_2, &t2_vals, &w_vals));
    let r2 = w2.sub(&lagrange_interp(4, p, &t2_2, &t2_vals, &w_vals));
    (
        vec!["t1", "w1", "t2", "w2"],
        vec![f1, f2, c1, c2, pt1, pt2, r1, r2],
    )
}

/// 5. Hessian cubic addition (x1,y1,1) + (x2,y2,1) = (xQ:yQ:1) with Rabinowitsch
///    non-degeneracy s*(x2*y2 - x1*y1) - 1 = 0 and negation-invariant P_B(x + y) = 0 (5 vars).
pub fn build_hessian_m2(
    curve: HessianCurve,
    fb_pts: &[HPoint],
    q: HPoint,
) -> (Vec<&'static str>, Vec<MPoly>) {
    let p = curve.p;
    let qn = curve.normalize(q);
    let x1 = MPoly::var(5, p, 0);
    let y1 = MPoly::var(5, p, 1);
    let x2 = MPoly::var(5, p, 2);
    let y2 = MPoly::var(5, p, 3);
    let s = MPoly::var(5, p, 4);
    let one = MPoly::constant(5, p, 1);
    let z3 = x2.mul(&y2).sub(&x1.mul(&y1));
    let x3 = y1.pow(2).mul(&x2).sub(&y2.pow(2).mul(&x1));
    let y3 = x1.pow(2).mul(&y2).sub(&x2.pow(2).mul(&y1));
    let f1 = x3.sub(&z3.scale(qn.x));
    let f2 = y3.sub(&z3.scale(qn.y));
    let three_d = mod_mul(3, curve.d, p);
    let c1 = x1
        .pow(3)
        .add(&y1.pow(3))
        .add(&one)
        .sub(&x1.mul(&y1).scale(three_d));
    let c2 = x2
        .pow(3)
        .add(&y2.pow(3))
        .add(&one)
        .sub(&x2.mul(&y2).scale(three_d));
    let nondeg = s.mul(&z3).sub(&one);
    let sums: Vec<u64> = fb_pts
        .iter()
        .map(|pt| {
            let n = curve.normalize(*pt);
            mod_add(n.x, n.y, p)
        })
        .collect();
    let pb1 = poly_from_roots(5, p, &x1.add(&y1), &sums);
    let pb2 = poly_from_roots(5, p, &x2.add(&y2), &sums);
    (
        vec!["x1", "y1", "x2", "y2", "s"],
        vec![f1, f2, c1, c2, nondeg, pb1, pb2],
    )
}

// ---------------------------------------------------------------------------
// Live msolve 0.11.0 Subprocess Runner with Strict Wall-Clock Timeout
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
pub struct MsolveResult {
    pub censored: bool,
    pub sat: bool,
    pub quotient_dim: i64,
    pub d_f4: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: usize,
    pub f4_rounds: usize,
    pub wall_ms: f64,
}

pub fn run_msolve_fp(
    var_names: &[&str],
    p: u64,
    polys: &[MPoly],
    timeout_ms: u64,
) -> MsolveResult {
    let mut content = String::new();
    content.push_str(&var_names.join(", "));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (idx, poly) in polys.iter().enumerate() {
        content.push_str(&poly.to_msolve_string(var_names));
        if idx + 1 < polys.len() {
            content.push_str(",\n");
        } else {
            content.push('\n');
        }
    }

    let seq = TMP_COUNTER.fetch_add(1, Ordering::Relaxed);
    let tmp_path = format!("/tmp/msolve_pmmb_{}_{}.ms", std::process::id(), seq);
    fs::write(&tmp_path, &content).expect("write msolve input");

    let start = Instant::now();
    let mut child = Command::new("msolve")
        .args(["-v", "2", "-t", "1", "-f", &tmp_path])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn msolve 0.11.0");

    let limit = Duration::from_millis(timeout_ms);
    let mut timed_out = false;
    loop {
        if child.try_wait().expect("poll msolve").is_some() {
            break;
        }
        if start.elapsed() >= limit {
            let _ = child.kill();
            let _ = child.wait();
            timed_out = true;
            break;
        }
        thread::sleep(Duration::from_millis(5));
    }
    let wall_ms = start.elapsed().as_secs_f64() * 1000.0;
    let _ = fs::remove_file(&tmp_path);

    if timed_out {
        return MsolveResult {
            censored: true,
            sat: false,
            quotient_dim: -1,
            d_f4: 0,
            peak_rows: 0,
            peak_cols: 0,
            peak_cells: 0,
            f4_rounds: 0,
            wall_ms,
        };
    }

    let output = child.wait_with_output().expect("collect msolve output");
    assert!(
        output.status.success(),
        "msolve failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    let trimmed = stdout.trim();
    let (sat, quotient_dim) = if trimmed.starts_with("[-1]") {
        (false, 0i64)
    } else if trimmed.starts_with("[0,") {
        let parts: Vec<&str> = trimmed
            .trim_start_matches("[0,")
            .trim()
            .trim_start_matches('[')
            .split(',')
            .collect();
        let qdim = parts
            .get(2)
            .and_then(|s| s.trim().parse::<i64>().ok())
            .unwrap_or(-1);
        (qdim > 0, qdim)
    } else {
        (true, -1)
    };

    let mut d_f4 = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut peak_cells = 0usize;
    let mut f4_rounds = 0usize;
    for line in stderr.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        if toks.len() >= 6 && toks[4] == "x" {
            if let (Ok(deg), Ok(r), Ok(c)) = (
                toks[0].parse::<usize>(),
                toks[3].parse::<usize>(),
                toks[5].parse::<usize>(),
            ) {
                f4_rounds += 1;
                if deg > d_f4 {
                    d_f4 = deg;
                }
                let cells = r * c;
                if cells > peak_cells {
                    peak_cells = cells;
                    peak_rows = r;
                    peak_cols = c;
                }
            }
        }
    }

    MsolveResult {
        censored: false,
        sat,
        quotient_dim,
        d_f4,
        peak_rows,
        peak_cols,
        peak_cells,
        f4_rounds,
        wall_ms,
    }
}

/// Exact O(|B|) MITM m=2 decomposition counter on signed factor base B_pm = {+-P : P in fb}.
/// Returns `(ordered_solution_count, group_ops, wall_ms)`.
pub fn exact_mitm_m2(
    curve: WeierstrassCurve,
    fb_half: &[WPoint],
    q: WPoint,
) -> (usize, u64, f64) {
    let start = Instant::now();
    let mut fb_all = Vec::with_capacity(fb_half.len() * 2);
    let mut set = HashSet::with_capacity(fb_half.len() * 2);
    for &pt in fb_half {
        fb_all.push(pt);
        set.insert(pt);
        let npt = curve.neg(pt);
        if set.insert(npt) {
            fb_all.push(npt);
        }
    }
    let mut ops = 0u64;
    let mut sols = 0usize;
    for &p1 in &fb_all {
        let need = curve.add(q, curve.neg(p1));
        ops += 1;
        if set.contains(&need) {
            sols += 1;
        }
    }
    let wall_ms = start.elapsed().as_secs_f64() * 1000.0;
    (sols, ops, wall_ms)
}

/// Helper to check whether Montgomery S_3 matches Weierstrass S_3 on an affine point triple.
#[cfg(test)]
pub fn verify_s3_montgomery_identity(
    curve: MontgomeryCurve,
    p1: MPoint,
    p2: MPoint,
    p3: MPoint,
) -> bool {
    match (p1, p2, p3) {
        (MPoint::Aff(u1, _), MPoint::Aff(u2, _), MPoint::Aff(u3, _)) => {
            let (_, polys) = build_montgomery_m2(curve, &[u1, u2], u3);
            polys[0].eval(&[u1, u2]) == 0
        }
        _ => true,
    }
}
