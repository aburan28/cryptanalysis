//! Multivariate polynomial builder and `msolve 0.11.0` (`-g 2 -v 2 -t 1`) F4 harness
//! comparing `Z_B(x_i) = 0` presentations against flat split `L_V(x_i) = 0` on `S_3` and `S_4`.

use std::collections::BTreeMap;
use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};

use crate::fp::{fp_add, fp_mul, fp_sub, OpCounts};
use crate::poly::{poly_from_roots, Poly};

static MSOLVE_COUNTER: AtomicU64 = AtomicU64::new(0);

/// Multivariate polynomial in up to 16 variables, keyed by exponent tuple.
#[derive(Debug, Clone, Default)]
pub struct MPoly {
    pub terms: BTreeMap<Vec<u16>, u64>,
    pub nvars: usize,
}

impl MPoly {
    pub fn zero(nvars: usize) -> Self {
        Self {
            terms: BTreeMap::new(),
            nvars,
        }
    }

    pub fn constant(nvars: usize, c: u64, p: u64) -> Self {
        let mut out = Self::zero(nvars);
        let c = c % p;
        if c != 0 {
            out.terms.insert(vec![0u16; nvars], c);
        }
        out
    }

    pub fn var(nvars: usize, idx: usize) -> Self {
        let mut out = Self::zero(nvars);
        let mut exp = vec![0u16; nvars];
        exp[idx] = 1;
        out.terms.insert(exp, 1);
        out
    }

    pub fn from_univariate(nvars: usize, idx: usize, poly: &[u64], p: u64) -> Self {
        let mut out = Self::zero(nvars);
        for (deg, &c) in poly.iter().enumerate() {
            let c = c % p;
            if c != 0 {
                let mut exp = vec![0u16; nvars];
                exp[idx] = deg as u16;
                out.terms.insert(exp, c);
            }
        }
        out
    }

    pub fn add(&self, other: &Self, p: u64) -> Self {
        assert_eq!(self.nvars, other.nvars);
        let mut ops = OpCounts::default();
        let mut out = self.clone();
        for (k, &v) in &other.terms {
            let cur = out.terms.get(k).copied().unwrap_or(0);
            let sum = fp_add(cur, v, p, &mut ops);
            if sum == 0 {
                out.terms.remove(k);
            } else {
                out.terms.insert(k.clone(), sum);
            }
        }
        out
    }

    pub fn sub(&self, other: &Self, p: u64) -> Self {
        assert_eq!(self.nvars, other.nvars);
        let mut ops = OpCounts::default();
        let mut out = self.clone();
        for (k, &v) in &other.terms {
            let cur = out.terms.get(k).copied().unwrap_or(0);
            let diff = fp_sub(cur, v, p, &mut ops);
            if diff == 0 {
                out.terms.remove(k);
            } else {
                out.terms.insert(k.clone(), diff);
            }
        }
        out
    }

    pub fn scale(&self, c: u64, p: u64) -> Self {
        let c = c % p;
        if c == 0 {
            return Self::zero(self.nvars);
        }
        let mut ops = OpCounts::default();
        let mut out = Self::zero(self.nvars);
        for (k, &v) in &self.terms {
            let prod = fp_mul(v, c, p, &mut ops);
            if prod != 0 {
                out.terms.insert(k.clone(), prod);
            }
        }
        out
    }

    pub fn mul(&self, other: &Self, p: u64) -> Self {
        assert_eq!(self.nvars, other.nvars);
        let mut ops = OpCounts::default();
        let mut out = Self::zero(self.nvars);
        for (k1, &v1) in &self.terms {
            for (k2, &v2) in &other.terms {
                let mut exp = vec![0u16; self.nvars];
                for i in 0..self.nvars {
                    exp[i] = k1[i] + k2[i];
                }
                let prod = fp_mul(v1, v2, p, &mut ops);
                let cur = out.terms.get(&exp).copied().unwrap_or(0);
                let sum = fp_add(cur, prod, p, &mut ops);
                if sum == 0 {
                    out.terms.remove(&exp);
                } else {
                    out.terms.insert(exp, sum);
                }
            }
        }
        out
    }

    pub fn eval(&self, vals: &[u64], p: u64) -> u64 {
        let mut ops = OpCounts::default();
        let mut acc = 0u64;
        for (exp, &coeff) in &self.terms {
            let mut term = coeff;
            for (i, &e) in exp.iter().enumerate() {
                for _ in 0..e {
                    term = fp_mul(term, vals[i], p, &mut ops);
                }
            }
            acc = fp_add(acc, term, p, &mut ops);
        }
        acc
    }

    pub fn to_msolve_string(&self, names: &[String]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for (exp, &coeff) in self.terms.iter().rev() {
            let mut factors = Vec::new();
            let all_zero = exp.iter().all(|&e| e == 0);
            if coeff != 1 || all_zero {
                factors.push(coeff.to_string());
            }
            for (i, &e) in exp.iter().enumerate() {
                if e == 1 {
                    factors.push(names[i].clone());
                } else if e > 1 {
                    factors.push(format!("{}^{}", names[i], e));
                }
            }
            parts.push(factors.join("*"));
        }
        parts.join(" + ")
    }
}

/// Build `S_3(x_i, x_j, x_R)` where `x_R` is a fixed `F_p` scalar and `i, j` are variable indices.
pub fn build_s3_mpoly(nvars: usize, idx_x1: usize, idx_x2: usize, x_r: u64, a: u64, b: u64, p: u64) -> MPoly {
    let x1 = MPoly::var(nvars, idx_x1);
    let x2 = MPoly::var(nvars, idx_x2);
    let xr = MPoly::constant(nvars, x_r, p);
    let ca = MPoly::constant(nvars, a, p);
    let cb = MPoly::constant(nvars, b, p);

    // (x1 - x2)^2 * xr^2 - 2*((x1 + x2)*(x1*x2 + a) + 2*b)*xr + (x1*x2 - a)^2 - 4*b*(x1 + x2)
    let diff12 = x1.sub(&x2, p);
    let sum12 = x1.add(&x2, p);
    let prod12 = x1.mul(&x2, p);

    let t2 = diff12.mul(&diff12, p).mul(&xr.mul(&xr, p), p);
    let mid_inner = sum12.mul(&prod12.add(&ca, p), p).add(&cb.scale(2, p), p);
    let t1 = mid_inner.mul(&xr, p).scale(2, p);
    let prod_minus_a = prod12.sub(&ca, p);
    let t0 = prod_minus_a
        .mul(&prod_minus_a, p)
        .sub(&sum12.mul(&cb, p).scale(4, p), p);

    t2.sub(&t1, p).add(&t0, p)
}

/// Build exact irreducible `S_4(x_1, x_2, x_3, x_R) = Res_w(S_3(x_1, x_2, w), S_3(x_3, x_R, w))`
/// in 3 variables `(idx1, idx2, idx3)` for fixed scalar `x_R`.
pub fn build_s4_mpoly(
    nvars: usize,
    vars3: [usize; 3],
    x_r: u64,
    a: u64,
    b: u64,
    p: u64,
) -> MPoly {
    let [idx1, idx2, idx3] = vars3;
    let x1 = MPoly::var(nvars, idx1);
    let x2 = MPoly::var(nvars, idx2);
    let x3 = MPoly::var(nvars, idx3);
    let xr = MPoly::constant(nvars, x_r, p);
    let ca = MPoly::constant(nvars, a, p);
    let cb = MPoly::constant(nvars, b, p);

    // S_3(x1, x2, w) = A2 w^2 + A1 w + A0
    let diff12 = x1.sub(&x2, p);
    let sum12 = x1.add(&x2, p);
    let prod12 = x1.mul(&x2, p);
    let a2 = diff12.mul(&diff12, p);
    let a1 = MPoly::zero(nvars).sub(
        &sum12
            .mul(&prod12.add(&ca, p), p)
            .add(&cb.scale(2, p), p)
            .scale(2, p),
        p,
    );
    let pm_a = prod12.sub(&ca, p);
    let a0 = pm_a.mul(&pm_a, p).sub(&sum12.mul(&cb, p).scale(4, p), p);

    // S_3(x3, xr, w) = B2 w^2 + B1 w + B0
    let diff3r = x3.sub(&xr, p);
    let sum3r = x3.add(&xr, p);
    let prod3r = x3.mul(&xr, p);
    let b2 = diff3r.mul(&diff3r, p);
    let b1 = MPoly::zero(nvars).sub(
        &sum3r
            .mul(&prod3r.add(&ca, p), p)
            .add(&cb.scale(2, p), p)
            .scale(2, p),
        p,
    );
    let pm3_a = prod3r.sub(&ca, p);
    let b0 = pm3_a.mul(&pm3_a, p).sub(&sum3r.mul(&cb, p).scale(4, p), p);

    // Res_w(A, B) = (A2*B0 - A0*B2)^2 - (A2*B1 - A1*B2)*(A1*B0 - A0*B1)
    let m20 = a2.mul(&b0, p).sub(&a0.mul(&b2, p), p);
    let m21 = a2.mul(&b1, p).sub(&a1.mul(&b2, p), p);
    let m10 = a1.mul(&b0, p).sub(&a0.mul(&b1, p), p);
    m20.mul(&m20, p).sub(&m21.mul(&m10, p), p)
}

/// Build folded QRS squaring-chain equations for a monic polynomial `f(x_var)` of degree `2^t`:
/// introduces `t - 1` auxiliary variables `y_1 = x^2, y_2 = y_1^2, ..., y_{t-1} = y_{t-2}^2`
/// and one closing multilinear equation `y_{t-1}^2 + sum_{k < 2^t} c_k * prod_{bit j of k} z_j = 0`.
pub fn append_qrs_membership(
    nvars: usize,
    x_idx: usize,
    aux_start: usize,
    t: usize,
    f_monic: &Poly,
    p: u64,
    eqs: &mut Vec<MPoly>,
) {
    let n = 1usize << t;
    assert_eq!(f_monic.len(), n + 1);
    assert_eq!(f_monic[n], 1);
    assert!(t >= 2);

    // z_0 = x_idx, z_1 = aux_start, ..., z_{t-1} = aux_start + t - 2
    let mut z_indices = Vec::with_capacity(t);
    z_indices.push(x_idx);
    for j in 0..(t - 1) {
        z_indices.push(aux_start + j);
    }
    for j in 0..(t - 1) {
        let prev = MPoly::var(nvars, z_indices[j]);
        let cur = MPoly::var(nvars, z_indices[j + 1]);
        eqs.push(cur.sub(&prev.mul(&prev, p), p));
    }

    let top_var = MPoly::var(nvars, z_indices[t - 1]);
    let mut close = top_var.mul(&top_var, p);
    for (k, &ck) in f_monic[..n].iter().enumerate() {
        if ck == 0 {
            continue;
        }
        let mut mon = MPoly::constant(nvars, ck, p);
        for (bit, &z_idx) in z_indices.iter().enumerate() {
            if ((k >> bit) & 1) == 1 {
                mon = mon.mul(&MPoly::var(nvars, z_idx), p);
            }
        }
        close = close.add(&mon, p);
    }
    eqs.push(close);
}

#[derive(Debug, Clone)]
pub struct MsolveMetrics {
    pub solving_degree: u32,
    pub max_rows: u64,
    pub max_cols: u64,
    pub zero_reductions: u64,
    pub elapsed_s: f64,
    pub planted_verified: bool,
}

pub fn run_msolve_f4(
    var_names: &[String],
    p: u64,
    eqs: &[MPoly],
    planted_assignment: Option<&[u64]>,
) -> MsolveMetrics {
    if let Some(sol) = planted_assignment {
        for eq in eqs {
            assert_eq!(
                eq.eval(sol, p),
                0,
                "planted assignment fails input polynomial before msolve"
            );
        }
    }

    let uid = MSOLVE_COUNTER.fetch_add(1, Ordering::Relaxed);
    let pid = std::process::id();
    let dir: PathBuf = std::env::temp_dir().join(format!("auxtorsion_msolve_{}_{}", pid, uid));
    fs::create_dir_all(&dir).expect("create temp dir for msolve");
    let in_path = dir.join("sys.ms");
    let out_path = dir.join("sys.gb");

    let mut content = String::new();
    content.push_str(&var_names.join(","));
    content.push('\n');
    content.push_str(&p.to_string());
    content.push('\n');
    for (idx, eq) in eqs.iter().enumerate() {
        content.push_str(&eq.to_msolve_string(var_names));
        if idx + 1 < eqs.len() {
            content.push(',');
        }
        content.push('\n');
    }
    fs::write(&in_path, &content).expect("write msolve input");

    let output = Command::new("msolve")
        .arg("-f")
        .arg(&in_path)
        .arg("-o")
        .arg(&out_path)
        .arg("-g")
        .arg("2")
        .arg("-v")
        .arg("2")
        .arg("-t")
        .arg("1")
        .output()
        .expect("invoke msolve 0.11.0");

    assert!(
        output.status.success(),
        "msolve exited with non-zero status: {}",
        String::from_utf8_lossy(&output.stderr)
    );

    let log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );

    let mut max_deg = 0u32;
    let mut max_cols = 0u64;
    let mut max_rows = 0u64;
    let mut zero_reductions = 0u64;
    let mut elapsed_s = 0.0f64;

    for line in log.lines() {
        let toks: Vec<&str> = line.split_whitespace().collect();
        // F4 round row: `deg sel pairs rows x cols density new data ...`
        if toks.len() >= 10 && toks[4] == "x" {
            if let (Ok(d), Ok(r), Ok(c)) = (
                toks[0].parse::<u32>(),
                toks[3].parse::<u64>(),
                toks[5].parse::<u64>(),
            ) {
                max_deg = max_deg.max(d);
                if c > max_cols {
                    max_cols = c;
                    max_rows = r;
                }
                if let Ok(zr) = toks[9].parse::<u64>() {
                    zero_reductions += zr;
                }
            }
        }
        if line.contains("overall(elapsed)") {
            for tok in &toks {
                if let Ok(v) = tok.parse::<f64>() {
                    elapsed_s = v;
                    break;
                }
            }
        }
    }

    let gb_txt = fs::read_to_string(&out_path).unwrap_or_default();
    let inconsistent = gb_txt.trim().starts_with("[1]") || gb_txt.contains("\n1\n]");
    let planted_verified = match planted_assignment {
        Some(_) => !inconsistent,
        None => true,
    };

    let _ = fs::remove_dir_all(&dir);

    MsolveMetrics {
        solving_degree: max_deg,
        max_rows,
        max_cols,
        zero_reductions,
        elapsed_s,
        planted_verified,
    }
}

/// Build flat split univariate `MPoly` from a set of roots in `F_p`.
pub fn build_flat_split_mpoly(nvars: usize, var_idx: usize, roots: &[u64], p: u64) -> (Poly, MPoly) {
    let mut ops = OpCounts::default();
    let uni = poly_from_roots(roots, p, &mut ops);
    let mp = MPoly::from_univariate(nvars, var_idx, &uni, p);
    (uni, mp)
}
