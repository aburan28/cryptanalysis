//! Real `msolve 0.11.0` F4 driver with strict per-call wall timeout enforcement,
//! plus exact Weil-descended `S_3` system builders over `boolean` (Panels 1 & 2B)
//! and prime fields `F_p` (Panel 3).

use std::collections::BTreeSet;
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

use crate::fp::{mod_add, mod_mul, mod_sub, FpCurve};
use crate::gf2::{BinCurve, Gf2n};

#[derive(Clone, Debug)]
pub struct MsolveRun {
    pub label: String,
    pub num_vars: usize,
    pub num_eqs: usize,
    pub input_max_deg: usize,
    pub gb_size: usize,
    pub peak_rows: usize,
    pub peak_cols: usize,
    pub peak_cells: u64,
    pub d_f4: u16,
    pub wall_ms: f64,
    pub censored: bool,
    pub output_text: String,
}

/// Execute real `msolve 0.11.0` with `-g 2 -v 2 -t 1` and strict `timeout_ms` wall cap.
pub fn run_msolve(
    label: &str,
    input_body: &str,
    num_vars: usize,
    num_eqs: usize,
    input_max_deg: usize,
    timeout_ms: u64,
) -> MsolveRun {
    let pid = std::process::id();
    let safe_lbl: String = label
        .chars()
        .map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' })
        .collect();
    let in_path = format!("/tmp/bpnqc_ms_{pid}_{safe_lbl}.ms");
    let out_path = format!("/tmp/bpnqc_ms_{pid}_{safe_lbl}.out");
    std::fs::write(&in_path, input_body).expect("write msolve input file");

    let t0 = Instant::now();
    let mut child = Command::new("msolve")
        .args(["-f", &in_path, "-o", &out_path, "-g", "2", "-v", "2", "-t", "1"])
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("failed to spawn msolve 0.11.0");

    let deadline = Duration::from_millis(timeout_ms);
    let mut censored = false;
    loop {
        match child.try_wait().expect("try_wait msolve") {
            Some(_) => break,
            None => {
                if t0.elapsed() >= deadline {
                    let _ = child.kill();
                    let _ = child.wait();
                    censored = true;
                    break;
                }
                std::thread::sleep(Duration::from_millis(5));
            }
        }
    }
    let wall_ms = t0.elapsed().as_secs_f64() * 1000.0;
    let output = child.wait_with_output().expect("collect msolve output");
    let combined_log = format!(
        "{}\n{}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    let out_text = if !censored {
        std::fs::read_to_string(&out_path).unwrap_or_default()
    } else {
        String::new()
    };
    let _ = std::fs::remove_file(&in_path);
    let _ = std::fs::remove_file(&out_path);

    let mut gb_size = 0usize;
    let mut peak_rows = 0usize;
    let mut peak_cols = 0usize;
    let mut d_f4 = input_max_deg as u16;
    for line in combined_log.lines() {
        let tr = line.trim();
        if let Some(rest) = tr.strip_prefix("size of basis") {
            if let Ok(v) = rest.trim().parse::<usize>() {
                gb_size = v;
            }
        }
        if let Some(rest) = tr.strip_prefix("max. matrix data") {
            let parts: Vec<&str> = rest.split_whitespace().collect();
            if parts.len() >= 3 && parts[1] == "x" {
                peak_rows = parts[0].parse().unwrap_or(0);
                peak_cols = parts[2].parse().unwrap_or(0);
            }
        }
        // Step lines look like: "<deg>  <pairs>  ...  <rows> x <cols>"
        let toks: Vec<&str> = tr.split_whitespace().collect();
        if toks.len() >= 6 && toks.contains(&"x") {
            if let Ok(deg) = toks[0].parse::<u16>() {
                if deg > d_f4 && deg <= 256 {
                    d_f4 = deg;
                }
            }
        }
    }
    // If msolve reduced purely linear system without step table, record at least 1 x num_vars
    if !censored && peak_rows == 0 && gb_size > 0 {
        peak_rows = num_eqs;
        peak_cols = num_vars + 1;
    }
    let peak_cells = (peak_rows as u64) * (peak_cols as u64);
    MsolveRun {
        label: label.to_string(),
        num_vars,
        num_eqs,
        input_max_deg,
        gb_size,
        peak_rows,
        peak_cols,
        peak_cells,
        d_f4,
        wall_ms,
        censored,
        output_text: out_text,
    }
}

/// Boolean polynomial over `F_2[z_0, ..., z_{m-1}] / (z_i^2 + z_i)`, represented as sorted
/// list of squarefree monomial bitmasks (`u32`, supporting up to 32 Boolean variables).
#[derive(Clone, Debug, Default)]
pub struct BoolPoly {
    pub terms: BTreeSet<u32>,
}

impl BoolPoly {
    pub fn zero() -> Self {
        Self { terms: BTreeSet::new() }
    }

    pub fn from_const(c: bool) -> Self {
        let mut p = Self::zero();
        if c {
            p.terms.insert(0);
        }
        p
    }

    pub fn var(idx: usize) -> Self {
        assert!(idx < 32);
        let mut p = Self::zero();
        p.terms.insert(1u32 << idx);
        p
    }

    pub fn add_assign(&mut self, other: &Self) {
        for &m in &other.terms {
            if !self.terms.remove(&m) {
                self.terms.insert(m);
            }
        }
    }

    pub fn add(&self, other: &Self) -> Self {
        let mut out = self.clone();
        out.add_assign(other);
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mut out = Self::zero();
        for &m1 in &self.terms {
            for &m2 in &other.terms {
                let prod = m1 | m2; // Boolean ring: x_i^2 = x_i!
                if !out.terms.remove(&prod) {
                    out.terms.insert(prod);
                }
            }
        }
        out
    }

    pub fn max_deg(&self) -> usize {
        self.terms.iter().map(|&m| m.count_ones() as usize).max().unwrap_or(0)
    }

    pub fn to_msolve_str(&self, var_names: &[String]) -> String {
        if self.terms.is_empty() {
            return "0".to_string();
        }
        let mut parts = Vec::with_capacity(self.terms.len());
        for &m in &self.terms {
            if m == 0 {
                parts.push("1".to_string());
            } else {
                let mut facs = Vec::new();
                for (i, name) in var_names.iter().enumerate() {
                    if ((m >> i) & 1) == 1 {
                        facs.push(name.as_str());
                    }
                }
                parts.push(facs.join("*"));
            }
        }
        parts.join(" + ")
    }
}

/// Element of `GF(2^n)` whose `n` bit coordinates are Boolean polynomials.
#[derive(Clone, Debug)]
pub struct SymGf2n {
    pub coords: Vec<BoolPoly>,
}

impl SymGf2n {
    pub fn from_const(n: usize, val: u32) -> Self {
        let mut coords = Vec::with_capacity(n);
        for i in 0..n {
            coords.push(BoolPoly::from_const(((val >> i) & 1) == 1));
        }
        Self { coords }
    }

    /// Symbolic linear combination `sum_{j=0}^{k-1} z_{var_offset + j} * basis[j]`.
    pub fn from_subspace(n: usize, basis: &[u32], var_offset: usize) -> Self {
        let mut coords = vec![BoolPoly::zero(); n];
        for (j, &b) in basis.iter().enumerate() {
            let vj = BoolPoly::var(var_offset + j);
            for (bit, coord) in coords.iter_mut().enumerate() {
                if ((b >> bit) & 1) == 1 {
                    coord.add_assign(&vj);
                }
            }
        }
        Self { coords }
    }

    pub fn add(&self, other: &Self) -> Self {
        let coords = self
            .coords
            .iter()
            .zip(&other.coords)
            .map(|(a, b)| a.add(b))
            .collect();
        Self { coords }
    }

    /// Exact symbolic multiplication in `GF(2^n)` using `field.mul(1<<i, 1<<j)`.
    pub fn mul(&self, other: &Self, field: &Gf2n) -> Self {
        let n = field.n as usize;
        let mut out = vec![BoolPoly::zero(); n];
        for i in 0..n {
            if self.coords[i].terms.is_empty() {
                continue;
            }
            for j in 0..n {
                if other.coords[j].terms.is_empty() {
                    continue;
                }
                let prod_bp = self.coords[i].mul(&other.coords[j]);
                if prod_bp.terms.is_empty() {
                    continue;
                }
                let basis_prod = field.mul(1u32 << i, 1u32 << j);
                for (bit, dst) in out.iter_mut().enumerate() {
                    if ((basis_prod >> bit) & 1) == 1 {
                        dst.add_assign(&prod_bp);
                    }
                }
            }
        }
        Self { coords: out }
    }

    /// Exact Frobenius squaring in `GF(2^n)`: purely `F_2`-linear in Boolean coordinates!
    pub fn sq(&self, field: &Gf2n) -> Self {
        let n = field.n as usize;
        let mut out = vec![BoolPoly::zero(); n];
        for i in 0..n {
            if self.coords[i].terms.is_empty() {
                continue;
            }
            let sq_ei = field.sq(1u32 << i);
            for (bit, dst) in out.iter_mut().enumerate() {
                if ((sq_ei >> bit) & 1) == 1 {
                    dst.add_assign(&self.coords[i]);
                }
            }
        }
        Self { coords: out }
    }

    /// Exact trace `Tr(self) in BoolPoly`.
    pub fn trace(&self, field: &Gf2n) -> BoolPoly {
        let mut acc = BoolPoly::zero();
        for (i, c) in self.coords.iter().enumerate() {
            if ((field.trace_mask >> i) & 1) == 1 {
                acc.add_assign(c);
            }
        }
        acc
    }
}

/// Build `msolve` Boolean input for **Panel 1 True Subfield** symmetric Weil-descended `S_3`:
/// Because `V = F_{2^k}` is multiplicatively closed, `u = x1 + x2 in V` and `v = x1*x2 in V`
/// linearize `S_3(x1, x2, xR) = v^2 + xR^2 u^2 + xR v + b = 0` into `n = 2k` **degree-1** Boolean eqs!
pub fn build_true_subfield_s3_boolean(
    curve: &BinCurve,
    subfield_basis: &[u32],
    x_r: u32,
) -> (String, usize, usize, usize) {
    let n = curve.field.n as usize;
    let k = subfield_basis.len();
    let num_vars = 2 * k;
    let var_names: Vec<String> = (0..k)
        .map(|i| format!("u{i}"))
        .chain((0..k).map(|i| format!("v{i}")))
        .collect();

    let u = SymGf2n::from_subspace(n, subfield_basis, 0);
    let v = SymGf2n::from_subspace(n, subfield_basis, k);
    let xr = SymGf2n::from_const(n, x_r);
    let xr2 = SymGf2n::from_const(n, curve.field.sq(x_r));
    let b = SymGf2n::from_const(n, curve.b);

    let v2 = v.sq(&curve.field);
    let u2 = u.sq(&curve.field);
    let t2 = xr2.mul(&u2, &curve.field);
    let t3 = xr.mul(&v, &curve.field);
    let s3 = v2.add(&t2).add(&t3).add(&b);

    let mut eq_strs = Vec::new();
    let mut max_deg = 0usize;
    for eq in &s3.coords {
        if !eq.terms.is_empty() {
            max_deg = max_deg.max(eq.max_deg());
            eq_strs.push(eq.to_msolve_str(&var_names));
        }
    }
    let body = format!("{}\nboolean\n{}\n", var_names.join(", "), eq_strs.join(",\n"));
    (body, num_vars, eq_strs.len(), max_deg)
}

/// Parse unique or affine Boolean solution `(u, v)` from `msolve -g 2` reduced GB of linear system.
/// For a unique Boolean point `(z_0, ..., z_{m-1})`, msolve outputs `[z_{m-1}+c_{m-1}, ..., z_0+c_0]`.
pub fn parse_linear_boolean_solutions(
    gb_text: &str,
    subfield_basis: &[u32],
    curve: &BinCurve,
) -> Vec<(u32, u32)> {
    let k = subfield_basis.len();
    let num_vars = 2 * k;
    let var_names: Vec<String> = (0..k)
        .map(|i| format!("u{i}"))
        .chain((0..k).map(|i| format!("v{i}")))
        .collect();
    // Extract bracketed GB list
    let start = match gb_text.find('[') {
        Some(i) => i + 1,
        None => return Vec::new(),
    };
    let end = match gb_text.rfind(']') {
        Some(i) => i,
        None => return Vec::new(),
    };
    let inner = gb_text[start..end].trim();
    if inner == "1" || inner.is_empty() {
        return Vec::new();
    }
    // Parse each linear equation in GB into (mask, rhs_bit)
    let mut eqs: Vec<(u32, u32)> = Vec::new();
    for raw in inner.split(',') {
        let poly = raw.trim();
        if poly.is_empty() {
            continue;
        }
        let mut mask = 0u32;
        let mut rhs = 0u32;
        for term in poly.split('+') {
            let t = term.trim();
            let t = t.strip_prefix("1*").unwrap_or(t);
            if t == "1" {
                rhs ^= 1;
            } else {
                // strip ^1 if present
                let vname = t.strip_suffix("^1").unwrap_or(t);
                if let Some(pos) = var_names.iter().position(|vn| vn == vname) {
                    mask ^= 1u32 << pos;
                } else {
                    // Non-linear term => shouldn't happen for true subfield linear GB
                    return Vec::new();
                }
            }
        }
        eqs.push((mask, rhs));
    }
    // Solve small GF(2) linear system for all solutions (usually 1 unique (u,v), at most 2)
    let mut piv_rows: Vec<(u32, u32, usize)> = Vec::new();
    for (mut m, mut r) in eqs {
        for &(pm, pr, pcol) in &piv_rows {
            if ((m >> pcol) & 1) == 1 {
                m ^= pm;
                r ^= pr;
            }
        }
        if m == 0 {
            if r != 0 {
                return Vec::new();
            }
            continue;
        }
        let pcol = m.trailing_zeros() as usize;
        for (pm, pr, _) in &mut piv_rows {
            if ((*pm >> pcol) & 1) == 1 {
                *pm ^= m;
                *pr ^= r;
            }
        }
        piv_rows.push((m, r, pcol));
    }
    let mut is_pivot = vec![false; num_vars];
    for &(_, _, pcol) in &piv_rows {
        is_pivot[pcol] = true;
    }
    let free_vars: Vec<usize> = (0..num_vars).filter(|&i| !is_pivot[i]).collect();
    if free_vars.len() > 8 {
        return Vec::new();
    }
    let mut pairs = Vec::new();
    for assign in 0..(1usize << free_vars.len()) {
        let mut bits = 0u32;
        for (idx, &fv) in free_vars.iter().enumerate() {
            if ((assign >> idx) & 1) == 1 {
                bits |= 1u32 << fv;
            }
        }
        for &(pm, pr, pcol) in &piv_rows {
            let other = pm & !(1u32 << pcol);
            let val = (other & bits).count_ones() & 1 ^ pr;
            if val == 1 {
                bits |= 1u32 << pcol;
            }
        }
        let mut u = 0u32;
        let mut v = 0u32;
        for (j, &b) in subfield_basis.iter().enumerate() {
            if ((bits >> j) & 1) == 1 {
                u ^= b;
            }
            if ((bits >> (k + j)) & 1) == 1 {
                v ^= b;
            }
        }
        // Recover x1, x2 in F_{2^k} from X^2 + u X + v = 0
        let roots = curve.field.solve_quadratic_eq(u, v);
        if roots.len() == 2 {
            let (x1, x2) = (roots[0].min(roots[1]), roots[0].max(roots[1]));
            // Check membership in subfield_basis span (automatically holds iff x1^{2^k} == x1)
            let mut x1p = x1;
            for _ in 0..k {
                x1p = curve.field.sq(x1p);
            }
            if x1p == x1 {
                pairs.push((x1, x2));
            }
        } else if roots.len() == 1 && u == 0 {
            let x1 = roots[0];
            let mut x1p = x1;
            for _ in 0..k {
                x1p = curve.field.sq(x1p);
            }
            if x1p == x1 {
                pairs.push((x1, x1));
            }
        }
    }
    pairs.sort();
    pairs.dedup();
    pairs
}

/// Build `msolve` Boolean input for raw subspace Weil-descended `S_3(x1, x2, xR) = 0`
/// with `x1, x2 in V` (`2k` Boolean variables, dense quadratic equations).
pub fn build_subspace_s3_boolean(
    curve: &BinCurve,
    basis: &[u32],
    x_r: u32,
) -> (String, usize, usize, usize) {
    let n = curve.field.n as usize;
    let k = basis.len();
    let num_vars = 2 * k;
    let var_names: Vec<String> = (0..k)
        .map(|i| format!("a{i}"))
        .chain((0..k).map(|i| format!("c{i}")))
        .collect();

    let x1 = SymGf2n::from_subspace(n, basis, 0);
    let x2 = SymGf2n::from_subspace(n, basis, k);
    let xr = SymGf2n::from_const(n, x_r);
    let xr2 = SymGf2n::from_const(n, curve.field.sq(x_r));
    let b = SymGf2n::from_const(n, curve.b);

    let x1x2 = x1.mul(&x2, &curve.field);
    let x1x2_sq = x1x2.sq(&curve.field);
    let sum_sq = x1.sq(&curve.field).add(&x2.sq(&curve.field));
    let s3 = x1x2_sq
        .add(&xr2.mul(&sum_sq, &curve.field))
        .add(&xr.mul(&x1x2, &curve.field))
        .add(&b);

    let mut eq_strs = Vec::new();
    let mut max_deg = 0usize;
    for eq in &s3.coords {
        if !eq.terms.is_empty() {
            max_deg = max_deg.max(eq.max_deg());
            eq_strs.push(eq.to_msolve_str(&var_names));
        }
    }
    let body = format!("{}\nboolean\n{}\n", var_names.join(", "), eq_strs.join(",\n"));
    (body, num_vars, eq_strs.len(), max_deg)
}

/// Build `msolve` Boolean input for **`Tr(x^3) = 0` non-linearized membership** over a
/// `(k + 1)`-dimensional ambient subspace (so `|V| ~ 2^k` matches `V_lin`!).
pub fn build_trace_cube_s3_boolean(
    curve: &BinCurve,
    basis_kp1: &[u32],
    x_r: u32,
) -> (String, usize, usize, usize) {
    let n = curve.field.n as usize;
    let k1 = basis_kp1.len();
    let num_vars = 2 * k1;
    let var_names: Vec<String> = (0..k1)
        .map(|i| format!("a{i}"))
        .chain((0..k1).map(|i| format!("c{i}")))
        .collect();

    let x1 = SymGf2n::from_subspace(n, basis_kp1, 0);
    let x2 = SymGf2n::from_subspace(n, basis_kp1, k1);
    let xr = SymGf2n::from_const(n, x_r);
    let xr2 = SymGf2n::from_const(n, curve.field.sq(x_r));
    let b = SymGf2n::from_const(n, curve.b);

    let x1x2 = x1.mul(&x2, &curve.field);
    let x1x2_sq = x1x2.sq(&curve.field);
    let sum_sq = x1.sq(&curve.field).add(&x2.sq(&curve.field));
    let s3 = x1x2_sq
        .add(&xr2.mul(&sum_sq, &curve.field))
        .add(&xr.mul(&x1x2, &curve.field))
        .add(&b);

    // Non-linearized cubic trace constraints: Tr(x1^3) = 0 and Tr(x2^3) = 0 (degree 2 in Boolean ring? Wait:
    // x1^3 = x1^2 * x1 is quadratic in Boolean ring; x1^7 = x1^4 * x1^2 * x1 is CUBIC!)
    // Use Tr(x^7) = 0 (d=7 is in our preregistered trace_power_exponents [3,5,7,9,15]) so it's genuine degree 3!
    let x1_2 = x1.sq(&curve.field);
    let x1_4 = x1_2.sq(&curve.field);
    let x1_7 = x1.mul(&x1_2, &curve.field).mul(&x1_4, &curve.field);
    let tr1 = x1_7.trace(&curve.field);

    let x2_2 = x2.sq(&curve.field);
    let x2_4 = x2_2.sq(&curve.field);
    let x2_7 = x2.mul(&x2_2, &curve.field).mul(&x2_4, &curve.field);
    let tr2 = x2_7.trace(&curve.field);

    let mut eq_strs = Vec::new();
    let mut max_deg = 0usize;
    for eq in s3.coords.iter().chain([&tr1, &tr2]) {
        if !eq.terms.is_empty() {
            max_deg = max_deg.max(eq.max_deg());
            eq_strs.push(eq.to_msolve_str(&var_names));
        }
    }
    let body = format!("{}\nboolean\n{}\n", var_names.join(", "), eq_strs.join(",\n"));
    (body, num_vars, eq_strs.len(), max_deg)
}

/// Build `msolve` Boolean input for **Rational Correspondence `x_i = (t_i^2 + c1) / (t_i + c2)`**
/// over `t_1, t_2 in V_lin`, clearing denominators `Q(t_1)^2 Q(t_2)^2 S_3(P(t_1)/Q(t_1), P(t_2)/Q(t_2), xR) = 0`.
pub fn build_rational_corresp_s3_boolean(
    curve: &BinCurve,
    basis: &[u32],
    c1: u32,
    c2: u32,
    x_r: u32,
) -> (String, usize, usize, usize) {
    let n = curve.field.n as usize;
    let k = basis.len();
    let num_vars = 2 * k;
    let var_names: Vec<String> = (0..k)
        .map(|i| format!("t{i}"))
        .chain((0..k).map(|i| format!("s{i}")))
        .collect();

    let t1 = SymGf2n::from_subspace(n, basis, 0);
    let t2 = SymGf2n::from_subspace(n, basis, k);
    let c1s = SymGf2n::from_const(n, c1);
    let c2s = SymGf2n::from_const(n, c2);
    let xr = SymGf2n::from_const(n, x_r);
    let xr2 = SymGf2n::from_const(n, curve.field.sq(x_r));
    let b = SymGf2n::from_const(n, curve.b);

    // P(t) = t^2 + c1 (linear in Boolean!), Q(t) = t + c2 (linear in Boolean!).
    // Cleared S_3: P1^2 P2^2 + xR^2 (P1^2 Q2^2 + P2^2 Q1^2) + xR P1 Q1 P2 Q2 + b Q1^2 Q2^2 = 0
    // Note: P1*Q1 has degree 2, P2*Q2 has degree 2 => P1*Q1*P2*Q2 has degree 4 in Boolean ring!
    let p1 = t1.sq(&curve.field).add(&c1s);
    let q1 = t1.add(&c2s);
    let p2 = t2.sq(&curve.field).add(&c1s);
    let q2 = t2.add(&c2s);

    let p1_2 = p1.sq(&curve.field);
    let q1_2 = q1.sq(&curve.field);
    let p2_2 = p2.sq(&curve.field);
    let q2_2 = q2.sq(&curve.field);

    let p1q1 = p1.mul(&q1, &curve.field);
    let p2q2 = p2.mul(&q2, &curve.field);

    let term1 = p1_2.mul(&p2_2, &curve.field);
    let term2 = xr2.mul(&p1_2.mul(&q2_2, &curve.field).add(&p2_2.mul(&q1_2, &curve.field)), &curve.field);
    let term3 = xr.mul(&p1q1.mul(&p2q2, &curve.field), &curve.field);
    let term4 = b.mul(&q1_2.mul(&q2_2, &curve.field), &curve.field);
    let cleared = term1.add(&term2).add(&term3).add(&term4);

    let mut eq_strs = Vec::new();
    let mut max_deg = 0usize;
    for eq in &cleared.coords {
        if !eq.terms.is_empty() {
            max_deg = max_deg.max(eq.max_deg());
            eq_strs.push(eq.to_msolve_str(&var_names));
        }
    }
    let body = format!("{}\nboolean\n{}\n", var_names.join(", "), eq_strs.join(",\n"));
    (body, num_vars, eq_strs.len(), max_deg)
}

/// Build `msolve` input over prime field `F_p` encoding `S_3(x1, x2, xR) = 0` directly with
/// algebraic membership `P_B(x1) = 0, P_B(x2) = 0`.
pub fn build_fp_s3_membership(
    curve: &FpCurve,
    x_r: u64,
    vanishing_poly: &[u64],
) -> (String, usize, usize, usize) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    // S_3(x1, x2, xR) = (x1 - x2)^2 xR^2 - 2((x1 + x2)(x1 x2 + A) + 2B) xR + (x1 x2 - A)^2 - 4B(x1 + x2)
    // Expand coefficients of monomials x1^i x2^j mod p:
    let xr2 = mod_mul(x_r, x_r, p);
    let two_xr = mod_mul(2, x_r, p);
    let c_22 = 1u64; // x1^2 x2^2
    let c_21 = mod_sub(0, two_xr, p);
    let c_12 = c_21;
    let c_20 = xr2;
    let c_02 = xr2;
    let c_11 = mod_sub(mod_sub(0, mod_mul(2, xr2, p), p), mod_mul(2, a, p), p);
    let c_10 = mod_sub(mod_sub(0, mod_mul(two_xr, a, p), p), mod_mul(4, b, p), p);
    let c_01 = c_10;
    let c_00 = mod_sub(mod_mul(a, a, p), mod_mul(4, mod_mul(b, x_r, p), p), p);

    let s3_str = format!(
        "{c_22}*x1^2*x2^2 + {c_21}*x1^2*x2 + {c_12}*x1*x2^2 + {c_20}*x1^2 + {c_02}*x2^2 + {c_11}*x1*x2 + {c_10}*x1 + {c_01}*x2 + {c_00}"
    );
    let fmt_uni = |var: &str| -> String {
        let mut terms = Vec::new();
        for (deg, &c) in vanishing_poly.iter().enumerate().rev() {
            if c == 0 {
                continue;
            }
            if deg == 0 {
                terms.push(format!("{c}"));
            } else if deg == 1 {
                terms.push(format!("{c}*{var}"));
            } else {
                terms.push(format!("{c}*{var}^{deg}"));
            }
        }
        terms.join(" + ")
    };
    let pb1 = fmt_uni("x1");
    let pb2 = fmt_uni("x2");
    let max_deg = (vanishing_poly.len() - 1).max(4);
    let body = format!("x1, x2\n{p}\n{s3_str},\n{pb1},\n{pb2}\n");
    (body, 2, 3, max_deg)
}

/// Build `msolve` input over prime field `F_p` encoding **Dickson-3 correspondence**
/// `x1 = D_3(t1, a_d) = t1^3 - 3 a_d t1`, `x2 = D_3(t2, a_d)` with `S_3(x1, x2, xR) = 0`
/// and `P_I(t1) = 0, P_I(t2) = 0`.
pub fn build_fp_s3_dickson_corresp(
    curve: &FpCurve,
    x_r: u64,
    a_d: u64,
    vanishing_t: &[u64],
) -> (String, usize, usize, usize) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let xr2 = mod_mul(x_r, x_r, p);
    let two_xr = mod_mul(2, x_r, p);
    let c_21 = mod_sub(0, two_xr, p);
    let c_11 = mod_sub(mod_sub(0, mod_mul(2, xr2, p), p), mod_mul(2, a, p), p);
    let c_10 = mod_sub(mod_sub(0, mod_mul(two_xr, a, p), p), mod_mul(4, b, p), p);
    let c_00 = mod_sub(mod_mul(a, a, p), mod_mul(4, mod_mul(b, x_r, p), p), p);
    let s3_str = format!(
        "1*x1^2*x2^2 + {c_21}*x1^2*x2 + {c_21}*x1*x2^2 + {xr2}*x1^2 + {xr2}*x2^2 + {c_11}*x1*x2 + {c_10}*x1 + {c_10}*x2 + {c_00}"
    );
    let neg_3a = mod_sub(0, mod_mul(3, a_d, p), p);
    let neg_1 = p - 1;
    let d1 = format!("t1^3 + {neg_3a}*t1 + {neg_1}*x1");
    let d2 = format!("t2^3 + {neg_3a}*t2 + {neg_1}*x2");
    let fmt_uni = |var: &str| -> String {
        let mut terms = Vec::new();
        for (deg, &c) in vanishing_t.iter().enumerate().rev() {
            if c == 0 {
                continue;
            }
            if deg == 0 {
                terms.push(format!("{c}"));
            } else if deg == 1 {
                terms.push(format!("{c}*{var}"));
            } else {
                terms.push(format!("{c}*{var}^{deg}"));
            }
        }
        terms.join(" + ")
    };
    let pt1 = fmt_uni("t1");
    let pt2 = fmt_uni("t2");
    let max_deg = (vanishing_t.len() - 1).max(4);
    let body = format!("x1, x2, t1, t2\n{p}\n{s3_str},\n{d1},\n{d2},\n{pt1},\n{pt2}\n");
    (body, 4, 5, max_deg)
}

/// Build `msolve` input over prime field `F_p` encoding **Power-Residue correspondence**
/// `x1^3 = u1`, `x2^3 = u2`, `P_S(u1) = 0, P_S(u2) = 0`, coupled with `S_3(x1, x2, xR) = 0`.
pub fn build_fp_s3_power_residue_corresp(
    curve: &FpCurve,
    x_r: u64,
    vanishing_u: &[u64],
) -> (String, usize, usize, usize) {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let xr2 = mod_mul(x_r, x_r, p);
    let two_xr = mod_mul(2, x_r, p);
    let c_21 = mod_sub(0, two_xr, p);
    let c_11 = mod_sub(mod_sub(0, mod_mul(2, xr2, p), p), mod_mul(2, a, p), p);
    let c_10 = mod_sub(mod_sub(0, mod_mul(two_xr, a, p), p), mod_mul(4, b, p), p);
    let c_00 = mod_sub(mod_mul(a, a, p), mod_mul(4, mod_mul(b, x_r, p), p), p);
    let s3_str = format!(
        "1*x1^2*x2^2 + {c_21}*x1^2*x2 + {c_21}*x1*x2^2 + {xr2}*x1^2 + {xr2}*x2^2 + {c_11}*x1*x2 + {c_10}*x1 + {c_10}*x2 + {c_00}"
    );
    let neg_1 = p - 1;
    let e1 = format!("x1^3 + {neg_1}*u1");
    let e2 = format!("x2^3 + {neg_1}*u2");
    let fmt_uni = |var: &str| -> String {
        let mut terms = Vec::new();
        for (deg, &c) in vanishing_u.iter().enumerate().rev() {
            if c == 0 {
                continue;
            }
            if deg == 0 {
                terms.push(format!("{c}"));
            } else if deg == 1 {
                terms.push(format!("{c}*{var}"));
            } else {
                terms.push(format!("{c}*{var}^{deg}"));
            }
        }
        terms.join(" + ")
    };
    let pu1 = fmt_uni("u1");
    let pu2 = fmt_uni("u2");
    let max_deg = (vanishing_u.len() - 1).max(4);
    let body = format!("x1, x2, u1, u2\n{p}\n{s3_str},\n{e1},\n{e2},\n{pu1},\n{pu2}\n");
    (body, 4, 5, max_deg)
}

/// Also verify `S_3` over `F_p` satisfies `S_3(x1, x2, x3) == 0` for collinear points.
pub fn eval_fp_s3(curve: &FpCurve, x1: u64, x2: u64, x3: u64) -> u64 {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let d12 = mod_sub(x1, x2, p);
    let t1 = mod_mul(mod_mul(d12, d12, p), mod_mul(x3, x3, p), p);
    let x1p2 = mod_add(x1, x2, p);
    let x1m2 = mod_mul(x1, x2, p);
    let inner = mod_add(mod_mul(x1p2, mod_add(x1m2, a, p), p), mod_mul(2, b, p), p);
    let t2 = mod_mul(mod_mul(2, inner, p), x3, p);
    let d3 = mod_sub(x1m2, a, p);
    let t3 = mod_mul(d3, d3, p);
    let t4 = mod_mul(mod_mul(4, b, p), x1p2, p);
    mod_sub(mod_add(mod_sub(t1, t2, p), t3, p), t4, p)
}
