#![forbid(unsafe_code)]

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Seed Manifest Loader
// ============================================================================

#[derive(Clone, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }

    pub fn range(&mut self, lo: u64, hi_excl: u64) -> u64 {
        debug_assert!(lo < hi_excl);
        let span = hi_excl - lo;
        lo + (self.next_u64() % span)
    }

    pub fn nonzero_fp(&mut self, p: u64) -> u64 {
        self.range(1, p)
    }
}

#[derive(Clone, Debug)]
pub struct SeedConfig {
    pub panel1_prime_gen: u64,
    pub panel1_r1_pencils: u64,
    pub panel1_r2_pencils: u64,
    pub panel2_add_dlp: u64,
    pub panel2_hfe_sym: u64,
    pub panel3_curve_gen: u64,
    pub panel3a_s3_targets: u64,
    pub panel3b_hankel_targets: u64,
    pub panel4_rho_targets: u64,
    pub panel4_rho_walks: u64,
    pub panel12_prime_bits: Vec<u32>,
    pub panel34_curve_bits: Vec<u32>,
    pub r1_n: usize,
    pub r1_k: usize,
    pub r2_n: usize,
    pub r2_k: usize,
    pub hfe_n: usize,
    pub hfe_k: usize,
    pub add_dlp_n: usize,
    pub add_dlp_k: usize,
    pub s3_targets_per_curve: usize,
    pub hankel_dims: Vec<usize>,
    pub ec_pencil_n: usize,
    pub ec_pencil_k: usize,
    pub blowup_dims: Vec<usize>,
    pub rho_walk_width: usize,
    pub rho_targets_per_curve: usize,
}

fn extract_u64_key(json: &str, key: &str) -> Result<u64, String> {
    let pat = format!("\"{key}\"");
    let pos = json
        .find(&pat)
        .ok_or_else(|| format!("missing JSON key {key}"))?;
    let after = &json[pos + pat.len()..];
    let colon = after
        .find(':')
        .ok_or_else(|| format!("missing colon after {key}"))?;
    let rest = after[colon + 1..].trim_start();
    let end = rest
        .find(|c: char| !c.is_ascii_digit())
        .unwrap_or(rest.len());
    rest[..end]
        .parse::<u64>()
        .map_err(|e| format!("failed to parse u64 for {key}: {e}"))
}

fn extract_u64_array(json: &str, key: &str) -> Result<Vec<u64>, String> {
    let pat = format!("\"{key}\"");
    let pos = json
        .find(&pat)
        .ok_or_else(|| format!("missing JSON array key {key}"))?;
    let after = &json[pos + pat.len()..];
    let lb = after
        .find('[')
        .ok_or_else(|| format!("missing '[' for {key}"))?;
    let rb = after[lb..]
        .find(']')
        .ok_or_else(|| format!("missing ']' for {key}"))?;
    let inner = &after[lb + 1..lb + rb];
    let mut out = Vec::new();
    for tok in inner.split(',') {
        let t = tok.trim();
        if !t.is_empty() {
            out.push(
                t.parse::<u64>()
                    .map_err(|e| format!("bad integer '{t}' in {key}: {e}"))?,
            );
        }
    }
    Ok(out)
}

impl SeedConfig {
    pub fn from_json(json: &str) -> Result<Self, String> {
        Ok(Self {
            panel1_prime_gen: extract_u64_key(json, "panel1_prime_gen")?,
            panel1_r1_pencils: extract_u64_key(json, "panel1_r1_pencils")?,
            panel1_r2_pencils: extract_u64_key(json, "panel1_r2_pencils")?,
            panel2_add_dlp: extract_u64_key(json, "panel2_add_dlp")?,
            panel2_hfe_sym: extract_u64_key(json, "panel2_hfe_sym")?,
            panel3_curve_gen: extract_u64_key(json, "panel3_curve_gen")?,
            panel3a_s3_targets: extract_u64_key(json, "panel3a_s3_targets")?,
            panel3b_hankel_targets: extract_u64_key(json, "panel3b_hankel_targets")?,
            panel4_rho_targets: extract_u64_key(json, "panel4_rho_targets")?,
            panel4_rho_walks: extract_u64_key(json, "panel4_rho_walks")?,
            panel12_prime_bits: extract_u64_array(json, "panel12_prime_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            panel34_curve_bits: extract_u64_array(json, "panel34_curve_bits")?
                .into_iter()
                .map(|x| x as u32)
                .collect(),
            r1_n: extract_u64_key(json, "r1_n")? as usize,
            r1_k: extract_u64_key(json, "r1_k")? as usize,
            r2_n: extract_u64_key(json, "r2_n")? as usize,
            r2_k: extract_u64_key(json, "r2_k")? as usize,
            hfe_n: extract_u64_key(json, "hfe_n")? as usize,
            hfe_k: extract_u64_key(json, "hfe_k")? as usize,
            add_dlp_n: extract_u64_key(json, "add_dlp_n")? as usize,
            add_dlp_k: extract_u64_key(json, "add_dlp_k")? as usize,
            s3_targets_per_curve: extract_u64_key(json, "s3_targets_per_curve")? as usize,
            hankel_dims: extract_u64_array(json, "hankel_dims")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            ec_pencil_n: extract_u64_key(json, "ec_pencil_n")? as usize,
            ec_pencil_k: extract_u64_key(json, "ec_pencil_k")? as usize,
            blowup_dims: extract_u64_array(json, "blowup_dims")?
                .into_iter()
                .map(|x| x as usize)
                .collect(),
            rho_walk_width: extract_u64_key(json, "rho_walk_width")? as usize,
            rho_targets_per_curve: extract_u64_key(json, "rho_targets_per_curve")? as usize,
        })
    }
}

// ============================================================================
// 2. Counted Prime-Field Arithmetic F_p
// ============================================================================

#[derive(Clone, Copy, Debug, Default)]
pub struct OpCounter {
    pub fmul: u64,
    pub finv: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fmul + 30 * self.finv
    }
}

#[inline]
pub fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = u128::from(a) + u128::from(b);
    (s % u128::from(p)) as u64
}

#[inline]
pub fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        p - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 {
        0
    } else {
        p - a
    }
}

#[inline]
pub fn fp_mul_raw(a: u64, b: u64, p: u64) -> u64 {
    ((u128::from(a) * u128::from(b)) % u128::from(p)) as u64
}

#[inline]
pub fn fp_mul(a: u64, b: u64, p: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fmul += 1;
    fp_mul_raw(a, b, p)
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if (exp & 1) == 1 {
            acc = fp_mul_raw(acc, base, p);
        }
        base = fp_mul_raw(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv_raw(a: u64, p: u64) -> u64 {
    debug_assert!(a != 0 && a < p);
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = i128::from(p);
    let mut new_r: i128 = i128::from(a);
    while new_r != 0 {
        let q = r / new_r;
        let tmp_t = t - q * new_t;
        t = new_t;
        new_t = tmp_t;
        let tmp_r = r - q * new_r;
        r = new_r;
        new_r = tmp_r;
    }
    debug_assert!(r == 1);
    if t < 0 {
        t += i128::from(p);
    }
    t as u64
}

#[inline]
pub fn fp_inv(a: u64, p: u64, ctr: &mut OpCounter) -> u64 {
    ctr.finv += 1;
    fp_inv_raw(a, p)
}

pub fn legendre_symbol(a: u64, p: u64) -> i8 {
    let r = a % p;
    if r == 0 {
        return 0;
    }
    let e = fp_pow_raw(r, (p - 1) / 2, p);
    if e == 1 {
        1
    } else {
        -1
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &sp in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == sp {
            return true;
        }
        if n.is_multiple_of(sp) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    'outer: for &a in &bases {
        if a >= n {
            continue;
        }
        let mut x = fp_pow_raw(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = fp_mul_raw(x, x, n);
            if x == n - 1 {
                continue 'outer;
            }
        }
        return false;
    }
    true
}

pub fn isqrt_u64(n: u64) -> u64 {
    if n == 0 {
        return 0;
    }
    let mut x = (n as f64).sqrt() as u64;
    while x.saturating_mul(x) > n {
        x -= 1;
    }
    while (x + 1).saturating_mul(x + 1) <= n {
        x += 1;
    }
    x
}

pub fn sample_prime_with_bits(rng: &mut SplitMix64, bits: u32, used: &[u64]) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let mut cand = rng.range(lo, hi) | 1;
        if cand < lo {
            cand |= lo;
        }
        if cand >= hi {
            continue;
        }
        if is_prime_u64(cand) && !used.contains(&cand) {
            return cand;
        }
    }
}

// ============================================================================
// 3. Exact Matrix & Linear Algebra Engine over F_p
// ============================================================================

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MatFp {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<u64>,
}

impl MatFp {
    pub fn zeros(rows: usize, cols: usize) -> Self {
        Self {
            rows,
            cols,
            data: vec![0; rows * cols],
        }
    }

    #[inline]
    pub fn get(&self, r: usize, c: usize) -> u64 {
        self.data[r * self.cols + c]
    }

    #[inline]
    pub fn set(&mut self, r: usize, c: usize, val: u64) {
        self.data[r * self.cols + c] = val;
    }

    pub fn is_symmetric(&self) -> bool {
        if self.rows != self.cols {
            return false;
        }
        for i in 0..self.rows {
            for j in (i + 1)..self.cols {
                if self.get(i, j) != self.get(j, i) {
                    return false;
                }
            }
        }
        true
    }

    pub fn mul_vec(&self, v: &[u64], p: u64, ctr: &mut OpCounter) -> Vec<u64> {
        debug_assert_eq!(self.cols, v.len());
        let mut out = vec![0u64; self.rows];
        for (i, slot) in out.iter_mut().enumerate() {
            let mut acc = 0u64;
            for (j, &vj) in v.iter().enumerate() {
                let aij = self.get(i, j);
                if aij != 0 && vj != 0 {
                    let prod = fp_mul(aij, vj, p, ctr);
                    acc = fp_add(acc, prod, p);
                }
            }
            *slot = acc;
        }
        out
    }

    pub fn eval_quad_form(&self, v: &[u64], p: u64, ctr: &mut OpCounter) -> u64 {
        let mv = self.mul_vec(v, p, ctr);
        let mut acc = 0u64;
        for (&vi, &mvi) in v.iter().zip(mv.iter()) {
            if vi != 0 && mvi != 0 {
                let prod = fp_mul(vi, mvi, p, ctr);
                acc = fp_add(acc, prod, p);
            }
        }
        acc
    }

    pub fn rref_and_pivots(&self, p: u64, ctr: &mut OpCounter) -> (MatFp, Vec<usize>) {
        let mut a = self.clone();
        let mut pivots = Vec::new();
        let mut r = 0usize;
        for c in 0..a.cols {
            if r >= a.rows {
                break;
            }
            let mut piv = None;
            for i in r..a.rows {
                if a.get(i, c) != 0 {
                    piv = Some(i);
                    break;
                }
            }
            let Some(piv_row) = piv else {
                continue;
            };
            if piv_row != r {
                for j in c..a.cols {
                    let tmp = a.get(r, j);
                    let v = a.get(piv_row, j);
                    a.set(r, j, v);
                    a.set(piv_row, j, tmp);
                }
            }
            let inv_p = fp_inv(a.get(r, c), p, ctr);
            a.set(r, c, 1);
            for j in (c + 1)..a.cols {
                let val = a.get(r, j);
                if val != 0 {
                    let scaled = fp_mul(val, inv_p, p, ctr);
                    a.set(r, j, scaled);
                }
            }
            for i in 0..a.rows {
                if i == r {
                    continue;
                }
                let factor = a.get(i, c);
                if factor != 0 {
                    a.set(i, c, 0);
                    for j in (c + 1)..a.cols {
                        let rj = a.get(r, j);
                        if rj != 0 {
                            let sub_term = fp_mul(factor, rj, p, ctr);
                            let cur = a.get(i, j);
                            a.set(i, j, fp_sub(cur, sub_term, p));
                        }
                    }
                }
            }
            pivots.push(c);
            r += 1;
        }
        (a, pivots)
    }

    pub fn rank(&self, p: u64, ctr: &mut OpCounter) -> usize {
        let (_, pivots) = self.rref_and_pivots(p, ctr);
        pivots.len()
    }

    pub fn right_kernel_basis(&self, p: u64, ctr: &mut OpCounter) -> (usize, Vec<Vec<u64>>) {
        let (rref, pivots) = self.rref_and_pivots(p, ctr);
        let rank = pivots.len();
        let mut is_pivot = vec![false; self.cols];
        for &pc in &pivots {
            is_pivot[pc] = true;
        }
        let mut basis = Vec::new();
        for free_c in 0..self.cols {
            if is_pivot[free_c] {
                continue;
            }
            let mut v = vec![0u64; self.cols];
            v[free_c] = 1;
            for (row_idx, &piv_c) in pivots.iter().enumerate() {
                let entry = rref.get(row_idx, free_c);
                if entry != 0 {
                    v[piv_c] = fp_neg(entry, p);
                }
            }
            basis.push(v);
        }
        (rank, basis)
    }

    pub fn determinant(&self, p: u64, ctr: &mut OpCounter) -> u64 {
        debug_assert_eq!(self.rows, self.cols);
        let n = self.rows;
        let mut a = self.clone();
        let mut det = 1u64;
        for c in 0..n {
            let mut piv = None;
            for i in c..n {
                if a.get(i, c) != 0 {
                    piv = Some(i);
                    break;
                }
            }
            let Some(piv_row) = piv else {
                return 0;
            };
            if piv_row != c {
                for j in c..n {
                    let tmp = a.get(c, j);
                    let v = a.get(piv_row, j);
                    a.set(c, j, v);
                    a.set(piv_row, j, tmp);
                }
                det = fp_neg(det, p);
            }
            let diag = a.get(c, c);
            det = fp_mul(det, diag, p, ctr);
            let inv_diag = fp_inv(diag, p, ctr);
            for i in (c + 1)..n {
                let factor_raw = a.get(i, c);
                if factor_raw != 0 {
                    let factor = fp_mul(factor_raw, inv_diag, p, ctr);
                    a.set(i, c, 0);
                    for j in (c + 1)..n {
                        let cj = a.get(c, j);
                        if cj != 0 {
                            let sub_term = fp_mul(factor, cj, p, ctr);
                            let cur = a.get(i, j);
                            a.set(i, j, fp_sub(cur, sub_term, p));
                        }
                    }
                }
            }
        }
        det
    }
}

pub fn eval_pencil(pencil: &[MatFp], x: &[u64], p: u64, ctr: &mut OpCounter) -> MatFp {
    debug_assert_eq!(pencil.len(), x.len() + 1);
    let mut out = pencil[0].clone();
    for (k, &xk) in x.iter().enumerate() {
        if xk == 0 {
            continue;
        }
        let mk = &pencil[k + 1];
        for idx in 0..out.data.len() {
            let v = mk.data[idx];
            if v != 0 {
                let prod = fp_mul(xk, v, p, ctr);
                out.data[idx] = fp_add(out.data[idx], prod, p);
            }
        }
    }
    out
}

pub fn outer_product(u: &[u64], v: &[u64], p: u64, ctr: &mut OpCounter) -> MatFp {
    let mut m = MatFp::zeros(u.len(), v.len());
    for (i, &ui) in u.iter().enumerate() {
        for (j, &vj) in v.iter().enumerate() {
            m.set(i, j, fp_mul(ui, vj, p, ctr));
        }
    }
    m
}

pub fn mat_add(a: &MatFp, b: &MatFp, p: u64) -> MatFp {
    debug_assert_eq!(a.rows, b.rows);
    debug_assert_eq!(a.cols, b.cols);
    let mut out = MatFp::zeros(a.rows, a.cols);
    for idx in 0..out.data.len() {
        out.data[idx] = fp_add(a.data[idx], b.data[idx], p);
    }
    out
}

pub fn mat_sub(a: &MatFp, b: &MatFp, p: u64) -> MatFp {
    debug_assert_eq!(a.rows, b.rows);
    debug_assert_eq!(a.cols, b.cols);
    let mut out = MatFp::zeros(a.rows, a.cols);
    for idx in 0..out.data.len() {
        out.data[idx] = fp_sub(a.data[idx], b.data[idx], p);
    }
    out
}

pub fn mat_scale(a: &MatFp, s: u64, p: u64, ctr: &mut OpCounter) -> MatFp {
    let mut out = MatFp::zeros(a.rows, a.cols);
    for idx in 0..out.data.len() {
        out.data[idx] = fp_mul(a.data[idx], s, p, ctr);
    }
    out
}

// ============================================================================
// 4. Support-Minors (SM) Linearization & Kipnis-Shamir (KS) Verification
// ============================================================================

pub fn combinations(n: usize, k: usize) -> Vec<Vec<usize>> {
    fn rec(start: usize, n: usize, k: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if cur.len() == k {
            out.push(cur.clone());
            return;
        }
        let rem = k - cur.len();
        for x in start..=(n - rem) {
            cur.push(x);
            rec(x + 1, n, k, cur, out);
            cur.pop();
        }
    }
    if k > n {
        return Vec::new();
    }
    let mut out = Vec::new();
    let mut cur = Vec::with_capacity(k);
    rec(0, n, k, &mut cur, &mut out);
    out
}

pub fn binomial_u128(n: usize, k: usize) -> u128 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc = 1u128;
    for i in 0..k {
        acc = acc * ((n - i) as u128) / ((i + 1) as u128);
    }
    acc
}

#[derive(Clone, Debug)]
pub struct SmSolveResult {
    pub sm_rows: usize,
    pub sm_cols: usize,
    pub sm_rank: usize,
    pub kernel_dim: usize,
    pub recovered_x: Option<Vec<u64>>,
    pub consistency_ok: bool,
    pub recovered_rank: Option<usize>,
    pub ks_kernel_dim: usize,
    pub ks_verified: bool,
}

pub fn solve_support_minors(
    pencil: &[MatFp],
    r: usize,
    p: u64,
    ctr: &mut OpCounter,
) -> SmSolveResult {
    let k_vars = pencil.len() - 1;
    let m = pencil[0].rows;
    let n = pencil[0].cols;
    let r_combos = combinations(n, r);
    let r1_combos = combinations(n, r + 1);
    let c_nr = r_combos.len();
    let c_nr1 = r1_combos.len();

    let mut r_index: HashMap<Vec<usize>, usize> = HashMap::with_capacity(c_nr);
    for (idx, comb) in r_combos.iter().enumerate() {
        r_index.insert(comb.clone(), idx);
    }

    let sm_rows = m * c_nr1;
    let sm_cols = (k_vars + 1) * c_nr;
    let mut sm = MatFp::zeros(sm_rows, sm_cols);

    let mut sub = Vec::with_capacity(r);
    for row_i in 0..m {
        for (j_idx, j_set) in r1_combos.iter().enumerate() {
            let eq_row = row_i * c_nr1 + j_idx;
            for (t, &col_jt) in j_set.iter().enumerate() {
                sub.clear();
                for (u, &col_u) in j_set.iter().enumerate() {
                    if u != t {
                        sub.push(col_u);
                    }
                }
                let t_idx = r_index[&sub];
                let neg_sign = (t & 1) == 1;
                for (k, mk) in pencil.iter().enumerate() {
                    let entry = mk.get(row_i, col_jt);
                    if entry != 0 {
                        let signed = if neg_sign { fp_neg(entry, p) } else { entry };
                        let sm_col = k * c_nr + t_idx;
                        let cur = sm.get(eq_row, sm_col);
                        sm.set(eq_row, sm_col, fp_add(cur, signed, p));
                    }
                }
            }
        }
    }

    let (sm_rank, kernel) = sm.right_kernel_basis(p, ctr);
    let kernel_dim = kernel.len();

    if kernel_dim != 1 {
        return SmSolveResult {
            sm_rows,
            sm_cols,
            sm_rank,
            kernel_dim,
            recovered_x: None,
            consistency_ok: false,
            recovered_rank: None,
            ks_kernel_dim: 0,
            ks_verified: false,
        };
    }

    let z = &kernel[0];
    let mut anchor = None;
    for (j, &zj) in z.iter().enumerate().take(c_nr) {
        if zj != 0 {
            anchor = Some(j);
            break;
        }
    }
    let Some(t_star) = anchor else {
        return SmSolveResult {
            sm_rows,
            sm_cols,
            sm_rank,
            kernel_dim,
            recovered_x: None,
            consistency_ok: false,
            recovered_rank: None,
            ks_kernel_dim: 0,
            ks_verified: false,
        };
    };

    let inv_c0 = fp_inv(z[t_star], p, ctr);
    let mut x_rec = Vec::with_capacity(k_vars);
    for k in 1..=k_vars {
        x_rec.push(fp_mul(z[k * c_nr + t_star], inv_c0, p, ctr));
    }

    let mut consistency_ok = true;
    for (k_idx, &xk) in x_rec.iter().enumerate() {
        let k = k_idx + 1;
        for j in 0..c_nr {
            let expected = fp_mul(xk, z[j], p, ctr);
            if z[k * c_nr + j] != expected {
                consistency_ok = false;
            }
        }
    }

    let mut ver_ctr = OpCounter::default();
    let m_star = eval_pencil(pencil, &x_rec, p, &mut ver_ctr);
    let (rec_rank, ks_basis) = m_star.right_kernel_basis(p, &mut ver_ctr);
    let ks_verified = if let Some(ks_v) = ks_basis.first() {
        let non_zero = ks_v.iter().any(|&c| c != 0);
        let prod = m_star.mul_vec(ks_v, p, &mut ver_ctr);
        non_zero && prod.iter().all(|&c| c == 0)
    } else {
        false
    };

    SmSolveResult {
        sm_rows,
        sm_cols,
        sm_rank,
        kernel_dim,
        recovered_x: Some(x_rec),
        consistency_ok,
        recovered_rank: Some(rec_rank),
        ks_kernel_dim: ks_basis.len(),
        ks_verified,
    }
}

// ============================================================================
// 5. Prime-Order Elliptic Curves E(F_p), Semaev S_3 & Pollard Rho W=16 Neg
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub g: Point,
}

impl Curve {
    pub fn on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                let lhs = fp_mul_raw(y, y, self.p);
                let x2 = fp_mul_raw(x, x, self.p);
                let x3 = fp_mul_raw(x2, x, self.p);
                let ax = fp_mul_raw(self.a, x, self.p);
                let rhs = fp_add(fp_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, fp_neg(y, self.p)),
        }
    }

    pub fn double(&self, pt: Point, ctr: &mut OpCounter) -> Point {
        let Point::Aff(x, y) = pt else {
            return Point::Inf;
        };
        if y == 0 {
            return Point::Inf;
        }
        let x2 = fp_mul(x, x, self.p, ctr);
        let three_x2 = fp_add(fp_add(x2, x2, self.p), x2, self.p);
        let num = fp_add(three_x2, self.a, self.p);
        let den = fp_add(y, y, self.p);
        let inv_den = fp_inv(den, self.p, ctr);
        let lam = fp_mul(num, inv_den, self.p, ctr);
        let lam2 = fp_mul(lam, lam, self.p, ctr);
        let two_x = fp_add(x, x, self.p);
        let xr = fp_sub(lam2, two_x, self.p);
        let dx = fp_sub(x, xr, self.p);
        let yr = fp_sub(fp_mul(lam, dx, self.p, ctr), y, self.p);
        Point::Aff(xr, yr)
    }

    pub fn add(&self, p1: Point, p2: Point, ctr: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        self.double(p1, ctr)
                    } else {
                        Point::Inf
                    }
                } else {
                    let dy = fp_sub(y2, y1, self.p);
                    let dx = fp_sub(x2, x1, self.p);
                    let inv_dx = fp_inv(dx, self.p, ctr);
                    let lam = fp_mul(dy, inv_dx, self.p, ctr);
                    let lam2 = fp_mul(lam, lam, self.p, ctr);
                    let xr = fp_sub(fp_sub(lam2, x1, self.p), x2, self.p);
                    let x1_xr = fp_sub(x1, xr, self.p);
                    let yr = fp_sub(fp_mul(lam, x1_xr, self.p, ctr), y1, self.p);
                    Point::Aff(xr, yr)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, pt: Point, ctr: &mut OpCounter) -> Point {
        let mut acc = Point::Inf;
        let mut base = pt;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base, ctr);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base, ctr);
            }
        }
        acc
    }

    pub fn canonical_neg(&self, pt: Point) -> (Point, bool) {
        match pt {
            Point::Inf => (Point::Inf, false),
            Point::Aff(x, y) => {
                if y > self.p / 2 {
                    (Point::Aff(x, self.p - y), true)
                } else {
                    (pt, false)
                }
            }
        }
    }
}

fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow_raw(n, (p + 1) / 4, p));
    }
    // Tonelli-Shanks
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = fp_pow_raw(z, q, p);
    let mut t = fp_pow_raw(n, q, p);
    let mut r = fp_pow_raw(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut t2 = fp_mul_raw(t, t, p);
        while t2 != 1 {
            t2 = fp_mul_raw(t2, t2, p);
            i += 1;
        }
        let b = fp_pow_raw(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul_raw(b, b, p);
        t = fp_mul_raw(t, c, p);
        r = fp_mul_raw(r, b, p);
    }
    Some(r)
}

fn find_point_on_curve(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..128 {
        let x = rng.range(1, p);
        let x2 = fp_mul_raw(x, x, p);
        let x3 = fp_mul_raw(x2, x, p);
        let rhs = fp_add(fp_add(x3, fp_mul_raw(a, x, p), p), b, p);
        if let Some(y) = fp_sqrt(rhs, p) {
            if y != 0 {
                return Some(Point::Aff(x, y));
            }
        }
    }
    None
}

/// Exact prime-order verification via Hasse-interval BSGS:
/// If a prime N in [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)] satisfies [N]G == Inf (G != Inf)
/// and 2*N > p + 1 + 2*sqrt(p), then N == #E(F_p) is mathematically guaranteed.
pub fn find_prime_order_curve(
    p: u64,
    rng: &mut SplitMix64,
) -> Option<Curve> {
    let hasse_rad = 2 * isqrt_u64(p) + 2;
    let lo = (p + 1).saturating_sub(hasse_rad);
    let hi = p + 1 + hasse_rad;
    let width = hi - lo + 1;
    let m_step = isqrt_u64(width) + 2;

    for _ in 0..400 {
        let a = rng.nonzero_fp(p);
        let b = rng.nonzero_fp(p);
        // Non-singular & j != 0, 1728 (both a != 0 and b != 0 already ensure j != 0, 1728)
        let a3 = fp_mul_raw(fp_mul_raw(a, a, p), a, p);
        let b2 = fp_mul_raw(b, b, p);
        let disc = fp_add(fp_mul_raw(4, a3, p), fp_mul_raw(27, b2, p), p);
        if disc == 0 {
            continue;
        }
        let Some(g) = find_point_on_curve(p, a, b, rng) else {
            continue;
        };
        let probe = Curve {
            p,
            a,
            b,
            order: 0,
            g,
        };
        let mut ctr = OpCounter::default();
        // Baby steps: j*G for j = 0..m_step
        let mut baby: HashMap<u64, Vec<u64>> = HashMap::with_capacity(m_step as usize + 1);
        let mut cur = Point::Inf;
        for j in 0..=m_step {
            let key = match cur {
                Point::Inf => u64::MAX,
                Point::Aff(x, _) => x,
            };
            baby.entry(key).or_default().push(j);
            cur = probe.add(cur, g, &mut ctr);
        }
        let giant_step = probe.scalar_mul(2 * m_step, g, &mut ctr);
        let base_start = lo + m_step;
        let mut cur_giant = probe.scalar_mul(base_start, g, &mut ctr);
        let max_i = (width / (2 * m_step)) + 2;
        let mut found_order = None;
        'search: for i in 0..=max_i {
            let center = base_start + i * (2 * m_step);
            let key = match cur_giant {
                Point::Inf => u64::MAX,
                Point::Aff(x, _) => x,
            };
            if let Some(js) = baby.get(&key) {
                for &j in js {
                    for &cand in &[center.saturating_sub(j), center + j] {
                        if cand >= lo
                            && cand <= hi
                            && cand != p
                            && is_prime_u64(cand)
                            && 2 * cand > hi
                        {
                            let chk = probe.scalar_mul(cand, g, &mut ctr);
                            if chk == Point::Inf {
                                found_order = Some(cand);
                                break 'search;
                            }
                        }
                    }
                }
            }
            cur_giant = probe.add(cur_giant, giant_step, &mut ctr);
        }
        if let Some(order) = found_order {
            return Some(Curve {
                p,
                a,
                b,
                order,
                g,
            });
        }
    }
    None
}

/// Exact Semaev S_3(x_1, x_2, x_3) for y^2 = x^3 + a x + b over F_p.
pub fn eval_semaev_s3(a: u64, b: u64, x1: u64, x2: u64, x3: u64, p: u64) -> u64 {
    let diff = fp_sub(x1, x2, p);
    let diff2 = fp_mul_raw(diff, diff, p);
    let x3_2 = fp_mul_raw(x3, x3, p);
    let t1 = fp_mul_raw(diff2, x3_2, p);

    let sum = fp_add(x1, x2, p);
    let prod = fp_mul_raw(x1, x2, p);
    let inner = fp_add(
        fp_mul_raw(sum, fp_add(prod, a, p), p),
        fp_add(b, b, p),
        p,
    );
    let t2 = fp_mul_raw(2, fp_mul_raw(inner, x3, p), p);

    let prod_sub_a = fp_sub(prod, a, p);
    let t3 = fp_mul_raw(prod_sub_a, prod_sub_a, p);
    let t4 = fp_mul_raw(4, fp_mul_raw(b, sum, p), p);

    fp_sub(fp_add(fp_sub(t1, t2, p), t3, p), t4, p)
}

/// Exact 4x4 symmetric quadratic-form matrix M_{S_3}(x_Q) in basis [1, x_1, x_2, x_1*x_2].
/// Satisfies v^T M_{S_3}(x_Q) v == S_3(x_1, x_2, x_Q) identically over F_p.
pub fn semaev_s3_sym_matrix(a: u64, b: u64, xq: u64, p: u64) -> MatFp {
    let mut m = MatFp::zeros(4, 4);
    let a2 = fp_mul_raw(a, a, p);
    let four_b_xq = fp_mul_raw(4, fp_mul_raw(b, xq, p), p);
    let c00 = fp_sub(a2, four_b_xq, p);

    let lin = fp_neg(fp_add(fp_add(b, b, p), fp_mul_raw(a, xq, p), p), p);
    let xq2 = fp_mul_raw(xq, xq, p);
    let inv2 = fp_inv_raw(2, p);
    let half_cross = fp_neg(fp_mul_raw(fp_add(xq2, a, p), inv2, p), p);
    let neg_xq = fp_neg(xq, p);

    m.set(0, 0, c00);
    m.set(0, 1, lin);
    m.set(1, 0, lin);
    m.set(0, 2, lin);
    m.set(2, 0, lin);
    m.set(0, 3, half_cross);
    m.set(3, 0, half_cross);

    m.set(1, 1, xq2);
    m.set(1, 2, half_cross);
    m.set(2, 1, half_cross);
    m.set(1, 3, neg_xq);
    m.set(3, 1, neg_xq);

    m.set(2, 2, xq2);
    m.set(2, 3, neg_xq);
    m.set(3, 2, neg_xq);

    m.set(3, 3, 1);
    m
}

/// Build m x m Hankel/moment matrix H_m(k)_{i,j} = x([k + i + j]G).
pub fn build_ec_hankel_matrix(curve: &Curve, k_start: u64, m: usize, ctr: &mut OpCounter) -> MatFp {
    let seq_len = 2 * m - 1;
    let mut xs = Vec::with_capacity(seq_len);
    let mut cur = curve.scalar_mul(k_start, curve.g, ctr);
    for _ in 0..seq_len {
        let x = match cur {
            Point::Inf => 0,
            Point::Aff(xv, _) => xv,
        };
        xs.push(x);
        cur = curve.add(cur, curve.g, ctr);
    }
    let mut h = MatFp::zeros(m, m);
    for i in 0..m {
        for j in 0..m {
            h.set(i, j, xs[i + j]);
        }
    }
    h
}

/// Build target-coupled shifted EC pencil M_0 + sum_{t=1}^K x_t M_t in F_p^{n x n}.
/// M_0_{i,j} = x(Q + [i + j]G), M_t_{i,j} = x([17*t + i + j]G).
pub fn build_ec_target_pencil(
    curve: &Curve,
    q_pt: Point,
    n: usize,
    k_vars: usize,
    ctr: &mut OpCounter,
) -> Vec<MatFp> {
    let mut pencil = Vec::with_capacity(k_vars + 1);
    // M_0 from target Q
    let seq_len = 2 * n - 1;
    let mut qxs = Vec::with_capacity(seq_len);
    let mut cur = q_pt;
    for _ in 0..seq_len {
        let x = match cur {
            Point::Inf => 0,
            Point::Aff(xv, _) => xv,
        };
        qxs.push(x);
        cur = curve.add(cur, curve.g, ctr);
    }
    let mut m0 = MatFp::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            m0.set(i, j, qxs[i + j]);
        }
    }
    pencil.push(m0);

    for t in 1..=k_vars {
        let shift = (17 * t as u64) % (curve.order - 2 * n as u64 - 2) + 2;
        pencil.push(build_ec_hankel_matrix(curve, shift, n, ctr));
    }
    pencil
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub restarts: u32,
    pub ops: OpCounter,
    pub peak_bytes: usize,
    pub wall_ms: f64,
}

/// Teske W=16 Pollard rho with canonical negation map and Brent cycle detection.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    q_pt: Point,
    width: usize,
    seed: u64,
) -> RhoResult {
    let t0 = Instant::now();
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut ctr = OpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    // Working-set memory: width step points (Point + u + v = 32 B each) + state (~96 B)
    let peak_bytes = width * 32 + 96;

    // Build W=16 Sidon-independent Teske step points in just 14 EC doublings:
    // T_0..T_7 = 2^j * G and T_8..T_15 = 2^j * Q (unique binary representation => zero 3/4-step relations!)
    let half = width / 2;
    let mut step_pts = Vec::with_capacity(width);
    let mut step_u = Vec::with_capacity(width);
    let mut step_v = Vec::with_capacity(width);
    let mut cur_g = curve.g;
    for j in 0..half {
        step_pts.push(cur_g);
        step_u.push((1u64 << j) % n);
        step_v.push(0);
        if j + 1 < half {
            cur_g = curve.double(cur_g, &mut ctr);
        }
    }
    let mut cur_q = q_pt;
    for j in 0..(width - half) {
        step_pts.push(cur_q);
        step_u.push(0);
        step_v.push((1u64 << j) % n);
        if j + 1 < width - half {
            cur_q = curve.double(cur_q, &mut ctr);
        }
    }

    loop {
        let salt = rng.next_u64();
        let hash_idx = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => {
                    let mut z = (x ^ salt).wrapping_mul(0x9e37_79b9_7f4a_7c15);
                    z ^= z >> 30;
                    z = z.wrapping_mul(0xbf58_476d_1ce4_e5b9);
                    ((z ^ (z >> 27)) as usize) % width
                }
            }
        };

        let step_fn = |pt: Point, a: u64, b: u64, ctr: &mut OpCounter| -> (Point, u64, u64) {
            let mut idx = hash_idx(pt);
            let cur_x = match pt {
                Point::Inf => 0,
                Point::Aff(x, _) => x,
            };
            for _ in 0..width {
                let (next_pt, na, nb) = if idx == 0 {
                    (curve.double(pt, ctr), fp_add(a, a, n), fp_add(b, b, n))
                } else {
                    (
                        curve.add(pt, step_pts[idx], ctr),
                        fp_add(a, step_u[idx], n),
                        fp_add(b, step_v[idx], n),
                    )
                };
                let (canon, negated) = curve.canonical_neg(next_pt);
                let next_x = match canon {
                    Point::Inf => 0,
                    Point::Aff(x, _) => x,
                };
                // Stateless Wiener-Zuccherato 2-cycle escape
                if idx != 0 && negated && hash_idx(canon) == idx && cur_x <= next_x {
                    idx = (idx + 1) % width;
                    continue;
                }
                return if negated {
                    (canon, fp_neg(na, n), fp_neg(nb, n))
                } else {
                    (canon, na, nb)
                };
            }
            let next_pt = curve.double(pt, ctr);
            let (canon, negated) = curve.canonical_neg(next_pt);
            let na = fp_add(a, a, n);
            let nb = fp_add(b, b, n);
            if negated {
                (canon, fp_neg(na, n), fp_neg(nb, n))
            } else {
                (canon, na, nb)
            }
        };

        let init_idx = (rng.next_u64() as usize) % width;
        let init_pt = step_pts[init_idx];
        let a0 = step_u[init_idx];
        let b0 = step_v[init_idx];
        let (mut tort_p, mut tort_a, mut tort_b) = {
            let (c, neg) = curve.canonical_neg(init_pt);
            if neg {
                (c, fp_neg(a0, n), fp_neg(b0, n))
            } else {
                (c, a0, b0)
            }
        };
        let (mut hare_p, mut hare_a, mut hare_b) = step_fn(tort_p, tort_a, tort_b, &mut ctr);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_steps_this_try = 24 * isqrt_u64(n) + 256;
        let mut local_steps = 1u64;

        while tort_p != hare_p && local_steps < max_steps_this_try {
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step_fn(hare_p, hare_a, hare_b, &mut ctr);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            total_steps += 1;
            local_steps += 1;
        }

        if tort_p == hare_p {
            // Check both +/- relations since canonical_neg folds +/-P
            let db_same = fp_sub(tort_b, hare_b, n);
            if db_same != 0 {
                let da = fp_sub(hare_a, tort_a, n);
                let cand = fp_mul_raw(da, fp_inv_raw(db_same, n), n);
                let mut vctr = OpCounter::default();
                if curve.scalar_mul(cand, curve.g, &mut vctr) == q_pt {
                    return RhoResult {
                        recovered_k: cand,
                        verified: true,
                        steps: total_steps,
                        restarts,
                        ops: ctr,
                        peak_bytes,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
                let neg_cand = fp_neg(cand, n);
                if curve.scalar_mul(neg_cand, curve.g, &mut vctr) == q_pt {
                    return RhoResult {
                        recovered_k: neg_cand,
                        verified: true,
                        steps: total_steps,
                        restarts,
                        ops: ctr,
                        peak_bytes,
                        wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
                    };
                }
            }
        }
        restarts += 1;
        if restarts > 64 {
            return RhoResult {
                recovered_k: 0,
                verified: false,
                steps: total_steps,
                restarts,
                ops: ctr,
                peak_bytes,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
    }
}

// ============================================================================
// 6. Statistical Helpers (OLS, ROC-AUC, Miller-Madow Bias-Corrected MI)
// ============================================================================

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
    pub n: usize,
}

fn t_crit_95(df: usize) -> f64 {
    match df {
        0..=1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7..=10 => 2.262,
        11..=15 => 2.145,
        16..=20 => 2.093,
        21..=25 => 2.069,
        26..=30 => 2.052,
        _ => 1.982,
    }
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len();
    debug_assert_eq!(n, ys.len());
    let nf = n as f64;
    let mx = xs.iter().sum::<f64>() / nf;
    let my = ys.iter().sum::<f64>() / nf;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let dx = x - mx;
        let dy = y - my;
        sxx += dx * dx;
        sxy += dx * dy;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = intercept + slope * x;
        let err = y - pred;
        sse += err * err;
    }
    let r2 = if syy > 1e-18 {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    } else {
        0.0
    };
    let df = n.saturating_sub(2);
    let se_slope = if df > 0 && sxx > 0.0 {
        (sse / (df as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let half = t_crit_95(df) * se_slope;
    OlsFit {
        slope,
        intercept,
        r2,
        ci95_lo: slope - half,
        ci95_hi: slope + half,
        n,
    }
}

pub fn roc_auc(scores: &[f64], labels: &[bool]) -> f64 {
    let n = scores.len();
    if n == 0 {
        return 0.5;
    }
    let mut pairs: Vec<(f64, bool)> = scores
        .iter()
        .copied()
        .zip(labels.iter().copied())
        .collect();
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));
    let n_pos = pairs.iter().filter(|p| p.1).count() as f64;
    let n_neg = (n as f64) - n_pos;
    if n_pos == 0.0 || n_neg == 0.0 {
        return 0.5;
    }
    let mut rank_sum_pos = 0.0;
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (pairs[j].0 - pairs[i].0).abs() <= 1e-15 {
            j += 1;
        }
        let avg_rank = 0.5 * ((i + 1) as f64 + j as f64);
        let pos_in_group = pairs[i..j].iter().filter(|p| p.1).count() as f64;
        rank_sum_pos += pos_in_group * avg_rank;
        i = j;
    }
    (rank_sum_pos - n_pos * (n_pos + 1.0) / 2.0) / (n_pos * n_neg)
}

/// Returns (mi_raw_bits, mi_bias_corrected_bits) via Miller-Madow correction.
pub fn mutual_info_bits(xs: &[usize], ys: &[usize], bx: usize, by: usize) -> (f64, f64) {
    let n = xs.len();
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut joint = vec![0usize; bx * by];
    let mut cx = vec![0usize; bx];
    let mut cy = vec![0usize; by];
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        joint[x * by + y] += 1;
        cx[x] += 1;
        cy[y] += 1;
    }
    let nf = n as f64;
    let mut mi_raw = 0.0;
    let mut nz_joint = 0usize;
    let nz_x = cx.iter().filter(|&&c| c > 0).count();
    let nz_y = cy.iter().filter(|&&c| c > 0).count();
    for x in 0..bx {
        for y in 0..by {
            let cxy = joint[x * by + y];
            if cxy > 0 {
                nz_joint += 1;
                let pxy = cxy as f64 / nf;
                let px = cx[x] as f64 / nf;
                let py = cy[y] as f64 / nf;
                mi_raw += pxy * (pxy / (px * py)).log2();
            }
        }
    }
    let df_bias = nz_joint
        .saturating_sub(nz_x)
        .saturating_sub(nz_y)
        .saturating_add(1);
    let mm_corr = (df_bias as f64) / (2.0 * nf * std::f64::consts::LN_2);
    let mi_bc = (mi_raw - mm_corr).max(0.0);
    (mi_raw, mi_bc)
}

// ============================================================================
// 7. Experiment Panels 1..4 Data Structures & Runners
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub bits: u32,
    pub p: u64,
    pub r1_sm_rows: usize,
    pub r1_sm_cols: usize,
    pub r1_sm_rank: usize,
    pub r1_kernel_dim: usize,
    pub r1_exact_match: bool,
    pub r1_ks_verified: bool,
    pub r1_ops30: u64,
    pub r1_wall_ms: f64,
    pub r2_sm_rows: usize,
    pub r2_sm_cols: usize,
    pub r2_sm_rank: usize,
    pub r2_kernel_dim: usize,
    pub r2_exact_match: bool,
    pub r2_ks_verified: bool,
    pub r2_ops30: u64,
    pub r2_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Row {
    pub bits: u32,
    pub p: u64,
    pub add_det_zero: bool,
    pub add_ks_verified: bool,
    pub add_sm_exact_match: bool,
    pub add_ops30: u64,
    pub add_wall_ms: f64,
    pub hfe_symmetric: bool,
    pub hfe_sm_rows: usize,
    pub hfe_sm_cols: usize,
    pub hfe_sm_rank: usize,
    pub hfe_kernel_dim: usize,
    pub hfe_exact_match: bool,
    pub hfe_ks_verified: bool,
    pub hfe_ops30: u64,
    pub hfe_wall_ms: f64,
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub bits: u32,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    // 3A: Semaev S_3 symmetric 4x4 pencil audit
    pub s3_targets: usize,
    pub s3_form_parity_ok: usize,
    pub s3_negation_invariance_ok: usize,
    pub s3_full_rank_count: usize,
    pub s3_zero_det_count: usize,
    pub s3_auc_lsb: f64,
    pub s3_auc_half: f64,
    pub s3_mi_raw_bits: f64,
    pub s3_mi_bc_bits: f64,
    // 3B: Hankel H_m(k) full rank & target-coupled SM probe
    pub hankel_ranks: Vec<usize>,
    pub hankel_full_rank_all: bool,
    pub hankel_ops30: u64,
    pub hankel_wall_ms: f64,
    pub ec_sm_r1_rank: usize,
    pub ec_sm_r1_cols: usize,
    pub ec_sm_r1_kernel_dim: usize,
    pub ec_sm_r2_rank: usize,
    pub ec_sm_r2_cols: usize,
    pub ec_sm_r2_kernel_dim: usize,
    pub ec_sm_probe_ops30: u64,
    pub ec_sm_probe_wall_ms: f64,
    // Panel 4: Pollard rho W=16 neg
    pub rho_solves: usize,
    pub rho_verified: usize,
    pub rho_mean_steps: f64,
    pub rho_mean_ops30: f64,
    pub rho_mean_wall_ms: f64,
    pub rho_peak_bytes: usize,
    pub rho_total_restarts: u32,
}

#[derive(Clone, Debug)]
pub struct BlowupRow {
    pub n: usize,
    pub k_vars: usize,
    pub r_half: usize,
    pub cols_half: u128,
    pub rows_half: u128,
    pub log2_cols_half: f64,
    pub r_high: usize,
    pub cols_high: u128,
    pub rows_high: u128,
    pub high_underdetermined: bool,
}

#[derive(Clone, Debug)]
pub struct FullExperimentOutput {
    pub panel1_rows: Vec<Panel1Row>,
    pub panel2_rows: Vec<Panel2Row>,
    pub panel3_rows: Vec<Panel3CurveRow>,
    pub panel3c_rows: Vec<BlowupRow>,
    pub p1_r1_ols: OlsFit,
    pub p1_r2_ols: OlsFit,
    pub p2_add_ols: OlsFit,
    pub p2_hfe_ols: OlsFit,
    pub p3a_global_auc_lsb: f64,
    pub p3a_global_auc_half: f64,
    pub p3a_global_mi_raw_bits: f64,
    pub p3a_global_mi_bc_bits: f64,
    pub p3c_log2_cols_ols: OlsFit,
    pub p4_rho_ols: OlsFit,
    pub p4_ec_sm_probe_ols: OlsFit,
    pub p4_ec_hankel_probe_ols: OlsFit,
}

fn random_mat(rng: &mut SplitMix64, rows: usize, cols: usize, p: u64) -> MatFp {
    let mut m = MatFp::zeros(rows, cols);
    for idx in 0..m.data.len() {
        m.data[idx] = rng.range(0, p);
    }
    m
}

fn random_sym_mat(rng: &mut SplitMix64, n: usize, p: u64) -> MatFp {
    let mut m = MatFp::zeros(n, n);
    for i in 0..n {
        m.set(i, i, rng.range(0, p));
        for j in (i + 1)..n {
            let v = rng.range(0, p);
            m.set(i, j, v);
            m.set(j, i, v);
        }
    }
    m
}

fn random_vec_nonzero(rng: &mut SplitMix64, n: usize, p: u64) -> Vec<u64> {
    (0..n).map(|_| rng.nonzero_fp(p)).collect()
}

pub fn make_planted_rank1_pencil(
    rng: &mut SplitMix64,
    n: usize,
    k_vars: usize,
    p: u64,
) -> (Vec<MatFp>, Vec<u64>) {
    let mut setup_ctr = OpCounter::default();
    let u = random_vec_nonzero(rng, n, p);
    let v = random_vec_nonzero(rng, n, p);
    let target = outer_product(&u, &v, p, &mut setup_ctr);
    let x_star: Vec<u64> = (0..k_vars).map(|_| rng.nonzero_fp(p)).collect();
    let mut ms = Vec::with_capacity(k_vars);
    let mut sum_xm = MatFp::zeros(n, n);
    for &xk in &x_star {
        let mk = random_mat(rng, n, n, p);
        let scaled = mat_scale(&mk, xk, p, &mut setup_ctr);
        sum_xm = mat_add(&sum_xm, &scaled, p);
        ms.push(mk);
    }
    let m0 = mat_sub(&target, &sum_xm, p);
    let mut pencil = Vec::with_capacity(k_vars + 1);
    pencil.push(m0);
    pencil.extend(ms);
    (pencil, x_star)
}

pub fn make_planted_rank2_pencil(
    rng: &mut SplitMix64,
    n: usize,
    k_vars: usize,
    p: u64,
) -> (Vec<MatFp>, Vec<u64>) {
    let mut setup_ctr = OpCounter::default();
    let target = loop {
        let u1 = random_vec_nonzero(rng, n, p);
        let v1 = random_vec_nonzero(rng, n, p);
        let u2 = random_vec_nonzero(rng, n, p);
        let v2 = random_vec_nonzero(rng, n, p);
        let r = mat_add(
            &outer_product(&u1, &v1, p, &mut setup_ctr),
            &outer_product(&u2, &v2, p, &mut setup_ctr),
            p,
        );
        if r.rank(p, &mut setup_ctr) == 2 {
            break r;
        }
    };
    let x_star: Vec<u64> = (0..k_vars).map(|_| rng.nonzero_fp(p)).collect();
    let mut ms = Vec::with_capacity(k_vars);
    let mut sum_xm = MatFp::zeros(n, n);
    for &xk in &x_star {
        let mk = random_mat(rng, n, n, p);
        let scaled = mat_scale(&mk, xk, p, &mut setup_ctr);
        sum_xm = mat_add(&sum_xm, &scaled, p);
        ms.push(mk);
    }
    let m0 = mat_sub(&target, &sum_xm, p);
    let mut pencil = Vec::with_capacity(k_vars + 1);
    pencil.push(m0);
    pencil.extend(ms);
    (pencil, x_star)
}

pub fn make_hfe_symmetric_rank2_pencil(
    rng: &mut SplitMix64,
    n: usize,
    k_vars: usize,
    p: u64,
) -> (Vec<MatFp>, Vec<u64>) {
    let mut setup_ctr = OpCounter::default();
    let target = loop {
        let u1 = random_vec_nonzero(rng, n, p);
        let u2 = random_vec_nonzero(rng, n, p);
        let lam = rng.nonzero_fp(p);
        let r1 = outer_product(&u1, &u1, p, &mut setup_ctr);
        let r2 = mat_scale(&outer_product(&u2, &u2, p, &mut setup_ctr), lam, p, &mut setup_ctr);
        let r = mat_add(&r1, &r2, p);
        if r.rank(p, &mut setup_ctr) == 2 {
            break r;
        }
    };
    let x_star: Vec<u64> = (0..k_vars).map(|_| rng.nonzero_fp(p)).collect();
    let mut ms = Vec::with_capacity(k_vars);
    let mut sum_xm = MatFp::zeros(n, n);
    for &xk in &x_star {
        let mk = random_sym_mat(rng, n, p);
        let scaled = mat_scale(&mk, xk, p, &mut setup_ctr);
        sum_xm = mat_add(&sum_xm, &scaled, p);
        ms.push(mk);
    }
    let m0 = mat_sub(&target, &sum_xm, p);
    let mut pencil = Vec::with_capacity(k_vars + 1);
    pencil.push(m0);
    pencil.extend(ms);
    (pencil, x_star)
}

pub fn run_full_experiment(cfg: &SeedConfig) -> FullExperimentOutput {
    // --- Sample 24 primes for Panels 1 & 2 ---
    let mut p_rng = SplitMix64::new(cfg.panel1_prime_gen);
    let mut primes = Vec::with_capacity(cfg.panel12_prime_bits.len());
    for &b in &cfg.panel12_prime_bits {
        let p = sample_prime_with_bits(&mut p_rng, b, &primes);
        primes.push(p);
    }

    // --- Panel 1: SM r=1 (5x5, K=4) & SM r=2 (6x6, K=4) + KS Verification ---
    let mut r1_rng = SplitMix64::new(cfg.panel1_r1_pencils);
    let mut r2_rng = SplitMix64::new(cfg.panel1_r2_pencils);
    let mut panel1_rows = Vec::with_capacity(primes.len());

    for (&bits, &p) in cfg.panel12_prime_bits.iter().zip(primes.iter()) {
        // Rank-1 control
        let (pencil1, x1_star) = make_planted_rank1_pencil(&mut r1_rng, cfg.r1_n, cfg.r1_k, p);
        let mut ctr1 = OpCounter::default();
        let t1 = Instant::now();
        let res1 = solve_support_minors(&pencil1, 1, p, &mut ctr1);
        let wall1 = t1.elapsed().as_secs_f64() * 1000.0;
        let r1_ok = res1.recovered_x.as_deref() == Some(x1_star.as_slice())
            && res1.consistency_ok
            && res1.recovered_rank == Some(1);

        // Rank-2 control
        let (pencil2, x2_star) = make_planted_rank2_pencil(&mut r2_rng, cfg.r2_n, cfg.r2_k, p);
        let mut ctr2 = OpCounter::default();
        let t2 = Instant::now();
        let res2 = solve_support_minors(&pencil2, 2, p, &mut ctr2);
        let wall2 = t2.elapsed().as_secs_f64() * 1000.0;
        let r2_ok = res2.recovered_x.as_deref() == Some(x2_star.as_slice())
            && res2.consistency_ok
            && res2.recovered_rank == Some(2);

        panel1_rows.push(Panel1Row {
            bits,
            p,
            r1_sm_rows: res1.sm_rows,
            r1_sm_cols: res1.sm_cols,
            r1_sm_rank: res1.sm_rank,
            r1_kernel_dim: res1.kernel_dim,
            r1_exact_match: r1_ok,
            r1_ks_verified: res1.ks_verified,
            r1_ops30: ctr1.ops30(),
            r1_wall_ms: wall1,
            r2_sm_rows: res2.sm_rows,
            r2_sm_cols: res2.sm_cols,
            r2_sm_rank: res2.sm_rank,
            r2_kernel_dim: res2.kernel_dim,
            r2_exact_match: r2_ok,
            r2_ks_verified: res2.ks_verified,
            r2_ops30: ctr2.ops30(),
            r2_wall_ms: wall2,
        });
    }

    // --- Panel 2: F_p^+ Additive-DLP Rank-1 & HFE Symmetric Rank-2 ---
    let mut add_rng = SplitMix64::new(cfg.panel2_add_dlp);
    let mut hfe_rng = SplitMix64::new(cfg.panel2_hfe_sym);
    let mut panel2_rows = Vec::with_capacity(primes.len());

    for (&bits, &p) in cfg.panel12_prime_bits.iter().zip(primes.iter()) {
        // (i) F_p^+ additive-DLP rank-1 pencil
        let g_add = add_rng.nonzero_fp(p);
        let k_secret = add_rng.range(2, p - 1);
        let q_add = fp_mul_raw(k_secret, g_add, p);

        // Canonical 2x2 check: det [[G, Q], [1, k]] == 0 and KS kernel (-k, 1)
        let mut m2 = MatFp::zeros(2, 2);
        m2.set(0, 0, g_add);
        m2.set(0, 1, q_add);
        m2.set(1, 0, 1);
        m2.set(1, 1, k_secret);
        let mut tmp_ctr = OpCounter::default();
        let add_det_zero = m2.determinant(p, &mut tmp_ctr) == 0;
        let ks_v2 = vec![fp_neg(k_secret, p), 1];
        let prod2 = m2.mul_vec(&ks_v2, p, &mut tmp_ctr);
        let add_ks_2x2 = prod2.iter().all(|&c| c == 0);

        // Public-only 3x3 rank-1 pencil M(x) = (G*R - Q*M_1) + x*(G*M_1)
        let mut setup_ctr = OpCounter::default();
        let u = random_vec_nonzero(&mut add_rng, cfg.add_dlp_n, p);
        let v = random_vec_nonzero(&mut add_rng, cfg.add_dlp_n, p);
        let r_mat = outer_product(&u, &v, p, &mut setup_ctr);
        let m1_base = loop {
            let cand = random_mat(&mut add_rng, cfg.add_dlp_n, cfg.add_dlp_n, p);
            if cand.rank(p, &mut setup_ctr) == cfg.add_dlp_n {
                break cand;
            }
        };
        let m0_add = mat_sub(
            &mat_scale(&r_mat, g_add, p, &mut setup_ctr),
            &mat_scale(&m1_base, q_add, p, &mut setup_ctr),
            p,
        );
        let m1_add = mat_scale(&m1_base, g_add, p, &mut setup_ctr);
        let add_pencil = vec![m0_add, m1_add];

        let mut ctr_add = OpCounter::default();
        let t_add = Instant::now();
        let res_add = solve_support_minors(&add_pencil, 1, p, &mut ctr_add);
        let wall_add = t_add.elapsed().as_secs_f64() * 1000.0;
        let add_sm_exact_match = res_add.recovered_x.as_deref() == Some(&[k_secret][..])
            && res_add.consistency_ok
            && res_add.recovered_rank == Some(1)
            && fp_mul_raw(k_secret, g_add, p) == q_add;

        // (ii) HFE-style symmetric rank-2 quadratic-form pencil (6x6, K=4)
        let (hfe_pencil, hfe_x_star) =
            make_hfe_symmetric_rank2_pencil(&mut hfe_rng, cfg.hfe_n, cfg.hfe_k, p);
        let hfe_symmetric = hfe_pencil.iter().all(|m| m.is_symmetric());
        let mut ctr_hfe = OpCounter::default();
        let t_hfe = Instant::now();
        let res_hfe = solve_support_minors(&hfe_pencil, 2, p, &mut ctr_hfe);
        let wall_hfe = t_hfe.elapsed().as_secs_f64() * 1000.0;
        let hfe_ok = res_hfe.recovered_x.as_deref() == Some(hfe_x_star.as_slice())
            && res_hfe.consistency_ok
            && res_hfe.recovered_rank == Some(2);

        panel2_rows.push(Panel2Row {
            bits,
            p,
            add_det_zero,
            add_ks_verified: add_ks_2x2 && res_add.ks_verified,
            add_sm_exact_match,
            add_ops30: ctr_add.ops30(),
            add_wall_ms: wall_add,
            hfe_symmetric,
            hfe_sm_rows: res_hfe.sm_rows,
            hfe_sm_cols: res_hfe.sm_cols,
            hfe_sm_rank: res_hfe.sm_rank,
            hfe_kernel_dim: res_hfe.kernel_dim,
            hfe_exact_match: hfe_ok,
            hfe_ks_verified: res_hfe.ks_verified,
            hfe_ops30: ctr_hfe.ops30(),
            hfe_wall_ms: wall_hfe,
        });
    }

    // --- Panel 3 & Panel 4: 28 Cold Prime-Order E(F_p) Curves (12b..18b) ---
    let mut c_rng = SplitMix64::new(cfg.panel3_curve_gen);
    let mut s3_rng = SplitMix64::new(cfg.panel3a_s3_targets);
    let mut hk_rng = SplitMix64::new(cfg.panel3b_hankel_targets);
    let mut rho_t_rng = SplitMix64::new(cfg.panel4_rho_targets);
    let mut used_curve_primes = Vec::with_capacity(cfg.panel34_curve_bits.len());
    let mut panel3_rows = Vec::with_capacity(cfg.panel34_curve_bits.len());

    let mut global_det_norm = Vec::new();
    let mut global_lsb = Vec::new();
    let mut global_half = Vec::new();
    let mut global_x_bins = Vec::new();
    let mut global_y_bins = Vec::new();

    for (curve_idx, &bits) in cfg.panel34_curve_bits.iter().enumerate() {
        let curve = loop {
            let p = sample_prime_with_bits(&mut c_rng, bits, &used_curve_primes);
            if let Some(c) = find_prime_order_curve(p, &mut c_rng) {
                used_curve_primes.push(p);
                break c;
            }
        };

        // --- 3A: Semaev S_3 Symmetric 4x4 Quadratic-Form Audit (1,000 targets/curve) ---
        let n_t = cfg.s3_targets_per_curve;
        let mut s3_form_parity_ok = 0usize;
        let mut s3_neg_ok = 0usize;
        let mut s3_full_rank = 0usize;
        let mut s3_zero_det = 0usize;
        let mut det_scores = Vec::with_capacity(n_t);
        let mut lsb_labels = Vec::with_capacity(n_t);
        let mut half_labels = Vec::with_capacity(n_t);
        let mut x_bins = Vec::with_capacity(n_t);
        let mut y_bins = Vec::with_capacity(n_t);

        let mut s3_ctr = OpCounter::default();
        for _ in 0..n_t {
            let k = s3_rng.range(2, curve.order - 1);
            let q = curve.scalar_mul(k, curve.g, &mut s3_ctr);
            let Point::Aff(xq, _) = q else {
                continue;
            };
            let m_s3 = semaev_s3_sym_matrix(curve.a, curve.b, xq, curve.p);
            let x1 = s3_rng.range(0, curve.p);
            let x2 = s3_rng.range(0, curve.p);
            let v = [1, x1, x2, fp_mul_raw(x1, x2, curve.p)];
            let qf = m_s3.eval_quad_form(&v, curve.p, &mut s3_ctr);
            let s3_val = eval_semaev_s3(curve.a, curve.b, x1, x2, xq, curve.p);
            if qf == s3_val && m_s3.is_symmetric() {
                s3_form_parity_ok += 1;
            }
            // Verify k <-> N - k negation invariance
            let q_neg = curve.neg(q);
            if let Point::Aff(xq_neg, _) = q_neg {
                let m_neg = semaev_s3_sym_matrix(curve.a, curve.b, xq_neg, curve.p);
                if m_neg == m_s3 {
                    s3_neg_ok += 1;
                }
            }
            let det = m_s3.determinant(curve.p, &mut s3_ctr);
            let rk = m_s3.rank(curve.p, &mut s3_ctr);
            if rk == 4 {
                s3_full_rank += 1;
            }
            if det == 0 {
                s3_zero_det += 1;
            }

            let d_norm = (det as f64) / (curve.p as f64);
            let is_odd = (k & 1) == 1;
            let is_lo = k < (curve.order / 2);
            det_scores.push(d_norm);
            lsb_labels.push(is_odd);
            half_labels.push(is_lo);

            let leg = legendre_symbol(det, curve.p);
            let leg_bin = match leg {
                -1 => 0usize,
                0 => 1usize,
                _ => 2usize,
            };
            let xb = ((det as usize) & 7) * 3 + leg_bin; // 24 bins
            let yb = ((k as usize) & 7) * 2 + usize::from(is_lo); // 16 bins
            x_bins.push(xb);
            y_bins.push(yb);

            global_det_norm.push(d_norm);
            global_lsb.push(is_odd);
            global_half.push(is_lo);
            global_x_bins.push(xb);
            global_y_bins.push(yb);
        }

        let s3_auc_lsb = roc_auc(&det_scores, &lsb_labels);
        let s3_auc_half = roc_auc(&det_scores, &half_labels);
        let (s3_mi_raw_bits, s3_mi_bc_bits) = mutual_info_bits(&x_bins, &y_bins, 24, 16);

        // --- 3B: Hankel H_m(k) Full-Rank Wall (m in {6, 8, 12}) & Target-Coupled SM Probe ---
        let max_m = *cfg.hankel_dims.iter().max().unwrap_or(&12);
        let k_hk = hk_rng.range(2, curve.order - (2 * max_m as u64) - 2);
        let mut hk_ctr = OpCounter::default();
        let t_hk = Instant::now();
        let mut hankel_ranks = Vec::with_capacity(cfg.hankel_dims.len());
        let mut hankel_full_rank_all = true;
        for &m in &cfg.hankel_dims {
            let h = build_ec_hankel_matrix(&curve, k_hk, m, &mut hk_ctr);
            let (rk, ks_basis) = h.right_kernel_basis(curve.p, &mut hk_ctr);
            hankel_ranks.push(rk);
            if rk != m || !ks_basis.is_empty() {
                hankel_full_rank_all = false;
            }
        }
        let hankel_wall_ms = t_hk.elapsed().as_secs_f64() * 1000.0;

        let q_hk = curve.scalar_mul(k_hk, curve.g, &mut OpCounter::default());
        let mut sm_probe_ctr = OpCounter::default();
        let t_sm = Instant::now();
        let ec_pencil = build_ec_target_pencil(
            &curve,
            q_hk,
            cfg.ec_pencil_n,
            cfg.ec_pencil_k,
            &mut sm_probe_ctr,
        );
        let sm_r1 = solve_support_minors(&ec_pencil, 1, curve.p, &mut sm_probe_ctr);
        let sm_r2 = solve_support_minors(&ec_pencil, 2, curve.p, &mut sm_probe_ctr);
        let ec_sm_probe_wall_ms = t_sm.elapsed().as_secs_f64() * 1000.0;

        // --- Panel 4: W=16 Negated Pollard Rho (4 targets/curve = 112 solves) ---
        let mut rho_verified = 0usize;
        let mut rho_steps_sum = 0u64;
        let mut rho_ops30_sum = 0u64;
        let mut rho_wall_sum = 0.0f64;
        let mut rho_peak_bytes = 0usize;
        let mut rho_total_restarts = 0u32;

        for t_idx in 0..cfg.rho_targets_per_curve {
            let k_rho = rho_t_rng.range(2, curve.order - 1);
            let q_rho = curve.scalar_mul(k_rho, curve.g, &mut OpCounter::default());
            let walk_seed = cfg
                .panel4_rho_walks
                .wrapping_add((curve_idx as u64) * 1000 + t_idx as u64);
            let res = pollard_rho_w16_neg(&curve, q_rho, cfg.rho_walk_width, walk_seed);
            if res.verified && res.recovered_k == k_rho {
                rho_verified += 1;
            }
            rho_steps_sum += res.steps;
            rho_ops30_sum += res.ops.ops30();
            rho_wall_sum += res.wall_ms;
            rho_peak_bytes = rho_peak_bytes.max(res.peak_bytes);
            rho_total_restarts += res.restarts;
        }
        let n_rho = cfg.rho_targets_per_curve as f64;

        panel3_rows.push(Panel3CurveRow {
            bits,
            p: curve.p,
            a: curve.a,
            b: curve.b,
            order: curve.order,
            s3_targets: n_t,
            s3_form_parity_ok,
            s3_negation_invariance_ok: s3_neg_ok,
            s3_full_rank_count: s3_full_rank,
            s3_zero_det_count: s3_zero_det,
            s3_auc_lsb,
            s3_auc_half,
            s3_mi_raw_bits,
            s3_mi_bc_bits,
            hankel_ranks,
            hankel_full_rank_all,
            hankel_ops30: hk_ctr.ops30(),
            hankel_wall_ms,
            ec_sm_r1_rank: sm_r1.sm_rank,
            ec_sm_r1_cols: sm_r1.sm_cols,
            ec_sm_r1_kernel_dim: sm_r1.kernel_dim,
            ec_sm_r2_rank: sm_r2.sm_rank,
            ec_sm_r2_cols: sm_r2.sm_cols,
            ec_sm_r2_kernel_dim: sm_r2.kernel_dim,
            ec_sm_probe_ops30: sm_probe_ctr.ops30(),
            ec_sm_probe_wall_ms,
            rho_solves: cfg.rho_targets_per_curve,
            rho_verified,
            rho_mean_steps: (rho_steps_sum as f64) / n_rho,
            rho_mean_ops30: (rho_ops30_sum as f64) / n_rho,
            rho_mean_wall_ms: rho_wall_sum / n_rho,
            rho_peak_bytes,
            rho_total_restarts,
        });
    }

    // --- 3C: Support-Minors Combinatorial Blowup Calibration ---
    let mut panel3c_rows = Vec::with_capacity(cfg.blowup_dims.len());
    for &n in &cfg.blowup_dims {
        let k_vars = n;
        let r_half = n / 2;
        let cols_half = ((k_vars + 1) as u128) * binomial_u128(n, r_half);
        let rows_half = (n as u128) * binomial_u128(n, r_half + 1);
        let r_high = n - 2;
        let cols_high = ((k_vars + 1) as u128) * binomial_u128(n, r_high);
        let rows_high = (n as u128) * binomial_u128(n, r_high + 1);
        panel3c_rows.push(BlowupRow {
            n,
            k_vars,
            r_half,
            cols_half,
            rows_half,
            log2_cols_half: (cols_half as f64).log2(),
            r_high,
            cols_high,
            rows_high,
            high_underdetermined: rows_high < cols_high,
        });
    }

    // --- OLS Scaling Fits ---
    let p12_logp: Vec<f64> = primes.iter().map(|&p| (p as f64).log2()).collect();
    let p1_r1_ols = ols_fit(
        &p12_logp,
        &panel1_rows
            .iter()
            .map(|r| (r.r1_ops30 as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p1_r2_ols = ols_fit(
        &p12_logp,
        &panel1_rows
            .iter()
            .map(|r| (r.r2_ops30 as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p2_add_ols = ols_fit(
        &p12_logp,
        &panel2_rows
            .iter()
            .map(|r| (r.add_ops30 as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p2_hfe_ols = ols_fit(
        &p12_logp,
        &panel2_rows
            .iter()
            .map(|r| (r.hfe_ops30 as f64).log2())
            .collect::<Vec<_>>(),
    );

    let p34_logn: Vec<f64> = panel3_rows
        .iter()
        .map(|r| (r.order as f64).log2())
        .collect();
    let p4_rho_ols = ols_fit(
        &p34_logn,
        &panel3_rows
            .iter()
            .map(|r| r.rho_mean_ops30.log2())
            .collect::<Vec<_>>(),
    );
    let p4_ec_sm_probe_ols = ols_fit(
        &p34_logn,
        &panel3_rows
            .iter()
            .map(|r| (r.ec_sm_probe_ops30 as f64).log2())
            .collect::<Vec<_>>(),
    );
    let p4_ec_hankel_probe_ols = ols_fit(
        &p34_logn,
        &panel3_rows
            .iter()
            .map(|r| (r.hankel_ops30 as f64).log2())
            .collect::<Vec<_>>(),
    );

    let p3c_log2_cols_ols = ols_fit(
        &panel3c_rows.iter().map(|r| r.n as f64).collect::<Vec<_>>(),
        &panel3c_rows
            .iter()
            .map(|r| r.log2_cols_half)
            .collect::<Vec<_>>(),
    );

    let p3a_global_auc_lsb = roc_auc(&global_det_norm, &global_lsb);
    let p3a_global_auc_half = roc_auc(&global_det_norm, &global_half);
    let (p3a_global_mi_raw_bits, p3a_global_mi_bc_bits) =
        mutual_info_bits(&global_x_bins, &global_y_bins, 24, 16);

    FullExperimentOutput {
        panel1_rows,
        panel2_rows,
        panel3_rows,
        panel3c_rows,
        p1_r1_ols,
        p1_r2_ols,
        p2_add_ols,
        p2_hfe_ols,
        p3a_global_auc_lsb,
        p3a_global_auc_half,
        p3a_global_mi_raw_bits,
        p3a_global_mi_bc_bits,
        p3c_log2_cols_ols,
        p4_rho_ols,
        p4_ec_sm_probe_ols,
        p4_ec_hankel_probe_ols,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_det_2x2_and_3x3_exact() {
        let p = 65521u64;
        let mut ctr = OpCounter::default();
        let mut m2 = MatFp::zeros(2, 2);
        m2.set(0, 0, 17);
        m2.set(0, 1, 23);
        m2.set(1, 0, 31);
        m2.set(1, 1, 41);
        let expected2 = fp_sub(fp_mul_raw(17, 41, p), fp_mul_raw(23, 31, p), p);
        assert_eq!(m2.determinant(p, &mut ctr), expected2);

        let mut m3 = MatFp::zeros(3, 3);
        let vals = [3, 7, 11, 13, 19, 29, 37, 43, 53];
        for i in 0..3 {
            for j in 0..3 {
                m3.set(i, j, vals[i * 3 + j]);
            }
        }
        let c0 = fp_sub(fp_mul_raw(19, 53, p), fp_mul_raw(29, 43, p), p);
        let c1 = fp_sub(fp_mul_raw(13, 53, p), fp_mul_raw(29, 37, p), p);
        let c2 = fp_sub(fp_mul_raw(13, 43, p), fp_mul_raw(19, 37, p), p);
        let expected3 = fp_add(
            fp_sub(fp_mul_raw(3, c0, p), fp_mul_raw(7, c1, p), p),
            fp_mul_raw(11, c2, p),
            p,
        );
        assert_eq!(m3.determinant(p, &mut ctr), expected3);
    }

    #[test]
    fn test_sm_r1_r2_and_hfe_positive_controls() {
        let p = 65521u64;
        let mut rng = SplitMix64::new(12345);
        let mut ctr = OpCounter::default();

        let (p1, x1) = make_planted_rank1_pencil(&mut rng, 5, 4, p);
        let r1 = solve_support_minors(&p1, 1, p, &mut ctr);
        assert_eq!(r1.sm_rows, 50);
        assert_eq!(r1.sm_cols, 25);
        assert_eq!(r1.kernel_dim, 1);
        assert_eq!(r1.recovered_x.as_deref(), Some(x1.as_slice()));
        assert!(r1.consistency_ok && r1.ks_verified);
        assert_eq!(r1.recovered_rank, Some(1));

        let (p2, x2) = make_planted_rank2_pencil(&mut rng, 6, 4, p);
        let r2 = solve_support_minors(&p2, 2, p, &mut ctr);
        assert_eq!(r2.sm_rows, 120);
        assert_eq!(r2.sm_cols, 75);
        assert_eq!(r2.kernel_dim, 1);
        assert_eq!(r2.recovered_x.as_deref(), Some(x2.as_slice()));
        assert!(r2.consistency_ok && r2.ks_verified);
        assert_eq!(r2.recovered_rank, Some(2));

        let (phfe, xhfe) = make_hfe_symmetric_rank2_pencil(&mut rng, 6, 4, p);
        assert!(phfe.iter().all(|m| m.is_symmetric()));
        let rhfe = solve_support_minors(&phfe, 2, p, &mut ctr);
        assert_eq!(rhfe.kernel_dim, 1);
        assert_eq!(rhfe.recovered_x.as_deref(), Some(xhfe.as_slice()));
        assert!(rhfe.consistency_ok && rhfe.ks_verified);
    }

    #[test]
    fn test_additive_hankel_rank_collapse_vs_ec_full_rank() {
        let p = 65521u64;
        let g = 1337u64;
        let k = 4242u64;
        let mut ctr = OpCounter::default();
        // Additive progression H_m(k)_{i,j} = (k + i + j) * g collapses to rank 2 for all m >= 2
        for &m in &[6usize, 8, 12] {
            let mut h = MatFp::zeros(m, m);
            for i in 0..m {
                for j in 0..m {
                    h.set(i, j, fp_mul_raw(k + (i + j) as u64, g, p));
                }
            }
            assert_eq!(h.rank(p, &mut ctr), 2);
        }

        // Cold prime-order E(F_p) curve preserves full rank on H_6, H_8, H_12
        let mut rng = SplitMix64::new(98765);
        let curve = find_prime_order_curve(4099, &mut rng).expect("prime-order curve");
        for &m in &[6usize, 8, 12] {
            let h = build_ec_hankel_matrix(&curve, 123, m, &mut ctr);
            assert_eq!(h.rank(curve.p, &mut ctr), m);
        }
    }

    #[test]
    fn test_semaev_s3_sym_matrix_identity() {
        let p = 4099u64;
        let mut rng = SplitMix64::new(777);
        let curve = find_prime_order_curve(p, &mut rng).expect("curve");
        let mut ctr = OpCounter::default();
        for _ in 0..50 {
            let xq = rng.range(0, p);
            let x1 = rng.range(0, p);
            let x2 = rng.range(0, p);
            let m = semaev_s3_sym_matrix(curve.a, curve.b, xq, p);
            assert!(m.is_symmetric());
            let v = [1, x1, x2, fp_mul_raw(x1, x2, p)];
            assert_eq!(
                m.eval_quad_form(&v, p, &mut ctr),
                eval_semaev_s3(curve.a, curve.b, x1, x2, xq, p)
            );
        }
    }

    #[test]
    fn test_pollard_rho_w16_neg_exact_recovery() {
        let mut rng = SplitMix64::new(555);
        let curve = find_prime_order_curve(8191, &mut rng).expect("curve");
        let k = 1234u64 % (curve.order - 2) + 2;
        let q = curve.scalar_mul(k, curve.g, &mut OpCounter::default());
        let res = pollard_rho_w16_neg(&curve, q, 16, 42);
        assert!(res.verified);
        assert_eq!(res.recovered_k, k);
        assert!(res.peak_bytes < 2048);
    }

    #[test]
    fn test_support_minors_combinatorial_blowup() {
        for &m in &[3usize, 4, 5, 6, 8, 10] {
            let n = 2 * m;
            let lhs = 1u128 << (2 * m);
            let rhs = ((2 * m + 1) as u128) * binomial_u128(n, m);
            assert!(lhs <= rhs);
            // High rank r = n - 2 is strictly underdetermined for K = n
            let cols = ((n + 1) as u128) * binomial_u128(n, n - 2);
            let rows = (n as u128) * binomial_u128(n, n - 1);
            assert!(rows < cols);
        }
    }
}
