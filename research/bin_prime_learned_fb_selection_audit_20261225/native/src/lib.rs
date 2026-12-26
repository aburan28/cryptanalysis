#![forbid(unsafe_code)]

//! Wave 61A (`BIN-PRIME-LEARNED-FB-SELECTION-AUDIT-20261225`, `EXP-BPLF-001`):
//! Zero-dependency Rust experimental engine resolving
//! `LEAD-ICB-learned-cost-model-factor-base-selection`.
//!
//! Implements:
//! - Exact binary field `F_{2^n}` arithmetic (`n in {12, 13, 14, 16, 17, 19, 23}`),
//!   Rabin irreducibility verification, exact subfield `F_{2^k} = ker(x -> x^{2^k} + x)`,
//!   and exact binary elliptic curves `E_{a,b}(F_{2^n})` (Koblitz + ordinary).
//! - Exact prime-field `F_p` arithmetic and prime-order curves `E(F_p)` (`12..18b`).
//! - Exact Montgomery-batched pair-table (`pt`) and algebraic Semaev `S_3` decomposition.
//! - Exact signed Union-Find cycle-closure linear algebra for end-to-end `m = 2` IC solves.
//! - Exact `<-1, tau>` Koblitz Pollard rho and `W = 16` Montgomery-batched prime-field Pollard rho.
//! - Exact zero-dependency gated ridge / log-linear cost model (`ic-ridge`) with strict
//!   train-only standardization, inner-CV lambda selection, and A/A null calibration.

use std::collections::HashMap;
use std::time::Instant;

// ============================================================================
// 1. Deterministic PRNG (splitmix64-v1) & Minimal Zero-Dep JSON Parser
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

    pub fn gen_range(&mut self, bound: u64) -> u64 {
        assert!(bound > 0);
        let zone = u64::MAX - (u64::MAX % bound);
        loop {
            let v = self.next_u64();
            if v < zone {
                return v % bound;
            }
        }
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

#[derive(Clone, Debug)]
pub enum JsonVal {
    Null,
    Bool(bool),
    Num(f64),
    Str(String),
    Arr(Vec<JsonVal>),
    Obj(Vec<(String, JsonVal)>),
}

impl JsonVal {
    pub fn parse(src: &str) -> Result<Self, String> {
        let bytes = src.as_bytes();
        let mut pos = 0;
        let v = Self::parse_val(bytes, &mut pos)?;
        Self::skip_ws(bytes, &mut pos);
        if pos != bytes.len() {
            return Err(format!("trailing JSON bytes at {pos}"));
        }
        Ok(v)
    }

    fn skip_ws(b: &[u8], pos: &mut usize) {
        while *pos < b.len() && matches!(b[*pos], b' ' | b'\n' | b'\r' | b'\t') {
            *pos += 1;
        }
    }

    fn parse_val(b: &[u8], pos: &mut usize) -> Result<Self, String> {
        Self::skip_ws(b, pos);
        if *pos >= b.len() {
            return Err("unexpected EOF in JSON".into());
        }
        match b[*pos] {
            b'{' => Self::parse_obj(b, pos),
            b'[' => Self::parse_arr(b, pos),
            b'"' => Ok(JsonVal::Str(Self::parse_str(b, pos)?)),
            b't' => {
                if b[*pos..].starts_with(b"true") {
                    *pos += 4;
                    Ok(JsonVal::Bool(true))
                } else {
                    Err("invalid token".into())
                }
            }
            b'f' => {
                if b[*pos..].starts_with(b"false") {
                    *pos += 5;
                    Ok(JsonVal::Bool(false))
                } else {
                    Err("invalid token".into())
                }
            }
            b'n' => {
                if b[*pos..].starts_with(b"null") {
                    *pos += 4;
                    Ok(JsonVal::Null)
                } else {
                    Err("invalid token".into())
                }
            }
            _ => Self::parse_num(b, pos),
        }
    }

    fn parse_str(b: &[u8], pos: &mut usize) -> Result<String, String> {
        if b[*pos] != b'"' {
            return Err("expected quote".into());
        }
        *pos += 1;
        let mut out = String::new();
        while *pos < b.len() {
            let c = b[*pos];
            *pos += 1;
            if c == b'"' {
                return Ok(out);
            }
            if c == b'\\' {
                if *pos >= b.len() {
                    return Err("unterminated escape".into());
                }
                let esc = b[*pos];
                *pos += 1;
                match esc {
                    b'"' => out.push('"'),
                    b'\\' => out.push('\\'),
                    b'/' => out.push('/'),
                    b'n' => out.push('\n'),
                    b'r' => out.push('\r'),
                    b't' => out.push('\t'),
                    _ => return Err("unsupported escape".into()),
                }
            } else {
                out.push(c as char);
            }
        }
        Err("unterminated string".into())
    }

    fn parse_num(b: &[u8], pos: &mut usize) -> Result<Self, String> {
        let start = *pos;
        while *pos < b.len()
            && matches!(
                b[*pos],
                b'0'..=b'9' | b'-' | b'+' | b'.' | b'e' | b'E'
            )
        {
            *pos += 1;
        }
        let s = std::str::from_utf8(&b[start..*pos]).map_err(|e| e.to_string())?;
        let num = s.parse::<f64>().map_err(|e| format!("bad number {s}: {e}"))?;
        Ok(JsonVal::Num(num))
    }

    fn parse_arr(b: &[u8], pos: &mut usize) -> Result<Self, String> {
        *pos += 1;
        let mut items = Vec::new();
        Self::skip_ws(b, pos);
        if *pos < b.len() && b[*pos] == b']' {
            *pos += 1;
            return Ok(JsonVal::Arr(items));
        }
        loop {
            items.push(Self::parse_val(b, pos)?);
            Self::skip_ws(b, pos);
            if *pos >= b.len() {
                return Err("unterminated array".into());
            }
            if b[*pos] == b']' {
                *pos += 1;
                return Ok(JsonVal::Arr(items));
            }
            if b[*pos] != b',' {
                return Err("expected comma in array".into());
            }
            *pos += 1;
        }
    }

    fn parse_obj(b: &[u8], pos: &mut usize) -> Result<Self, String> {
        *pos += 1;
        let mut fields = Vec::new();
        Self::skip_ws(b, pos);
        if *pos < b.len() && b[*pos] == b'}' {
            *pos += 1;
            return Ok(JsonVal::Obj(fields));
        }
        loop {
            Self::skip_ws(b, pos);
            let k = Self::parse_str(b, pos)?;
            Self::skip_ws(b, pos);
            if *pos >= b.len() || b[*pos] != b':' {
                return Err("expected colon".into());
            }
            *pos += 1;
            let v = Self::parse_val(b, pos)?;
            fields.push((k, v));
            Self::skip_ws(b, pos);
            if *pos >= b.len() {
                return Err("unterminated object".into());
            }
            if b[*pos] == b'}' {
                *pos += 1;
                return Ok(JsonVal::Obj(fields));
            }
            if b[*pos] != b',' {
                return Err("expected comma in object".into());
            }
            *pos += 1;
        }
    }

    pub fn get(&self, key: &str) -> Option<&JsonVal> {
        match self {
            JsonVal::Obj(fs) => fs.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }

    pub fn as_u64(&self) -> u64 {
        match self {
            JsonVal::Num(x) => *x as u64,
            _ => panic!("expected number"),
        }
    }

    pub fn as_usize(&self) -> usize {
        self.as_u64() as usize
    }

    pub fn as_f64(&self) -> f64 {
        match self {
            JsonVal::Num(x) => *x,
            _ => panic!("expected f64"),
        }
    }

    pub fn as_vec_usize(&self) -> Vec<usize> {
        match self {
            JsonVal::Arr(xs) => xs.iter().map(JsonVal::as_usize).collect(),
            _ => panic!("expected array"),
        }
    }

    pub fn as_vec_f64(&self) -> Vec<f64> {
        match self {
            JsonVal::Arr(xs) => xs.iter().map(JsonVal::as_f64).collect(),
            _ => panic!("expected array"),
        }
    }
}

#[derive(Clone, Debug)]
pub struct SeedsConfig {
    pub master_seed: u64,
    pub streams: HashMap<String, u64>,
    pub p1_degrees: Vec<usize>,
    pub p1_pool_m: usize,
    pub p1_train_pools: usize,
    pub p1_test_seeds: usize,
    pub p1_pilot_pairs: usize,
    pub p1_eval_pairs: usize,
    pub p1_aa_repeats: usize,
    pub p1_lambdas: Vec<f64>,
    pub p1_gate_r2: f64,
    pub p2_degrees: Vec<usize>,
    pub p2_dims_k: Vec<usize>,
    pub p2_pool_m: usize,
    pub p2_curves_per_deg: usize,
    pub p2_pilot_targets: usize,
    pub p2_m3_targets: usize,
    pub p2_e2e_targets: usize,
    pub p2_aa_repeats: usize,
    pub p2_lambdas: Vec<f64>,
    pub p2_gate_r2: f64,
    pub p3_bits: Vec<usize>,
    pub p3_pool_m: usize,
    pub p3_fb_scale: f64,
    pub p3_pilot_targets: usize,
    pub p3_rho_width: usize,
    pub p3_aa_repeats: usize,
    pub p3_lambdas: Vec<f64>,
    pub p3_gate_r2: f64,
}

impl SeedsConfig {
    pub fn from_json(src: &str) -> Result<Self, String> {
        let root = JsonVal::parse(src)?;
        let master_seed = root.get("master_seed").ok_or("missing master_seed")?.as_u64();
        let mut streams = HashMap::new();
        if let Some(JsonVal::Obj(fs)) = root.get("streams") {
            for (k, v) in fs {
                streams.insert(k.clone(), v.as_u64());
            }
        }
        let p1 = root.get("panel1_params").ok_or("missing panel1_params")?;
        let p2 = root.get("panel2_params").ok_or("missing panel2_params")?;
        let p3 = root.get("panel3_params").ok_or("missing panel3_params")?;
        Ok(Self {
            master_seed,
            streams,
            p1_degrees: p1.get("composite_degrees").unwrap().as_vec_usize(),
            p1_pool_m: p1.get("pool_size_m").unwrap().as_usize(),
            p1_train_pools: p1.get("train_pools_per_degree").unwrap().as_usize(),
            p1_test_seeds: p1.get("test_seeds_per_degree").unwrap().as_usize(),
            p1_pilot_pairs: p1.get("pilot_pairs").unwrap().as_usize(),
            p1_eval_pairs: p1.get("eval_pairs").unwrap().as_usize(),
            p1_aa_repeats: p1.get("aa_perm_repeats").unwrap().as_usize(),
            p1_lambdas: p1.get("ridge_lambdas").unwrap().as_vec_f64(),
            p1_gate_r2: p1.get("gate_cv_r2_threshold").unwrap().as_f64(),
            p2_degrees: p2.get("prime_degrees").unwrap().as_vec_usize(),
            p2_dims_k: p2.get("subspace_dims_k").unwrap().as_vec_usize(),
            p2_pool_m: p2.get("pool_size_m").unwrap().as_usize(),
            p2_curves_per_deg: p2.get("curves_per_degree").unwrap().as_usize(),
            p2_pilot_targets: p2.get("pilot_targets").unwrap().as_usize(),
            p2_m3_targets: p2.get("m3_eval_targets").unwrap().as_usize(),
            p2_e2e_targets: p2.get("e2e_targets_per_koblitz").unwrap().as_usize(),
            p2_aa_repeats: p2.get("aa_perm_repeats").unwrap().as_usize(),
            p2_lambdas: p2.get("ridge_lambdas").unwrap().as_vec_f64(),
            p2_gate_r2: p2.get("gate_cv_r2_threshold").unwrap().as_f64(),
            p3_bits: p3.get("prime_bits").unwrap().as_vec_usize(),
            p3_pool_m: p3.get("pool_size_m").unwrap().as_usize(),
            p3_fb_scale: p3.get("fb_size_scale_sqrt_p").unwrap().as_f64(),
            p3_pilot_targets: p3.get("pilot_targets").unwrap().as_usize(),
            p3_rho_width: p3.get("rho_walk_width").unwrap().as_usize(),
            p3_aa_repeats: p3.get("aa_perm_repeats").unwrap().as_usize(),
            p3_lambdas: p3.get("ridge_lambdas").unwrap().as_vec_f64(),
            p3_gate_r2: p3.get("gate_cv_r2_threshold").unwrap().as_f64(),
        })
    }

    pub fn stream(&self, name: &str) -> SplitMix64 {
        SplitMix64::new(*self.streams.get(name).unwrap_or(&self.master_seed))
    }
}

// ============================================================================
// 2. Exact Binary Field F_{2^n} & F_2 Linear Algebra
// ============================================================================

#[derive(Clone, Debug)]
pub struct Gf2n {
    pub n: usize,
    pub mod_poly: u32,
    pub mask: u32,
    pub trace_mask: u32,
    /// Linear preimage basis for `t^2 + t = gamma` on `ker(Tr)`.
    /// Given `gamma` with `Tr(gamma) = 0`, we express `gamma` in the image basis
    /// of `L(t) = t^2 + t` via an `n x n` GF(2) matrix `quad_solve_rows`.
    quad_solve_cols: Vec<u32>,
}

/// Binary polynomial degree (`-1` for 0).
fn poly_deg(p: u64) -> isize {
    if p == 0 {
        -1
    } else {
        (63 - p.leading_zeros()) as isize
    }
}

fn poly_rem(mut a: u64, b: u64) -> u64 {
    let db = poly_deg(b);
    assert!(db >= 0);
    while poly_deg(a) >= db {
        let shift = (poly_deg(a) - db) as u32;
        a ^= b << shift;
    }
    a
}

fn poly_mul_mod(mut a: u64, mut b: u64, m: u64) -> u64 {
    let mut res = 0u64;
    let dm = poly_deg(m) as u32;
    while b != 0 {
        if (b & 1) != 0 {
            res ^= a;
        }
        a <<= 1;
        if ((a >> dm) & 1) != 0 {
            a ^= m;
        }
        b >>= 1;
    }
    res
}

fn poly_gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        let r = poly_rem(a, b);
        a = b;
        b = r;
    }
    a
}

/// Rabin's exact irreducibility test for a polynomial `f` of degree `n` over `F_2`.
pub fn rabin_is_irreducible(f: u32, n: usize) -> bool {
    let f64 = f as u64;
    if poly_deg(f64) != n as isize || (f64 & 1) == 0 {
        return false;
    }
    // Find distinct prime factors of n
    let mut rem = n;
    let mut primes = Vec::new();
    let mut d = 2usize;
    while d * d <= rem {
        if rem.is_multiple_of(d) {
            primes.push(d);
            while rem.is_multiple_of(d) {
                rem /= d;
            }
        }
        d += 1;
    }
    if rem > 1 {
        primes.push(rem);
    }
    // Check gcd(z^{2^{n/p}} + z, f) == 1 for all prime p | n
    for p in primes {
        let k = n / p;
        let mut h = 2u64; // z
        for _ in 0..k {
            h = poly_mul_mod(h, h, f64);
        }
        if poly_gcd(h ^ 2, f64) != 1 {
            return false;
        }
    }
    // Check z^{2^n} == z (mod f)
    let mut h = 2u64;
    for _ in 0..n {
        h = poly_mul_mod(h, h, f64);
    }
    h == 2
}

pub fn default_irreducible_poly(n: usize) -> u32 {
    match n {
        12 => 0x1053,    // z^12 + z^6 + z^4 + z + 1
        13 => 0x201B,    // z^13 + z^4 + z^3 + z + 1
        14 => 0x402B,    // z^14 + z^5 + z^3 + z + 1
        16 => 0x1002B,   // z^16 + z^5 + z^3 + z + 1
        17 => 0x20009,   // z^17 + z^3 + 1
        19 => 0x80027,   // z^19 + z^5 + z^2 + z + 1
        23 => 0x800021,  // z^23 + z^5 + 1
        _ => panic!("unsupported binary degree {n}"),
    }
}

impl Gf2n {
    pub fn new(n: usize) -> Self {
        let mod_poly = default_irreducible_poly(n);
        assert!(
            rabin_is_irreducible(mod_poly, n),
            "polynomial 0x{mod_poly:x} not irreducible of degree {n}"
        );
        let mask = (1u32 << n) - 1;
        let mut gf = Self {
            n,
            mod_poly,
            mask,
            trace_mask: 0,
            quad_solve_cols: vec![0; n],
        };
        // Precompute trace mask
        let mut tm = 0u32;
        for j in 0..n {
            let mut x = 1u32 << j;
            let mut tr = x;
            for _ in 1..n {
                x = gf.sq(x);
                tr ^= x;
            }
            debug_assert!(tr == 0 || tr == 1);
            if tr == 1 {
                tm |= 1u32 << j;
            }
        }
        gf.trace_mask = tm;

        // Build exact F_2 right-inverse of L(t) = t^2 + t on ker(Tr):
        // Column j of L is L(z^j) = z^{2j} + z^j. Since L(1) = 0, columns j=1..n-1
        // span the (n-1)-dimensional hyperplane ker(Tr). Augment with pivot row
        // for Tr(gamma) so we get an invertible n x n matrix on F_2^n.
        let mut mat: Vec<(u32, u32)> = Vec::with_capacity(n);
        // Basis inputs: t_j = 1 << j for j = 1..n-1 map to L(t_j).
        for j in 1..n {
            let t = 1u32 << j;
            let img = gf.sq(t) ^ t;
            mat.push((img, t));
        }
        // Add a dummy vector with trace 1 mapped to 0 so matrix has full rank n.
        let tr1_bit = (0..n).find(|&j| ((tm >> j) & 1) == 1).unwrap();
        mat.push((1u32 << tr1_bit, 0));

        // Gauss-Jordan over F_2 to invert mat: find preimage of each unit vector e_i.
        let mut rows: Vec<(u32, u32)> = mat;
        for col in 0..n {
            let piv = (col..n).find(|&r| ((rows[r].0 >> col) & 1) == 1);
            let piv = piv.expect("L(t) + trace basis must have full rank n");
            rows.swap(col, piv);
            let prow = rows[col];
            for (r, row) in rows.iter_mut().enumerate() {
                if r != col && ((row.0 >> col) & 1) == 1 {
                    row.0 ^= prow.0;
                    row.1 ^= prow.1;
                }
            }
        }
        for (col, row) in rows.iter().enumerate().take(n) {
            debug_assert_eq!(row.0, 1u32 << col);
            gf.quad_solve_cols[col] = row.1;
        }
        gf
    }

    #[inline]
    pub fn mul(&self, mut a: u32, mut b: u32) -> u32 {
        let mut res = 0u32;
        let top = 1u32 << self.n;
        let mp = self.mod_poly;
        while b != 0 {
            if (b & 1) != 0 {
                res ^= a;
            }
            a <<= 1;
            if (a & top) != 0 {
                a ^= mp;
            }
            b >>= 1;
        }
        res
    }

    #[inline]
    pub fn sq(&self, a: u32) -> u32 {
        self.mul(a, a)
    }

    pub fn pow(&self, mut base: u32, mut exp: u64) -> u32 {
        let mut acc = 1u32;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    /// Exact multiplicative inverse in `F_{2^n}` via extended binary Euclidean algorithm.
    pub fn inv(&self, a: u32) -> u32 {
        debug_assert!(a != 0);
        let mut u = a;
        let mut v = self.mod_poly;
        let mut g1 = 1u32;
        let mut g2 = 0u32;
        while u != 1 {
            let deg_u = 31 - u.leading_zeros() as i32;
            let deg_v = 31 - v.leading_zeros() as i32;
            let mut j = deg_u - deg_v;
            if j < 0 {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
                j = -j;
            }
            u ^= v << (j as u32);
            g1 ^= g2 << (j as u32);
        }
        g1 & self.mask
    }

    /// Exact Montgomery batch inversion over `F_{2^n}` (returns `0` for `0` entries).
    pub fn batch_inv(&self, xs: &[u32], out: &mut Vec<u32>) {
        out.clear();
        out.resize(xs.len(), 0);
        let mut prefix = Vec::with_capacity(xs.len());
        let mut acc = 1u32;
        for &x in xs {
            if x != 0 {
                acc = self.mul(acc, x);
            }
            prefix.push(acc);
        }
        if acc == 0 {
            return;
        }
        let mut inv_acc = self.inv(acc);
        for i in (0..xs.len()).rev() {
            if xs[i] == 0 {
                out[i] = 0;
            } else {
                let prev = if i == 0 { 1 } else { prefix[i - 1] };
                out[i] = self.mul(inv_acc, prev);
                inv_acc = self.mul(inv_acc, xs[i]);
            }
        }
    }

    #[inline]
    pub fn trace(&self, x: u32) -> u32 {
        (x & self.trace_mask).count_ones() & 1
    }

    /// Solve `t^2 + t = gamma` in `F_{2^n}`. Returns `Some(t)` iff `Tr(gamma) == 0`.
    #[inline]
    pub fn solve_quadratic(&self, gamma: u32) -> Option<u32> {
        if self.trace(gamma) != 0 {
            return None;
        }
        let mut t = 0u32;
        let mut g = gamma;
        while g != 0 {
            let bit = g.trailing_zeros() as usize;
            t ^= self.quad_solve_cols[bit];
            g &= g - 1;
        }
        debug_assert_eq!(self.sq(t) ^ t, gamma);
        Some(t)
    }

    /// Compute exact basis of the unique subfield `F_{2^k} = ker(x -> x^{2^k} + x)` in `F_{2^n}`
    /// when `k | n`.
    pub fn subfield_basis(&self, k: usize) -> Vec<u32> {
        assert_eq!(self.n % k, 0);
        // Build columns of L_k(x) = x^{2^k} + x for basis x = 1 << j.
        let mut cols = vec![0u32; self.n];
        for (j, slot) in cols.iter_mut().enumerate() {
            let mut x = 1u32 << j;
            for _ in 0..k {
                x = self.sq(x);
            }
            *slot = x ^ (1u32 << j);
        }
        // Compute nullspace of n x n matrix `M` where `M * v = sum_j v_j * cols[j]`.
        let mut rows = vec![0u32; self.n];
        for (j, &c) in cols.iter().enumerate() {
            for (r, row) in rows.iter_mut().enumerate() {
                if ((c >> r) & 1) != 0 {
                    *row |= 1u32 << j;
                }
            }
        }
        let mut piv_cols = Vec::new();
        let mut r = 0usize;
        for c in 0..self.n {
            if let Some(p) = (r..self.n).find(|&i| ((rows[i] >> c) & 1) == 1) {
                rows.swap(r, p);
                let prow = rows[r];
                for (i, row) in rows.iter_mut().enumerate() {
                    if i != r && ((*row >> c) & 1) == 1 {
                        *row ^= prow;
                    }
                }
                piv_cols.push(c);
                r += 1;
            }
        }
        let mut is_piv = vec![false; self.n];
        for &c in &piv_cols {
            is_piv[c] = true;
        }
        let mut basis = Vec::new();
        for (free_c, &piv_flag) in is_piv.iter().enumerate().take(self.n) {
            if !piv_flag {
                let mut vec_v = 1u32 << free_c;
                for (row_idx, &pc) in piv_cols.iter().enumerate() {
                    if ((rows[row_idx] >> free_c) & 1) == 1 {
                        vec_v |= 1u32 << pc;
                    }
                }
                basis.push(vec_v);
            }
        }
        assert_eq!(basis.len(), k);
        basis
    }
}

/// Exact `F_2` rank of a slice of bit-vectors in `u32`.
pub fn gf2_rank(vecs: &[u32]) -> usize {
    let mut basis = [0u32; 32];
    let mut rank = 0usize;
    for &v_in in vecs {
        let mut v = v_in;
        while v != 0 {
            let b = 31 - v.leading_zeros() as usize;
            if basis[b] != 0 {
                v ^= basis[b];
            } else {
                basis[b] = v;
                rank += 1;
                break;
            }
        }
    }
    rank
}

/// Sample a uniformly random `k`-dimensional `F_2`-subspace of `F_{2^n}`.
pub fn sample_random_subspace(n: usize, k: usize, rng: &mut SplitMix64) -> Vec<u32> {
    let mask = (1u32 << n) - 1;
    let mut basis = Vec::with_capacity(k);
    let mut rref = [0u32; 32];
    while basis.len() < k {
        let cand = (rng.next_u64() as u32) & mask;
        if cand == 0 {
            continue;
        }
        let mut v = cand;
        while v != 0 {
            let b = 31 - v.leading_zeros() as usize;
            if rref[b] != 0 {
                v ^= rref[b];
            } else {
                rref[b] = v;
                basis.push(cand);
                break;
            }
        }
    }
    basis
}

/// Enumerate all `2^k` elements of the subspace spanned by `basis`.
pub fn enumerate_subspace(basis: &[u32]) -> Vec<u32> {
    let k = basis.len();
    let mut elems = Vec::with_capacity(1 << k);
    elems.push(0);
    for &b in basis {
        let cur_len = elems.len();
        for i in 0..cur_len {
            elems.push(elems[i] ^ b);
        }
    }
    elems
}

// ============================================================================
// 3. Binary Elliptic Curves E_{a,b}(F_{2^n}) & Pair-Table / S_3 / Koblitz Rho
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BinPoint {
    Inf,
    Affine(u32, u32),
}

#[derive(Clone, Debug)]
pub struct BinCurve {
    pub gf: Gf2n,
    pub a: u32,
    pub b: u32,
    pub order: u64,
    pub cofactor: u64,
    pub subgroup_order: u64,
    pub generator: BinPoint,
    pub is_koblitz: bool,
    pub lambda_tau: u64,
}

impl BinCurve {
    pub fn is_on_curve(&self, p: BinPoint) -> bool {
        match p {
            BinPoint::Inf => true,
            BinPoint::Affine(x, y) => {
                let y2 = self.gf.sq(y);
                let xy = self.gf.mul(x, y);
                let x2 = self.gf.sq(x);
                let x3 = self.gf.mul(x2, x);
                let ax2 = self.gf.mul(self.a, x2);
                (y2 ^ xy) == (x3 ^ ax2 ^ self.b)
            }
        }
    }

    #[inline]
    pub fn neg(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(x, x ^ y),
        }
    }

    pub fn double(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => {
                if x == 0 {
                    return BinPoint::Inf;
                }
                let lam = x ^ self.gf.mul(y, self.gf.inv(x));
                let x3 = self.gf.sq(lam) ^ lam ^ self.a;
                let y3 = self.gf.sq(x) ^ self.gf.mul(lam ^ 1, x3);
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, p: BinPoint, q: BinPoint) -> BinPoint {
        match (p, q) {
            (BinPoint::Inf, r) | (r, BinPoint::Inf) => r,
            (BinPoint::Affine(x1, y1), BinPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p);
                    }
                    return BinPoint::Inf;
                }
                let lam = self.gf.mul(y1 ^ y2, self.gf.inv(x1 ^ x2));
                let x3 = self.gf.sq(lam) ^ lam ^ x1 ^ x2 ^ self.a;
                let y3 = self.gf.mul(lam, x1 ^ x3) ^ x3 ^ y1;
                BinPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: BinPoint) -> BinPoint {
        let mut acc = BinPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    #[inline]
    pub fn frobenius_tau(&self, p: BinPoint) -> BinPoint {
        match p {
            BinPoint::Inf => BinPoint::Inf,
            BinPoint::Affine(x, y) => BinPoint::Affine(self.gf.sq(x), self.gf.sq(y)),
        }
    }

    /// Canonical point lift from `x != 0`: returns `Some((x, min(y, y^x)))` iff on curve.
    #[inline]
    pub fn lift_x(&self, x: u32) -> Option<(u32, u32)> {
        if x == 0 {
            return None;
        }
        let x2 = self.gf.sq(x);
        let gamma = x ^ self.a ^ self.gf.mul(self.b, self.gf.inv(x2));
        let t = self.gf.solve_quadratic(gamma)?;
        let y0 = self.gf.mul(x, t);
        let y1 = y0 ^ x;
        Some((x, y0.min(y1)))
    }

    /// Fast batch lift of all `x != 0` in `xs` onto `E_{a,b}(F_{2^n})` using Montgomery batch inv.
    pub fn batch_lift_xs(&self, xs: &[u32]) -> Vec<(u32, u32)> {
        let mut x2s = Vec::with_capacity(xs.len());
        for &x in xs {
            x2s.push(if x == 0 { 0 } else { self.gf.sq(x) });
        }
        let mut invs = Vec::new();
        self.gf.batch_inv(&x2s, &mut invs);
        let mut pts = Vec::new();
        for (&x, &inv_x2) in xs.iter().zip(invs.iter()) {
            if x == 0 {
                continue;
            }
            let gamma = x ^ self.a ^ self.gf.mul(self.b, inv_x2);
            if let Some(t) = self.gf.solve_quadratic(gamma) {
                let y0 = self.gf.mul(x, t);
                let y1 = y0 ^ x;
                pts.push((x, y0.min(y1)));
            }
        }
        pts
    }

    pub fn koblitz_order(n: usize, a: u32) -> u64 {
        let mu: i128 = if a == 0 { -1 } else { 1 };
        let mut t0: i128 = 2;
        let mut t1: i128 = mu;
        for _ in 1..n {
            let t2 = mu * t1 - 2 * t0;
            t0 = t1;
            t1 = t2;
        }
        ((1i128 << n) + 1 - t1) as u64
    }

    pub fn new_koblitz(n: usize, a: u32) -> Self {
        let gf = Gf2n::new(n);
        let order = Self::koblitz_order(n, a);
        let (cofactor, subgroup_order) = split_cofactor_largest_prime(order);
        let mut curve = Self {
            gf,
            a,
            b: 1,
            order,
            cofactor,
            subgroup_order,
            generator: BinPoint::Inf,
            is_koblitz: true,
            lambda_tau: 0,
        };
        let mut rng = SplitMix64::new(0x4b4f_424c_0000_0000 ^ ((n as u64) << 8) ^ (a as u64));
        curve.generator = curve.find_subgroup_generator(&mut rng);
        curve.lambda_tau = curve.compute_lambda_tau();
        curve
    }

    /// Count exact order of `E_{a,b}(F_{2^n})` via BSGS over Hasse's interval.
    pub fn count_order_bsgs(gf: &Gf2n, a: u32, b: u32, rng: &mut SplitMix64) -> u64 {
        let tmp = Self {
            gf: gf.clone(),
            a,
            b,
            order: 0,
            cofactor: 1,
            subgroup_order: 1,
            generator: BinPoint::Inf,
            is_koblitz: false,
            lambda_tau: 0,
        };
        let q = 1u64 << gf.n;
        let bound = (2.0 * (q as f64).sqrt()).ceil() as u64 + 2;
        let lo = (q + 1).saturating_sub(bound);
        let hi = q + 1 + bound;
        let mut candidates: Vec<u64> = Vec::new();
        for _attempt in 0..32 {
            // Sample random point on curve
            let p = loop {
                let x = ((rng.next_u64() as u32) & gf.mask).max(1);
                if let Some((px, py)) = tmp.lift_x(x) {
                    break BinPoint::Affine(px, py);
                }
            };
            if candidates.is_empty() {
                // BSGS on [lo, hi] for [m]P == Inf: write m = lo + i*s + j
                let width = hi - lo + 1;
                let step = ((width as f64).sqrt().ceil() as u64).max(1);
                let mut baby: HashMap<(u32, u32), Vec<u64>> = HashMap::with_capacity(step as usize);
                let mut cur = BinPoint::Inf;
                let mut zero_hits = Vec::new();
                for j in 0..step {
                    match cur {
                        BinPoint::Inf => zero_hits.push(j),
                        BinPoint::Affine(x, y) => baby.entry((x, y)).or_default().push(j),
                    }
                    cur = tmp.add(cur, p);
                }
                let giant_step = cur; // [step]P
                let mut acc = tmp.scalar_mul(lo, p);
                let n_giants = width / step + 1;
                for i in 0..=n_giants {
                    let base_m = lo + i * step;
                    match acc {
                        BinPoint::Inf => {
                            for &j in &zero_hits {
                                let m = base_m + j;
                                if m >= lo && m <= hi && m.is_multiple_of(2) {
                                    candidates.push(m);
                                }
                            }
                        }
                        BinPoint::Affine(x, y) => {
                            let neg_p = tmp.neg(BinPoint::Affine(x, y));
                            if let BinPoint::Affine(nx, ny) = neg_p {
                                if let Some(js) = baby.get(&(nx, ny)) {
                                    for &j in js {
                                        let m = base_m + j;
                                        if m >= lo && m <= hi && m.is_multiple_of(2) {
                                            candidates.push(m);
                                        }
                                    }
                                }
                            }
                        }
                    }
                    acc = tmp.add(acc, giant_step);
                }
                candidates.sort_unstable();
                candidates.dedup();
            } else {
                candidates.retain(|&m| tmp.scalar_mul(m, p) == BinPoint::Inf);
            }
            if candidates.len() == 1 {
                return candidates[0];
            }
        }
        assert_eq!(candidates.len(), 1, "BSGS order counting must find unique order");
        candidates[0]
    }

    pub fn new_ordinary_near_prime(n: usize, rng: &mut SplitMix64) -> Self {
        let gf = Gf2n::new(n);
        loop {
            let a = (rng.next_u64() & 1) as u32;
            let b = (rng.next_u64() as u32) & gf.mask;
            if b <= 1 {
                continue;
            }
            let order = Self::count_order_bsgs(&gf, a, b, rng);
            let (cofactor, r) = split_cofactor_largest_prime(order);
            if (cofactor == 2 || cofactor == 4) && is_prime_u64(r) {
                let mut curve = Self {
                    gf: gf.clone(),
                    a,
                    b,
                    order,
                    cofactor,
                    subgroup_order: r,
                    generator: BinPoint::Inf,
                    is_koblitz: false,
                    lambda_tau: 0,
                };
                curve.generator = curve.find_subgroup_generator(rng);
                return curve;
            }
        }
    }

    fn find_subgroup_generator(&self, rng: &mut SplitMix64) -> BinPoint {
        loop {
            let x = ((rng.next_u64() as u32) & self.gf.mask).max(1);
            if let Some((px, py)) = self.lift_x(x) {
                let p = BinPoint::Affine(px, py);
                let g = self.scalar_mul(self.cofactor, p);
                if g != BinPoint::Inf && self.scalar_mul(self.subgroup_order, g) == BinPoint::Inf {
                    return g;
                }
            }
        }
    }

    /// Compute exact Frobenius eigenvalue `lambda_tau` mod `r` with `tau(G) == [lambda_tau]G`.
    fn compute_lambda_tau(&self) -> u64 {
        let r = self.subgroup_order;
        assert!(is_prime_u64(r) && r > 3);
        // Solve lambda^2 - mu * lambda + 2 == 0 (mod r), where mu = (-1)^(1-a).
        // Discriminant D = mu^2 - 8 = -7 (mod r).
        let d = (r - (7 % r)) % r;
        let sqrt_d = mod_sqrt_prime(d, r).expect("Koblitz -7 must be QR mod prime r");
        let inv2 = r.div_ceil(2);
        let mu_mod = if self.a == 0 { r - 1 } else { 1 };
        let cand1 = (((mu_mod + sqrt_d) % r) as u128 * (inv2 as u128) % (r as u128)) as u64;
        let cand2 = (((mu_mod + r - sqrt_d) % r) as u128 * (inv2 as u128) % (r as u128)) as u64;
        let tau_g = self.frobenius_tau(self.generator);
        if self.scalar_mul(cand1, self.generator) == tau_g {
            cand1
        } else {
            assert_eq!(
                self.scalar_mul(cand2, self.generator),
                tau_g,
                "tau(G) must match one root of lambda^2 - mu*lambda + 2 = 0"
            );
            cand2
        }
    }

    /// Exact `<-1, tau>` canonical orbit representative of `P`:
    /// returns `(canon_x, canon_y, shift_e, sign_neg)` such that
    /// `(canon_x, canon_y) = (-1)^{sign_neg} * tau^{shift_e}(P)`.
    pub fn canonical_tau_orbit(&self, p: BinPoint) -> (u32, u32, usize, bool) {
        let BinPoint::Affine(mut x, mut y) = p else {
            return (0, 0, 0, false);
        };
        let mut best_x = x;
        let mut best_y = y;
        let mut best_e = 0usize;
        for e in 1..self.gf.n {
            x = self.gf.sq(x);
            y = self.gf.sq(y);
            if x < best_x {
                best_x = x;
                best_y = y;
                best_e = e;
            }
        }
        let neg_y = best_y ^ best_x;
        if neg_y < best_y {
            (best_x, neg_y, best_e, true)
        } else {
            (best_x, best_y, best_e, false)
        }
    }
}

/// Fast flat open-addressing pair table storing unique `x`-coordinates of `+-P_i +- P_j`.
#[derive(Clone, Debug)]
pub struct PairTable {
    keys: Vec<u32>,
    /// Packed `(i: u16, j: u16, flags: u8)`: bit 0 = P_i-P_j (else P_i+P_j), bit 1 = double 2*P_i
    vals: Vec<(u16, u16, u8)>,
    mask: usize,
    pub unique_count: usize,
    pub setup_ec_adds: u64,
}

impl PairTable {
    pub fn new(expected: usize) -> Self {
        let mut cap = 64usize;
        while cap < expected * 2 + 16 {
            cap <<= 1;
        }
        Self {
            keys: vec![u32::MAX; cap],
            vals: vec![(0, 0, 0); cap],
            mask: cap - 1,
            unique_count: 0,
            setup_ec_adds: 0,
        }
    }

    #[inline]
    fn hash_u32(x: u32) -> usize {
        let mut h = x;
        h ^= h >> 16;
        h = h.wrapping_mul(0x7feb_352d);
        h ^= h >> 15;
        h = h.wrapping_mul(0x846c_a68b);
        h ^= h >> 16;
        h as usize
    }

    #[inline]
    pub fn insert(&mut self, x: u32, i: u16, j: u16, flags: u8) {
        let mut idx = Self::hash_u32(x) & self.mask;
        loop {
            let k = self.keys[idx];
            if k == u32::MAX {
                self.keys[idx] = x;
                self.vals[idx] = (i, j, flags);
                self.unique_count += 1;
                return;
            }
            if k == x {
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    #[inline]
    pub fn lookup(&self, x: u32) -> Option<(u16, u16, u8)> {
        let mut idx = Self::hash_u32(x) & self.mask;
        loop {
            let k = self.keys[idx];
            if k == x {
                return Some(self.vals[idx]);
            }
            if k == u32::MAX {
                return None;
            }
            idx = (idx + 1) & self.mask;
        }
    }
}

/// Build exact Montgomery-batched pair table `T_2(B)` for binary curve points `fb`.
pub fn build_binary_pair_table(curve: &BinCurve, fb: &[(u32, u32)]) -> PairTable {
    let b_len = fb.len();
    let mut pt = PairTable::new(b_len * b_len + 4);
    if b_len == 0 {
        return pt;
    }
    let mut denoms = Vec::with_capacity(b_len);
    let mut invs = Vec::with_capacity(b_len);
    // 1. Doubles 2*P_i
    denoms.clear();
    for &(x, _) in fb {
        denoms.push(x);
    }
    curve.gf.batch_inv(&denoms, &mut invs);
    for (i, (&(x, y), &inv_x)) in fb.iter().zip(invs.iter()).enumerate() {
        if x == 0 {
            continue;
        }
        let lam = x ^ curve.gf.mul(y, inv_x);
        let x3 = curve.gf.sq(lam) ^ lam ^ curve.a;
        pt.insert(x3, i as u16, i as u16, 2);
        pt.setup_ec_adds += 1;
    }
    // 2. Pairwise P_i + P_j and P_i - P_j (i < j)
    for i in 0..b_len {
        let (x1, y1) = fb[i];
        denoms.clear();
        for &(x2, _) in &fb[(i + 1)..] {
            denoms.push(x1 ^ x2);
        }
        curve.gf.batch_inv(&denoms, &mut invs);
        for (off, (&(x2, y2), &inv_dx)) in fb[(i + 1)..].iter().zip(invs.iter()).enumerate() {
            let j = i + 1 + off;
            if x1 == x2 {
                continue;
            }
            // P_i + P_j
            let lam_p = curve.gf.mul(y1 ^ y2, inv_dx);
            let x_p = curve.gf.sq(lam_p) ^ lam_p ^ x1 ^ x2 ^ curve.a;
            pt.insert(x_p, i as u16, j as u16, 0);
            // P_i - P_j (where -P_j = (x2, y2 ^ x2))
            let lam_m = curve.gf.mul(y1 ^ y2 ^ x2, inv_dx);
            let x_m = curve.gf.sq(lam_m) ^ lam_m ^ x1 ^ x2 ^ curve.a;
            pt.insert(x_m, i as u16, j as u16, 1);
            pt.setup_ec_adds += 2;
        }
    }
    pt
}

/// Exact algebraic Semaev `S_3(x_1, x_2, x_R) = 0` decomposition over binary subspace `V`.
/// Returns `(Option<(i, j)>, quad_tests_performed)` where `i, j` index `fb`.
pub fn binary_algebraic_s3_decompose(
    curve: &BinCurve,
    v_elems: &[u32],
    v_membership: &[bool],
    fb_x_to_idx: &HashMap<u32, usize>,
    xr: u32,
) -> (Option<(usize, usize)>, u64) {
    let mut tests = 0u64;
    if xr == 0 {
        return (None, 0);
    }
    let xr2 = curve.gf.sq(xr);
    for &x1 in v_elems {
        if x1 == 0 {
            continue;
        }
        tests += 1;
        let x1_2 = curve.gf.sq(x1);
        let a_coef = x1_2 ^ xr2;
        let b_coef = curve.gf.mul(xr, x1);
        let c_coef = curve.gf.mul(xr2, x1_2) ^ curve.b;
        if a_coef == 0 {
            // x1 == xr => x2 = c_coef / b_coef = x(2 P_1)
            if b_coef != 0 {
                let x2 = curve.gf.mul(c_coef, curve.gf.inv(b_coef));
                if x2 != 0 && v_membership[x2 as usize] {
                    if let (Some(&i), Some(&j)) = (fb_x_to_idx.get(&x1), fb_x_to_idx.get(&x2)) {
                        return (Some((i, j)), tests);
                    }
                }
            }
            continue;
        }
        // Solve a_coef * x2^2 + b_coef * x2 + c_coef = 0
        // Set x2 = (b_coef / a_coef) * t => t^2 + t = (a_coef * c_coef) / b_coef^2
        let b2 = curve.gf.sq(b_coef);
        let rhs = curve.gf.mul(curve.gf.mul(a_coef, c_coef), curve.gf.inv(b2));
        if let Some(t) = curve.gf.solve_quadratic(rhs) {
            let scale = curve.gf.mul(b_coef, curve.gf.inv(a_coef));
            let r0 = curve.gf.mul(scale, t);
            let r1 = r0 ^ scale;
            for x2 in [r0, r1] {
                if x2 != 0 && v_membership[x2 as usize] {
                    if let (Some(&i), Some(&j)) = (fb_x_to_idx.get(&x1), fb_x_to_idx.get(&x2)) {
                        return (Some((i, j)), tests);
                    }
                }
            }
        }
    }
    (None, tests)
}

// ============================================================================
// 4. Exact Signed Union-Find Cycle-Closure Linear Algebra (mod odd prime r)
// ============================================================================

#[derive(Clone, Debug)]
pub struct SignedUfLa {
    r: u64,
    parent: Vec<usize>,
    /// Sign `s in {+1, -1}` encoded as `bool` (`false` => +1, `true` => -1):
    /// `P_u = sign(u) * P_{parent[u]} + alpha[u]*G + beta[u]*Q`
    neg_sign: Vec<bool>,
    alpha: Vec<u64>,
    beta: Vec<u64>,
    /// If root `root` has been solved as `P_root = a*G + b*Q`, store `Some((a, b))`.
    known: Vec<Option<(u64, u64)>>,
}

#[inline]
fn mod_add(a: u64, b: u64, m: u64) -> u64 {
    let s = a + b;
    if s >= m { s - m } else { s }
}

#[inline]
fn mod_sub(a: u64, b: u64, m: u64) -> u64 {
    if a >= b { a - b } else { a + m - b }
}

#[inline]
fn mod_neg(a: u64, m: u64) -> u64 {
    if a == 0 { 0 } else { m - a }
}

#[inline]
fn mod_mul(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % (m as u128)) as u64
}

pub fn mod_pow(mut a: u64, mut e: u64, m: u64) -> u64 {
    let mut acc = 1u64 % m;
    a %= m;
    while e > 0 {
        if (e & 1) != 0 {
            acc = mod_mul(acc, a, m);
        }
        a = mod_mul(a, a, m);
        e >>= 1;
    }
    acc
}

pub fn mod_inv_prime(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    mod_pow(a % p, p - 2, p)
}

impl SignedUfLa {
    pub fn new(num_vars: usize, r: u64) -> Self {
        Self {
            r,
            parent: (0..num_vars).collect(),
            neg_sign: vec![false; num_vars],
            alpha: vec![0; num_vars],
            beta: vec![0; num_vars],
            known: vec![None; num_vars],
        }
    }

    /// Find root of `u`, returning `(root, neg_sign, alpha, beta)` such that
    /// `P_u = (if neg_sign {-1} else {+1}) * P_root + alpha*G + beta*Q`.
    fn find(&mut self, u: usize) -> (usize, bool, u64, u64) {
        if self.parent[u] == u {
            return (u, false, 0, 0);
        }
        let p = self.parent[u];
        let (root, p_neg, p_a, p_b) = self.find(p);
        let u_neg = self.neg_sign[u];
        let eff_a = if u_neg {
            mod_sub(self.alpha[u], p_a, self.r)
        } else {
            mod_add(self.alpha[u], p_a, self.r)
        };
        let eff_b = if u_neg {
            mod_sub(self.beta[u], p_b, self.r)
        } else {
            mod_add(self.beta[u], p_b, self.r)
        };
        let eff_neg = u_neg ^ p_neg;
        self.parent[u] = root;
        self.neg_sign[u] = eff_neg;
        self.alpha[u] = eff_a;
        self.beta[u] = eff_b;
        (root, eff_neg, eff_a, eff_b)
    }

    fn solve_linear_eq(&self, coeff_g: u64, coeff_q: u64) -> Option<u64> {
        // coeff_g * G + coeff_q * Q = O => k = -coeff_g / coeff_q mod r
        if coeff_q == 0 {
            return None;
        }
        let neg_g = mod_neg(coeff_g, self.r);
        Some(mod_mul(neg_g, mod_inv_prime(coeff_q, self.r), self.r))
    }

    /// Add relation `a*G + b*Q = s1*P_i + s2*P_j` (where `s1, s2 in {+1, -1}` encoded as
    /// `s1_neg`, `s2_neg`). Returns `Some(k)` as soon as a non-trivial cycle solves `Q = [k]G`.
    pub fn add_relation(
        &mut self,
        i: usize,
        s1_neg: bool,
        j: usize,
        s2_neg: bool,
        a: u64,
        b: u64,
    ) -> Option<u64> {
        let r = self.r;
        let (ri, ni, ai, bi) = self.find(i);
        let (rj, nj, aj, bj) = self.find(j);
        let e1_neg = s1_neg ^ ni; // effective sign of P_{ri} on RHS
        let e2_neg = s2_neg ^ nj; // effective sign of P_{rj} on RHS
        // Move alpha/beta terms to LHS:
        // lhs_a*G + lhs_b*Q = (e1)*P_{ri} + (e2)*P_{rj}
        let mut lhs_a = a % r;
        let mut lhs_b = b % r;
        if s1_neg {
            lhs_a = mod_add(lhs_a, ai, r);
            lhs_b = mod_add(lhs_b, bi, r);
        } else {
            lhs_a = mod_sub(lhs_a, ai, r);
            lhs_b = mod_sub(lhs_b, bi, r);
        }
        if s2_neg {
            lhs_a = mod_add(lhs_a, aj, r);
            lhs_b = mod_add(lhs_b, bj, r);
        } else {
            lhs_a = mod_sub(lhs_a, aj, r);
            lhs_b = mod_sub(lhs_b, bj, r);
        }

        if ri == rj {
            if e1_neg != e2_neg {
                // P_{ri} cancels completely! lhs_a*G + lhs_b*Q = O
                return self.solve_linear_eq(lhs_a, lhs_b);
            }
            // Same sign: +-2 * P_{ri} = lhs_a*G + lhs_b*Q
            let inv2 = r.div_ceil(2);
            let pa = if e1_neg {
                mod_mul(mod_neg(lhs_a, r), inv2, r)
            } else {
                mod_mul(lhs_a, inv2, r)
            };
            let pb = if e1_neg {
                mod_mul(mod_neg(lhs_b, r), inv2, r)
            } else {
                mod_mul(lhs_b, inv2, r)
            };
            if let Some((ka, kb)) = self.known[ri] {
                let da = mod_sub(pa, ka, r);
                let db = mod_sub(pb, kb, r);
                return self.solve_linear_eq(da, db);
            }
            self.known[ri] = Some((pa, pb));
            return None;
        }

        // Different roots ri != rj:
        // If both roots are known, eliminate immediately!
        if let (Some((ka1, kb1)), Some((ka2, kb2))) = (self.known[ri], self.known[rj]) {
            let mut ra = 0u64;
            let mut rb = 0u64;
            if e1_neg {
                ra = mod_sub(ra, ka1, r);
                rb = mod_sub(rb, kb1, r);
            } else {
                ra = mod_add(ra, ka1, r);
                rb = mod_add(rb, kb1, r);
            }
            if e2_neg {
                ra = mod_sub(ra, ka2, r);
                rb = mod_sub(rb, kb2, r);
            } else {
                ra = mod_add(ra, ka2, r);
                rb = mod_add(rb, kb2, r);
            }
            let da = mod_sub(lhs_a, ra, r);
            let db = mod_sub(lhs_b, rb, r);
            return self.solve_linear_eq(da, db);
        }

        // Express P_{rj} in terms of P_{ri}:
        // (e2)*P_{rj} = (-e1)*P_{ri} + lhs_a*G + lhs_b*Q
        // => P_{rj} = (e2 ? +e1 : -e1)*P_{ri} + (e2 ? -lhs_a : +lhs_a)*G + (e2 ? -lhs_b : +lhs_b)*Q
        let link_neg = !(e1_neg ^ e2_neg);
        let link_a = if e2_neg { mod_neg(lhs_a, r) } else { lhs_a };
        let link_b = if e2_neg { mod_neg(lhs_b, r) } else { lhs_b };

        if let Some((ka2, kb2)) = self.known[rj] {
            // Also propagate known[rj] to known[ri]:
            // (e1)*P_{ri} = lhs_a*G + lhs_b*Q - (e2)*(ka2*G + kb2*Q)
            let (ra, rb) = if e2_neg {
                (mod_add(lhs_a, ka2, r), mod_add(lhs_b, kb2, r))
            } else {
                (mod_sub(lhs_a, ka2, r), mod_sub(lhs_b, kb2, r))
            };
            let pa1 = if e1_neg { mod_neg(ra, r) } else { ra };
            let pb1 = if e1_neg { mod_neg(rb, r) } else { rb };
            self.known[ri] = Some((pa1, pb1));
        }

        self.parent[rj] = ri;
        self.neg_sign[rj] = link_neg;
        self.alpha[rj] = link_a;
        self.beta[rj] = link_b;
        None
    }
}

/// Exact `<-1, tau>` Koblitz Pollard rho solver on `E_a(F_{2^n})`.
/// Returns `(k_rec, steps, ec_adds, verified)`.
pub fn koblitz_tau_pollard_rho(
    curve: &BinCurve,
    target_q: BinPoint,
    rng: &mut SplitMix64,
) -> (u64, u64, u64, bool) {
    assert!(curve.is_koblitz);
    let r = curve.subgroup_order;
    let g = curve.generator;
    // Precompute tau^e powers of lambda_tau mod r
    let mut lam_pows = vec![1u64; curve.gf.n];
    for e in 1..curve.gf.n {
        lam_pows[e] = mod_mul(lam_pows[e - 1], curve.lambda_tau, r);
    }
    // 16 deterministic r-adding step points M_j = [aj]G + [bj]Q
    let mut m_pts = Vec::with_capacity(16);
    let mut m_ab = Vec::with_capacity(16);
    for _ in 0..16 {
        let a = 1 + rng.gen_range(r - 1);
        let b = 1 + rng.gen_range(r - 1);
        let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target_q));
        m_pts.push(pt);
        m_ab.push((a, b));
    }

    let mut total_steps = 0u64;
    let mut total_adds = 0u64;
    let mut seen: HashMap<u32, (u32, u64, u64)> = HashMap::new();

    for _restart in 0..64 {
        let mut a = 1 + rng.gen_range(r - 1);
        let mut b = 1 + rng.gen_range(r - 1);
        let mut p = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target_q));
        let mut prev_x = u32::MAX;
        let max_walk = (((r as f64).sqrt() * 8.0) as u64).max(200);
        for _ in 0..max_walk {
            let (cx, cy, shift_e, neg_s) = curve.canonical_tau_orbit(p);
            let mult = lam_pows[shift_e];
            a = mod_mul(a, mult, r);
            b = mod_mul(b, mult, r);
            if neg_s {
                a = mod_neg(a, r);
                b = mod_neg(b, r);
            }
            p = BinPoint::Affine(cx, cy);

            if let Some(&(oy, oa, ob)) = seen.get(&cx) {
                // Either P == O_p or P == -O_p
                let same_y = oy == cy;
                let (da, db) = if same_y {
                    (mod_sub(a, oa, r), mod_sub(ob, b, r))
                } else {
                    (mod_add(a, oa, r), mod_neg(mod_add(b, ob, r), r))
                };
                if db != 0 {
                    let k = mod_mul(da, mod_inv_prime(db, r), r);
                    let ok = curve.scalar_mul(k, g) == target_q;
                    if ok {
                        return (k, total_steps, total_adds, true);
                    }
                }
                break; // Trivial self-collision -> fresh restart
            }
            seen.insert(cx, (cy, a, b));

            // Partition index from canonical x, with 1-step fruitless-cycle escape
            let mut idx = PairTable::hash_u32(cx) & 15;
            let mut next_p = curve.add(p, m_pts[idx]);
            total_adds += 1;
            let (nx, _, _, _) = curve.canonical_tau_orbit(next_p);
            if nx == prev_x || nx == cx || next_p == BinPoint::Inf {
                idx = (idx + 1) & 15;
                next_p = curve.add(p, m_pts[idx]);
                total_adds += 1;
            }
            prev_x = cx;
            p = next_p;
            a = mod_add(a, m_ab[idx].0, r);
            b = mod_add(b, m_ab[idx].1, r);
            total_steps += 1;
        }
    }
    (0, total_steps, total_adds, false)
}

/// Live end-to-end binary `m = 2` IC solver (either `pt` lookup or algebraic `S_3`).
/// Returns `(k_rec, total_ops, setup_ops, rel_steps, relations_found, verified)`.
pub fn binary_m2_e2e_solve(
    curve: &BinCurve,
    target_q: BinPoint,
    v_elems: &[u32],
    v_membership: &[bool],
    fb: &[(u32, u32)],
    use_pair_table: bool,
    rng: &mut SplitMix64,
) -> (u64, u64, u64, u64, u64, bool) {
    let r = curve.subgroup_order;
    let h = curve.cofactor;
    let g = curve.generator;
    let mut uf = SignedUfLa::new(fb.len(), r);

    let pt = if use_pair_table {
        Some(build_binary_pair_table(curve, fb))
    } else {
        None
    };
    let setup_ops = pt.as_ref().map_or(0, |t| t.setup_ec_adds);
    let fb_x_to_idx: HashMap<u32, usize> = if !use_pair_table {
        fb.iter().enumerate().map(|(i, &(x, _))| (x, i)).collect()
    } else {
        HashMap::new()
    };

    // Random walk R_{t+1} = R_t + G (or random linear combo) for 1 EC add per step!
    let mut a = 1 + rng.gen_range(r - 1);
    let mut b = 1 + rng.gen_range(r - 1);
    let mut cur = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target_q));
    let mut rel_steps = 0u64;
    let mut work_ops = setup_ops;
    let mut relations = 0u64;

    let max_steps = 2_000_000u64;
    while rel_steps < max_steps {
        rel_steps += 1;
        // 1 EC add to step: alternate +G and +Q pseudorandomly
        let step_q = (rel_steps & 7) == 0;
        if step_q {
            cur = curve.add(cur, target_q);
            b = mod_add(b, 1, r);
        } else {
            cur = curve.add(cur, g);
            a = mod_add(a, 1, r);
        }
        work_ops += 1;

        let BinPoint::Affine(xr, yr) = cur else {
            continue;
        };

        let hit_pair: Option<(usize, usize)> = if let Some(ref table) = pt {
            table.lookup(xr).map(|(i, j, _)| (i as usize, j as usize))
        } else {
            let (opt, qtests) =
                binary_algebraic_s3_decompose(curve, v_elems, v_membership, &fb_x_to_idx, xr);
            work_ops += qtests;
            opt
        };

        if let Some((i, j)) = hit_pair {
            let pi = BinPoint::Affine(fb[i].0, fb[i].1);
            let pj = BinPoint::Affine(fb[j].0, fb[j].1);
            let r_pt = BinPoint::Affine(xr, yr);
            let mut matched = None;
            for &(s1, s2) in &[(false, false), (false, true), (true, false), (true, true)] {
                let t1 = if s1 { curve.neg(pi) } else { pi };
                let t2 = if s2 { curve.neg(pj) } else { pj };
                if curve.add(t1, t2) == r_pt {
                    matched = Some((s1, s2));
                    break;
                }
            }
            if let Some((s1, s2)) = matched {
                relations += 1;
                // Multiply relation by cofactor h to project cleanly into <G> of order r!
                let ha = mod_mul(h % r, a, r);
                let hb = mod_mul(h % r, b, r);
                if let Some(k) = uf.add_relation(i, s1, j, s2, ha, hb) {
                    if curve.scalar_mul(k, g) == target_q {
                        return (k, work_ops, setup_ops, rel_steps, relations, true);
                    }
                }
            }
        }
    }
    (0, work_ops, setup_ops, rel_steps, relations, false)
}

// ============================================================================
// 5. Prime-Field Arithmetic, Prime-Order Curves E(F_p) & W=16 Pollard Rho
// ============================================================================

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for p in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while d.is_multiple_of(2) {
        d /= 2;
        s += 1;
    }
    for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if a >= n {
            continue;
        }
        let mut x = mod_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut witness = true;
        for _ in 0..(s - 1) {
            x = mod_mul(x, x, n);
            if x == n - 1 {
                witness = false;
                break;
            }
        }
        if witness {
            return false;
        }
    }
    true
}

pub fn split_cofactor_largest_prime(mut n: u64) -> (u64, u64) {
    let mut cof = 1u64;
    let mut d = 2u64;
    while d * d <= n && d < 1000 {
        while n.is_multiple_of(d) {
            if is_prime_u64(n) {
                return (cof, n);
            }
            cof *= d;
            n /= d;
        }
        d += 1;
    }
    (cof, n)
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = mod_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks modular square root mod odd prime `p`.
pub fn mod_sqrt_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while q.is_multiple_of(2) {
        q /= 2;
        s += 1;
    }
    let mut z = 2u64;
    while legendre_symbol(z, p) != -1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FpPoint {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct FpCurve {
    pub bits: usize,
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub generator: FpPoint,
}

impl FpCurve {
    pub fn is_on_curve(&self, pt: FpPoint) -> bool {
        match pt {
            FpPoint::Inf => true,
            FpPoint::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let rhs = mod_add(mod_add(x3, mod_mul(self.a, x, self.p), self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => FpPoint::Affine(x, mod_neg(y, self.p)),
        }
    }

    pub fn double(&self, pt: FpPoint) -> FpPoint {
        match pt {
            FpPoint::Inf => FpPoint::Inf,
            FpPoint::Affine(x, y) => {
                if y == 0 {
                    return FpPoint::Inf;
                }
                let p = self.p;
                let num = mod_add(mod_mul(3, mod_mul(x, x, p), p), self.a, p);
                let den = mod_add(y, y, p);
                let lam = mod_mul(num, mod_inv_prime(den, p), p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x, p), x, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x, x3, p), p), y, p);
                FpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn add(&self, pt1: FpPoint, pt2: FpPoint) -> FpPoint {
        match (pt1, pt2) {
            (FpPoint::Inf, r) | (r, FpPoint::Inf) => r,
            (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(pt1);
                    }
                    return FpPoint::Inf;
                }
                let lam = mod_mul(mod_sub(y2, y1, p), mod_inv_prime(mod_sub(x2, x1, p), p), p);
                let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                FpPoint::Affine(x3, y3)
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: FpPoint) -> FpPoint {
        let mut acc = FpPoint::Inf;
        while k > 0 {
            if (k & 1) != 0 {
                acc = self.add(acc, base);
            }
            base = self.double(base);
            k >>= 1;
        }
        acc
    }

    pub fn lift_x(&self, x: u64) -> Option<(u64, u64)> {
        let p = self.p;
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(self.a, x, p), p), self.b, p);
        let y = mod_sqrt_prime(rhs, p)?;
        if y == 0 {
            return None; // avoid 2-torsion
        }
        let y_neg = p - y;
        Some((x, y.min(y_neg)))
    }

    pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
        let mut total = 1i64; // point at infinity
        for x in 0..p {
            let x2 = mod_mul(x, x, p);
            let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
            total += 1 + legendre_symbol(rhs, p) as i64;
        }
        total as u64
    }

    pub fn generate_prime_order(bits: usize, rng: &mut SplitMix64) -> Self {
        let lo = 1u64 << (bits - 1);
        let hi = (1u64 << bits) - 1;
        loop {
            let mut p = lo + rng.gen_range(hi - lo);
            p |= 1;
            if p <= 7 || !is_prime_u64(p) {
                continue;
            }
            for _ in 0..16 {
                let a = 1 + rng.gen_range(p - 1);
                let b = 1 + rng.gen_range(p - 1);
                // Check non-singular: 4a^3 + 27b^2 != 0 mod p
                let disc = mod_add(
                    mod_mul(4, mod_mul(a, mod_mul(a, a, p), p), p),
                    mod_mul(27, mod_mul(b, b, p), p),
                    p,
                );
                if disc == 0 {
                    continue;
                }
                let order = Self::count_points_exact(p, a, b);
                if order != p && is_prime_u64(order) {
                    let mut curve = Self {
                        bits,
                        p,
                        a,
                        b,
                        order,
                        generator: FpPoint::Inf,
                    };
                    let g = loop {
                        let x = rng.gen_range(p);
                        if let Some((gx, gy)) = curve.lift_x(x) {
                            let pt = FpPoint::Affine(gx, gy);
                            if curve.scalar_mul(order, pt) == FpPoint::Inf {
                                break pt;
                            }
                        }
                    };
                    curve.generator = g;
                    return curve;
                }
            }
        }
    }

    pub fn batch_inv(&self, xs: &[u64], out: &mut Vec<u64>) {
        let p = self.p;
        out.clear();
        out.resize(xs.len(), 0);
        let mut prefix = Vec::with_capacity(xs.len());
        let mut acc = 1u64;
        for &x in xs {
            if x != 0 {
                acc = mod_mul(acc, x, p);
            }
            prefix.push(acc);
        }
        if acc == 0 {
            return;
        }
        let mut inv_acc = mod_inv_prime(acc, p);
        for i in (0..xs.len()).rev() {
            if xs[i] == 0 {
                out[i] = 0;
            } else {
                let prev = if i == 0 { 1 } else { prefix[i - 1] };
                out[i] = mod_mul(inv_acc, prev, p);
                inv_acc = mod_mul(inv_acc, xs[i], p);
            }
        }
    }
}

/// Build exact Montgomery-batched pair table `T_2(B)` for prime-field curve points `fb`.
pub fn build_fp_pair_table(curve: &FpCurve, fb: &[(u64, u64)]) -> PairTable {
    let b_len = fb.len();
    let p = curve.p;
    let mut pt = PairTable::new(b_len * b_len + 4);
    if b_len == 0 {
        return pt;
    }
    let mut denoms = Vec::with_capacity(b_len);
    let mut invs = Vec::with_capacity(b_len);
    // 1. Doubles 2*P_i
    denoms.clear();
    for &(_, y) in fb {
        denoms.push(mod_add(y, y, p));
    }
    curve.batch_inv(&denoms, &mut invs);
    for (i, (&(x, y), &inv_2y)) in fb.iter().zip(invs.iter()).enumerate() {
        if y == 0 {
            continue;
        }
        let num = mod_add(mod_mul(3, mod_mul(x, x, p), p), curve.a, p);
        let lam = mod_mul(num, inv_2y, p);
        let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x, p), x, p);
        pt.insert(x3 as u32, i as u16, i as u16, 2);
        pt.setup_ec_adds += 1;
    }
    // 2. Pairwise P_i + P_j and P_i - P_j (i < j)
    for i in 0..b_len {
        let (x1, y1) = fb[i];
        denoms.clear();
        for &(x2, _) in &fb[(i + 1)..] {
            denoms.push(mod_sub(x2, x1, p));
        }
        curve.batch_inv(&denoms, &mut invs);
        for (off, (&(x2, y2), &inv_dx)) in fb[(i + 1)..].iter().zip(invs.iter()).enumerate() {
            let j = i + 1 + off;
            if x1 == x2 {
                continue;
            }
            // P_i + P_j
            let lam_p = mod_mul(mod_sub(y2, y1, p), inv_dx, p);
            let x_p = mod_sub(mod_sub(mod_mul(lam_p, lam_p, p), x1, p), x2, p);
            pt.insert(x_p as u32, i as u16, j as u16, 0);
            // P_i - P_j
            let ny2 = mod_neg(y2, p);
            let lam_m = mod_mul(mod_sub(ny2, y1, p), inv_dx, p);
            let x_m = mod_sub(mod_sub(mod_mul(lam_m, lam_m, p), x1, p), x2, p);
            pt.insert(x_m as u32, i as u16, j as u16, 1);
            pt.setup_ec_adds += 2;
        }
    }
    pt
}

/// Live end-to-end prime-field `m = 2` IC solver via `PairTable` + `SignedUfLa`.
/// Returns `(k_rec, total_ec_adds, setup_ec_adds, rel_steps, relations_found, verified)`.
pub fn fp_m2_e2e_solve(
    curve: &FpCurve,
    target_q: FpPoint,
    fb: &[(u64, u64)],
    rng: &mut SplitMix64,
) -> (u64, u64, u64, u64, u64, bool) {
    let n = curve.order;
    let g = curve.generator;
    let pt = build_fp_pair_table(curve, fb);
    let setup_adds = pt.setup_ec_adds;
    let mut uf = SignedUfLa::new(fb.len(), n);

    let mut a = 1 + rng.gen_range(n - 1);
    let mut b = 1 + rng.gen_range(n - 1);
    let mut cur = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target_q));
    let mut rel_steps = 0u64;
    let mut relations = 0u64;
    let max_steps = 500_000u64;

    while rel_steps < max_steps {
        rel_steps += 1;
        if (rel_steps & 7) == 0 {
            cur = curve.add(cur, target_q);
            b = mod_add(b, 1, n);
        } else {
            cur = curve.add(cur, g);
            a = mod_add(a, 1, n);
        }
        let FpPoint::Affine(xr, yr) = cur else {
            continue;
        };
        if let Some((i16, j16, _)) = pt.lookup(xr as u32) {
            let i = i16 as usize;
            let j = j16 as usize;
            let pi = FpPoint::Affine(fb[i].0, fb[i].1);
            let pj = FpPoint::Affine(fb[j].0, fb[j].1);
            let r_pt = FpPoint::Affine(xr, yr);
            let mut matched = None;
            for &(s1, s2) in &[(false, false), (false, true), (true, false), (true, true)] {
                let t1 = if s1 { curve.neg(pi) } else { pi };
                let t2 = if s2 { curve.neg(pj) } else { pj };
                if curve.add(t1, t2) == r_pt {
                    matched = Some((s1, s2));
                    break;
                }
            }
            if let Some((s1, s2)) = matched {
                relations += 1;
                if let Some(k) = uf.add_relation(i, s1, j, s2, a, b) {
                    if curve.scalar_mul(k, g) == target_q {
                        return (k, setup_adds + rel_steps, setup_adds, rel_steps, relations, true);
                    }
                }
            }
        }
    }
    (0, setup_adds + rel_steps, setup_adds, rel_steps, relations, false)
}

/// Matched `W = 16` Montgomery-batched cycle-free prime-field Pollard rho (`O(1)` DP table).
/// Returns `(k_rec, total_ec_adds, peak_bytes, verified)`.
pub fn fp_pollard_rho_w16(
    curve: &FpCurve,
    target_q: FpPoint,
    width: usize,
    rng: &mut SplitMix64,
) -> (u64, u64, usize, bool) {
    let n = curve.order;
    let p = curve.p;
    let g = curve.generator;
    // 16 r-adding walk steps
    let mut step_pts = Vec::with_capacity(16);
    let mut step_ab = Vec::with_capacity(16);
    for _ in 0..16 {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target_q));
        step_pts.push(pt);
        step_ab.push((a, b));
    }

    // DP density targeting ~16-32 stored distinguished points (< 2 KiB RAM)
    let dp_bits = (curve.bits / 2).saturating_sub(4).max(1);
    let dp_mask = (1u64 << dp_bits) - 1;
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();

    let mut lanes: Vec<(FpPoint, u64, u64, u64, u64)> = Vec::with_capacity(width);
    for _ in 0..width {
        let a = 1 + rng.gen_range(n - 1);
        let b = 1 + rng.gen_range(n - 1);
        let pt = curve.add(curve.scalar_mul(a, g), curve.scalar_mul(b, target_q));
        lanes.push((pt, a, b, u64::MAX, 0));
    }

    let mut total_adds = 0u64;
    let mut denoms = Vec::with_capacity(width);
    let mut invs = Vec::with_capacity(width);
    let mut step_idx = vec![0usize; width];
    let max_rounds = (((n as f64).sqrt() * 24.0) as u64 / (width as u64)).max(2000);
    let stale_limit = 24 * (dp_mask + 1);

    for _round in 0..max_rounds {
        denoms.clear();
        for (l, &(pt, _, _, prev_x, _)) in lanes.iter().enumerate() {
            match pt {
                FpPoint::Inf => {
                    step_idx[l] = 0;
                    denoms.push(0);
                }
                FpPoint::Affine(x, _) => {
                    let mut idx = PairTable::hash_u32(x as u32) & 15;
                    if x == prev_x {
                        idx = (idx + 1) & 15;
                    }
                    step_idx[l] = idx;
                    if let FpPoint::Affine(mx, _) = step_pts[idx] {
                        denoms.push(mod_sub(mx, x, p));
                    } else {
                        denoms.push(0);
                    }
                }
            }
        }
        curve.batch_inv(&denoms, &mut invs);
        for l in 0..width {
            let (pt, a, b, prev_x, stale) = lanes[l];
            let cur_x = match pt {
                FpPoint::Affine(x, _) => x,
                FpPoint::Inf => u64::MAX,
            };
            let mut idx = step_idx[l];
            let (mut sa, mut sb) = step_ab[idx];
            let mut next_pt = match (pt, step_pts[idx]) {
                (FpPoint::Affine(x1, y1), FpPoint::Affine(x2, y2)) if x1 != x2 => {
                    let lam = mod_mul(mod_sub(y2, y1, p), invs[l], p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, p), p), y1, p);
                    FpPoint::Affine(x3, y3)
                }
                _ => curve.add(pt, step_pts[idx]),
            };
            total_adds += 1;
            // 1-step negation-cycle escape: if we bounced back to prev_x or cur_x, take next step
            if let FpPoint::Affine(nx, _) = next_pt {
                if nx == prev_x || nx == cur_x {
                    idx = (idx + 1) & 15;
                    sa = step_ab[idx].0;
                    sb = step_ab[idx].1;
                    next_pt = curve.add(pt, step_pts[idx]);
                    total_adds += 1;
                }
            }
            let mut na = mod_add(a, sa, n);
            let mut nb = mod_add(b, sb, n);
            let norm_pt = match next_pt {
                FpPoint::Inf => {
                    na = 1 + rng.gen_range(n - 1);
                    nb = 1 + rng.gen_range(n - 1);
                    curve.add(curve.scalar_mul(na, g), curve.scalar_mul(nb, target_q))
                }
                FpPoint::Affine(x, y) => {
                    let ny = p - y;
                    if ny < y {
                        na = mod_neg(na, n);
                        nb = mod_neg(nb, n);
                        FpPoint::Affine(x, ny)
                    } else {
                        FpPoint::Affine(x, y)
                    }
                }
            };
            let next_stale = stale + 1;
            lanes[l] = (norm_pt, na, nb, cur_x, next_stale);
            if let FpPoint::Affine(x, y) = norm_pt {
                if (x & dp_mask) == 0 {
                    if let Some(&(oy, oa, ob)) = dp_table.get(&x) {
                        let same_y = oy == y;
                        let (da, db) = if same_y {
                            (mod_sub(na, oa, n), mod_sub(ob, nb, n))
                        } else {
                            (mod_add(na, oa, n), mod_neg(mod_add(nb, ob, n), n))
                        };
                        if db != 0 {
                            let k = mod_mul(da, mod_inv_prime(db, n), n);
                            if curve.scalar_mul(k, g) == target_q {
                                let peak_bytes = width * 24 + dp_table.len() * 32;
                                return (k, total_adds, peak_bytes, true);
                            }
                        }
                        let ra = 1 + rng.gen_range(n - 1);
                        let rb = 1 + rng.gen_range(n - 1);
                        let rp = curve.add(curve.scalar_mul(ra, g), curve.scalar_mul(rb, target_q));
                        lanes[l] = (rp, ra, rb, u64::MAX, 0);
                    } else {
                        dp_table.insert(x, (y, na, nb));
                        lanes[l].4 = 0;
                    }
                } else if next_stale > stale_limit {
                    let ra = 1 + rng.gen_range(n - 1);
                    let rb = 1 + rng.gen_range(n - 1);
                    let rp = curve.add(curve.scalar_mul(ra, g), curve.scalar_mul(rb, target_q));
                    lanes[l] = (rp, ra, rb, u64::MAX, 0);
                }
            }
        }
    }
    let peak_bytes = width * 24 + dp_table.len() * 32;
    (0, total_adds, peak_bytes, false)
}

// ============================================================================
// 6. Exact Zero-Dep Gated Ridge / Log-Linear Cost Model & Statistics
// ============================================================================

#[derive(Clone, Debug)]
pub struct RidgeModel {
    pub means: Vec<f64>,
    pub stds: Vec<f64>,
    pub weights: Vec<f64>,
    pub intercept: f64,
    pub best_lambda: f64,
    pub train_cv_r2: f64,
    pub gate_open: bool,
}

fn solve_linear_system_f64(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for i in 0..n {
        let mut piv = i;
        for r in (i + 1)..n {
            if a[r][i].abs() > a[piv][i].abs() {
                piv = r;
            }
        }
        a.swap(i, piv);
        b.swap(i, piv);
        let diag = a[i][i];
        if diag.abs() < 1e-15 {
            continue;
        }
        let piv_row = a[i].clone();
        for r in (i + 1)..n {
            let factor = a[r][i] / diag;
            for (dst, &src) in a[r][i..n].iter_mut().zip(&piv_row[i..n]) {
                *dst -= factor * src;
            }
            b[r] -= factor * b[i];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut sum = b[i];
        for c in (i + 1)..n {
            sum -= a[i][c] * x[c];
        }
        x[i] = if a[i][i].abs() < 1e-15 {
            0.0
        } else {
            sum / a[i][i]
        };
    }
    x
}

fn fit_ridge_fixed_lambda(
    x_rows: &[Vec<f64>],
    y_vals: &[f64],
    lambda: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, f64) {
    let n = x_rows.len();
    let d = x_rows[0].len();
    let mut means = vec![0.0; d];
    for row in x_rows {
        for j in 0..d {
            means[j] += row[j];
        }
    }
    for m in &mut means {
        *m /= n as f64;
    }
    let mut stds = vec![0.0; d];
    for row in x_rows {
        for j in 0..d {
            let diff = row[j] - means[j];
            stds[j] += diff * diff;
        }
    }
    for s in &mut stds {
        *s = (*s / n as f64).sqrt();
        if *s < 1e-12 {
            *s = 1.0;
        }
    }
    let y_mean = y_vals.iter().sum::<f64>() / n as f64;
    let mut xtx = vec![vec![0.0; d]; d];
    let mut xty = vec![0.0; d];
    for (row, &y) in x_rows.iter().zip(y_vals.iter()) {
        let z: Vec<f64> = (0..d).map(|j| (row[j] - means[j]) / stds[j]).collect();
        let yc = y - y_mean;
        for j in 0..d {
            xty[j] += z[j] * yc;
            for k in 0..d {
                xtx[j][k] += z[j] * z[k];
            }
        }
    }
    for (j, row) in xtx.iter_mut().enumerate() {
        row[j] += lambda;
    }
    let weights = solve_linear_system_f64(xtx, xty);
    (means, stds, weights, y_mean)
}

impl RidgeModel {
    /// Fit gated ridge regression with leave-one-group-out CV strictly inside training data.
    pub fn fit_grouped_cv(
        x_train: &[Vec<f64>],
        y_train: &[f64],
        groups: &[usize],
        lambdas: &[f64],
        gate_r2_thresh: f64,
    ) -> Self {
        let mut uniq_groups: Vec<usize> = groups.to_vec();
        uniq_groups.sort_unstable();
        uniq_groups.dedup();

        let mut best_lambda = lambdas[0];
        let mut best_cv_r2 = f64::NEG_INFINITY;

        for &lam in lambdas {
            let mut preds = vec![0.0; y_train.len()];
            if uniq_groups.len() >= 2 {
                for &g in &uniq_groups {
                    let mut tr_x = Vec::new();
                    let mut tr_y = Vec::new();
                    for i in 0..x_train.len() {
                        if groups[i] != g {
                            tr_x.push(x_train[i].clone());
                            tr_y.push(y_train[i]);
                        }
                    }
                    let (ms, ss, ws, b0) = fit_ridge_fixed_lambda(&tr_x, &tr_y, lam);
                    for i in 0..x_train.len() {
                        if groups[i] == g {
                            let mut yhat = b0;
                            for j in 0..ws.len() {
                                yhat += ws[j] * (x_train[i][j] - ms[j]) / ss[j];
                            }
                            preds[i] = yhat;
                        }
                    }
                }
            } else {
                // Fallback 4-fold CV if single group
                for fold in 0..4 {
                    let mut tr_x = Vec::new();
                    let mut tr_y = Vec::new();
                    for i in 0..x_train.len() {
                        if i % 4 != fold {
                            tr_x.push(x_train[i].clone());
                            tr_y.push(y_train[i]);
                        }
                    }
                    let (ms, ss, ws, b0) = fit_ridge_fixed_lambda(&tr_x, &tr_y, lam);
                    for i in 0..x_train.len() {
                        if i % 4 == fold {
                            let mut yhat = b0;
                            for j in 0..ws.len() {
                                yhat += ws[j] * (x_train[i][j] - ms[j]) / ss[j];
                            }
                            preds[i] = yhat;
                        }
                    }
                }
            }
            let r2 = compute_r2(y_train, &preds);
            if r2 > best_cv_r2 {
                best_cv_r2 = r2;
                best_lambda = lam;
            }
        }
        let (means, stds, weights, intercept) =
            fit_ridge_fixed_lambda(x_train, y_train, best_lambda);
        Self {
            means,
            stds,
            weights,
            intercept,
            best_lambda,
            train_cv_r2: best_cv_r2,
            gate_open: best_cv_r2 > gate_r2_thresh,
        }
    }

    pub fn predict(&self, x: &[f64]) -> f64 {
        let mut yhat = self.intercept;
        for (j, &xv) in x.iter().enumerate().take(self.weights.len()) {
            yhat += self.weights[j] * (xv - self.means[j]) / self.stds[j];
        }
        yhat
    }
}

pub fn compute_r2(y_true: &[f64], y_pred: &[f64]) -> f64 {
    let n = y_true.len() as f64;
    let y_mean = y_true.iter().sum::<f64>() / n;
    let mut sse = 0.0;
    let mut sst = 0.0;
    for (&y, &yh) in y_true.iter().zip(y_pred.iter()) {
        sse += (y - yh) * (y - yh);
        sst += (y - y_mean) * (y - y_mean);
    }
    if sst < 1e-15 {
        0.0
    } else {
        1.0 - sse / sst
    }
}

fn rank_with_ties(vals: &[f64]) -> Vec<f64> {
    let n = vals.len();
    let mut idx: Vec<usize> = (0..n).collect();
    idx.sort_by(|&a, &b| vals[a].partial_cmp(&vals[b]).unwrap_or(std::cmp::Ordering::Equal));
    let mut ranks = vec![0.0; n];
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (vals[idx[j]] - vals[idx[i]]).abs() < 1e-12 {
            j += 1;
        }
        let avg_rank = (i + j - 1) as f64 * 0.5 + 1.0;
        for &pos in &idx[i..j] {
            ranks[pos] = avg_rank;
        }
        i = j;
    }
    ranks
}

pub fn pearson_corr(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len() as f64;
    let mx = x.iter().sum::<f64>() / n;
    let my = y.iter().sum::<f64>() / n;
    let mut num = 0.0;
    let mut dx2 = 0.0;
    let mut dy2 = 0.0;
    for (&a, &b) in x.iter().zip(y.iter()) {
        let da = a - mx;
        let db = b - my;
        num += da * db;
        dx2 += da * da;
        dy2 += db * db;
    }
    if dx2 < 1e-15 || dy2 < 1e-15 {
        0.0
    } else {
        num / (dx2 * dy2).sqrt()
    }
}

pub fn spearman_corr(x: &[f64], y: &[f64]) -> f64 {
    let rx = rank_with_ties(x);
    let ry = rank_with_ties(y);
    pearson_corr(&rx, &ry)
}

#[derive(Clone, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub r2: f64,
    pub ci95_lo: f64,
    pub ci95_hi: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        sxx += (x - mx) * (x - mx);
        sxy += (x - mx) * (y - my);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    let mut sst = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let pred = intercept + slope * x;
        sse += (y - pred) * (y - pred);
        sst += (y - my) * (y - my);
    }
    let se_slope = if xs.len() > 2 {
        (sse / ((xs.len() - 2) as f64) / sxx).sqrt()
    } else {
        0.0
    };
    let t_crit = 2.074; // df ~ 22 two-sided 95%
    OlsFit {
        slope,
        intercept,
        r2: if sst < 1e-15 { 1.0 } else { 1.0 - sse / sst },
        ci95_lo: slope - t_crit * se_slope,
        ci95_hi: slope + t_crit * se_slope,
    }
}

pub fn mean_f64(xs: &[f64]) -> f64 {
    if xs.is_empty() {
        0.0
    } else {
        xs.iter().sum::<f64>() / (xs.len() as f64)
    }
}

pub fn std_f64(xs: &[f64]) -> f64 {
    if xs.len() < 2 {
        return 0.0;
    }
    let m = mean_f64(xs);
    let v = xs.iter().map(|&x| (x - m) * (x - m)).sum::<f64>() / ((xs.len() - 1) as f64);
    v.sqrt()
}

// ============================================================================
// 7. Subspace Feature Extraction & Panel 1, 2, 3 Runners
// ============================================================================

#[derive(Clone, Debug)]
pub struct BinSubspaceInfo {
    pub basis: Vec<u32>,
    pub elems: Vec<u32>,
    pub dim_vv: usize,
    pub dim_v_cap_v2: usize,
    pub dim_v_plus_v2: usize,
    pub tr_zero_frac: f64,
    pub fb_points: Vec<(u32, u32)>,
}

pub fn analyze_binary_subspace(curve: &BinCurve, basis: Vec<u32>) -> BinSubspaceInfo {
    let k = basis.len();
    let gf = &curve.gf;
    let mut prods = Vec::with_capacity(k * (k + 1) / 2);
    for i in 0..k {
        for j in i..k {
            prods.push(gf.mul(basis[i], basis[j]));
        }
    }
    let dim_vv = gf2_rank(&prods);
    let mut v_and_v2 = Vec::with_capacity(2 * k);
    for &b in &basis {
        v_and_v2.push(b);
        v_and_v2.push(gf.sq(b));
    }
    let dim_v_plus_v2 = gf2_rank(&v_and_v2);
    let dim_v_cap_v2 = 2 * k - dim_v_plus_v2;
    let elems = enumerate_subspace(&basis);
    let tr_zeros = elems.iter().filter(|&&x| gf.trace(x) == 0).count();
    let tr_zero_frac = (tr_zeros as f64) / (elems.len() as f64);
    let fb_points = curve.batch_lift_xs(&elems);
    BinSubspaceInfo {
        basis,
        elems,
        dim_vv,
        dim_v_cap_v2,
        dim_v_plus_v2,
        tr_zero_frac,
        fb_points,
    }
}

/// Exact self-relation cost on a binary subspace `V`: fraction of pairs `(P_i, P_j)` in `B(V)`
/// whose sum `P_i + P_j` (or `P_i - P_j`) lands back inside `V` (`x(P_i +- P_j) in V`).
fn measure_self_relation_rate(
    curve: &BinCurve,
    info: &BinSubspaceInfo,
    v_member: &[bool],
    num_pairs: usize,
    rng: &mut SplitMix64,
) -> (f64, usize) {
    let b = info.fb_points.len();
    if b < 2 {
        return (0.0, 0);
    }
    let mut hits = 0usize;
    for _ in 0..num_pairs {
        let i = rng.gen_range(b as u64) as usize;
        let mut j = rng.gen_range((b - 1) as u64) as usize;
        if j >= i {
            j += 1;
        }
        let pi = BinPoint::Affine(info.fb_points[i].0, info.fb_points[i].1);
        let pj = BinPoint::Affine(info.fb_points[j].0, info.fb_points[j].1);
        if let BinPoint::Affine(x3, _) = curve.add(pi, pj) {
            if v_member[x3 as usize] {
                hits += 1;
            }
        }
    }
    ((hits as f64) / (num_pairs as f64), hits)
}

#[derive(Clone, Debug)]
pub struct Panel1DegreeSummary {
    pub n: usize,
    pub k: usize,
    pub seeds_tested: usize,
    pub top1_hits: usize,
    pub gate_open_count: usize,
    pub subfield_dim_vv: usize,
    pub random_mean_dim_vv: f64,
    pub subfield_dim_cap_v2: usize,
    pub random_mean_dim_cap_v2: f64,
    pub subfield_mean_cost: f64,
    pub pool_mean_cost: f64,
    pub subfield_speedup_vs_mean: f64,
    pub train_cv_r2: f64,
    pub oos_r2: f64,
    pub oos_spearman: f64,
    pub aa_perm_top1_rate: f64,
}

#[derive(Clone, Debug)]
pub struct Panel1Result {
    pub per_degree: Vec<Panel1DegreeSummary>,
    pub total_seeds: usize,
    pub total_top1_hits: usize,
    pub total_gate_open: usize,
    pub min_subfield_speedup: f64,
    pub mean_subfield_speedup: f64,
    pub mean_aa_perm_top1_rate: f64,
}

pub fn run_panel1(cfg: &SeedsConfig) -> Panel1Result {
    let mut sub_rng = cfg.stream("panel1_subspaces");
    let mut pilot_rng = cfg.stream("panel1_pilot");
    let mut aa_rng = cfg.stream("panel1_aa_perm");

    let mut per_degree = Vec::new();
    let mut total_seeds = 0usize;
    let mut total_top1 = 0usize;
    let mut total_gate = 0usize;

    for &n in &cfg.p1_degrees {
        let k = n / 2;
        let curve = BinCurve::new_koblitz(n, 0);
        let subfield_basis = curve.gf.subfield_basis(k);
        let subfield_info = analyze_binary_subspace(&curve, subfield_basis.clone());
        assert_eq!(subfield_info.dim_vv, k, "true subfield must have dim(V*V)=k");
        assert_eq!(
            subfield_info.dim_v_cap_v2, k,
            "true subfield must have dim(V cap V^2)=k"
        );

        let mut v_member = vec![false; 1 << n];
        let mut eval_candidate = |info: &BinSubspaceInfo,
                                  p_rng: &mut SplitMix64|
         -> (Vec<f64>, f64, f64) {
            for &e in &info.elems {
                v_member[e as usize] = true;
            }
            let (_, pilot_hits) =
                measure_self_relation_rate(&curve, info, &v_member, cfg.p1_pilot_pairs, p_rng);
            let (_, eval_hits) =
                measure_self_relation_rate(&curve, info, &v_member, cfg.p1_eval_pairs, p_rng);
            for &e in &info.elems {
                v_member[e as usize] = false;
            }
            let pilot_log_cost =
                (((cfg.p1_pilot_pairs + 1) as f64) / ((pilot_hits + 1) as f64)).ln();
            let true_cost = ((cfg.p1_eval_pairs + 1) as f64) / ((eval_hits + 1) as f64);
            let feats = vec![
                (info.dim_vv as f64) / (n as f64),
                (info.dim_v_cap_v2 as f64) / (k as f64),
                info.tr_zero_frac,
                pilot_log_cost,
            ];
            (feats, true_cost, true_cost.ln())
        };

        // Training pools (strictly separate seeds from test pools)
        let mut x_train = Vec::new();
        let mut y_train = Vec::new();
        let mut g_train = Vec::new();
        for pool_idx in 0..cfg.p1_train_pools {
            let plant_pos = sub_rng.gen_range(cfg.p1_pool_m as u64) as usize;
            for j in 0..cfg.p1_pool_m {
                let info = if j == plant_pos {
                    subfield_info.clone()
                } else {
                    let b = sample_random_subspace(n, k, &mut sub_rng);
                    analyze_binary_subspace(&curve, b)
                };
                let (feats, _cost, log_c) = eval_candidate(&info, &mut pilot_rng);
                x_train.push(feats);
                y_train.push(log_c);
                g_train.push(pool_idx);
            }
        }

        let model = RidgeModel::fit_grouped_cv(
            &x_train,
            &y_train,
            &g_train,
            &cfg.p1_lambdas,
            cfg.p1_gate_r2,
        );

        // Fit A/A label-permuted null models
        let mut aa_models = Vec::new();
        for _ in 0..cfg.p1_aa_repeats {
            let mut perm_y = y_train.clone();
            aa_rng.shuffle(&mut perm_y);
            aa_models.push(RidgeModel::fit_grouped_cv(
                &x_train,
                &perm_y,
                &g_train,
                &cfg.p1_lambdas,
                cfg.p1_gate_r2,
            ));
        }

        // Held-out test pools (`test_seeds_per_degree` = 10 per degree -> 30 total!)
        let mut top1_hits = 0usize;
        let mut gate_open_count = 0usize;
        let mut aa_hits = 0usize;
        let mut aa_total = 0usize;
        let mut all_y_true = Vec::new();
        let mut all_y_pred = Vec::new();
        let mut sub_costs = Vec::new();
        let mut mean_costs = Vec::new();
        let mut rand_dim_vv = Vec::new();
        let mut rand_dim_cap = Vec::new();

        for _seed_idx in 0..cfg.p1_test_seeds {
            let plant_pos = sub_rng.gen_range(cfg.p1_pool_m as u64) as usize;
            let mut pool_feats = Vec::with_capacity(cfg.p1_pool_m);
            let mut pool_costs = Vec::with_capacity(cfg.p1_pool_m);
            let mut pool_preds = Vec::with_capacity(cfg.p1_pool_m);
            for j in 0..cfg.p1_pool_m {
                let info = if j == plant_pos {
                    subfield_info.clone()
                } else {
                    let b = sample_random_subspace(n, k, &mut sub_rng);
                    let inf = analyze_binary_subspace(&curve, b);
                    rand_dim_vv.push(inf.dim_vv as f64);
                    rand_dim_cap.push(inf.dim_v_cap_v2 as f64);
                    inf
                };
                let (feats, cost, log_c) = eval_candidate(&info, &mut pilot_rng);
                let pred = model.predict(&feats);
                all_y_true.push(log_c);
                all_y_pred.push(pred);
                pool_feats.push(feats);
                pool_costs.push(cost);
                pool_preds.push(pred);
            }
            if model.gate_open {
                gate_open_count += 1;
            }
            let best_idx = pool_preds
                .iter()
                .enumerate()
                .min_by(|a, b| a.1.partial_cmp(b.1).unwrap())
                .unwrap()
                .0;
            if best_idx == plant_pos && model.gate_open {
                top1_hits += 1;
            }
            sub_costs.push(pool_costs[plant_pos]);
            mean_costs.push(mean_f64(&pool_costs));

            for am in &aa_models {
                let abest = if am.gate_open {
                    pool_feats
                        .iter()
                        .enumerate()
                        .map(|(idx, f)| (idx, am.predict(f)))
                        .min_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
                        .unwrap()
                        .0
                } else {
                    // Gated fallback selects a uniform baseline slot (index 0)
                    0
                };
                if abest == plant_pos {
                    aa_hits += 1;
                }
                aa_total += 1;
            }
        }

        let sub_m = mean_f64(&sub_costs);
        let pool_m = mean_f64(&mean_costs);
        total_seeds += cfg.p1_test_seeds;
        total_top1 += top1_hits;
        total_gate += gate_open_count;

        per_degree.push(Panel1DegreeSummary {
            n,
            k,
            seeds_tested: cfg.p1_test_seeds,
            top1_hits,
            gate_open_count,
            subfield_dim_vv: subfield_info.dim_vv,
            random_mean_dim_vv: mean_f64(&rand_dim_vv),
            subfield_dim_cap_v2: subfield_info.dim_v_cap_v2,
            random_mean_dim_cap_v2: mean_f64(&rand_dim_cap),
            subfield_mean_cost: sub_m,
            pool_mean_cost: pool_m,
            subfield_speedup_vs_mean: pool_m / sub_m,
            train_cv_r2: model.train_cv_r2,
            oos_r2: compute_r2(&all_y_true, &all_y_pred),
            oos_spearman: spearman_corr(&all_y_true, &all_y_pred),
            aa_perm_top1_rate: (aa_hits as f64) / (aa_total as f64),
        });
    }

    let speedups: Vec<f64> = per_degree.iter().map(|d| d.subfield_speedup_vs_mean).collect();
    let aa_rates: Vec<f64> = per_degree.iter().map(|d| d.aa_perm_top1_rate).collect();
    Panel1Result {
        min_subfield_speedup: speedups.iter().cloned().fold(f64::INFINITY, f64::min),
        mean_subfield_speedup: mean_f64(&speedups),
        mean_aa_perm_top1_rate: mean_f64(&aa_rates),
        per_degree,
        total_seeds,
        total_top1_hits: total_top1,
        total_gate_open: total_gate,
    }
}

// ============================================================================
// 8. Panel 2 — Prime-Degree Binary & Koblitz E_a(F_{2^n}) Audit
// ============================================================================

#[derive(Clone, Debug)]
pub struct Panel2CellSummary {
    pub n: usize,
    pub k: usize,
    pub total_subspaces: usize,
    pub rigidity_cap_violations: usize,
    pub rigidity_vv_violations: usize,
    pub mean_dim_vv: f64,
    pub mean_dim_cap_v2: f64,
    pub mean_fb_size: f64,
    // Cardinality-normalized m=2 yield (pure structural skill)
    pub norm_m2_train_cv_r2: f64,
    pub norm_m2_gate_open: bool,
    pub norm_m2_oos_r2: f64,
    pub norm_m2_oos_spearman: f64,
    pub norm_m2_top1_over_mean: f64,
    pub norm_m2_aa_perm_top1_over_mean: f64,
    // Cardinality-normalized m=3 yield (pure structural skill)
    pub norm_m3_oos_r2: f64,
    pub norm_m3_oos_spearman: f64,
    pub norm_m3_top1_over_mean: f64,
    // Raw m=2 cost (with |V cap E_a| cardinality confound!)
    pub raw_m2_struct_only_oos_r2: f64,
    pub raw_m2_struct_only_top1_over_mean: f64,
    pub raw_m2_full_oos_r2: f64,
    pub raw_m2_full_top1_over_mean: f64,
    pub raw_m2_hand_max_fb_over_mean: f64,
    pub raw_m2_hand_min_vv_over_mean: f64,
    pub raw_m2_full_over_hand_max_fb: f64,
    pub raw_m2_charged_pool_over_mean: f64,
    // Algebraic S_3 vs exact pair-table per-relation cost ratio
    pub alg_s3_over_pt_per_rel: f64,
    pub aa_split_half_ratio: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2KoblitzE2ERow {
    pub n: usize,
    pub a: u32,
    pub subgroup_order: u64,
    pub k_subspace: usize,
    pub targets: usize,
    pub verified_all: usize,
    pub alg_s3_ridge_mean_ops: f64,
    pub pt_ridge_mean_ops: f64,
    pub pt_ridge_charged_mean_ops: f64,
    pub pt_random_mean_ops: f64,
    pub tau_rho_mean_ops: f64,
    pub alg_over_pt_ratio: f64,
    pub pt_ridge_over_tau_rho: f64,
    pub pt_ridge_charged_over_pt_rand: f64,
}

#[derive(Clone, Debug)]
pub struct Panel2Result {
    pub total_subspaces: usize,
    pub total_rigidity_cap_violations: usize,
    pub total_rigidity_vv_violations: usize,
    pub cells: Vec<Panel2CellSummary>,
    pub koblitz_e2e: Vec<Panel2KoblitzE2ERow>,
    pub total_e2e_solves: usize,
    pub total_e2e_verified: usize,
    pub pt_beats_alg_count: usize,
    pub rho_beats_pt_and_ridge_count: usize,
    pub mean_norm_m2_oos_r2: f64,
    pub mean_norm_m2_top1_over_mean: f64,
    pub mean_norm_m2_aa_top1_over_mean: f64,
    pub mean_raw_struct_only_oos_r2: f64,
    pub mean_raw_full_oos_r2: f64,
    pub mean_raw_full_over_hand_max_fb: f64,
    pub max_aa_split_dev: f64,
}

struct BinCandRecord {
    curve_id: usize,
    is_holdout: bool,
    info: BinSubspaceInfo,
    struct_feats: Vec<f64>,
    full_feats: Vec<f64>,
    raw_pt_m2_cost: f64,
    norm_m2_cost: f64,
    norm_m3_cost: f64,
}

pub fn run_panel2(cfg: &SeedsConfig) -> Panel2Result {
    let mut curve_rng = cfg.stream("panel2_curves");
    let mut sub_rng = cfg.stream("panel2_subspaces");
    let mut pilot_rng = cfg.stream("panel2_pilot");
    let mut aa_rng = cfg.stream("panel2_aa_perm");
    let mut split_rng = cfg.stream("panel2_aa_split");
    let mut solve_rng = cfg.stream("panel2_solves");
    let mut rho_rng = cfg.stream("panel2_rho");

    let mut cells = Vec::new();
    let mut koblitz_e2e = Vec::new();
    let mut total_subspaces = 0usize;
    let mut total_cap_viol = 0usize;
    let mut total_vv_viol = 0usize;
    let mut total_e2e_solves = 0usize;
    let mut total_e2e_verified = 0usize;
    let mut pt_beats_alg_count = 0usize;
    let mut rho_beats_pt_and_ridge_count = 0usize;

    for &n in &cfg.p2_degrees {
        // 4 curves per prime degree: 2 train ordinary + 2 holdout (1 Koblitz + 1 ordinary)
        let koblitz_a = if n == 17 { 1 } else { 0 };
        let train_c0 = BinCurve::new_ordinary_near_prime(n, &mut curve_rng);
        let train_c1 = BinCurve::new_ordinary_near_prime(n, &mut curve_rng);
        let hold_koblitz = BinCurve::new_koblitz(n, koblitz_a);
        let hold_ord = BinCurve::new_ordinary_near_prime(n, &mut curve_rng);
        let curves = [
            (0usize, false, train_c0),
            (1usize, false, train_c1),
            (2usize, true, hold_koblitz),
            (3usize, true, hold_ord),
        ];

        for &k in &cfg.p2_dims_k {
            let mut records: Vec<BinCandRecord> = Vec::new();
            let mut cap_viol = 0usize;
            let mut vv_viol = 0usize;
            let mut alg_ratios = Vec::new();
            let mut split_a1 = Vec::new();
            let mut split_a2 = Vec::new();

            for (cid, is_holdout, curve) in &curves {
                let nx = ((curve.order - 2) / 2) as f64;
                // Generate fresh m=3 evaluation targets for this curve
                let mut m3_targets = Vec::with_capacity(cfg.p2_m3_targets);
                for _ in 0..cfg.p2_m3_targets {
                    let s = 1 + pilot_rng.gen_range(curve.subgroup_order - 1);
                    m3_targets.push(curve.scalar_mul(s, curve.generator));
                }
                // Generate fresh pilot targets for empirical pilot feature
                let mut pilot_targets = Vec::with_capacity(cfg.p2_pilot_targets);
                for _ in 0..cfg.p2_pilot_targets {
                    let s = 1 + pilot_rng.gen_range(curve.subgroup_order - 1);
                    if let BinPoint::Affine(xr, _) = curve.scalar_mul(s, curve.generator) {
                        pilot_targets.push(xr);
                    }
                }

                for _j in 0..cfg.p2_pool_m {
                    let basis = sample_random_subspace(n, k, &mut sub_rng);
                    let info = analyze_binary_subspace(curve, basis);
                    total_subspaces += 1;
                    if info.dim_v_cap_v2 > k - 1 {
                        cap_viol += 1;
                    }
                    if info.dim_vv < k + 1 {
                        vv_viol += 1;
                    }
                    let pt = build_binary_pair_table(curve, &info.fb_points);
                    let p2 = (pt.unique_count.max(1) as f64) / nx;
                    let raw_pt_m2_cost = 1.0 / p2;
                    let raw_alg_m2_cost = ((1usize << k) as f64) / p2;
                    alg_ratios.push(raw_alg_m2_cost / raw_pt_m2_cost);

                    let fb_sz = (info.fb_points.len().max(1)) as f64;
                    let expected_p2 = 1.0 - (-(fb_sz * fb_sz) / nx).exp();
                    let norm_y2 = p2 / expected_p2.max(1e-12);
                    let norm_m2_cost = 1.0 / norm_y2.max(1e-9);

                    // Pilot yield on m=2 lookups
                    let pilot_hits = pilot_targets
                        .iter()
                        .filter(|&&xr| pt.lookup(xr).is_some())
                        .count();
                    let pilot_log_cost =
                        (((pilot_targets.len() + 1) as f64) / ((pilot_hits + 1) as f64)).ln();

                    // Exact m=3 hit rate via pair table: R +- P_l in T_2(V)
                    let mut m3_hits = 0usize;
                    for &rt in &m3_targets {
                        let mut found = false;
                        for &(px, py) in &info.fb_points {
                            let pl = BinPoint::Affine(px, py);
                            if let BinPoint::Affine(x1, _) = curve.add(rt, pl) {
                                if pt.lookup(x1).is_some() {
                                    found = true;
                                    break;
                                }
                            }
                            if let BinPoint::Affine(x2, _) = curve.add(rt, curve.neg(pl)) {
                                if pt.lookup(x2).is_some() {
                                    found = true;
                                    break;
                                }
                            }
                        }
                        if found {
                            m3_hits += 1;
                        }
                    }
                    let p3 = ((m3_hits as f64) + 0.5) / ((m3_targets.len() as f64) + 1.0);
                    let expected_p3 = 1.0 - (-((2.0 / 3.0) * fb_sz * fb_sz * fb_sz) / nx).exp();
                    let norm_y3 = p3 / expected_p3.max(1e-12);
                    let norm_m3_cost = 1.0 / norm_y3.max(1e-9);

                    let struct_feats = vec![
                        (info.dim_vv as f64) / (n as f64),
                        (info.dim_v_cap_v2 as f64) / (k as f64),
                        (info.dim_v_plus_v2 as f64) / ((2 * k).min(n) as f64),
                        info.tr_zero_frac,
                    ];
                    let mut full_feats = struct_feats.clone();
                    full_feats.push((info.fb_points.len() as f64 + 1.0).ln());
                    full_feats.push(pilot_log_cost);

                    if *is_holdout {
                        if (split_rng.next_u64() & 1) == 0 {
                            split_a1.push(norm_m2_cost);
                        } else {
                            split_a2.push(norm_m2_cost);
                        }
                    }

                    records.push(BinCandRecord {
                        curve_id: *cid,
                        is_holdout: *is_holdout,
                        info,
                        struct_feats,
                        full_feats,
                        raw_pt_m2_cost,
                        norm_m2_cost,
                        norm_m3_cost,
                    });
                }
            }

            total_cap_viol += cap_viol;
            total_vv_viol += vv_viol;

            // Strict train / holdout split by curve_id
            let tr_idx: Vec<usize> = (0..records.len())
                .filter(|&i| !records[i].is_holdout)
                .collect();
            let ho_idx: Vec<usize> = (0..records.len())
                .filter(|&i| records[i].is_holdout)
                .collect();

            let x_tr_struct: Vec<Vec<f64>> =
                tr_idx.iter().map(|&i| records[i].struct_feats.clone()).collect();
            let x_tr_full: Vec<Vec<f64>> =
                tr_idx.iter().map(|&i| records[i].full_feats.clone()).collect();
            let g_tr: Vec<usize> = tr_idx.iter().map(|&i| records[i].curve_id).collect();

            // 1. Cardinality-normalized m=2 model (structural features)
            let y_tr_nm2: Vec<f64> = tr_idx.iter().map(|&i| records[i].norm_m2_cost.ln()).collect();
            let model_nm2 = RidgeModel::fit_grouped_cv(
                &x_tr_struct,
                &y_tr_nm2,
                &g_tr,
                &cfg.p2_lambdas,
                cfg.p2_gate_r2,
            );

            // 2. Cardinality-normalized m=3 model (structural features)
            let y_tr_nm3: Vec<f64> = tr_idx.iter().map(|&i| records[i].norm_m3_cost.ln()).collect();
            let model_nm3 = RidgeModel::fit_grouped_cv(
                &x_tr_struct,
                &y_tr_nm3,
                &g_tr,
                &cfg.p2_lambdas,
                cfg.p2_gate_r2,
            );

            // 3. Raw m=2 cost models: structural-only vs full (including |V cap E_a| + pilot)
            let y_tr_raw: Vec<f64> = tr_idx.iter().map(|&i| records[i].raw_pt_m2_cost.ln()).collect();
            let model_raw_struct = RidgeModel::fit_grouped_cv(
                &x_tr_struct,
                &y_tr_raw,
                &g_tr,
                &cfg.p2_lambdas,
                cfg.p2_gate_r2,
            );
            let model_raw_full = RidgeModel::fit_grouped_cv(
                &x_tr_full,
                &y_tr_raw,
                &g_tr,
                &cfg.p2_lambdas,
                cfg.p2_gate_r2,
            );

            // A/A permutation null on normalized m=2
            let mut aa_models = Vec::new();
            for _ in 0..cfg.p2_aa_repeats {
                let mut py = y_tr_nm2.clone();
                aa_rng.shuffle(&mut py);
                aa_models.push(RidgeModel::fit_grouped_cv(
                    &x_tr_struct,
                    &py,
                    &g_tr,
                    &cfg.p2_lambdas,
                    cfg.p2_gate_r2,
                ));
            }

            // Evaluate strictly out-of-sample across the 2 held-out curve pools (cid 2 and 3)
            let y_ho_nm2: Vec<f64> = ho_idx.iter().map(|&i| records[i].norm_m2_cost.ln()).collect();
            let p_ho_nm2: Vec<f64> = ho_idx
                .iter()
                .map(|&i| model_nm2.predict(&records[i].struct_feats))
                .collect();
            let y_ho_nm3: Vec<f64> = ho_idx.iter().map(|&i| records[i].norm_m3_cost.ln()).collect();
            let p_ho_nm3: Vec<f64> = ho_idx
                .iter()
                .map(|&i| model_nm3.predict(&records[i].struct_feats))
                .collect();
            let y_ho_raw: Vec<f64> = ho_idx.iter().map(|&i| records[i].raw_pt_m2_cost.ln()).collect();
            let p_ho_raw_s: Vec<f64> = ho_idx
                .iter()
                .map(|&i| model_raw_struct.predict(&records[i].struct_feats))
                .collect();
            let p_ho_raw_f: Vec<f64> = ho_idx
                .iter()
                .map(|&i| model_raw_full.predict(&records[i].full_feats))
                .collect();

            let mut nm2_ratios = Vec::new();
            let mut nm2_aa_ratios = Vec::new();
            let mut nm3_ratios = Vec::new();
            let mut raw_s_ratios = Vec::new();
            let mut raw_f_ratios = Vec::new();
            let mut hand_fb_ratios = Vec::new();
            let mut hand_vv_ratios = Vec::new();
            let mut full_over_hand_ratios = Vec::new();
            let mut charged_over_mean_ratios = Vec::new();

            for ho_cid in [2usize, 3usize] {
                let pool: Vec<&BinCandRecord> =
                    records.iter().filter(|r| r.curve_id == ho_cid).collect();
                let mean_nm2 = mean_f64(&pool.iter().map(|r| r.norm_m2_cost).collect::<Vec<_>>());
                let mean_nm3 = mean_f64(&pool.iter().map(|r| r.norm_m3_cost).collect::<Vec<_>>());
                let mean_raw =
                    mean_f64(&pool.iter().map(|r| r.raw_pt_m2_cost).collect::<Vec<_>>());

                let sel_nm2 = pool
                    .iter()
                    .min_by(|a, b| {
                        model_nm2
                            .predict(&a.struct_feats)
                            .partial_cmp(&model_nm2.predict(&b.struct_feats))
                            .unwrap()
                    })
                    .unwrap();
                nm2_ratios.push(sel_nm2.norm_m2_cost / mean_nm2);

                for am in &aa_models {
                    let sel_aa = pool
                        .iter()
                        .min_by(|a, b| {
                            am.predict(&a.struct_feats)
                                .partial_cmp(&am.predict(&b.struct_feats))
                                .unwrap()
                        })
                        .unwrap();
                    nm2_aa_ratios.push(sel_aa.norm_m2_cost / mean_nm2);
                }

                let sel_nm3 = pool
                    .iter()
                    .min_by(|a, b| {
                        model_nm3
                            .predict(&a.struct_feats)
                            .partial_cmp(&model_nm3.predict(&b.struct_feats))
                            .unwrap()
                    })
                    .unwrap();
                nm3_ratios.push(sel_nm3.norm_m3_cost / mean_nm3);

                let sel_raw_s = pool
                    .iter()
                    .min_by(|a, b| {
                        model_raw_struct
                            .predict(&a.struct_feats)
                            .partial_cmp(&model_raw_struct.predict(&b.struct_feats))
                            .unwrap()
                    })
                    .unwrap();
                raw_s_ratios.push(sel_raw_s.raw_pt_m2_cost / mean_raw);

                let sel_raw_f = pool
                    .iter()
                    .min_by(|a, b| {
                        model_raw_full
                            .predict(&a.full_feats)
                            .partial_cmp(&model_raw_full.predict(&b.full_feats))
                            .unwrap()
                    })
                    .unwrap();
                raw_f_ratios.push(sel_raw_f.raw_pt_m2_cost / mean_raw);

                let hand_fb = pool
                    .iter()
                    .max_by_key(|r| r.info.fb_points.len())
                    .unwrap();
                hand_fb_ratios.push(hand_fb.raw_pt_m2_cost / mean_raw);
                full_over_hand_ratios.push(sel_raw_f.raw_pt_m2_cost / hand_fb.raw_pt_m2_cost);

                let hand_vv = pool.iter().min_by_key(|r| r.info.dim_vv).unwrap();
                hand_vv_ratios.push(hand_vv.raw_pt_m2_cost / mean_raw);

                // Charged pool cost: M = 64 candidates * (2^k lift/feature ops + pilot_targets)
                // compared against collecting B relations on a single random base.
                let mean_fb = mean_f64(&pool.iter().map(|r| r.info.fb_points.len() as f64).collect::<Vec<_>>());
                let t_eval = ((1usize << k) + cfg.p2_pilot_targets) as f64;
                let single_base_total = mean_fb * mean_fb + mean_fb * mean_raw;
                let sel_fb = sel_raw_f.info.fb_points.len() as f64;
                let charged_total =
                    (cfg.p2_pool_m as f64) * t_eval + sel_fb * sel_fb + sel_fb * sel_raw_f.raw_pt_m2_cost;
                charged_over_mean_ratios.push(charged_total / single_base_total);
            }

            let aa_split_ratio = if !split_a1.is_empty() && !split_a2.is_empty() {
                mean_f64(&split_a1) / mean_f64(&split_a2)
            } else {
                1.0
            };

            cells.push(Panel2CellSummary {
                n,
                k,
                total_subspaces: records.len(),
                rigidity_cap_violations: cap_viol,
                rigidity_vv_violations: vv_viol,
                mean_dim_vv: mean_f64(&records.iter().map(|r| r.info.dim_vv as f64).collect::<Vec<_>>()),
                mean_dim_cap_v2: mean_f64(
                    &records
                        .iter()
                        .map(|r| r.info.dim_v_cap_v2 as f64)
                        .collect::<Vec<_>>(),
                ),
                mean_fb_size: mean_f64(
                    &records
                        .iter()
                        .map(|r| r.info.fb_points.len() as f64)
                        .collect::<Vec<_>>(),
                ),
                norm_m2_train_cv_r2: model_nm2.train_cv_r2,
                norm_m2_gate_open: model_nm2.gate_open,
                norm_m2_oos_r2: compute_r2(&y_ho_nm2, &p_ho_nm2),
                norm_m2_oos_spearman: spearman_corr(&y_ho_nm2, &p_ho_nm2),
                norm_m2_top1_over_mean: mean_f64(&nm2_ratios),
                norm_m2_aa_perm_top1_over_mean: mean_f64(&nm2_aa_ratios),
                norm_m3_oos_r2: compute_r2(&y_ho_nm3, &p_ho_nm3),
                norm_m3_oos_spearman: spearman_corr(&y_ho_nm3, &p_ho_nm3),
                norm_m3_top1_over_mean: mean_f64(&nm3_ratios),
                raw_m2_struct_only_oos_r2: compute_r2(&y_ho_raw, &p_ho_raw_s),
                raw_m2_struct_only_top1_over_mean: mean_f64(&raw_s_ratios),
                raw_m2_full_oos_r2: compute_r2(&y_ho_raw, &p_ho_raw_f),
                raw_m2_full_top1_over_mean: mean_f64(&raw_f_ratios),
                raw_m2_hand_max_fb_over_mean: mean_f64(&hand_fb_ratios),
                raw_m2_hand_min_vv_over_mean: mean_f64(&hand_vv_ratios),
                raw_m2_full_over_hand_max_fb: mean_f64(&full_over_hand_ratios),
                raw_m2_charged_pool_over_mean: mean_f64(&charged_over_mean_ratios),
                alg_s3_over_pt_per_rel: mean_f64(&alg_ratios),
                aa_split_half_ratio: aa_split_ratio,
            });

            // Live E2E verified solves on the held-out prime-degree Koblitz curve at matched
            // near-optimal m=2 subspace dimension (k=5 for n=13, k=6 for n=17, k=7 for n=19,23)
            let k_e2e = match n {
                13 => 5,
                17 => 6,
                _ => 7,
            };
            if k == k_e2e {
                let kcurve = &curves[2].2;
                let kpool: Vec<&BinCandRecord> =
                    records.iter().filter(|r| r.curve_id == 2).collect();
                let best_ridge = kpool
                    .iter()
                    .min_by(|a, b| {
                        model_raw_full
                            .predict(&a.full_feats)
                            .partial_cmp(&model_raw_full.predict(&b.full_feats))
                            .unwrap()
                    })
                    .unwrap();
                let mut v_mem_best = vec![false; 1 << n];
                for &e in &best_ridge.info.elems {
                    v_mem_best[e as usize] = true;
                }
                let pool_overhead =
                    (cfg.p2_pool_m as u64) * ((1u64 << k) + cfg.p2_pilot_targets as u64);

                let mut alg_ops_v = Vec::new();
                let mut pt_ridge_v = Vec::new();
                let mut pt_charged_v = Vec::new();
                let mut pt_rand_v = Vec::new();
                let mut rho_ops_v = Vec::new();
                let mut ver_ok = 0usize;

                for t_idx in 0..cfg.p2_e2e_targets {
                    let secret = 1 + solve_rng.gen_range(kcurve.subgroup_order - 1);
                    let target_q = kcurve.scalar_mul(secret, kcurve.generator);

                    // Arm 1: Algebraic S_3 with ic-ridge selected subspace
                    let (k1, ops1, _, _, _, ok1) = binary_m2_e2e_solve(
                        kcurve,
                        target_q,
                        &best_ridge.info.elems,
                        &v_mem_best,
                        &best_ridge.info.fb_points,
                        false,
                        &mut solve_rng,
                    );
                    assert!(ok1 && k1 == secret);

                    // Arm 2: Exact pair-table (pt) with ic-ridge selected subspace
                    let (k2, ops2, _, _, _, ok2) = binary_m2_e2e_solve(
                        kcurve,
                        target_q,
                        &best_ridge.info.elems,
                        &v_mem_best,
                        &best_ridge.info.fb_points,
                        true,
                        &mut solve_rng,
                    );
                    assert!(ok2 && k2 == secret);

                    // Arm 3: Exact pair-table (pt) with random subspace from pool
                    let rand_cand = kpool[t_idx % kpool.len()];
                    let (k3, ops3, _, _, _, ok3) = binary_m2_e2e_solve(
                        kcurve,
                        target_q,
                        &rand_cand.info.elems,
                        &v_mem_best,
                        &rand_cand.info.fb_points,
                        true,
                        &mut solve_rng,
                    );
                    assert!(ok3 && k3 == secret);

                    // Arm 4: Matched <-1, tau> Koblitz Pollard rho
                    let (k4, _steps4, adds4, ok4) =
                        koblitz_tau_pollard_rho(kcurve, target_q, &mut rho_rng);
                    assert!(ok4 && k4 == secret);

                    total_e2e_solves += 4;
                    if ok1 && ok2 && ok3 && ok4 {
                        total_e2e_verified += 4;
                        ver_ok += 4;
                    }
                    if ops2 < ops1 {
                        pt_beats_alg_count += 1;
                    }
                    if adds4 < ops2 && adds4 < ops1 {
                        rho_beats_pt_and_ridge_count += 1;
                    }

                    alg_ops_v.push(ops1 as f64);
                    pt_ridge_v.push(ops2 as f64);
                    pt_charged_v.push((ops2 + pool_overhead) as f64);
                    pt_rand_v.push(ops3 as f64);
                    rho_ops_v.push(adds4 as f64);
                }

                let m_alg = mean_f64(&alg_ops_v);
                let m_pt_r = mean_f64(&pt_ridge_v);
                let m_pt_c = mean_f64(&pt_charged_v);
                let m_pt_rnd = mean_f64(&pt_rand_v);
                let m_rho = mean_f64(&rho_ops_v);
                koblitz_e2e.push(Panel2KoblitzE2ERow {
                    n,
                    a: koblitz_a,
                    subgroup_order: kcurve.subgroup_order,
                    k_subspace: k,
                    targets: cfg.p2_e2e_targets,
                    verified_all: ver_ok,
                    alg_s3_ridge_mean_ops: m_alg,
                    pt_ridge_mean_ops: m_pt_r,
                    pt_ridge_charged_mean_ops: m_pt_c,
                    pt_random_mean_ops: m_pt_rnd,
                    tau_rho_mean_ops: m_rho,
                    alg_over_pt_ratio: m_alg / m_pt_r,
                    pt_ridge_over_tau_rho: m_pt_r / m_rho,
                    pt_ridge_charged_over_pt_rand: m_pt_c / m_pt_rnd,
                });
            }
        }
    }

    let max_aa_split_dev = cells
        .iter()
        .map(|c| (c.aa_split_half_ratio - 1.0).abs())
        .fold(0.0f64, f64::max);

    Panel2Result {
        total_subspaces,
        total_rigidity_cap_violations: total_cap_viol,
        total_rigidity_vv_violations: total_vv_viol,
        mean_norm_m2_oos_r2: mean_f64(&cells.iter().map(|c| c.norm_m2_oos_r2).collect::<Vec<_>>()),
        mean_norm_m2_top1_over_mean: mean_f64(
            &cells.iter().map(|c| c.norm_m2_top1_over_mean).collect::<Vec<_>>(),
        ),
        mean_norm_m2_aa_top1_over_mean: mean_f64(
            &cells
                .iter()
                .map(|c| c.norm_m2_aa_perm_top1_over_mean)
                .collect::<Vec<_>>(),
        ),
        mean_raw_struct_only_oos_r2: mean_f64(
            &cells
                .iter()
                .map(|c| c.raw_m2_struct_only_oos_r2)
                .collect::<Vec<_>>(),
        ),
        mean_raw_full_oos_r2: mean_f64(&cells.iter().map(|c| c.raw_m2_full_oos_r2).collect::<Vec<_>>()),
        mean_raw_full_over_hand_max_fb: mean_f64(
            &cells
                .iter()
                .map(|c| c.raw_m2_full_over_hand_max_fb)
                .collect::<Vec<_>>(),
        ),
        max_aa_split_dev,
        cells,
        koblitz_e2e,
        total_e2e_solves,
        total_e2e_verified,
        pt_beats_alg_count,
        rho_beats_pt_and_ridge_count,
    }
}

// ============================================================================
// 9. Panel 3 — Prime-Field E(F_p) Analog (`24` Curves `12..18b`, `M = 64`)
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum FpBaseFamily {
    XInterval,
    ApFlat,
    ResidueSet,
    RandomSubset,
}

fn generate_fp_factor_base(
    curve: &FpCurve,
    b0: usize,
    family: FpBaseFamily,
    rng: &mut SplitMix64,
) -> Vec<(u64, u64)> {
    let p = curve.p;
    let mut pts = Vec::with_capacity(b0);
    let mut used = vec![false; p as usize];
    match family {
        FpBaseFamily::XInterval => {
            let mut x = rng.gen_range(p);
            while pts.len() < b0 {
                if !used[x as usize] {
                    if let Some(pt) = curve.lift_x(x) {
                        used[x as usize] = true;
                        pts.push(pt);
                    }
                }
                x = if x + 1 == p { 0 } else { x + 1 };
            }
        }
        FpBaseFamily::ApFlat => {
            let mut x = rng.gen_range(p);
            let stride = 2 + rng.gen_range(p - 3);
            while pts.len() < b0 {
                if !used[x as usize] {
                    if let Some(pt) = curve.lift_x(x) {
                        used[x as usize] = true;
                        pts.push(pt);
                    }
                }
                x = mod_add(x, stride, p);
            }
        }
        FpBaseFamily::ResidueSet => {
            // QR or QNR residue filter (alternating across candidates)
            let want_qr = (rng.next_u64() & 1) == 0;
            let mut x = 1 + rng.gen_range(p - 1);
            let step = 1 + rng.gen_range(p - 2);
            let mut tries = 0usize;
            while pts.len() < b0 {
                tries += 1;
                if !used[x as usize] {
                    let leg = legendre_symbol(x, p);
                    let ok_res = if tries > (p as usize) * 2 {
                        true
                    } else if want_qr {
                        leg == 1
                    } else {
                        leg == -1
                    };
                    if ok_res {
                        if let Some(pt) = curve.lift_x(x) {
                            used[x as usize] = true;
                            pts.push(pt);
                        }
                    }
                }
                x = mod_add(x, step, p);
            }
        }
        FpBaseFamily::RandomSubset => {
            while pts.len() < b0 {
                let x = rng.gen_range(p);
                if !used[x as usize] {
                    if let Some(pt) = curve.lift_x(x) {
                        used[x as usize] = true;
                        pts.push(pt);
                    }
                }
            }
        }
    }
    pts
}

fn extract_fp_base_features(curve: &FpCurve, fb: &[(u64, u64)], pilot_log_cost: f64) -> Vec<f64> {
    let p = curve.p;
    let pf = p as f64;
    let b0 = fb.len();
    let mut xs: Vec<u64> = fb.iter().map(|&(x, _)| x).collect();
    xs.sort_unstable();
    // 1. Minimal circular arc interval span / p
    let mut max_gap = 0u64;
    for i in 0..(b0 - 1) {
        max_gap = max_gap.max(xs[i + 1] - xs[i]);
    }
    let wrap_gap = p - xs[b0 - 1] + xs[0];
    max_gap = max_gap.max(wrap_gap);
    let interval_span = ((p - max_gap) as f64) / pf;

    // 2. Normalized variance Var(X / p)
    let x_norm: Vec<f64> = xs.iter().map(|&x| (x as f64) / pf).collect();
    let xm = mean_f64(&x_norm);
    let x_var = x_norm.iter().map(|&v| (v - xm) * (v - xm)).sum::<f64>() / (b0 as f64);

    // 3. Exact additive doubling |X + X| mod p normalized by min(p, b0*(b0+1)/2)
    let mut seen = vec![false; p as usize];
    let mut sum_count = 0usize;
    for i in 0..b0 {
        let xi = xs[i];
        for &xj in &xs[i..b0] {
            let s = mod_add(xi, xj, p) as usize;
            if !seen[s] {
                seen[s] = true;
                sum_count += 1;
            }
        }
    }
    let max_possible = (p as usize).min(b0 * (b0 + 1) / 2);
    let additive_doubling = (sum_count as f64) / (max_possible as f64);

    // 4. Legendre balance in [-1, 1]
    let leg_sum: i32 = xs.iter().map(|&x| legendre_symbol(x, p)).sum();
    let legendre_balance = (leg_sum as f64) / (b0 as f64);

    vec![
        interval_span,
        x_var,
        additive_doubling,
        legendre_balance,
        pilot_log_cost,
    ]
}

#[derive(Clone, Debug)]
pub struct Panel3CurveRow {
    pub curve_idx: usize,
    pub bits: usize,
    pub p: u64,
    pub order: u64,
    pub is_holdout: bool,
    pub fb_size: usize,
    pub pool_mean_m2_cost: f64,
    pub ridge_top1_m2_cost: f64,
    pub ridge_top1_over_mean: f64,
    pub hand_top1_over_mean: f64,
    pub oracle_min_over_mean: f64,
    pub ic_ridge_e2e_adds: u64,
    pub ic_ridge_charged_adds: u64,
    pub random_fb_e2e_adds: u64,
    pub hand_rule_e2e_adds: u64,
    pub rho_w16_adds: u64,
    pub rho_peak_bytes: usize,
    pub solves_verified: usize,
}

#[derive(Clone, Debug)]
pub struct Panel3Result {
    pub total_curves: usize,
    pub holdout_curves: usize,
    pub total_bases_evaluated: usize,
    pub train_cv_r2_struct: f64,
    pub train_cv_r2_full: f64,
    pub gate_open_struct: bool,
    pub gate_open_full: bool,
    pub holdout_oos_r2_struct: f64,
    pub holdout_oos_r2_full: f64,
    pub holdout_spearman_struct: f64,
    pub holdout_spearman_full: f64,
    pub holdout_top1_over_mean: f64,
    pub holdout_top1_std: f64,
    pub holdout_aa_perm_top1_over_mean: f64,
    pub aa_split_half_ratio: f64,
    pub family_mean_m2_costs: Vec<(String, f64, f64, f64)>,
    pub total_e2e_solves: usize,
    pub total_e2e_verified: usize,
    pub holdout_e2e_ridge_over_random: f64,
    pub holdout_e2e_charged_over_random: f64,
    pub rho_beats_ic_all_curves: usize,
    pub max_rho_peak_bytes: usize,
    pub ols_ic_ridge_adds: OlsFit,
    pub ols_random_fb_adds: OlsFit,
    pub ols_rho_w16_adds: OlsFit,
    pub rows: Vec<Panel3CurveRow>,
}

struct FpCandRecord {
    curve_idx: usize,
    is_holdout: bool,
    family: FpBaseFamily,
    fb: Vec<(u64, u64)>,
    struct_feats: Vec<f64>,
    full_feats: Vec<f64>,
    m2_cost: f64,
    /// Relative log cost `ln(cost / curve_mean_cost)` so cross-bitlength regression is apples-to-apples!
    rel_log_cost: f64,
}

pub fn run_panel3(cfg: &SeedsConfig) -> Panel3Result {
    let mut curve_rng = cfg.stream("panel3_curves");
    let mut base_rng = cfg.stream("panel3_bases");
    let mut pilot_rng = cfg.stream("panel3_pilot");
    let mut aa_rng = cfg.stream("panel3_aa_perm");
    let mut split_rng = cfg.stream("panel3_aa_split");
    let mut solve_rng = cfg.stream("panel3_solves");
    let mut rho_rng = cfg.stream("panel3_rho");

    let mut curves = Vec::with_capacity(cfg.p3_bits.len());
    let mut is_holdout_curve = Vec::with_capacity(cfg.p3_bits.len());
    let mut bit_counts: HashMap<usize, usize> = HashMap::new();
    for &b in &cfg.p3_bits {
        let idx_in_bit = *bit_counts.get(&b).unwrap_or(&0);
        bit_counts.insert(b, idx_in_bit + 1);
        // 6 curves per bit-length: first 3 train, last 3 holdout!
        let ho = idx_in_bit >= 3;
        curves.push(FpCurve::generate_prime_order(b, &mut curve_rng));
        is_holdout_curve.push(ho);
    }

    let families = [
        FpBaseFamily::XInterval,
        FpBaseFamily::ApFlat,
        FpBaseFamily::ResidueSet,
        FpBaseFamily::RandomSubset,
    ];
    let per_fam = cfg.p3_pool_m / 4;

    let mut records: Vec<FpCandRecord> = Vec::with_capacity(curves.len() * cfg.p3_pool_m);
    let mut split_a1 = Vec::new();
    let mut split_a2 = Vec::new();

    for (cidx, curve) in curves.iter().enumerate() {
        let b0 = ((curve.p as f64).sqrt() * cfg.p3_fb_scale).floor() as usize;
        let nx = ((curve.order - 1) / 2) as f64;
        // Pilot targets for this curve
        let mut pilot_xs = Vec::with_capacity(cfg.p3_pilot_targets);
        for _ in 0..cfg.p3_pilot_targets {
            let s = 1 + pilot_rng.gen_range(curve.order - 1);
            if let FpPoint::Affine(xr, _) = curve.scalar_mul(s, curve.generator) {
                pilot_xs.push(xr as u32);
            }
        }

        let start_idx = records.len();
        let mut raw_costs = Vec::with_capacity(cfg.p3_pool_m);
        for &fam in &families {
            for _ in 0..per_fam {
                let fb = generate_fp_factor_base(curve, b0, fam, &mut base_rng);
                let pt = build_fp_pair_table(curve, &fb);
                let p2 = (pt.unique_count.max(1) as f64) / nx;
                let cost = 1.0 / p2;
                let phits = pilot_xs.iter().filter(|&&x| pt.lookup(x).is_some()).count();
                let p_log = (((pilot_xs.len() + 1) as f64) / ((phits + 1) as f64)).ln();
                let full_feats = extract_fp_base_features(curve, &fb, p_log);
                let struct_feats = full_feats[..4].to_vec();
                raw_costs.push(cost);
                records.push(FpCandRecord {
                    curve_idx: cidx,
                    is_holdout: is_holdout_curve[cidx],
                    family: fam,
                    fb,
                    struct_feats,
                    full_feats,
                    m2_cost: cost,
                    rel_log_cost: 0.0,
                });
            }
        }
        let c_mean = mean_f64(&raw_costs);
        for rec in &mut records[start_idx..] {
            rec.rel_log_cost = (rec.m2_cost / c_mean).ln();
            if rec.is_holdout {
                if (split_rng.next_u64() & 1) == 0 {
                    split_a1.push(rec.m2_cost / c_mean);
                } else {
                    split_a2.push(rec.m2_cost / c_mean);
                }
            }
        }
    }

    // Strict train / holdout split by curve
    let tr_idx: Vec<usize> = (0..records.len())
        .filter(|&i| !records[i].is_holdout)
        .collect();
    let ho_idx: Vec<usize> = (0..records.len())
        .filter(|&i| records[i].is_holdout)
        .collect();
    let x_tr_s: Vec<Vec<f64>> = tr_idx.iter().map(|&i| records[i].struct_feats.clone()).collect();
    let x_tr_f: Vec<Vec<f64>> = tr_idx.iter().map(|&i| records[i].full_feats.clone()).collect();
    let y_tr: Vec<f64> = tr_idx.iter().map(|&i| records[i].rel_log_cost).collect();
    let g_tr: Vec<usize> = tr_idx.iter().map(|&i| records[i].curve_idx).collect();

    let model_s =
        RidgeModel::fit_grouped_cv(&x_tr_s, &y_tr, &g_tr, &cfg.p3_lambdas, cfg.p3_gate_r2);
    let model_f =
        RidgeModel::fit_grouped_cv(&x_tr_f, &y_tr, &g_tr, &cfg.p3_lambdas, cfg.p3_gate_r2);

    // A/A permutation null
    let mut aa_models = Vec::new();
    for _ in 0..cfg.p3_aa_repeats {
        let mut py = y_tr.clone();
        aa_rng.shuffle(&mut py);
        aa_models.push(RidgeModel::fit_grouped_cv(
            &x_tr_f,
            &py,
            &g_tr,
            &cfg.p3_lambdas,
            cfg.p3_gate_r2,
        ));
    }

    let y_ho: Vec<f64> = ho_idx.iter().map(|&i| records[i].rel_log_cost).collect();
    let p_ho_s: Vec<f64> = ho_idx
        .iter()
        .map(|&i| model_s.predict(&records[i].struct_feats))
        .collect();
    let p_ho_f: Vec<f64> = ho_idx
        .iter()
        .map(|&i| model_f.predict(&records[i].full_feats))
        .collect();

    // Per-family summary on held-out curves
    let fam_names = [
        (FpBaseFamily::XInterval, "x_interval"),
        (FpBaseFamily::ApFlat, "ap_flat"),
        (FpBaseFamily::ResidueSet, "residue_set"),
        (FpBaseFamily::RandomSubset, "random_subset"),
    ];
    let mut family_mean_m2_costs = Vec::new();
    for &(fam, fname) in &fam_names {
        let f_recs: Vec<&FpCandRecord> = ho_idx
            .iter()
            .map(|&i| &records[i])
            .filter(|r| r.family == fam)
            .collect();
        let mean_rel = mean_f64(&f_recs.iter().map(|r| r.rel_log_cost.exp()).collect::<Vec<_>>());
        let mean_span = mean_f64(&f_recs.iter().map(|r| r.struct_feats[0]).collect::<Vec<_>>());
        let mean_doub = mean_f64(&f_recs.iter().map(|r| r.struct_feats[2]).collect::<Vec<_>>());
        family_mean_m2_costs.push((fname.to_string(), mean_rel, mean_span, mean_doub));
    }

    // Per-curve evaluation + 96/96 live verified E2E solves (24 curves x 4 arms)
    let mut rows = Vec::with_capacity(curves.len());
    let mut ho_top1_ratios = Vec::new();
    let mut ho_aa_ratios = Vec::new();
    let mut ho_e2e_ridge_over_rand = Vec::new();
    let mut ho_e2e_charged_over_rand = Vec::new();
    let mut total_e2e_solves = 0usize;
    let mut total_e2e_verified = 0usize;
    let mut rho_beats_ic_all_curves = 0usize;
    let mut max_rho_peak_bytes = 0usize;

    let mut log_n_xs = Vec::new();
    let mut log_ic_ridge_ys = Vec::new();
    let mut log_rand_fb_ys = Vec::new();
    let mut log_rho_ys = Vec::new();

    for (cidx, curve) in curves.iter().enumerate() {
        let pool: Vec<&FpCandRecord> = records.iter().filter(|r| r.curve_idx == cidx).collect();
        let mean_c = mean_f64(&pool.iter().map(|r| r.m2_cost).collect::<Vec<_>>());
        let min_c = pool
            .iter()
            .map(|r| r.m2_cost)
            .fold(f64::INFINITY, f64::min);

        let sel_ridge = pool
            .iter()
            .min_by(|a, b| {
                model_f
                    .predict(&a.full_feats)
                    .partial_cmp(&model_f.predict(&b.full_feats))
                    .unwrap()
            })
            .unwrap();
        // Hand-rule: minimal additive doubling |X+X| (structured x-interval / AP heuristic)
        let sel_hand = pool
            .iter()
            .min_by(|a, b| {
                a.struct_feats[2]
                    .partial_cmp(&b.struct_feats[2])
                    .unwrap()
            })
            .unwrap();
        // Random baseline: first random_subset base
        let sel_rand = pool
            .iter()
            .find(|r| r.family == FpBaseFamily::RandomSubset)
            .unwrap();

        if is_holdout_curve[cidx] {
            ho_top1_ratios.push(sel_ridge.m2_cost / mean_c);
            for am in &aa_models {
                let aa_sel = pool
                    .iter()
                    .min_by(|a, b| {
                        am.predict(&a.full_feats)
                            .partial_cmp(&am.predict(&b.full_feats))
                            .unwrap()
                    })
                    .unwrap();
                ho_aa_ratios.push(aa_sel.m2_cost / mean_c);
            }
        }

        // Live verified 4-arm E2E ECDLP solve on a fresh secret target Q = [k]G
        let secret = 1 + solve_rng.gen_range(curve.order - 1);
        let target_q = curve.scalar_mul(secret, curve.generator);

        let (k1, adds1, _, _, _, ok1) =
            fp_m2_e2e_solve(curve, target_q, &sel_ridge.fb, &mut solve_rng);
        assert!(ok1 && k1 == secret);
        let (k2, adds2, _, _, _, ok2) =
            fp_m2_e2e_solve(curve, target_q, &sel_rand.fb, &mut solve_rng);
        assert!(ok2 && k2 == secret);
        let (k3, adds3, _, _, _, ok3) =
            fp_m2_e2e_solve(curve, target_q, &sel_hand.fb, &mut solve_rng);
        assert!(ok3 && k3 == secret);
        let (k4, adds4, peak_b, ok4) =
            fp_pollard_rho_w16(curve, target_q, cfg.p3_rho_width, &mut rho_rng);
        assert!(ok4 && k4 == secret);

        // Pool evaluation overhead: M = 64 candidates * (|B| lifts + pilot_targets)
        let b0 = sel_ridge.fb.len() as u64;
        let pool_overhead = (cfg.p3_pool_m as u64) * (b0 + cfg.p3_pilot_targets as u64);
        let charged_adds1 = adds1 + pool_overhead;

        total_e2e_solves += 4;
        let ver_c = (ok1 as usize) + (ok2 as usize) + (ok3 as usize) + (ok4 as usize);
        total_e2e_verified += ver_c;
        if adds4 < adds1 && adds4 < adds2 {
            rho_beats_ic_all_curves += 1;
        }
        max_rho_peak_bytes = max_rho_peak_bytes.max(peak_b);

        if is_holdout_curve[cidx] {
            ho_e2e_ridge_over_rand.push((adds1 as f64) / (adds2 as f64));
            ho_e2e_charged_over_rand.push((charged_adds1 as f64) / (adds2 as f64));
        }

        log_n_xs.push((curve.order as f64).log2());
        log_ic_ridge_ys.push((adds1 as f64).log2());
        log_rand_fb_ys.push((adds2 as f64).log2());
        log_rho_ys.push((adds4 as f64).log2());

        rows.push(Panel3CurveRow {
            curve_idx: cidx,
            bits: curve.bits,
            p: curve.p,
            order: curve.order,
            is_holdout: is_holdout_curve[cidx],
            fb_size: sel_ridge.fb.len(),
            pool_mean_m2_cost: mean_c,
            ridge_top1_m2_cost: sel_ridge.m2_cost,
            ridge_top1_over_mean: sel_ridge.m2_cost / mean_c,
            hand_top1_over_mean: sel_hand.m2_cost / mean_c,
            oracle_min_over_mean: min_c / mean_c,
            ic_ridge_e2e_adds: adds1,
            ic_ridge_charged_adds: charged_adds1,
            random_fb_e2e_adds: adds2,
            hand_rule_e2e_adds: adds3,
            rho_w16_adds: adds4,
            rho_peak_bytes: peak_b,
            solves_verified: ver_c,
        });
    }

    Panel3Result {
        total_curves: curves.len(),
        holdout_curves: is_holdout_curve.iter().filter(|&&h| h).count(),
        total_bases_evaluated: records.len(),
        train_cv_r2_struct: model_s.train_cv_r2,
        train_cv_r2_full: model_f.train_cv_r2,
        gate_open_struct: model_s.gate_open,
        gate_open_full: model_f.gate_open,
        holdout_oos_r2_struct: compute_r2(&y_ho, &p_ho_s),
        holdout_oos_r2_full: compute_r2(&y_ho, &p_ho_f),
        holdout_spearman_struct: spearman_corr(&y_ho, &p_ho_s),
        holdout_spearman_full: spearman_corr(&y_ho, &p_ho_f),
        holdout_top1_over_mean: mean_f64(&ho_top1_ratios),
        holdout_top1_std: std_f64(&ho_top1_ratios),
        holdout_aa_perm_top1_over_mean: mean_f64(&ho_aa_ratios),
        aa_split_half_ratio: mean_f64(&split_a1) / mean_f64(&split_a2),
        family_mean_m2_costs,
        total_e2e_solves,
        total_e2e_verified,
        holdout_e2e_ridge_over_random: mean_f64(&ho_e2e_ridge_over_rand),
        holdout_e2e_charged_over_random: mean_f64(&ho_e2e_charged_over_rand),
        rho_beats_ic_all_curves,
        max_rho_peak_bytes,
        ols_ic_ridge_adds: ols_fit(&log_n_xs, &log_ic_ridge_ys),
        ols_random_fb_adds: ols_fit(&log_n_xs, &log_rand_fb_ys),
        ols_rho_w16_adds: ols_fit(&log_n_xs, &log_rho_ys),
        rows,
    }
}

#[derive(Clone, Debug)]
pub struct FullStudyReport {
    pub wall_s: f64,
    pub panel1: Panel1Result,
    pub panel2: Panel2Result,
    pub panel3: Panel3Result,
}

pub fn run_full_study(cfg: &SeedsConfig) -> FullStudyReport {
    let t0 = Instant::now();
    let panel1 = run_panel1(cfg);
    let panel2 = run_panel2(cfg);
    let panel3 = run_panel3(cfg);
    let wall_s = t0.elapsed().as_secs_f64();
    FullStudyReport {
        wall_s,
        panel1,
        panel2,
        panel3,
    }
}

// ============================================================================
// 10. Unit Tests (Zero Mocks, Exact Mathematical Verification)
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_all_irreducible_polynomials_and_field_ops() {
        for &n in &[12, 13, 14, 16, 17, 19, 23] {
            let poly = default_irreducible_poly(n);
            assert!(rabin_is_irreducible(poly, n), "poly for n={n} failed Rabin");
            let gf = Gf2n::new(n);
            let mut rng = SplitMix64::new(1000 + n as u64);
            let mut xs = Vec::new();
            for _ in 0..32 {
                let a = ((rng.next_u64() as u32) & gf.mask).max(1);
                let inv_a = gf.inv(a);
                assert_eq!(gf.mul(a, inv_a), 1);
                // Quadratic solver round-trip
                let t = (rng.next_u64() as u32) & gf.mask;
                let gamma = gf.sq(t) ^ t;
                assert_eq!(gf.trace(gamma), 0);
                let sol = gf.solve_quadratic(gamma).expect("trace 0 must solve");
                assert_eq!(gf.sq(sol) ^ sol, gamma);
                xs.push(a);
            }
            let mut binvs = Vec::new();
            gf.batch_inv(&xs, &mut binvs);
            for (&a, &ia) in xs.iter().zip(binvs.iter()) {
                assert_eq!(gf.mul(a, ia), 1);
            }
        }
    }

    #[test]
    fn test_composite_subfield_closure_and_prime_rigidity() {
        for &n in &[12, 14, 16] {
            let k = n / 2;
            let gf = Gf2n::new(n);
            let basis = gf.subfield_basis(k);
            let elems = enumerate_subspace(&basis);
            assert_eq!(elems.len(), 1 << k);
            // Every element satisfies x^{2^k} = x
            for &x in &elems {
                let mut y = x;
                for _ in 0..k {
                    y = gf.sq(y);
                }
                assert_eq!(y, x);
            }
            // Product space dimension == k
            let mut prods = Vec::new();
            for i in 0..k {
                for j in i..k {
                    prods.push(gf.mul(basis[i], basis[j]));
                }
            }
            assert_eq!(gf2_rank(&prods), k);
        }

        // Prime-degree rigidity: dim(V cap V^2) <= k-1 and dim(V*V) >= k+1
        let mut rng = SplitMix64::new(4242);
        for &n in &[13, 17, 19, 23] {
            let curve = BinCurve::new_koblitz(n, if n == 17 { 1 } else { 0 });
            for &k in &[5, 6, 7] {
                for _ in 0..16 {
                    let b = sample_random_subspace(n, k, &mut rng);
                    let inf = analyze_binary_subspace(&curve, b);
                    assert!(inf.dim_v_cap_v2 < k);
                    assert!(inf.dim_vv > k);
                }
            }
        }
    }

    #[test]
    fn test_binary_pair_table_vs_algebraic_s3_exact_parity() {
        let curve = BinCurve::new_koblitz(13, 0);
        assert_eq!(curve.order, 8012);
        assert_eq!(curve.subgroup_order, 2003);
        let mut rng = SplitMix64::new(777);
        let basis = sample_random_subspace(13, 6, &mut rng);
        let info = analyze_binary_subspace(&curve, basis);
        let pt = build_binary_pair_table(&curve, &info.fb_points);
        let mut v_mem = vec![false; 1 << 13];
        for &e in &info.elems {
            v_mem[e as usize] = true;
        }
        let fb_map: HashMap<u32, usize> = info
            .fb_points
            .iter()
            .enumerate()
            .map(|(i, &(x, _))| (x, i))
            .collect();

        let mut agreed = 0usize;
        for _ in 0..200 {
            let s = 1 + rng.gen_range(curve.subgroup_order - 1);
            if let BinPoint::Affine(xr, _) = curve.scalar_mul(s, curve.generator) {
                let pt_hit = pt.lookup(xr).is_some();
                let (alg_opt, _) =
                    binary_algebraic_s3_decompose(&curve, &info.elems, &v_mem, &fb_map, xr);
                assert_eq!(
                    pt_hit,
                    alg_opt.is_some(),
                    "pair table and algebraic S_3 must agree bit-for-bit on x_R={xr}"
                );
                agreed += 1;
            }
        }
        assert_eq!(agreed, 200);
    }

    #[test]
    fn test_koblitz_tau_rho_and_binary_m2_e2e_recovery() {
        let mut rng = SplitMix64::new(9001);
        for &(n, a) in &[(13, 0), (17, 1)] {
            let curve = BinCurve::new_koblitz(n, a);
            let secret = 1 + rng.gen_range(curve.subgroup_order - 1);
            let q = curve.scalar_mul(secret, curve.generator);
            let (k_rho, _, _, ok_rho) = koblitz_tau_pollard_rho(&curve, q, &mut rng);
            assert!(ok_rho && k_rho == secret);

            let basis = sample_random_subspace(n, 6, &mut rng);
            let info = analyze_binary_subspace(&curve, basis);
            let mut v_mem = vec![false; 1 << n];
            for &e in &info.elems {
                v_mem[e as usize] = true;
            }
            let (k_pt, _, _, _, _, ok_pt) =
                binary_m2_e2e_solve(&curve, q, &info.elems, &v_mem, &info.fb_points, true, &mut rng);
            assert!(ok_pt && k_pt == secret);
        }
    }

    #[test]
    fn test_fp_curve_m2_ic_and_pollard_rho_w16() {
        let mut rng = SplitMix64::new(314159);
        let curve = FpCurve::generate_prime_order(12, &mut rng);
        assert!(is_prime_u64(curve.p));
        assert!(is_prime_u64(curve.order));
        assert_eq!(curve.scalar_mul(curve.order, curve.generator), FpPoint::Inf);

        let b0 = ((curve.p as f64).sqrt() * 0.5).floor() as usize;
        let fb = generate_fp_factor_base(&curve, b0, FpBaseFamily::RandomSubset, &mut rng);
        assert_eq!(fb.len(), b0);

        let secret = 1 + rng.gen_range(curve.order - 1);
        let q = curve.scalar_mul(secret, curve.generator);
        let (k_ic, _, _, _, _, ok_ic) = fp_m2_e2e_solve(&curve, q, &fb, &mut rng);
        assert!(ok_ic && k_ic == secret);

        let (k_rho, _, peak_b, ok_rho) = fp_pollard_rho_w16(&curve, q, 16, &mut rng);
        assert!(ok_rho && k_rho == secret);
        assert!(peak_b < 4096);
    }

    #[test]
    fn test_ridge_regression_recovers_exact_linear_signal() {
        let mut x = Vec::new();
        let mut y = Vec::new();
        let mut g = Vec::new();
        for i in 0..64 {
            let x1 = (i % 8) as f64;
            let x2 = (i / 8) as f64;
            x.push(vec![x1, x2]);
            y.push(2.0 + 3.5 * x1 - 1.25 * x2);
            g.push(i / 16);
        }
        let m = RidgeModel::fit_grouped_cv(&x, &y, &g, &[1e-4, 1e-2, 1.0], 0.05);
        assert!(m.gate_open);
        assert!(m.train_cv_r2 > 0.999);
        let pred = m.predict(&[5.0, 3.0]);
        assert!((pred - (2.0 + 3.5 * 5.0 - 1.25 * 3.0)).abs() < 1e-2);
    }
}
