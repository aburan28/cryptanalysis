#![forbid(unsafe_code)]

//! SIG-D6-SYZYGY-CASCADE-20261222
//! Exact GF(2) Boolean-ring Macaulay rank, trivial-syzygy subspace subtraction
//! (Koszul + Boolean idempotent/Frobenius), planted-syzygy unit-slope positive
//! control, and Weil-descended chained S_3 vs block/degree shape-matched null.

use std::collections::HashMap;
use std::env;
use std::fs;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Deterministic SplitMix64 PRNG (zero dependencies)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Rng {
    state: u64,
}

impl Rng {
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

    fn gen_range(&mut self, bound: usize) -> usize {
        assert!(bound > 0);
        (self.next_u64() % (bound as u64)) as usize
    }

    fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = self.gen_range(i + 1);
            slice.swap(i, j);
        }
    }
}

// ---------------------------------------------------------------------------
// Binary extension field GF(2^k) for k in {2, 3, 4, 5}
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct Gf2k {
    k: usize,
    mod_poly: u16,
}

impl Gf2k {
    fn new(k: usize) -> Self {
        let mod_poly = match k {
            2 => 0b111,    // z^2 + z + 1
            3 => 0b1011,   // z^3 + z + 1
            4 => 0b10011,  // z^4 + z + 1
            5 => 0b100101, // z^5 + z^2 + 1
            _ => panic!("unsupported GF(2^k) degree k={k}"),
        };
        Self { k, mod_poly }
    }

    fn mul(self, a: u16, b: u16) -> u16 {
        let mut x = a;
        let mut y = b;
        let mut acc = 0u16;
        let hi = 1u16 << self.k;
        while y != 0 {
            if (y & 1) != 0 {
                acc ^= x;
            }
            x <<= 1;
            if (x & hi) != 0 {
                x ^= self.mod_poly;
            }
            y >>= 1;
        }
        acc
    }

    fn sq(self, a: u16) -> u16 {
        self.mul(a, a)
    }

    #[cfg(test)]
    fn pow(self, mut base: u16, mut exp: u32) -> u16 {
        let mut acc = 1u16;
        while exp > 0 {
            if (exp & 1) != 0 {
                acc = self.mul(acc, base);
            }
            base = self.sq(base);
            exp >>= 1;
        }
        acc
    }

    #[cfg(test)]
    fn inv(self, a: u16) -> u16 {
        assert_ne!(a, 0);
        let order = (1u32 << self.k) - 1;
        self.pow(a, order - 1)
    }

    #[cfg(test)]
    fn s3(self, x: u16, y: u16, c: u16, b: u16) -> u16 {
        let xy = self.mul(x, y);
        let cx = self.mul(c, x);
        let cy = self.mul(c, y);
        let s = xy ^ cx ^ cy;
        self.sq(s) ^ self.mul(c, xy) ^ b
    }
}

// ---------------------------------------------------------------------------
// Boolean Polynomial over B_n = GF(2)[x_0, ..., x_{n-1}] / <x_i^2 + x_i>
// Each monomial is a squarefree bitmask u16.
// ---------------------------------------------------------------------------

#[derive(Clone, Debug, PartialEq, Eq)]
struct BoolPoly {
    terms: Vec<u16>, // strictly sorted, deduplicated mod 2
}

impl BoolPoly {
    fn from_terms(mut terms: Vec<u16>) -> Self {
        terms.sort_unstable();
        let mut out = Vec::with_capacity(terms.len());
        let mut i = 0;
        while i < terms.len() {
            let t = terms[i];
            let mut count = 1usize;
            while i + count < terms.len() && terms[i + count] == t {
                count += 1;
            }
            if (count & 1) == 1 {
                out.push(t);
            }
            i += count;
        }
        Self { terms: out }
    }

    fn degree(&self) -> usize {
        self.terms
            .iter()
            .map(|&m| m.count_ones() as usize)
            .max()
            .unwrap_or(0)
    }

    fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    fn add(&self, other: &Self) -> Self {
        let mut out = Vec::with_capacity(self.terms.len() + other.terms.len());
        let (mut i, mut j) = (0, 0);
        while i < self.terms.len() && j < other.terms.len() {
            if self.terms[i] < other.terms[j] {
                out.push(self.terms[i]);
                i += 1;
            } else if self.terms[i] > other.terms[j] {
                out.push(other.terms[j]);
                j += 1;
            } else {
                i += 1;
                j += 1;
            }
        }
        out.extend_from_slice(&self.terms[i..]);
        out.extend_from_slice(&other.terms[j..]);
        Self { terms: out }
    }

    fn add_one(&self) -> Self {
        let one = Self { terms: vec![0] };
        self.add(&one)
    }

    fn mul_monomial(&self, mask: u16) -> Self {
        let mut v = Vec::with_capacity(self.terms.len());
        for &t in &self.terms {
            v.push(t | mask);
        }
        Self::from_terms(v)
    }

    fn mul(&self, other: &Self) -> Self {
        let mut v = Vec::with_capacity(self.terms.len() * other.terms.len());
        for &a in &self.terms {
            for &b in &other.terms {
                v.push(a | b);
            }
        }
        Self::from_terms(v)
    }

    #[cfg(test)]
    fn eval(&self, assign: u16) -> u8 {
        let mut acc = 0u8;
        for &t in &self.terms {
            if (t & assign) == t {
                acc ^= 1;
            }
        }
        acc
    }

    fn degree_profile(&self) -> [usize; 3] {
        let mut p = [0usize; 3];
        for &t in &self.terms {
            let d = t.count_ones() as usize;
            assert!(d <= 2, "unexpected degree {d} > 2 in S3 profile");
            p[d] += 1;
        }
        p
    }
}

// ---------------------------------------------------------------------------
// Weil descent of S_3(u_a, u_b, c) = 0 in GF(2^k)
// ---------------------------------------------------------------------------

fn weil_descend_s3_block(f: Gf2k, var_offset_a: usize, var_offset_b: usize, c: u16, b: u16) -> Vec<BoolPoly> {
    let k = f.k;
    // Accumulate term lists for each output bit 0..k
    let mut polys: Vec<Vec<u16>> = vec![Vec::new(); k];

    // Constant term: b
    for (bit, poly) in polys.iter_mut().enumerate() {
        if ((b >> bit) & 1) == 1 {
            poly.push(0);
        }
    }

    // Linear terms from (c * u_a)^2 and (c * u_b)^2
    for i in 0..k {
        let ei = 1u16 << i;
        let v = f.sq(f.mul(c, ei));
        let mask_a = 1u16 << (var_offset_a + i);
        let mask_b = 1u16 << (var_offset_b + i);
        for (bit, poly) in polys.iter_mut().enumerate() {
            if ((v >> bit) & 1) == 1 {
                poly.push(mask_a);
                poly.push(mask_b);
            }
        }
    }

    // Bilinear terms from (u_a * u_b)^2 + c * (u_a * u_b)
    for i in 0..k {
        let ei = 1u16 << i;
        for j in 0..k {
            let ej = 1u16 << j;
            let prod = f.mul(ei, ej);
            let v = f.sq(prod) ^ f.mul(c, prod);
            let mask = (1u16 << (var_offset_a + i)) | (1u16 << (var_offset_b + j));
            for (bit, poly) in polys.iter_mut().enumerate() {
                if ((v >> bit) & 1) == 1 {
                    poly.push(mask);
                }
            }
        }
    }

    polys.into_iter().map(BoolPoly::from_terms).collect()
}

#[derive(Clone, Debug)]
struct BoolSystem {
    n: usize,
    polys: Vec<BoolPoly>,
    // Block metadata for shape-matched null (optional)
    block_vars: Vec<(usize, usize)>,
}

fn sample_nonzero(rng: &mut Rng, k: usize) -> u16 {
    let max = (1usize << k) - 1;
    (1 + rng.gen_range(max)) as u16
}

fn build_chained_s3(k: usize, seed: u64) -> BoolSystem {
    let n = 3 * k;
    let f = Gf2k::new(k);
    let mut rng = Rng::new(seed);
    let b = sample_nonzero(&mut rng, k);
    let c1 = sample_nonzero(&mut rng, k);
    let c2 = sample_nonzero(&mut rng, k);
    let qx = sample_nonzero(&mut rng, k);

    let mut polys = Vec::with_capacity(n);
    let mut block_vars = Vec::with_capacity(n);

    // Block 0: (u_0, u_1)
    for p in weil_descend_s3_block(f, 0, k, c1, b) {
        polys.push(p);
        block_vars.push((0, k));
    }
    // Block 1: (u_1, u_2)
    for p in weil_descend_s3_block(f, k, 2 * k, c2, b) {
        polys.push(p);
        block_vars.push((k, 2 * k));
    }
    // Block 2: (u_2, u_0)
    for p in weil_descend_s3_block(f, 2 * k, 0, qx, b) {
        polys.push(p);
        block_vars.push((2 * k, 0));
    }

    BoolSystem {
        n,
        polys,
        block_vars,
    }
}

fn build_shape_matched_null(target: &BoolSystem, k: usize, seed: u64) -> BoolSystem {
    let mut rng = Rng::new(seed);
    let mut polys = Vec::with_capacity(target.polys.len());

    for (idx, p) in target.polys.iter().enumerate() {
        let (off_a, off_b) = target.block_vars[idx];
        let profile = p.degree_profile();
        let mut vars = Vec::with_capacity(2 * k);
        for i in 0..k {
            vars.push(off_a + i);
        }
        for i in 0..k {
            vars.push(off_b + i);
        }

        let mut deg1_pool: Vec<u16> = vars.iter().map(|&v| 1u16 << v).collect();
        let mut deg2_pool: Vec<u16> = Vec::with_capacity(vars.len() * (vars.len() - 1) / 2);
        for i in 0..vars.len() {
            for j in (i + 1)..vars.len() {
                deg2_pool.push((1u16 << vars[i]) | (1u16 << vars[j]));
            }
        }
        rng.shuffle(&mut deg1_pool);
        rng.shuffle(&mut deg2_pool);

        let mut terms = Vec::with_capacity(profile[0] + profile[1] + profile[2]);
        if profile[0] == 1 {
            terms.push(0);
        }
        terms.extend_from_slice(&deg1_pool[..profile[1]]);
        terms.extend_from_slice(&deg2_pool[..profile[2]]);
        polys.push(BoolPoly::from_terms(terms));
    }

    BoolSystem {
        n: target.n,
        polys,
        block_vars: target.block_vars.clone(),
    }
}

fn random_quad_poly(n: usize, rng: &mut Rng) -> BoolPoly {
    let mut terms = Vec::new();
    if (rng.next_u64() & 1) == 1 {
        terms.push(0);
    }
    for i in 0..n {
        if (rng.next_u64() & 1) == 1 {
            terms.push(1u16 << i);
        }
    }
    for i in 0..n {
        for j in (i + 1)..n {
            if (rng.next_u64() & 1) == 1 {
                terms.push((1u16 << i) | (1u16 << j));
            }
        }
    }
    let mut p = BoolPoly::from_terms(terms);
    if p.degree() < 2 {
        p = p.add(&BoolPoly::from_terms(vec![(1u16 << 0) | (1u16 << 1)]));
    }
    p
}

fn random_linear_form(n: usize, rng: &mut Rng) -> BoolPoly {
    let mut terms = Vec::new();
    for i in 0..n {
        if (rng.next_u64() & 1) == 1 {
            terms.push(1u16 << i);
        }
    }
    if terms.is_empty() {
        terms.push(1u16 << rng.gen_range(n));
    }
    BoolPoly::from_terms(terms)
}

fn build_planted_syzygy_system(n: usize, planted_count: usize, linear_multiplier: bool, seed: u64) -> BoolSystem {
    let mut rng = Rng::new(seed);
    let mut polys: Vec<BoolPoly> = (0..n).map(|_| random_quad_poly(n, &mut rng)).collect();

    for r in 0..planted_count {
        let i1 = (2 * r) % n;
        let i2 = (2 * r + 1) % n;
        let syn = if linear_multiplier {
            let g1 = random_linear_form(n, &mut rng);
            let g2 = random_linear_form(n, &mut rng);
            g1.mul(&polys[i1]).add(&g2.mul(&polys[i2]))
        } else {
            polys[i1].add(&polys[i2])
        };
        polys.push(syn);
    }

    BoolSystem {
        n,
        polys,
        block_vars: Vec::new(),
    }
}

// ---------------------------------------------------------------------------
// Monomial indexing for B_n of degree <= D
// ---------------------------------------------------------------------------

struct MonomialBasis {
    monomials: Vec<u16>,
    index: HashMap<u16, u32>,
}

impl MonomialBasis {
    fn new(n: usize, max_deg: usize) -> Self {
        let mut monomials = Vec::new();
        for d in 0..=max_deg.min(n) {
            gen_subsets(n, d, 0, 0, &mut monomials);
        }
        let mut index = HashMap::with_capacity(monomials.len() * 2);
        for (i, &m) in monomials.iter().enumerate() {
            index.insert(m, i as u32);
        }
        Self { monomials, index }
    }

    fn len(&self) -> usize {
        self.monomials.len()
    }
}

fn gen_subsets(n: usize, rem: usize, start: usize, cur: u16, out: &mut Vec<u16>) {
    if rem == 0 {
        out.push(cur);
        return;
    }
    if n - start < rem {
        return;
    }
    for i in start..=(n - rem) {
        gen_subsets(n, rem - 1, i + 1, cur | (1u16 << i), out);
    }
}

fn binom(n: usize, k: usize) -> usize {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut num = 1usize;
    for i in 0..k {
        num = num * (n - i) / (i + 1);
    }
    num
}

// ---------------------------------------------------------------------------
// Exact GF(2) Streaming Gaussian Elimination (compact bitset rows)
// ---------------------------------------------------------------------------

struct Gf2BitsetEchelon {
    words: usize,
    pivots: Vec<Option<Vec<u64>>>,
    rank_count: usize,
}

impl Gf2BitsetEchelon {
    fn new(num_cols: usize) -> Self {
        Self {
            words: num_cols.div_ceil(64),
            pivots: vec![None; num_cols],
            rank_count: 0,
        }
    }

    /// Inserts a row given as sorted/deduplicated column indices; returns true if rank increased.
    fn insert_sparse(&mut self, cols: &[u32]) -> bool {
        if cols.is_empty() {
            return false;
        }
        let mut row = vec![0u64; self.words];
        for &c in cols {
            row[(c / 64) as usize] ^= 1u64 << (c % 64);
        }
        for w in 0..self.words {
            while row[w] != 0 {
                let b = row[w].trailing_zeros();
                let col = (w * 64) + (b as usize);
                if let Some(ref piv) = self.pivots[col] {
                    for k in w..self.words {
                        row[k] ^= piv[k];
                    }
                } else {
                    self.pivots[col] = Some(row);
                    self.rank_count += 1;
                    return true;
                }
            }
        }
        false
    }

    fn rank(&self) -> usize {
        self.rank_count
    }
}

// (Gf2BitsetEchelon is used for both Macaulay and trivial-syzygy echelon.)

// ---------------------------------------------------------------------------
// Exact Semi-regular Hilbert Series (Boolean & Polynomial Froberg)
// ---------------------------------------------------------------------------

/// [t^D] (1 + t)^n / prod_j (1 + t^{d_j})
fn boolean_semiregular_coeff(n: usize, degrees: &[usize], max_d: usize) -> Vec<i128> {
    let mut c = vec![0i128; max_d + 1];
    // Start with (1 + t)^n
    for (d, slot) in c.iter_mut().enumerate().take(max_d.min(n) + 1) {
        *slot = binom(n, d) as i128;
    }
    // Divide by (1 + t^{deg}) sequentially: out[k] = c[k] - out[k - deg]
    for &deg in degrees {
        if deg == 0 {
            continue;
        }
        for k in deg..=max_d {
            c[k] -= c[k - deg];
        }
    }
    c
}

/// [t^D] prod_j (1 - t^{d_j}) / (1 - t)^n
fn froberg_poly_coeff(n: usize, degrees: &[usize], max_d: usize) -> Vec<i128> {
    let mut c = vec![0i128; max_d + 1];
    c[0] = 1;
    // Multiply by (1 - t^{deg})
    for &deg in degrees {
        if deg == 0 {
            continue;
        }
        for k in (deg..=max_d).rev() {
            c[k] -= c[k - deg];
        }
    }
    // Divide by (1 - t)^n == multiply by (sum t^k) n times
    for _ in 0..n {
        for k in 1..=max_d {
            c[k] += c[k - 1];
        }
    }
    c
}

fn first_nonpos_degree(series: &[i128]) -> Option<usize> {
    series.iter().position(|&v| v <= 0)
}

// ---------------------------------------------------------------------------
// Core Macaulay + Exact Trivial-Syzygy Subtraction Census
// ---------------------------------------------------------------------------

#[derive(Clone, Debug)]
struct DegreeStats {
    n: usize,
    m: usize,
    degree: usize,
    cols: usize,
    rows: usize,
    rank: usize,
    ker_dim: usize,
    trivial_gens_koszul: usize,
    trivial_gens_idempotent: usize,
    trivial_rank: usize,
    n_syz: usize,
    hilbert_dim: usize, // cols - rank
    bool_semireg_series: i128,
    froberg_poly_series: i128,
    soundness_violations: usize,
    elapsed_ms: u64,
}

fn measure_degree(sys: &BoolSystem, max_d: usize) -> DegreeStats {
    let t0 = Instant::now();
    let n = sys.n;
    let m = sys.polys.len();
    let poly_degs: Vec<usize> = sys.polys.iter().map(|p| p.degree()).collect();

    let col_basis = MonomialBasis::new(n, max_d);
    let cols = col_basis.len();

    // Row block offsets: for equation j with degree d_j, rows are indexed by
    // monomials of degree <= max_d - d_j.
    let mut row_offsets = Vec::with_capacity(m);
    let mut total_rows = 0usize;
    let mut mult_bases: Vec<Option<MonomialBasis>> = Vec::with_capacity(m);

    for &dj in &poly_degs {
        row_offsets.push(total_rows);
        if dj <= max_d {
            let mb = MonomialBasis::new(n, max_d - dj);
            total_rows += mb.len();
            mult_bases.push(Some(mb));
        } else {
            mult_bases.push(None);
        }
    }

    // 1. Exact Macaulay matrix rank
    let mut mac_ech = Gf2BitsetEchelon::new(cols);
    let mut row_cols = Vec::new();
    for (j, mb_opt) in mult_bases.iter().enumerate() {
        let Some(ref mb) = mb_opt else { continue };
        let fj = &sys.polys[j];
        for &mon in &mb.monomials {
            row_cols.clear();
            for &t in &fj.terms {
                let prod = t | mon;
                let idx = *col_basis
                    .index
                    .get(&prod)
                    .unwrap_or_else(|| panic!("monomial {prod} exceeds degree {max_d}"));
                row_cols.push(idx);
            }
            // Deduplicate mod 2 (since Boolean OR can collide)
            row_cols.sort_unstable();
            let mut w = 0usize;
            let mut r = 0usize;
            while r < row_cols.len() {
                let v = row_cols[r];
                let mut cnt = 1usize;
                while r + cnt < row_cols.len() && row_cols[r + cnt] == v {
                    cnt += 1;
                }
                if (cnt & 1) == 1 {
                    row_cols[w] = v;
                    w += 1;
                }
                r += cnt;
            }
            row_cols.truncate(w);
            mac_ech.insert_sparse(&row_cols);
        }
    }
    let rank = mac_ech.rank();
    let ker_dim = total_rows - rank;

    // 2. Exact trivial syzygy subspace T_D:
    //    (a) Koszul: m * (f_j * e_i + f_i * e_j) for i < j, deg(m) <= max_d - d_i - d_j
    //    (b) Boolean idempotent: m * (f_j + 1) * e_j for deg(m) <= max_d - 2 * d_j
    let mut triv_ech = Gf2BitsetEchelon::new(total_rows);
    let mut koszul_gens = 0usize;
    let mut idem_gens = 0usize;
    let mut soundness_violations = 0usize;

    let mut verify_and_insert = |vec: Vec<u32>, sys_ref: &BoolSystem, r_off: &[usize], m_bases: &[Option<MonomialBasis>]| {
        // Soundness check: verify Phi_D(vec) == 0 in B_n
        // Decode each active row index back to (eq_idx, mon).
        let mut check_terms: Vec<u16> = Vec::new();
        for &ridx in &vec {
            let mut eq = 0usize;
            while eq + 1 < m && r_off[eq + 1] <= ridx as usize {
                eq += 1;
            }
            let local = (ridx as usize) - r_off[eq];
            let mon = m_bases[eq].as_ref().unwrap().monomials[local];
            for &t in &sys_ref.polys[eq].terms {
                check_terms.push(t | mon);
            }
        }
        let img = BoolPoly::from_terms(check_terms);
        if !img.is_zero() {
            soundness_violations += 1;
        }
        triv_ech.insert_sparse(&vec);
    };

    // (a) Koszul syzygies
    for i in 0..m {
        let di = poly_degs[i];
        let Some(ref mb_i) = mult_bases[i] else { continue };
        for j in (i + 1)..m {
            let dj = poly_degs[j];
            let Some(ref mb_j) = mult_bases[j] else { continue };
            if di + dj > max_d {
                continue;
            }
            let k_basis = MonomialBasis::new(n, max_d - di - dj);
            for &mon in &k_basis.monomials {
                let mut vec = Vec::with_capacity(sys.polys[j].terms.len() + sys.polys[i].terms.len());
                // f_j * mon * e_i
                let fj_m = sys.polys[j].mul_monomial(mon);
                for &t in &fj_m.terms {
                    let local = *mb_i.index.get(&t).expect("Koszul term out of row range i");
                    vec.push(row_offsets[i] as u32 + local);
                }
                // f_i * mon * e_j
                let fi_m = sys.polys[i].mul_monomial(mon);
                for &t in &fi_m.terms {
                    let local = *mb_j.index.get(&t).expect("Koszul term out of row range j");
                    vec.push(row_offsets[j] as u32 + local);
                }
                vec.sort_unstable();
                koszul_gens += 1;
                verify_and_insert(vec, sys, &row_offsets, &mult_bases);
            }
        }
    }

    // (b) Boolean idempotent / Frobenius syzygies: m * (f_j + 1) * e_j
    for j in 0..m {
        let dj = poly_degs[j];
        if 2 * dj > max_d {
            continue;
        }
        let Some(ref mb_j) = mult_bases[j] else { continue };
        let id_basis = MonomialBasis::new(n, max_d - 2 * dj);
        let fj_plus_1 = sys.polys[j].add_one();
        for &mon in &id_basis.monomials {
            let q = fj_plus_1.mul_monomial(mon);
            let mut vec = Vec::with_capacity(q.terms.len());
            for &t in &q.terms {
                let local = *mb_j.index.get(&t).expect("idempotent term out of row range");
                vec.push(row_offsets[j] as u32 + local);
            }
            vec.sort_unstable();
            idem_gens += 1;
            verify_and_insert(vec, sys, &row_offsets, &mult_bases);
        }
    }

    let trivial_rank = triv_ech.rank();
    assert!(
        trivial_rank <= ker_dim,
        "trivial_rank {trivial_rank} > ker_dim {ker_dim} at n={n}, D={max_d}"
    );
    let n_syz = ker_dim - trivial_rank;

    let bool_series = boolean_semiregular_coeff(n, &poly_degs, max_d);
    let frob_series = froberg_poly_coeff(n, &poly_degs, max_d);

    DegreeStats {
        n,
        m,
        degree: max_d,
        cols,
        rows: total_rows,
        rank,
        ker_dim,
        trivial_gens_koszul: koszul_gens,
        trivial_gens_idempotent: idem_gens,
        trivial_rank,
        n_syz,
        hilbert_dim: cols - rank,
        bool_semireg_series: bool_series[max_d],
        froberg_poly_series: frob_series[max_d],
        soundness_violations,
        elapsed_ms: t0.elapsed().as_millis() as u64,
    }
}

fn stats_to_json(arm: &str, seed: u64, extra: &str, s: &DegreeStats) -> String {
    format!(
        "{{\"arm\":\"{}\",\"seed\":{},\"n\":{},\"m\":{},\"degree\":{},\"cols\":{},\"rows\":{},\"rank\":{},\"ker_dim\":{},\"koszul_gens\":{},\"idempotent_gens\":{},\"trivial_rank\":{},\"n_syz\":{},\"hilbert_dim\":{},\"bool_semireg_series\":{},\"froberg_poly_series\":{},\"soundness_violations\":{},\"elapsed_ms\":{}{}}}",
        arm,
        seed,
        s.n,
        s.m,
        s.degree,
        s.cols,
        s.rows,
        s.rank,
        s.ker_dim,
        s.trivial_gens_koszul,
        s.trivial_gens_idempotent,
        s.trivial_rank,
        s.n_syz,
        s.hilbert_dim,
        s.bool_semireg_series,
        s.froberg_poly_series,
        s.soundness_violations,
        s.elapsed_ms,
        extra
    )
}

fn cmd_run_all() {
    let n_values = [6usize, 9, 12, 15];
    let degrees = [2usize, 3, 4, 5, 6];
    let primary_seeds = [101u64, 202, 303, 404, 505];
    let null_seeds = [1101u64, 1202, 1303, 1404, 1505];
    let aa_seeds_a = [2101u64, 2202, 2303, 2404, 2505];
    let aa_seeds_b = [3101u64, 3202, 3303, 3404, 3505];
    let planted_seeds = [4101u64, 4202, 4303];
    let planted_mults = [0usize, 1, 2, 3];

    for &n in &n_values {
        let k = n / 3;
        // Theoretical d_reg markers
        let deg2 = vec![2usize; n];
        let b_ser = boolean_semiregular_coeff(n, &deg2, 8);
        let f_ser = froberg_poly_coeff(n, &deg2, 8);
        let b_dreg = first_nonpos_degree(&b_ser).map(|v| v as i32).unwrap_or(-1);
        let f_dreg = first_nonpos_degree(&f_ser).map(|v| v as i32).unwrap_or(-1);
        let extra = format!(",\"bool_dreg_theory\":{b_dreg},\"froberg_dreg_theory\":{f_dreg}");

        // Primary paired chained_s3 vs shape_matched_null
        for (&ps, &ns) in primary_seeds.iter().zip(null_seeds.iter()) {
            let s3 = build_chained_s3(k, ps);
            let null = build_shape_matched_null(&s3, k, ns);
            for &d in &degrees {
                let st_s3 = measure_degree(&s3, d);
                println!("{}", stats_to_json("chained_s3", ps, &extra, &st_s3));
                let st_null = measure_degree(&null, d);
                println!("{}", stats_to_json("shape_matched_null", ns, &extra, &st_null));
            }
        }

        // A/A replicate control on chained_s3
        for (&sa, &sb) in aa_seeds_a.iter().zip(aa_seeds_b.iter()) {
            let s3a = build_chained_s3(k, sa);
            let s3b = build_chained_s3(k, sb);
            for &d in &degrees {
                let st_a = measure_degree(&s3a, d);
                println!("{}", stats_to_json("aa_a", sa, &extra, &st_a));
                let st_b = measure_degree(&s3b, d);
                println!("{}", stats_to_json("aa_b", sb, &extra, &st_b));
            }
        }
    }

    // Planted-syzygy unit-slope positive control (n=9, degree-2 and degree-3 linear Koszul)
    for &ps in &planted_seeds {
        for &mult in &planted_mults {
            let sys_d2 = build_planted_syzygy_system(9, mult, false, ps);
            let sys_d3 = build_planted_syzygy_system(9, mult, true, ps);
            for &d in &[2usize, 3, 4] {
                let st2 = measure_degree(&sys_d2, d);
                let ex2 = format!(",\"planted_mult\":{mult},\"linear_mult\":false");
                println!("{}", stats_to_json("planted_syzygy_d2", ps, &ex2, &st2));

                let st3 = measure_degree(&sys_d3, d);
                let ex3 = format!(",\"planted_mult\":{mult},\"linear_mult\":true");
                println!("{}", stats_to_json("planted_syzygy_d3", ps, &ex3, &st3));
            }
        }
    }
}

fn cmd_otto_arm(arm: &str, seed: u64, out_path: &str) {
    let k = 4usize; // n = 12 (fast, exact, well past d_reg)
    let n = 3 * k;
    let d = 5usize;
    let metrics = match arm {
        "chained_s3" => {
            let s3 = build_chained_s3(k, seed);
            let st = measure_degree(&s3, d);
            format!(
                "{{\"n_syz\":{},\"rank\":{},\"trivial_rank\":{},\"hilbert_dim\":{},\"soundness_violations\":{}}}\n",
                st.n_syz, st.rank, st.trivial_rank, st.hilbert_dim, st.soundness_violations
            )
        }
        "shape_matched_null" => {
            let s3 = build_chained_s3(k, seed.wrapping_add(7));
            let null = build_shape_matched_null(&s3, k, seed);
            let st = measure_degree(&null, d);
            format!(
                "{{\"n_syz\":{},\"rank\":{},\"trivial_rank\":{},\"hilbert_dim\":{},\"soundness_violations\":{}}}\n",
                st.n_syz, st.rank, st.trivial_rank, st.hilbert_dim, st.soundness_violations
            )
        }
        "planted_syzygy" => {
            let base = build_planted_syzygy_system(9, 0, true, seed);
            let planted = build_planted_syzygy_system(9, 3, true, seed);
            let st0 = measure_degree(&base, 3);
            let st3 = measure_degree(&planted, 3);
            let excess = st3.n_syz as i64 - st0.n_syz as i64;
            let slope_ppm = excess * 1_000_000 / 3;
            format!(
                "{{\"n_syz\":{},\"excess_d3\":{},\"slope_ppm\":{},\"soundness_violations\":{}}}\n",
                st3.n_syz,
                excess,
                slope_ppm,
                st0.soundness_violations + st3.soundness_violations
            )
        }
        "aa_replicate" => {
            let s3 = build_chained_s3(k, seed.wrapping_add(1000));
            let st = measure_degree(&s3, d);
            format!(
                "{{\"n_syz\":{},\"rank\":{},\"trivial_rank\":{},\"hilbert_dim\":{},\"soundness_violations\":{}}}\n",
                st.n_syz, st.rank, st.trivial_rank, st.hilbert_dim, st.soundness_violations
            )
        }
        other => panic!("unknown otto arm: {other} (n={n})"),
    };

    fs::write(out_path, metrics).expect("failed to write OTTO_METRICS");
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: sig_d6_syzygy run-all | otto-arm --arm NAME --seed S --out PATH");
        std::process::exit(2);
    }
    match args[1].as_str() {
        "run-all" => cmd_run_all(),
        "otto-arm" => {
            let mut arm = String::new();
            let mut seed = 0u64;
            let mut out = String::new();
            let mut i = 2usize;
            while i < args.len() {
                match args[i].as_str() {
                    "--arm" => {
                        arm = args[i + 1].clone();
                        i += 2;
                    }
                    "--seed" => {
                        seed = args[i + 1].parse().expect("bad seed");
                        i += 2;
                    }
                    "--out" => {
                        out = args[i + 1].clone();
                        i += 2;
                    }
                    other => panic!("unknown flag {other}"),
                }
            }
            if out.is_empty() {
                if let Ok(env_out) = env::var("OTTO_METRICS") {
                    out = env_out;
                }
            }
            if seed == 0 {
                if let Ok(env_seed) = env::var("OTTO_SEED") {
                    seed = env_seed.parse().expect("bad OTTO_SEED");
                }
            }
            cmd_otto_arm(&arm, seed, &out);
        }
        other => {
            eprintln!("unknown subcommand: {other}");
            std::process::exit(2);
        }
    }
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_gf2k_field_axioms() {
        for k in 2..=5 {
            let f = Gf2k::new(k);
            let q = 1u16 << k;
            for a in 1..q {
                let inv = f.inv(a);
                assert_eq!(f.mul(a, inv), 1, "inv failed for k={k}, a={a}");
                assert_eq!(f.mul(a, 1), a);
            }
            for a in 0..q {
                for b in 0..q {
                    assert_eq!(f.mul(a, b), f.mul(b, a));
                }
            }
        }
    }

    #[test]
    fn test_weil_descent_s3_exact_equivalence() {
        for k in 2..=4 {
            let f = Gf2k::new(k);
            let b = 3u16.min((1 << k) - 1);
            let c = 2u16;
            let polys = weil_descend_s3_block(f, 0, k, c, b);
            assert_eq!(polys.len(), k);
            let q = 1u16 << k;
            for ua in 0..q {
                for ub in 0..q {
                    let assign = ua | (ub << k);
                    let expected = f.s3(ua, ub, c, b);
                    let mut got = 0u16;
                    for (bit, p) in polys.iter().enumerate() {
                        got |= (p.eval(assign) as u16) << bit;
                    }
                    assert_eq!(got, expected, "mismatch at k={k}, ua={ua}, ub={ub}");
                }
            }
        }
    }

    #[test]
    fn test_boolean_idempotent_and_koszul_identities() {
        let mut rng = Rng::new(777);
        let a = random_quad_poly(6, &mut rng);
        let b = random_quad_poly(6, &mut rng);
        assert!(a.mul(&b).add(&b.mul(&a)).is_zero(), "Koszul identity failed");
        assert!(a.mul(&a.add_one()).is_zero(), "Idempotent identity failed");
        assert!(b.mul(&b.add_one()).is_zero(), "Idempotent identity failed");
    }

    #[test]
    fn test_shape_matched_null_preserves_degree_profile() {
        let s3 = build_chained_s3(3, 101);
        let null = build_shape_matched_null(&s3, 3, 1101);
        assert_eq!(s3.n, null.n);
        assert_eq!(s3.polys.len(), null.polys.len());
        for (p, q) in s3.polys.iter().zip(null.polys.iter()) {
            assert_eq!(p.degree_profile(), q.degree_profile());
        }
    }

    #[test]
    fn test_planted_syzygy_unit_slope() {
        for &seed in &[4101u64, 4202, 4303] {
            // Degree-2 planted syzygy at D = 2
            let base2 = measure_degree(&build_planted_syzygy_system(9, 0, false, seed), 2);
            assert_eq!(base2.soundness_violations, 0);
            for mult in 1..=3 {
                let st = measure_degree(&build_planted_syzygy_system(9, mult, false, seed), 2);
                assert_eq!(st.soundness_violations, 0);
                assert_eq!(st.n_syz - base2.n_syz, mult, "degree-2 slope != 1 at mult={mult}");
            }

            // Degree-3 linear-multiplier planted syzygy at D = 3
            let base3 = measure_degree(&build_planted_syzygy_system(9, 0, true, seed), 3);
            assert_eq!(base3.soundness_violations, 0);
            for mult in 1..=3 {
                let st = measure_degree(&build_planted_syzygy_system(9, mult, true, seed), 3);
                assert_eq!(st.soundness_violations, 0);
                assert_eq!(st.n_syz - base3.n_syz, mult, "degree-3 slope != 1 at mult={mult}");
            }
        }
    }

    #[test]
    fn test_small_chained_s3_trivial_syzygy_soundness() {
        let s3 = build_chained_s3(2, 101);
        for d in 2..=6 {
            let st = measure_degree(&s3, d);
            assert_eq!(st.soundness_violations, 0, "soundness violation at n=6, d={d}");
        }
    }

    #[test]
    fn test_semiregular_series_sanity() {
        // For n=6, m=6, all deg 2: (1+t)^6 / (1+t^2)^6
        let b = boolean_semiregular_coeff(6, &[2; 6], 4);
        assert_eq!(b[0], 1);
        assert_eq!(b[1], 6);
        assert_eq!(b[2], 15 - 6); // 9
        let f = froberg_poly_coeff(6, &[2; 6], 4);
        assert_eq!(f[0], 1);
        assert_eq!(f[1], 6);
        assert_eq!(f[2], 21 - 6); // 15
    }
}
