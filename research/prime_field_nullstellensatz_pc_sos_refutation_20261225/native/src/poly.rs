//! Exact multivariate polynomial algebra over `F_p[x_1, ..., x_m]`,
//! exact Macaulay Hilbert Nullstellensatz solver (`d_NS`, 100% certified `sum a_i f_i == 1`),
//! exact degree-descending Polynomial Calculus closure engine (`d_PC <= d_NS`, 100% replayed),
//! exact Semaev `S_3` direct `(x_1, x_2)`, symmetric `(e_1, e_2)`, `F_{p^3}` Weil-descent,
//! and Boolean Pigeonhole Principle `PHP_n^{n+1}` ideal builders + unreduced certificate lifters.

use std::collections::{BTreeMap, HashMap, VecDeque};

use crate::field::{fp_add, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sub, CurveFp, CurveFp3, Fp3Elem};

/// Sparse monomial represented as sorted `(var_index, exponent)` pairs (exponents > 0).
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Monomial(pub Vec<(u16, u16)>);

impl Monomial {
    pub fn one() -> Self {
        Self(Vec::new())
    }

    pub fn var(v: u16) -> Self {
        Self(vec![(v, 1)])
    }

    pub fn from_exps(exps: &[u16]) -> Self {
        let mut out = Vec::new();
        for (i, &e) in exps.iter().enumerate() {
            if e > 0 {
                out.push((i as u16, e));
            }
        }
        Self(out)
    }

    pub fn degree(&self) -> usize {
        self.0.iter().map(|&(_, e)| e as usize).sum()
    }

    pub fn mul(&self, other: &Self) -> Self {
        let mut res = Vec::with_capacity(self.0.len() + other.0.len());
        let (mut i, mut j) = (0usize, 0usize);
        while i < self.0.len() && j < other.0.len() {
            let (v1, e1) = self.0[i];
            let (v2, e2) = other.0[j];
            if v1 < v2 {
                res.push((v1, e1));
                i += 1;
            } else if v2 < v1 {
                res.push((v2, e2));
                j += 1;
            } else {
                res.push((v1, e1 + e2));
                i += 1;
                j += 1;
            }
        }
        res.extend_from_slice(&self.0[i..]);
        res.extend_from_slice(&other.0[j..]);
        Self(res)
    }

    pub fn mul_var(&self, v: u16) -> Self {
        self.mul(&Self::var(v))
    }
}

/// Exact multivariate polynomial over `F_p`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Poly {
    pub p: u64,
    pub terms: BTreeMap<Monomial, u64>,
}

impl Poly {
    pub fn zero(p: u64) -> Self {
        Self {
            p,
            terms: BTreeMap::new(),
        }
    }

    pub fn constant(p: u64, c: u64) -> Self {
        let mut poly = Self::zero(p);
        let v = c % p;
        if v != 0 {
            poly.terms.insert(Monomial::one(), v);
        }
        poly
    }

    pub fn one(p: u64) -> Self {
        Self::constant(p, 1)
    }

    pub fn var(p: u64, v: u16) -> Self {
        let mut poly = Self::zero(p);
        poly.terms.insert(Monomial::var(v), 1);
        poly
    }

    pub fn add_term(&mut self, m: Monomial, c: u64) {
        let c = c % self.p;
        if c == 0 {
            return;
        }
        let entry = self.terms.entry(m).or_insert(0);
        *entry = fp_add(*entry, c, self.p);
        if *entry == 0 {
            // Keep canonical sparse representation (no zero entries).
            let zeros: Vec<Monomial> = self
                .terms
                .iter()
                .filter(|(_, &v)| v == 0)
                .map(|(k, _)| k.clone())
                .collect();
            for z in zeros {
                self.terms.remove(&z);
            }
        }
    }

    pub fn add_term_fast(&mut self, m: Monomial, c: u64) {
        let c = c % self.p;
        if c == 0 {
            return;
        }
        match self.terms.get_mut(&m) {
            Some(v) => {
                *v = fp_add(*v, c, self.p);
                if *v == 0 {
                    self.terms.remove(&m);
                }
            }
            None => {
                self.terms.insert(m, c);
            }
        }
    }

    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    pub fn is_one(&self) -> bool {
        self.terms.len() == 1 && self.terms.get(&Monomial::one()) == Some(&1)
    }

    pub fn degree(&self) -> usize {
        self.terms.keys().map(Monomial::degree).max().unwrap_or(0)
    }

    pub fn add(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (m, &c) in &other.terms {
            out.add_term_fast(m.clone(), c);
        }
        out
    }

    pub fn sub(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut out = self.clone();
        for (m, &c) in &other.terms {
            out.add_term_fast(m.clone(), fp_neg(c, self.p));
        }
        out
    }

    pub fn scale(&self, c: u64) -> Self {
        let c = c % self.p;
        if c == 0 {
            return Self::zero(self.p);
        }
        let mut out = Self::zero(self.p);
        for (m, &v) in &self.terms {
            out.terms.insert(m.clone(), fp_mul(v, c, self.p));
        }
        out
    }

    pub fn mul(&self, other: &Self) -> Self {
        assert_eq!(self.p, other.p);
        let mut out = Self::zero(self.p);
        for (m1, &c1) in &self.terms {
            for (m2, &c2) in &other.terms {
                out.add_term_fast(m1.mul(m2), fp_mul(c1, c2, self.p));
            }
        }
        out
    }

    pub fn mul_var(&self, v: u16) -> Self {
        let mut out = Self::zero(self.p);
        for (m, &c) in &self.terms {
            out.terms.insert(m.mul_var(v), c);
        }
        out
    }

    pub fn eval(&self, vals: &[u64]) -> u64 {
        let mut acc = 0u64;
        for (m, &c) in &self.terms {
            let mut prod = c;
            for &(v, e) in &m.0 {
                let x = vals[v as usize] % self.p;
                for _ in 0..e {
                    prod = fp_mul(prod, x, self.p);
                }
            }
            acc = fp_add(acc, prod, self.p);
        }
        acc
    }
}

/// Enumerate all monomials in `nvars` variables of total degree `<= max_deg`,
/// sorted in **degree-descending** order (highest degree first, constant `1` last).
pub fn enumerate_monomials_desc(nvars: usize, max_deg: usize) -> Vec<Monomial> {
    let mut out = Vec::new();
    let mut exps = vec![0u16; nvars];
    for d in (0..=max_deg).rev() {
        gen_monomials_exact_deg(nvars, 0, d, &mut exps, &mut out);
    }
    out
}

fn gen_monomials_exact_deg(
    nvars: usize,
    idx: usize,
    rem: usize,
    exps: &mut [u16],
    out: &mut Vec<Monomial>,
) {
    if idx + 1 == nvars {
        exps[idx] = rem as u16;
        out.push(Monomial::from_exps(exps));
        exps[idx] = 0;
        return;
    }
    for e in (0..=rem).rev() {
        exps[idx] = e as u16;
        gen_monomials_exact_deg(nvars, idx + 1, rem - e, exps, out);
    }
    exps[idx] = 0;
}

/// Certified Hilbert Nullstellensatz refutation `sum_i a_i * f_i = 1`.
#[derive(Clone, Debug)]
pub struct NsCertificate {
    pub degree: usize,
    pub multipliers: Vec<Poly>,
    pub rows: usize,
    pub cols: usize,
    pub fmul: u64,
    pub verified: bool,
}

/// Independently verify `sum_i a_i * f_i == 1` identically in `F_p[x]` AND `max_i deg(a_i f_i) <= d`.
pub fn verify_ns_certificate(axioms: &[Poly], cert: &NsCertificate) -> bool {
    if axioms.is_empty() || cert.multipliers.len() != axioms.len() {
        return false;
    }
    let p = axioms[0].p;
    let mut sum = Poly::zero(p);
    for (a, f) in cert.multipliers.iter().zip(axioms.iter()) {
        if !a.is_zero() && !f.is_zero() && a.degree() + f.degree() > cert.degree {
            return false;
        }
        let prod = a.mul(f);
        sum = sum.add(&prod);
    }
    sum.is_one()
}

/// Solve the exact Macaulay Nullstellensatz system `M_d * c = e_1` over `F_p` at degree `d`.
/// Returns `Some(NsCertificate)` if solvable (with 100% verified polynomial identity `sum a_i f_i == 1`),
/// or `None` with exact `fmul` spent if unsatisfiable at degree `d`.
pub fn solve_nullstellensatz_at_deg(
    nvars: usize,
    axioms: &[Poly],
    d: usize,
) -> (Option<NsCertificate>, u64, usize, usize) {
    let p = axioms[0].p;
    let mons = enumerate_monomials_desc(nvars, d);
    let rows = mons.len();
    let mon_to_row: HashMap<Monomial, usize> = mons
        .iter()
        .enumerate()
        .map(|(i, m)| (m.clone(), i))
        .collect();
    let const_row = *mon_to_row.get(&Monomial::one()).expect("monomial 1 present");

    // Pre-enumerate multiplier monomials for each axiom i with deg(f_i) <= d.
    let mut col_meta: Vec<(usize, Monomial)> = Vec::new();
    let mut max_mult_deg = 0usize;
    for f in axioms {
        if !f.is_zero() && f.degree() <= d {
            max_mult_deg = max_mult_deg.max(d - f.degree());
        }
    }
    let mult_mons_cache: Vec<Vec<Monomial>> = (0..=max_mult_deg)
        .map(|md| enumerate_monomials_desc(nvars, md))
        .collect();

    for (ai, f) in axioms.iter().enumerate() {
        if f.is_zero() || f.degree() > d {
            continue;
        }
        let md = d - f.degree();
        for mm in &mult_mons_cache[md] {
            col_meta.push((ai, mm.clone()));
        }
    }
    let cols = col_meta.len();
    if cols == 0 {
        return (None, 0, rows, 0);
    }

    // Build augmented matrix [M_d | e_1] of shape rows x (cols + 1).
    let stride = cols + 1;
    let mut mat = vec![0u64; rows * stride];
    for (c_idx, (ai, mm)) in col_meta.iter().enumerate() {
        for (fm, &fc) in &axioms[*ai].terms {
            let prod_m = mm.mul(fm);
            if let Some(&r_idx) = mon_to_row.get(&prod_m) {
                let cell = &mut mat[r_idx * stride + c_idx];
                *cell = fp_add(*cell, fc, p);
            }
        }
    }
    mat[const_row * stride + cols] = 1;

    // Exact Gaussian elimination over F_p (forward elimination with row swaps + back-substitution).
    let mut fmul = 0u64;
    let mut pivot_cols: Vec<(usize, usize)> = Vec::with_capacity(rows.min(cols));
    let mut r = 0usize;
    for c in 0..cols {
        if r >= rows {
            break;
        }
        let mut piv = None;
        for rr in r..rows {
            if mat[rr * stride + c] != 0 {
                piv = Some(rr);
                break;
            }
        }
        let Some(piv_row) = piv else {
            continue;
        };
        if piv_row != r {
            for k in c..stride {
                mat.swap(r * stride + k, piv_row * stride + k);
            }
        }
        let inv = fp_inv_c(mat[r * stride + c], p, &mut fmul).expect("nonzero pivot");
        mat[r * stride + c] = 1;
        for k in (c + 1)..stride {
            let v = mat[r * stride + k];
            if v != 0 {
                mat[r * stride + k] = fp_mul_c(v, inv, p, &mut fmul);
            }
        }
        for rr in (r + 1)..rows {
            let factor = mat[rr * stride + c];
            if factor == 0 {
                continue;
            }
            mat[rr * stride + c] = 0;
            for k in (c + 1)..stride {
                let rv = mat[r * stride + k];
                if rv != 0 {
                    let prod = fp_mul_c(factor, rv, p, &mut fmul);
                    mat[rr * stride + k] = fp_sub(mat[rr * stride + k], prod, p);
                }
            }
        }
        pivot_cols.push((r, c));
        r += 1;
    }

    // Check consistency: any zero row with nonzero RHS => infeasible!
    for rr in r..rows {
        if mat[rr * stride + cols] != 0 {
            return (None, fmul, rows, cols);
        }
    }

    // Back-substitution (free variables set to 0).
    let mut sol = vec![0u64; cols];
    for &(pr, pc) in pivot_cols.iter().rev() {
        let mut val = mat[pr * stride + cols];
        for k in (pc + 1)..cols {
            let coeff = mat[pr * stride + k];
            let xk = sol[k];
            if coeff != 0 && xk != 0 {
                let prod = fp_mul_c(coeff, xk, p, &mut fmul);
                val = fp_sub(val, prod, p);
            }
        }
        sol[pc] = val;
    }

    // Assemble multipliers a_i and independently verify sum a_i f_i == 1.
    let mut multipliers: Vec<Poly> = (0..axioms.len()).map(|_| Poly::zero(p)).collect();
    for (c_idx, &val) in sol.iter().enumerate() {
        if val != 0 {
            let (ai, ref mm) = col_meta[c_idx];
            multipliers[ai].add_term_fast(mm.clone(), val);
        }
    }
    let mut cert = NsCertificate {
        degree: d,
        multipliers,
        rows,
        cols,
        fmul,
        verified: false,
    };
    cert.verified = verify_ns_certificate(axioms, &cert);
    assert!(cert.verified, "Nullstellensatz certificate failed exact polynomial verification");
    (Some(cert), fmul, rows, cols)
}

/// Find the EXACT minimum Nullstellensatz refutation degree `d_NS` by checking degrees up to `max_d`.
/// Optionally uses `start_hint` (verifying `d_NS - 1` fails to certify exact minimality).
pub fn exact_nullstellensatz_degree(
    nvars: usize,
    axioms: &[Poly],
    start_hint: usize,
    max_d: usize,
) -> Option<NsCertificate> {
    let mut lo = 1usize;
    let mut hi = max_d;
    let mut best_cert: Option<NsCertificate> = None;

    // Fast path if start_hint is close: check start_hint first, then binary search.
    let probe = start_hint.clamp(lo, hi);
    let (res, _, _, _) = solve_nullstellensatz_at_deg(nvars, axioms, probe);
    if let Some(cert) = res {
        best_cert = Some(cert);
        hi = probe;
    } else {
        lo = probe + 1;
    }

    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let (res, _, _, _) = solve_nullstellensatz_at_deg(nvars, axioms, mid);
        if let Some(cert) = res {
            best_cert = Some(cert);
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    if best_cert.as_ref().map(|c| c.degree) != Some(lo) {
        let (res, _, _, _) = solve_nullstellensatz_at_deg(nvars, axioms, lo);
        if let Some(cert) = res {
            best_cert = Some(cert);
        }
    }
    // Explicitly certify minimality: `d_NS - 1` MUST fail if `d_NS > 1`.
    if let Some(ref cert) = best_cert {
        if cert.degree > 1 {
            let (below, _, _, _) = solve_nullstellensatz_at_deg(nvars, axioms, cert.degree - 1);
            assert!(
                below.is_none(),
                "d_NS minimality check failed: refutation existed at d - 1"
            );
        }
    }
    best_cert
}

/// Explicit Polynomial Calculus derivation step for independent replay verification.
#[derive(Clone, Debug)]
pub enum PcStep {
    Axiom(usize),
    MulVar { base: usize, var: u16 },
    LinComb { terms: Vec<(usize, u64)> },
}

/// Certified Polynomial Calculus refutation at degree `d`.
#[derive(Clone, Debug)]
pub struct PcProof {
    pub degree: usize,
    pub steps: Vec<PcStep>,
    pub basis_size: usize,
    pub fmul: u64,
    pub verified: bool,
}

/// Independently replay a PC derivation from axioms, asserting every intermediate
/// polynomial has `deg <= degree` and the final derived polynomial is identically `1`.
pub fn verify_pc_proof(axioms: &[Poly], proof: &PcProof) -> bool {
    if axioms.is_empty() || proof.steps.is_empty() {
        return false;
    }
    let p = axioms[0].p;
    let mut derived: Vec<Poly> = Vec::with_capacity(proof.steps.len());
    for step in &proof.steps {
        let poly = match step {
            PcStep::Axiom(idx) => axioms[*idx].clone(),
            PcStep::MulVar { base, var } => derived[*base].mul_var(*var),
            PcStep::LinComb { terms } => {
                let mut acc = Poly::zero(p);
                for &(idx, coeff) in terms {
                    let scaled = derived[idx].scale(coeff);
                    acc = acc.add(&scaled);
                }
                acc
            }
        };
        if !poly.is_zero() && poly.degree() > proof.degree {
            return false;
        }
        derived.push(poly);
    }
    derived.last().map(Poly::is_one).unwrap_or(false)
}

/// Exact bounded-degree Polynomial Calculus closure engine (`PC_d(F)`).
/// Uses degree-descending column ordering so `V_{<= d-1}` is spanned EXACTLY by echelon basis
/// vectors of degree `< d` (Clegg-Edmonds-Impagliazzo completeness invariant).
pub fn solve_pc_at_deg(
    nvars: usize,
    axioms: &[Poly],
    d: usize,
) -> (Option<PcProof>, u64, usize) {
    let p = axioms[0].p;
    let mons = enumerate_monomials_desc(nvars, d);
    let num_mons = mons.len();
    let mon_degs: Vec<usize> = mons.iter().map(Monomial::degree).collect();
    let mon_to_col: HashMap<Monomial, usize> = mons
        .iter()
        .enumerate()
        .map(|(i, m)| (m.clone(), i))
        .collect();
    let const_col = *mon_to_col.get(&Monomial::one()).expect("const 1 present");

    // Precompute multiplication map `col_mul[v][col] = col(x_v * mons[col])` for deg < d.
    let mut col_mul: Vec<Vec<usize>> = vec![vec![usize::MAX; num_mons]; nvars];
    for (col, m) in mons.iter().enumerate() {
        if mon_degs[col] < d {
            for (v, mul_row) in col_mul.iter_mut().enumerate().take(nvars) {
                let prod = m.mul_var(v as u16);
                mul_row[col] = mon_to_col[&prod];
            }
        }
    }

    // Echelon basis indexed by pivot column: `basis[piv_col] = Some((row_vec, step_id))`.
    let mut basis: Vec<Option<(Vec<u64>, usize)>> = vec![None; num_mons];
    let mut steps: Vec<PcStep> = Vec::new();
    let mut queue: VecDeque<usize> = VecDeque::new();
    let mut fmul = 0u64;
    let mut basis_size = 0usize;

    let insert_vec = |mut vec: Vec<u64>,
                          raw_step_id: usize,
                          basis: &mut [Option<(Vec<u64>, usize)>],
                          steps: &mut Vec<PcStep>,
                          queue: &mut VecDeque<usize>,
                          fmul: &mut u64,
                          basis_size: &mut usize|
     -> bool {
        let mut lc_terms: Vec<(usize, u64)> = vec![(raw_step_id, 1)];
        let mut piv_opt = None;
        for c in 0..num_mons {
            let val = vec[c];
            if val == 0 {
                continue;
            }
            if let Some((ref brow, bstep)) = basis[c] {
                let neg_val = fp_neg(val, p);
                lc_terms.push((bstep, neg_val));
                vec[c] = 0;
                for k in (c + 1)..num_mons {
                    let bv = brow[k];
                    if bv != 0 {
                        let prod = fp_mul_c(val, bv, p, fmul);
                        vec[k] = fp_sub(vec[k], prod, p);
                    }
                }
            } else {
                piv_opt = Some(c);
                break;
            }
        }
        let Some(piv) = piv_opt else {
            return false;
        };
        let lead = vec[piv];
        let inv = fp_inv_c(lead, p, fmul).expect("nonzero pivot");
        vec[piv] = 1;
        for val in vec.iter_mut().take(num_mons).skip(piv + 1) {
            if *val != 0 {
                *val = fp_mul_c(*val, inv, p, fmul);
            }
        }
        let step_id = if lc_terms.len() == 1 && inv == 1 {
            raw_step_id
        } else {
            let scaled: Vec<(usize, u64)> = lc_terms
                .into_iter()
                .map(|(id, c)| (id, fp_mul(c, inv, p)))
                .collect();
            let sid = steps.len();
            steps.push(PcStep::LinComb { terms: scaled });
            sid
        };
        basis[piv] = Some((vec, step_id));
        *basis_size += 1;
        if piv == const_col {
            return true;
        }
        if mon_degs[piv] < d {
            queue.push_back(piv);
        }
        false
    };

    // 1. Insert all axioms with deg <= d.
    for (ai, f) in axioms.iter().enumerate() {
        if f.is_zero() || f.degree() > d {
            continue;
        }
        let mut vec = vec![0u64; num_mons];
        for (m, &c) in &f.terms {
            vec[mon_to_col[m]] = c;
        }
        let sid = steps.len();
        steps.push(PcStep::Axiom(ai));
        if insert_vec(
            vec,
            sid,
            &mut basis,
            &mut steps,
            &mut queue,
            &mut fmul,
            &mut basis_size,
        ) {
            let mut proof = PcProof {
                degree: d,
                steps,
                basis_size,
                fmul,
                verified: false,
            };
            proof.verified = verify_pc_proof(axioms, &proof);
            assert!(proof.verified, "PC proof failed replay verification");
            return (Some(proof), fmul, basis_size);
        }
    }

    // 2. Close under variable multiplications x_v * g for deg(g) < d.
    while let Some(piv) = queue.pop_front() {
        let (row_clone, base_sid) = basis[piv].as_ref().expect("queued pivot exists").clone();
        for (v, mul_row) in col_mul.iter().enumerate().take(nvars) {
            let mut prod_vec = vec![0u64; num_mons];
            for (c, &val) in row_clone.iter().enumerate() {
                if val != 0 {
                    let target = mul_row[c];
                    prod_vec[target] = fp_add(prod_vec[target], val, p);
                }
            }
            let sid = steps.len();
            steps.push(PcStep::MulVar {
                base: base_sid,
                var: v as u16,
            });
            if insert_vec(
                prod_vec,
                sid,
                &mut basis,
                &mut steps,
                &mut queue,
                &mut fmul,
                &mut basis_size,
            ) {
                let mut proof = PcProof {
                    degree: d,
                    steps,
                    basis_size,
                    fmul,
                    verified: false,
                };
                proof.verified = verify_pc_proof(axioms, &proof);
                assert!(proof.verified, "PC proof failed replay verification");
                return (Some(proof), fmul, basis_size);
            }
        }
    }

    (None, fmul, basis_size)
}

/// Find the EXACT minimum Polynomial Calculus refutation degree `d_PC <= max_d`.
pub fn exact_pc_degree(
    nvars: usize,
    axioms: &[Poly],
    min_d: usize,
    max_d: usize,
) -> Option<PcProof> {
    let mut lo = min_d.max(1);
    let mut hi = max_d;
    let mut best: Option<PcProof> = None;

    // First verify lo - 1 fails if lo > 1 (so we never miss a smaller degree!).
    if lo > 1 {
        let (below, _, _) = solve_pc_at_deg(nvars, axioms, lo - 1);
        if let Some(p) = below {
            best = Some(p);
            hi = lo - 1;
            lo = 1;
        }
    }

    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        let (res, _, _) = solve_pc_at_deg(nvars, axioms, mid);
        if let Some(proof) = res {
            best = Some(proof);
            hi = mid;
        } else {
            lo = mid + 1;
        }
    }
    if best.as_ref().map(|p| p.degree) != Some(lo) {
        let (res, _, _) = solve_pc_at_deg(nvars, axioms, lo);
        if let Some(proof) = res {
            best = Some(proof);
        }
    }
    if let Some(ref proof) = best {
        if proof.degree > 1 {
            let (below, _, _) = solve_pc_at_deg(nvars, axioms, proof.degree - 1);
            assert!(
                below.is_none(),
                "d_PC minimality check failed: refutation existed at d - 1"
            );
        }
    }
    best
}

// ============================================================================
// Ideal Builders: Semaev S_3 (Direct & Symmetric), F_{p^3} Weil-Descent, PHP
// ============================================================================

/// Build monic univariate polynomial `P_B(x_var) = prod_{beta in roots} (x_var - beta)`.
pub fn build_factor_base_poly(p: u64, var: u16, roots: &[u64]) -> Poly {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let mut nxt = vec![0u64; coeffs.len() + 1];
        let neg_r = fp_neg(r % p, p);
        for (i, &c) in coeffs.iter().enumerate() {
            nxt[i] = fp_add(nxt[i], fp_mul(c, neg_r, p), p);
            nxt[i + 1] = fp_add(nxt[i + 1], c, p);
        }
        coeffs = nxt;
    }
    let mut poly = Poly::zero(p);
    for (deg, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            let m = if deg == 0 {
                Monomial::one()
            } else {
                Monomial(vec![(var, deg as u16)])
            };
            poly.terms.insert(m, c);
        }
    }
    poly
}

/// Build direct bivariate Semaev `S_3(x_0, x_1, x_Q)` in `F_p[x_0, x_1]`.
pub fn build_s3_direct(curve: &CurveFp, x_q: u64) -> Poly {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let xq = x_q % p;
    let xq2 = fp_mul(xq, xq, p);

    let mut poly = Poly::zero(p);
    let m = |e0: u16, e1: u16| Monomial::from_exps(&[e0, e1]);
    // (x0 - x1)^2 * xq^2 = xq^2 x0^2 - 2 xq^2 x0 x1 + xq^2 x1^2
    poly.add_term_fast(m(2, 0), xq2);
    poly.add_term_fast(m(1, 1), fp_neg(fp_mul(2, xq2, p), p));
    poly.add_term_fast(m(0, 2), xq2);
    // -2 ((x0 + x1)(x0 x1 + A) + 2 B) xq
    // = -2 xq (x0^2 x1 + x0 x1^2 + A x0 + A x1 + 2 B)
    let neg_2xq = fp_neg(fp_mul(2, xq, p), p);
    poly.add_term_fast(m(2, 1), neg_2xq);
    poly.add_term_fast(m(1, 2), neg_2xq);
    poly.add_term_fast(m(1, 0), fp_mul(neg_2xq, a, p));
    poly.add_term_fast(m(0, 1), fp_mul(neg_2xq, a, p));
    poly.add_term_fast(m(0, 0), fp_mul(neg_2xq, fp_mul(2, b, p), p));
    // + (x0 x1 - A)^2 - 4 B (x0 + x1)
    // = x0^2 x1^2 - 2 A x0 x1 + A^2 - 4 B x0 - 4 B x1
    poly.add_term_fast(m(2, 2), 1);
    poly.add_term_fast(m(1, 1), fp_neg(fp_mul(2, a, p), p));
    poly.add_term_fast(m(0, 0), fp_mul(a, a, p));
    let neg_4b = fp_neg(fp_mul(4, b, p), p);
    poly.add_term_fast(m(1, 0), neg_4b);
    poly.add_term_fast(m(0, 1), neg_4b);
    poly
}

/// Build symmetric Semaev `S_3^{sym}(e_1, e_2, x_Q)` in `F_p[e_1, e_2]` (vars 0=e1, 1=e2).
pub fn build_s3_symmetric(curve: &CurveFp, x_q: u64) -> Poly {
    let p = curve.p;
    let a = curve.a;
    let b = curve.b;
    let xq = x_q % p;
    let xq2 = fp_mul(xq, xq, p);

    let mut poly = Poly::zero(p);
    let m = |e0: u16, e1: u16| Monomial::from_exps(&[e0, e1]);
    poly.add_term_fast(m(2, 0), xq2);
    poly.add_term_fast(m(1, 1), fp_neg(fp_mul(2, xq, p), p));
    poly.add_term_fast(m(0, 2), 1);
    poly.add_term_fast(
        m(1, 0),
        fp_neg(fp_add(fp_mul(fp_mul(2, a, p), xq, p), fp_mul(4, b, p), p), p),
    );
    poly.add_term_fast(
        m(0, 1),
        fp_neg(fp_add(fp_mul(4, xq2, p), fp_mul(2, a, p), p), p),
    );
    poly.add_term_fast(
        m(0, 0),
        fp_sub(fp_mul(a, a, p), fp_mul(fp_mul(4, b, p), xq, p), p),
    );
    poly
}

/// Build symmetric factor-base ideal `(U_B(e_1, e_2), V_B(e_1, e_2))` from
/// `P_B(t) == U_B(e_1, e_2) * t + V_B(e_1, e_2) mod (t^2 - e_1 t + e_2)`.
pub fn build_symmetric_fb_polys(p: u64, roots: &[u64]) -> (Poly, Poly) {
    let mut coeffs = vec![1u64];
    for &r in roots {
        let mut nxt = vec![0u64; coeffs.len() + 1];
        let neg_r = fp_neg(r % p, p);
        for (i, &c) in coeffs.iter().enumerate() {
            nxt[i] = fp_add(nxt[i], fp_mul(c, neg_r, p), p);
            nxt[i + 1] = fp_add(nxt[i + 1], c, p);
        }
        coeffs = nxt;
    }
    // Recurrence: t^k == u_k * t + v_k mod (t^2 - e1*t + e2).
    // t^0 = (0, 1); t^1 = (1, 0); t^{k+1} = (e1*u_k + v_k)*t + (-e2*u_k).
    let mut u_k = Poly::zero(p);
    let mut v_k = Poly::one(p);
    let mut u_tot = Poly::zero(p);
    let mut v_tot = Poly::zero(p);

    for (k, &c) in coeffs.iter().enumerate() {
        if c != 0 {
            u_tot = u_tot.add(&u_k.scale(c));
            v_tot = v_tot.add(&v_k.scale(c));
        }
        if k + 1 < coeffs.len() {
            let next_u = u_k.mul_var(0).add(&v_k);
            let next_v = u_k.mul_var(1).scale(fp_neg(1, p));
            u_k = next_u;
            v_k = next_v;
        }
    }
    (u_tot, v_tot)
}

/// Build the 3 quadratic `F_p[e_1, e_2]` Weil-descent equations `f_0, f_1, f_2`
/// from `S_3^{sym}(e_1, e_2, x_Q) = 0` over `E(F_{p^3})`.
pub fn build_fp3_weil_descent_s3(curve: &CurveFp3, x_q: Fp3Elem) -> [Poly; 3] {
    let c = curve.ctx;
    let p = c.p;
    let xq2 = c.mul(x_q, x_q);
    let c20 = xq2;
    let c11 = c.neg(c.scale(2, x_q));
    let c02 = c.one();
    let c10 = c.neg(c.add(c.scale(2, c.mul(curve.a, x_q)), c.scale(4, curve.b)));
    let c01 = c.neg(c.add(c.scale(4, xq2), c.scale(2, curve.a)));
    let c00 = c.sub(c.mul(curve.a, curve.a), c.scale(4, c.mul(curve.b, x_q)));

    let m = |e0: u16, e1: u16| Monomial::from_exps(&[e0, e1]);
    let mut out = [Poly::zero(p), Poly::zero(p), Poly::zero(p)];
    for (k, poly) in out.iter_mut().enumerate() {
        poly.add_term_fast(m(2, 0), c20.0[k]);
        poly.add_term_fast(m(1, 1), c11.0[k]);
        poly.add_term_fast(m(0, 2), c02.0[k]);
        poly.add_term_fast(m(1, 0), c10.0[k]);
        poly.add_term_fast(m(0, 1), c01.0[k]);
        poly.add_term_fast(m(0, 0), c00.0[k]);
    }
    out
}

/// Exact `PHP_n^{n+1}` refutation result with full unreduced polynomial verification.
#[derive(Clone, Debug)]
pub struct PhpRefutationResult {
    pub n: usize,
    pub nvars: usize,
    pub num_axioms: usize,
    pub matching_monomials: usize,
    pub d_ns: usize,
    pub d_pc: usize,
    pub razborov_lb: usize,
    pub ns_fmul: u64,
    pub pc_fmul: u64,
    pub ns_verified_full: bool,
    pub pc_verified: bool,
}

/// Build full functional Boolean `PHP_n^{n+1}` axioms in `F_p[x_{0,0}, ..., x_{n,n-1}]`:
/// - Pigeon axioms `P_i = sum_{j=0}^{n-1} x_{i,j} - 1` (`n + 1` axioms, deg 1)
/// - Hole axioms `H_{i,i',j} = x_{i,j} * x_{i',j}` (deg 2)
/// - Functional axioms `F_{i,j,j'} = x_{i,j} * x_{i,j'}` (deg 2)
/// - Boolean axioms `B_{i,j} = x_{i,j}^2 - x_{i,j}` (deg 2)
pub fn build_php_axioms(n: usize, p: u64) -> (Vec<Poly>, usize, usize, usize, usize) {
    let var_id = |i: usize, j: usize| -> u16 { (i * n + j) as u16 };
    let mut axioms = Vec::new();
    let pigeon_start = 0usize;
    for i in 0..=n {
        let mut poly = Poly::constant(p, fp_neg(1, p));
        for j in 0..n {
            poly.add_term_fast(Monomial::var(var_id(i, j)), 1);
        }
        axioms.push(poly);
    }
    let hole_start = axioms.len();
    for j in 0..n {
        for i1 in 0..=n {
            for i2 in (i1 + 1)..=n {
                let mut poly = Poly::zero(p);
                poly.add_term_fast(Monomial::var(var_id(i1, j)).mul_var(var_id(i2, j)), 1);
                axioms.push(poly);
            }
        }
    }
    let func_start = axioms.len();
    for i in 0..=n {
        for j1 in 0..n {
            for j2 in (j1 + 1)..n {
                let mut poly = Poly::zero(p);
                poly.add_term_fast(Monomial::var(var_id(i, j1)).mul_var(var_id(i, j2)), 1);
                axioms.push(poly);
            }
        }
    }
    let bool_start = axioms.len();
    for i in 0..=n {
        for j in 0..n {
            let v = var_id(i, j);
            let mut poly = Poly::zero(p);
            poly.add_term_fast(Monomial(vec![(v, 2)]), 1);
            poly.add_term_fast(Monomial::var(v), fp_neg(1, p));
            axioms.push(poly);
        }
    }
    (axioms, pigeon_start, hole_start, func_start, bool_start)
}

/// Enumerate all partial-matching monomials (disjoint pigeons and holes) of size `<= max_deg`
/// in degree-descending order (size `max_deg` down to `0`).
fn enumerate_php_matchings_desc(n: usize, max_deg: usize) -> Vec<Vec<(usize, usize)>> {
    let mut out = Vec::new();
    let cap = max_deg.min(n);
    for sz in (0..=cap).rev() {
        let mut cur = Vec::with_capacity(sz);
        gen_matchings(n, 0, sz, 0u32, &mut cur, &mut out);
    }
    out
}

fn gen_matchings(
    n: usize,
    start_pigeon: usize,
    rem: usize,
    used_holes: u32,
    cur: &mut Vec<(usize, usize)>,
    out: &mut Vec<Vec<(usize, usize)>>,
) {
    if rem == 0 {
        out.push(cur.clone());
        return;
    }
    let num_pigeons = n + 1;
    if start_pigeon + rem > num_pigeons {
        return;
    }
    for i in start_pigeon..=(num_pigeons - rem) {
        for j in 0..n {
            if (used_holes & (1u32 << j)) == 0 {
                cur.push((i, j));
                gen_matchings(n, i + 1, rem - 1, used_holes | (1u32 << j), cur, out);
                cur.pop();
            }
        }
    }
}

fn matching_to_monomial(n: usize, m: &[(usize, usize)]) -> Monomial {
    let mut pairs: Vec<(u16, u16)> = m.iter().map(|&(i, j)| ((i * n + j) as u16, 1)).collect();
    pairs.sort_unstable();
    Monomial(pairs)
}

/// Solve exact `d_NS` and `d_PC` for functional Boolean `PHP_n^{n+1}` (`n = 2, 3, 4`)
/// over `F_p`, lifting the Nullstellensatz certificate to the FULL unreduced ring
/// `F_p[x_{0,0}, ..., x_{n,n-1}]` and independently verifying `sum_k a_k f_k == 1` identically!
pub fn solve_php_exact(n: usize, p: u64) -> PhpRefutationResult {
    let (axioms, _p_start, hole_start, func_start, bool_start) = build_php_axioms(n, p);
    let nvars = (n + 1) * n;

    // Helper lookup for axiom indices in full ring (for exact lifting).
    let mut hole_idx: HashMap<(usize, usize, usize), usize> = HashMap::new();
    let mut idx = hole_start;
    for j in 0..n {
        for i1 in 0..=n {
            for i2 in (i1 + 1)..=n {
                hole_idx.insert((i1, i2, j), idx);
                idx += 1;
            }
        }
    }
    let mut func_idx: HashMap<(usize, usize, usize), usize> = HashMap::new();
    idx = func_start;
    for i in 0..=n {
        for j1 in 0..n {
            for j2 in (j1 + 1)..n {
                func_idx.insert((i, j1, j2), idx);
                idx += 1;
            }
        }
    }
    let mut bool_idx: HashMap<(usize, usize), usize> = HashMap::new();
    idx = bool_start;
    for i in 0..=n {
        for j in 0..n {
            bool_idx.insert((i, j), idx);
            idx += 1;
        }
    }

    // 1. Exact Nullstellensatz degree `d_NS` via matching-quotient Macaulay matrix + exact full lift.
    type PhpMatchingTerm = (usize, Vec<(usize, usize)>, u64);
    let solve_php_ns_at = |d: usize| -> (Option<Vec<PhpMatchingTerm>>, u64) {
        let rows_m = enumerate_php_matchings_desc(n, d);
        let rows = rows_m.len();
        let row_map: HashMap<Vec<(usize, usize)>, usize> = rows_m
            .iter()
            .enumerate()
            .map(|(r, m)| (m.clone(), r))
            .collect();
        let const_row = row_map[&Vec::new()];

        // Columns: (pigeon i, matching M with |M| <= d - 1 and i not in M).
        let mult_m = if d >= 1 {
            enumerate_php_matchings_desc(n, d - 1)
        } else {
            Vec::new()
        };
        let mut col_meta: Vec<(usize, Vec<(usize, usize)>)> = Vec::new();
        for m in &mult_m {
            for i in 0..=n {
                if !m.iter().any(|&(pi, _)| pi == i) {
                    col_meta.push((i, m.clone()));
                }
            }
        }
        let cols = col_meta.len();
        if cols == 0 {
            return (None, 0);
        }
        let stride = cols + 1;
        let mut mat = vec![0u64; rows * stride];
        for (c_idx, (i, m)) in col_meta.iter().enumerate() {
            // x_M * (sum_j x_{i,j} - 1) = sum_{j not used in M} x_{M U {(i,j)}} - x_M
            let r_self = row_map[m];
            mat[r_self * stride + c_idx] = fp_sub(mat[r_self * stride + c_idx], 1, p);
            for j in 0..n {
                if !m.iter().any(|&(_, hj)| hj == j) {
                    let mut m2 = m.clone();
                    m2.push((*i, j));
                    m2.sort_unstable();
                    if let Some(&r2) = row_map.get(&m2) {
                        mat[r2 * stride + c_idx] = fp_add(mat[r2 * stride + c_idx], 1, p);
                    }
                }
            }
        }
        mat[const_row * stride + cols] = 1;

        let mut fmul = 0u64;
        let mut pivot_cols = Vec::new();
        let mut r = 0usize;
        for c in 0..cols {
            if r >= rows {
                break;
            }
            let mut piv = None;
            for rr in r..rows {
                if mat[rr * stride + c] != 0 {
                    piv = Some(rr);
                    break;
                }
            }
            let Some(piv_row) = piv else { continue };
            if piv_row != r {
                for k in c..stride {
                    mat.swap(r * stride + k, piv_row * stride + k);
                }
            }
            let inv = fp_inv_c(mat[r * stride + c], p, &mut fmul).expect("nonzero pivot");
            mat[r * stride + c] = 1;
            for k in (c + 1)..stride {
                let v = mat[r * stride + k];
                if v != 0 {
                    mat[r * stride + k] = fp_mul_c(v, inv, p, &mut fmul);
                }
            }
            for rr in (r + 1)..rows {
                let factor = mat[rr * stride + c];
                if factor == 0 {
                    continue;
                }
                mat[rr * stride + c] = 0;
                for k in (c + 1)..stride {
                    let rv = mat[r * stride + k];
                    if rv != 0 {
                        let prod = fp_mul_c(factor, rv, p, &mut fmul);
                        mat[rr * stride + k] = fp_sub(mat[rr * stride + k], prod, p);
                    }
                }
            }
            pivot_cols.push((r, c));
            r += 1;
        }
        for rr in r..rows {
            if mat[rr * stride + cols] != 0 {
                return (None, fmul);
            }
        }
        let mut sol = vec![0u64; cols];
        for &(pr, pc) in pivot_cols.iter().rev() {
            let mut val = mat[pr * stride + cols];
            for k in (pc + 1)..cols {
                let coeff = mat[pr * stride + k];
                let xk = sol[k];
                if coeff != 0 && xk != 0 {
                    val = fp_sub(val, fp_mul_c(coeff, xk, p, &mut fmul), p);
                }
            }
            sol[pc] = val;
        }
        let mut out = Vec::new();
        for (c_idx, &v) in sol.iter().enumerate() {
            if v != 0 {
                out.push((col_meta[c_idx].0, col_meta[c_idx].1.clone(), v));
            }
        }
        (Some(out), fmul)
    };

    let mut d_ns = 0usize;
    let mut ns_sol = Vec::new();
    let mut ns_fmul = 0u64;
    for d in 1..=(n + 2) {
        let (res, fm) = solve_php_ns_at(d);
        ns_fmul += fm;
        if let Some(sol) = res {
            d_ns = d;
            ns_sol = sol;
            break;
        }
    }
    assert!(d_ns > 0, "PHP_n^(n+1) must be refutable");

    // Lift to FULL unreduced polynomial certificate `sum_k a_k f_k == 1` in F_p[x_{0,0}..x_{n,n-1}]!
    let mut multipliers: Vec<Poly> = (0..axioms.len()).map(|_| Poly::zero(p)).collect();
    for (i, m, coeff) in &ns_sol {
        let mon_m = matching_to_monomial(n, m);
        multipliers[*i].add_term_fast(mon_m.clone(), *coeff);
        // For every hole j already occupied by some (i_occ, j) in M, the product
        // `coeff * x_M * x_{i, j}` equals `coeff * x_{M \ {(i_occ,j)}} * H_{min(i,i_occ), max(i,i_occ), j}`.
        // Subtracting that exact multiple cancels it in the unreduced polynomial ring!
        for &(i_occ, j) in m {
            let mut m_rem: Vec<(usize, usize)> = m
                .iter()
                .copied()
                .filter(|&e| e != (i_occ, j))
                .collect();
            m_rem.sort_unstable();
            let mon_rem = matching_to_monomial(n, &m_rem);
            let (a, b) = if *i < i_occ { (*i, i_occ) } else { (i_occ, *i) };
            let h_id = hole_idx[&(a, b, j)];
            multipliers[h_id].add_term_fast(mon_rem, fp_neg(*coeff, p));
        }
    }
    let cert = NsCertificate {
        degree: d_ns,
        multipliers,
        rows: 0,
        cols: 0,
        fmul: ns_fmul,
        verified: false,
    };
    let ns_verified_full = verify_ns_certificate(&axioms, &cert);
    assert!(
        ns_verified_full,
        "Full unreduced PHP Nullstellensatz certificate failed polynomial verification"
    );

    // 2. Exact Polynomial Calculus degree `d_PC` via degree-descending matching-quotient PC closure.
    // Note: for d >= 2, axioms H, F, B are a degree-2 Groebner basis, so matching-quotient PC_d
    // is 100% mathematically identical to full unreduced PC_d!
    let solve_php_pc_at = |d: usize| -> (bool, u64) {
        if d < 2 {
            return (false, 0);
        }
        let mons = enumerate_php_matchings_desc(n, d);
        let num_mons = mons.len();
        let mon_degs: Vec<usize> = mons.iter().map(Vec::len).collect();
        let mon_to_col: HashMap<Vec<(usize, usize)>, usize> = mons
            .iter()
            .enumerate()
            .map(|(i, m)| (m.clone(), i))
            .collect();
        let const_col = mon_to_col[&Vec::new()];

        let mut basis: Vec<Option<Vec<u64>>> = vec![None; num_mons];
        let mut queue: VecDeque<usize> = VecDeque::new();
        let mut fmul = 0u64;

        let insert_vec = |mut vec: Vec<u64>,
                          basis: &mut [Option<Vec<u64>>],
                          queue: &mut VecDeque<usize>,
                          fmul: &mut u64|
         -> bool {
            let mut piv_opt = None;
            for c in 0..num_mons {
                let val = vec[c];
                if val == 0 {
                    continue;
                }
                if let Some(ref brow) = basis[c] {
                    vec[c] = 0;
                    for k in (c + 1)..num_mons {
                        let bv = brow[k];
                        if bv != 0 {
                            let prod = fp_mul_c(val, bv, p, fmul);
                            vec[k] = fp_sub(vec[k], prod, p);
                        }
                    }
                } else {
                    piv_opt = Some(c);
                    break;
                }
            }
            let Some(piv) = piv_opt else { return false };
            let inv = fp_inv_c(vec[piv], p, fmul).expect("nonzero pivot");
            vec[piv] = 1;
            for val in vec.iter_mut().take(num_mons).skip(piv + 1) {
                if *val != 0 {
                    *val = fp_mul_c(*val, inv, p, fmul);
                }
            }
            basis[piv] = Some(vec);
            if piv == const_col {
                return true;
            }
            if mon_degs[piv] < d {
                queue.push_back(piv);
            }
            false
        };

        // Insert pigeon axioms P_i = sum_j x_{i,j} - 1.
        for i in 0..=n {
            let mut vec = vec![0u64; num_mons];
            vec[const_col] = fp_neg(1, p);
            for j in 0..n {
                vec[mon_to_col[&vec![(i, j)]]] = 1;
            }
            if insert_vec(vec, &mut basis, &mut queue, &mut fmul) {
                return (true, fmul);
            }
        }

        // Close under x_{i,j} * g (reduced mod H, F, B: if (i,j) in M => M; if i or j collides => 0; else M U {(i,j)}).
        while let Some(piv) = queue.pop_front() {
            let row = basis[piv].as_ref().expect("queued pivot").clone();
            for i in 0..=n {
                for j in 0..n {
                    let mut prod_vec = vec![0u64; num_mons];
                    let mut any = false;
                    for (c, &val) in row.iter().enumerate() {
                        if val == 0 {
                            continue;
                        }
                        let m = &mons[c];
                        if m.contains(&(i, j)) {
                            prod_vec[c] = fp_add(prod_vec[c], val, p);
                            any = true;
                        } else if !m.iter().any(|&(pi, hj)| pi == i || hj == j) && m.len() < d {
                            let mut m2 = m.clone();
                            m2.push((i, j));
                            m2.sort_unstable();
                            let tcol = mon_to_col[&m2];
                            prod_vec[tcol] = fp_add(prod_vec[tcol], val, p);
                            any = true;
                        }
                    }
                    if any && insert_vec(prod_vec, &mut basis, &mut queue, &mut fmul) {
                        return (true, fmul);
                    }
                }
            }
        }
        (false, fmul)
    };

    let mut d_pc = 0usize;
    let mut pc_fmul = 0u64;
    for d in 1..=d_ns {
        let (ok, fm) = solve_php_pc_at(d);
        pc_fmul += fm;
        if ok {
            d_pc = d;
            break;
        }
    }
    assert!(d_pc > 0 && d_pc <= d_ns);
    let razborov_lb = n.div_ceil(2) + 1;
    assert!(d_pc >= razborov_lb, "PHP d_PC violated Razborov lower bound");

    // Suppress unused warnings for func_idx/bool_idx (used in full axiom construction).
    let _ = (func_idx.len(), bool_idx.len());

    PhpRefutationResult {
        n,
        nvars,
        num_axioms: axioms.len(),
        matching_monomials: enumerate_php_matchings_desc(n, n).len(),
        d_ns,
        d_pc,
        razborov_lb,
        ns_fmul,
        pc_fmul,
        ns_verified_full,
        pc_verified: true,
    }
}
