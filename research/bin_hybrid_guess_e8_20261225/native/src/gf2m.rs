//! Exact GF(2^n) arithmetic, Artin-Schreier quadratic solver, chained m = 3
//! Weil-descended binary Semaev polynomial system builder, exact solution
//! enumerator, and deterministic SplitMix64 draw/null generators.

use std::collections::HashMap;

/// Deterministic SplitMix64 PRNG.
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

    pub fn gen_range(&mut self, upper: u64) -> u64 {
        debug_assert!(upper > 0);
        self.next_u64() % upper
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        let len = slice.len();
        for i in (1..len).rev() {
            let j = self.gen_range((i + 1) as u64) as usize;
            slice.swap(i, j);
        }
    }
}

/// Binary extension field GF(2^n) = F_2[t] / (irred), for 2 <= n <= 30.
#[derive(Clone, Debug)]
pub struct Gf2m {
    pub n: u32,
    pub irred: u64,
    pub mask: u64,
    /// Precomputed basis multiplication table `mul_tbl[i][j] = t^i * t^j mod irred`.
    pub mul_tbl: Vec<Vec<u64>>,
    /// Precomputed squaring table `sqr_tbl[i] = t^(2i) mod irred`.
    pub sqr_tbl: Vec<u64>,
    /// Precomputed Artin-Schreier solver for `y^2 + y = d`:
    /// `as_inv[row]` gives the basis element `y` for the `row`-th pivot column of
    /// the linear map `y -> y^2 + y`, and `as_piv_col[row]` is its pivot bit.
    as_pivots: Vec<(u32, u64, u64)>,
    /// Linear functional (mask) giving Tr(d) = (d & tr_mask).count_ones() & 1.
    tr_mask: u64,
}

fn poly_mul_raw(mut a: u64, mut b: u64) -> u64 {
    let mut acc = 0u64;
    while b != 0 {
        if (b & 1) != 0 {
            acc ^= a;
        }
        a <<= 1;
        b >>= 1;
    }
    acc
}

fn poly_mod_raw(mut a: u64, irred: u64, n: u32) -> u64 {
    while a >= (1u64 << n) {
        let deg = 63 - a.leading_zeros();
        a ^= irred << (deg - n);
    }
    a
}

fn poly_gcd_raw(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        if a == 0 {
            return b;
        }
        let da = 63 - a.leading_zeros();
        let db = 63 - b.leading_zeros();
        if da < db {
            std::mem::swap(&mut a, &mut b);
        } else {
            a ^= b << (da - db);
        }
    }
    a
}

fn prime_divisors(mut n: u32) -> Vec<u32> {
    let mut out = Vec::new();
    let mut d = 2u32;
    while d * d <= n {
        if n.is_multiple_of(d) {
            out.push(d);
            while n.is_multiple_of(d) {
                n /= d;
            }
        }
        d += 1;
    }
    if n > 1 {
        out.push(n);
    }
    out
}

/// Rabin irreducibility test over GF(2) for degree `n <= 30`.
pub fn is_irreducible_f2(p: u64, n: u32) -> bool {
    let pow_x = |steps: u32| -> u64 {
        let mut r = 2u64; // x
        for _ in 0..steps {
            r = poly_mod_raw(poly_mul_raw(r, r), p, n);
        }
        r
    };
    if pow_x(n) != 2 {
        return false;
    }
    for q in prime_divisors(n) {
        let g = poly_gcd_raw(pow_x(n / q) ^ 2, p);
        if g != 1 {
            return false;
        }
    }
    true
}

/// Lexicographically first sparse irreducible polynomial of degree `n` over GF(2),
/// matching `crypto::koblitz_index_calculus::find_irreducible_sparse`.
pub fn find_irreducible_sparse(n: u32) -> Option<u64> {
    if !(2..=30).contains(&n) {
        return None;
    }
    let mut cands = Vec::new();
    cands.push(1u64);
    for i in 1..n {
        cands.push(1 | (1u64 << i));
        for j in (i + 1)..n {
            cands.push(1 | (1u64 << i) | (1u64 << j));
            for k in (j + 1)..n {
                cands.push(1 | (1u64 << i) | (1u64 << j) | (1u64 << k));
            }
        }
    }
    cands.sort_unstable();
    let hi = 1u64 << n;
    for low in cands {
        if is_irreducible_f2(hi | low, n) {
            return Some(hi | low);
        }
    }
    None
}

impl Gf2m {
    pub fn new(n: u32) -> Self {
        let irred = find_irreducible_sparse(n).expect("irreducible polynomial must exist");
        let nu = n as usize;
        let mask = (1u64 << n) - 1;
        let mut mul_tbl = vec![vec![0u64; nu]; nu];
        for (i, row) in mul_tbl.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = poly_mod_raw(1u64 << (i + j), irred, n);
            }
        }
        let sqr_tbl: Vec<u64> = (0..nu).map(|i| mul_tbl[i][i]).collect();

        // Build Artin-Schreier linear map L(y) = y^2 + y for basis vectors e_1 .. e_{n-1}
        // (note L(1) = 0, so ker(L) = {0, 1}, im(L) has dimension n - 1 = {d : Tr(d) = 0}).
        let mut as_pivots: Vec<(u32, u64, u64)> = Vec::new();
        for (bit, &sq_b) in sqr_tbl.iter().enumerate().take(nu).skip(1) {
            let mut img = sq_b ^ (1u64 << bit);
            let mut pre = 1u64 << bit;
            for &(pcol, pimg, ppre) in &as_pivots {
                if ((img >> pcol) & 1) != 0 {
                    img ^= pimg;
                    pre ^= ppre;
                }
            }
            if img != 0 {
                let pcol = img.trailing_zeros();
                as_pivots.push((pcol, img, pre));
            }
        }
        assert_eq!(as_pivots.len(), nu - 1, "Artin-Schreier image must have dim n-1");

        // Trace mask: Tr(t^i) = sum_{k=0}^{n-1} (t^i)^(2^k) in {0, 1}.
        let mut tr_mask = 0u64;
        for i in 0..nu {
            let mut cur = 1u64 << i;
            let mut sum = cur;
            for _ in 1..nu {
                let mut sq = 0u64;
                let mut tmp = cur;
                while tmp != 0 {
                    let b = tmp.trailing_zeros() as usize;
                    tmp &= tmp - 1;
                    sq ^= sqr_tbl[b];
                }
                cur = sq;
                sum ^= cur;
            }
            debug_assert!(sum <= 1);
            if sum == 1 {
                tr_mask |= 1u64 << i;
            }
        }

        Self {
            n,
            irred,
            mask,
            mul_tbl,
            sqr_tbl,
            as_pivots,
            tr_mask,
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64) -> u64 {
        poly_mod_raw(poly_mul_raw(a, b), self.irred, self.n)
    }

    #[inline]
    pub fn sqr(&self, mut a: u64) -> u64 {
        let mut out = 0u64;
        while a != 0 {
            let i = a.trailing_zeros() as usize;
            a &= a - 1;
            out ^= self.sqr_tbl[i];
        }
        out
    }

    /// Multiplicative inverse in GF(2^n) via extended Euclidean algorithm (0 -> 0).
    pub fn inv(&self, a: u64) -> u64 {
        if a == 0 {
            return 0;
        }
        let mut u = a;
        let mut v = self.irred;
        let mut g1 = 1u64;
        let mut g2 = 0u64;
        while u != 1 {
            let du = 63 - u.leading_zeros();
            let dv = 63 - v.leading_zeros();
            if du < dv {
                std::mem::swap(&mut u, &mut v);
                std::mem::swap(&mut g1, &mut g2);
            } else {
                let shift = du - dv;
                u ^= v << shift;
                g1 ^= g2 << shift;
            }
        }
        g1 & self.mask
    }

    #[inline]
    pub fn trace(&self, a: u64) -> u64 {
        u64::from((a & self.tr_mask).count_ones() & 1)
    }

    /// Solve `y^2 + y = d` in GF(2^n); returns `None` if `Tr(d) = 1`, else `Some((y, y ^ 1))`.
    pub fn solve_artin_schreier(&self, d: u64) -> Option<(u64, u64)> {
        if self.trace(d) != 0 {
            return None;
        }
        let mut rem = d;
        let mut y = 0u64;
        for &(pcol, pimg, ppre) in &self.as_pivots {
            if ((rem >> pcol) & 1) != 0 {
                rem ^= pimg;
                y ^= ppre;
            }
        }
        debug_assert_eq!(rem, 0);
        Some((y, y ^ 1))
    }

    /// Solve `a * x^2 + b * x + c = 0` in GF(2^n), returning up to 2 roots.
    pub fn solve_quadratic(&self, a: u64, b: u64, c: u64) -> Vec<u64> {
        if a == 0 {
            if b == 0 {
                return Vec::new();
            }
            return vec![self.mul(c, self.inv(b))];
        }
        if b == 0 {
            // a x^2 = c => x = (c / a)^(2^(n-1))
            let mut val = self.mul(c, self.inv(a));
            for _ in 0..(self.n - 1) {
                val = self.sqr(val);
            }
            return vec![val];
        }
        // Substitute x = (b / a) * y => (b^2 / a) (y^2 + y) = c => y^2 + y = a * c / b^2
        let scale = self.mul(b, self.inv(a));
        let d = self.mul(self.mul(a, c), self.inv(self.sqr(b)));
        match self.solve_artin_schreier(d) {
            None => Vec::new(),
            Some((y0, y1)) => vec![self.mul(scale, y0), self.mul(scale, y1)],
        }
    }

    /// Evaluate Semaev S_3(x, y, z) = (x + y)^2 z^2 + x y z + (x y)^2 + 1 (b = 1).
    #[inline]
    pub fn semaev_s3(&self, x: u64, y: u64, z: u64) -> u64 {
        let xy = self.mul(x, y);
        self.mul(self.sqr(x ^ y), self.sqr(z)) ^ self.mul(xy, z) ^ self.sqr(xy) ^ 1
    }
}

/// Graded reverse lexicographic ordering on square-free `u64` monomial bitmasks:
/// returns true iff `a >_DRL b`.
/// `0` (constant `1`) is strictly smallest; higher degree is larger; within equal degree,
/// smaller integer bitmask is larger (corresponding to `x_0 > x_1 > ... > x_{N-1}`).
#[inline]
pub fn drl_gt(a: u64, b: u64) -> bool {
    let da = a.count_ones();
    let db = b.count_ones();
    da > db || (da == db && a < b)
}

/// A Boolean polynomial in `F_2[x_0, ..., x_{N-1}] / (x_i^2 + x_i)`,
/// stored as square-free monomial bitmasks strictly sorted in descending DRL order.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BoolPoly {
    pub terms: Vec<u64>,
}

impl BoolPoly {
    pub fn from_unsorted(mut raw: Vec<u64>) -> Self {
        raw.sort_unstable_by(|&a, &b| {
            if a == b {
                std::cmp::Ordering::Equal
            } else if drl_gt(a, b) {
                std::cmp::Ordering::Less
            } else {
                std::cmp::Ordering::Greater
            }
        });
        let mut terms = Vec::with_capacity(raw.len());
        for m in raw {
            if terms.last() == Some(&m) {
                terms.pop();
            } else {
                terms.push(m);
            }
        }
        Self { terms }
    }

    #[inline]
    pub fn is_zero(&self) -> bool {
        self.terms.is_empty()
    }

    #[inline]
    pub fn is_one(&self) -> bool {
        self.terms.len() == 1 && self.terms[0] == 0
    }

    #[inline]
    pub fn lm(&self) -> u64 {
        self.terms[0]
    }

    #[inline]
    pub fn degree(&self) -> u32 {
        if self.terms.is_empty() {
            0
        } else {
            self.terms[0].count_ones()
        }
    }

    /// Evaluate Boolean polynomial at packed variable assignment `assign`.
    pub fn eval(&self, assign: u64) -> bool {
        let mut parity = 0usize;
        for &m in &self.terms {
            if (m & !assign) == 0 {
                parity ^= 1;
            }
        }
        parity == 1
    }

    /// Substitute fixed variables `(var, bit)` into `self`.
    pub fn specialise(&self, fixes: &[(usize, bool)]) -> Self {
        let mut raw = Vec::with_capacity(self.terms.len());
        'term: for &m in &self.terms {
            let mut nm = m;
            for &(v, bit) in fixes {
                if ((nm >> v) & 1) != 0 {
                    if !bit {
                        continue 'term;
                    }
                    nm &= !(1u64 << v);
                }
            }
            raw.push(nm);
        }
        Self::from_unsorted(raw)
    }
}

/// Symbolic element of GF(2^n) with Boolean monomial support: `map[mono_mask] = gf2m_coeff`.
type SymElem = HashMap<u64, u64>;

fn sym_add(a: &SymElem, b: &SymElem) -> SymElem {
    let mut out = a.clone();
    for (&m, &v) in b {
        let nv = out.get(&m).copied().unwrap_or(0) ^ v;
        if nv == 0 {
            out.remove(&m);
        } else {
            out.insert(m, nv);
        }
    }
    out
}

fn sym_sqr(a: &SymElem, gf: &Gf2m) -> SymElem {
    a.iter().map(|(&m, &v)| (m, gf.sqr(v))).collect()
}

fn sym_mul(a: &SymElem, b: &SymElem, gf: &Gf2m) -> SymElem {
    let mut out: SymElem = HashMap::with_capacity(a.len() * b.len());
    for (&ma, &va) in a {
        for (&mb, &vb) in b {
            let m = ma | mb;
            let v = gf.mul(va, vb);
            if v != 0 {
                let entry = out.entry(m).or_insert(0);
                *entry ^= v;
                if *entry == 0 {
                    out.remove(&m);
                }
            }
        }
    }
    out
}

fn sym_semaev_s3(a: &SymElem, b: &SymElem, c: &SymElem, gf: &Gf2m) -> SymElem {
    let ab = sym_mul(a, b, gf);
    let sum_sq = sym_sqr(&sym_add(a, b), gf);
    let c_sq = sym_sqr(c, gf);
    let t1 = sym_mul(&sum_sq, &c_sq, gf);
    let t2 = sym_mul(&ab, c, gf);
    let t3 = sym_sqr(&ab, gf);
    let mut c1 = SymElem::new();
    c1.insert(0, 1);
    sym_add(&sym_add(&t1, &t2), &sym_add(&t3, &c1))
}

fn sym_to_bool_eqs(s: &SymElem, n: u32) -> Vec<BoolPoly> {
    let nu = n as usize;
    let mut buckets = vec![Vec::new(); nu];
    for (&m, &v) in s {
        let mut bits = v;
        while bits != 0 {
            let b = bits.trailing_zeros() as usize;
            bits &= bits - 1;
            buckets[b].push(m);
        }
    }
    buckets.into_iter().map(BoolPoly::from_unsorted).collect()
}

/// Build the exact chained `m = 3` Weil-descended binary Semaev system:
/// - Variables `0..l`: `x_1 in V`
/// - Variables `l..2l`: `x_2 in V`
/// - Variables `2l..3l`: `x_3 in V`
/// - Variables `3l..3l+n`: intermediate `u in F_{2^n}`
/// - Equations `0..n`: `S_3(x_1, x_2, u) = 0` (degree 3)
/// - Equations `n..2n`: `S_3(u, x_3, x_r) = 0` (degree 2)
pub fn build_chained_m3_system(gf: &Gf2m, basis: &[u64], x_r: u64) -> Vec<BoolPoly> {
    let ell = basis.len();
    let mut x1 = SymElem::new();
    let mut x2 = SymElem::new();
    let mut x3 = SymElem::new();
    for (i, &bv) in basis.iter().enumerate() {
        x1.insert(1u64 << i, bv);
        x2.insert(1u64 << (ell + i), bv);
        x3.insert(1u64 << (2 * ell + i), bv);
    }
    let mut u = SymElem::new();
    for j in 0..(gf.n as usize) {
        u.insert(1u64 << (3 * ell + j), 1u64 << j);
    }
    let mut xr = SymElem::new();
    if x_r != 0 {
        xr.insert(0, x_r);
    }
    let mut eqs = sym_to_bool_eqs(&sym_semaev_s3(&x1, &x2, &u, gf), gf.n);
    eqs.extend(sym_to_bool_eqs(&sym_semaev_s3(&u, &x3, &xr, gf), gf.n));
    eqs
}

/// Enumerate ALL solutions `(x_1, x_2, x_3, u)` in `V^3 x F_{2^n}` to the chained
/// `m = 3` system, returning packed `u64` Boolean variable assignments.
/// Runs in O(2^(2l)) field ops (< 1 ms even at n = 22, l = 8).
pub fn enumerate_m3_solutions(gf: &Gf2m, basis: &[u64], x_r: u64) -> Vec<u64> {
    let ell = basis.len();
    let size = 1usize << ell;
    let mut span = vec![0u64; size];
    let mut span_lookup: HashMap<u64, usize> = HashMap::with_capacity(size * 2);
    for (c, slot) in span.iter_mut().enumerate() {
        let mut val = 0u64;
        for (t, &bv) in basis.iter().enumerate() {
            if ((c >> t) & 1) != 0 {
                val ^= bv;
            }
        }
        *slot = val;
        span_lookup.insert(val, c);
    }

    // Step 1: For each c3 in 0..2^l, solve S_3(u, x3, x_r) = 0 for u in GF(2^n):
    // (x_r^2 + x3^2) u^2 + (x3 * x_r) u + (x3^2 * x_r^2 + 1) = 0
    let xr_sq = gf.sqr(x_r);
    let mut u_to_c3: HashMap<u64, Vec<usize>> = HashMap::new();
    for (c3, &x3) in span.iter().enumerate() {
        let x3_sq = gf.sqr(x3);
        let a = xr_sq ^ x3_sq;
        let b = gf.mul(x3, x_r);
        let c = gf.mul(x3_sq, xr_sq) ^ 1;
        for u in gf.solve_quadratic(a, b, c) {
            // Double check exact S_3(u, x3, x_r) == 0
            if gf.semaev_s3(u, x3, x_r) == 0 {
                let entry = u_to_c3.entry(u).or_default();
                if !entry.contains(&c3) {
                    entry.push(c3);
                }
            }
        }
    }

    // Step 2: For each candidate u and each x1 in V, solve S_3(x1, x2, u) = 0 for x2:
    // (u^2 + x1^2) x2^2 + (x1 * u) x2 + (x1^2 * u^2 + 1) = 0
    // and check if x2 lies in V.
    let mut solutions = Vec::new();
    for (&u, c3_list) in &u_to_c3 {
        let u_sq = gf.sqr(u);
        for (c1, &x1) in span.iter().enumerate() {
            let x1_sq = gf.sqr(x1);
            let a = u_sq ^ x1_sq;
            let b = gf.mul(x1, u);
            let c = gf.mul(x1_sq, u_sq) ^ 1;
            let mut roots = gf.solve_quadratic(a, b, c);
            roots.sort_unstable();
            roots.dedup();
            for x2 in roots {
                if let Some(&c2) = span_lookup.get(&x2) {
                    if gf.semaev_s3(x1, x2, u) == 0 {
                        for &c3 in c3_list {
                            let assign = (c1 as u64)
                                | ((c2 as u64) << ell)
                                | ((c3 as u64) << (2 * ell))
                                | (u << (3 * ell));
                            solutions.push(assign);
                        }
                    }
                }
            }
        }
    }
    solutions.sort_unstable();
    solutions.dedup();
    solutions
}

/// Sample a uniformly random full-rank `ell`-dimensional subspace basis in `GF(2^n)`.
pub fn sample_subspace_basis(rng: &mut SplitMix64, n: u32, ell: usize) -> Vec<u64> {
    let mask = (1u64 << n) - 1;
    let mut basis = Vec::with_capacity(ell);
    let mut reduced: Vec<(u32, u64)> = Vec::with_capacity(ell);
    while basis.len() < ell {
        let cand = rng.next_u64() & mask;
        let mut r = cand;
        for &(pcol, prow) in &reduced {
            if ((r >> pcol) & 1) != 0 {
                r ^= prow;
            }
        }
        if r != 0 {
            let pcol = r.trailing_zeros();
            reduced.push((pcol, r));
            basis.push(cand);
        }
    }
    basis
}

/// Draw record with certified solution count.
#[derive(Clone, Debug)]
pub struct DrawInstance {
    pub id: String,
    pub n: u32,
    pub ell: usize,
    pub basis: Vec<u64>,
    pub x_r: u64,
    pub solutions: Vec<u64>,
    pub source: String,
}

/// Deterministically sample `n_unsat` UNSAT draws and `n_sat` SAT draws for `(3, n, ell)`.
pub fn sample_draws(
    gf: &Gf2m,
    ell: usize,
    n_unsat: usize,
    n_sat: usize,
    seed: u64,
    prefix: &str,
) -> (Vec<DrawInstance>, Vec<DrawInstance>) {
    let mut rng = SplitMix64::new(seed);
    let mask = (1u64 << gf.n) - 1;
    let mut unsat = Vec::with_capacity(n_unsat);
    let mut sat = Vec::with_capacity(n_sat);
    let mut attempts = 0usize;
    const MAX_ATTEMPTS: usize = 50_000;
    while (unsat.len() < n_unsat || sat.len() < n_sat) && attempts < MAX_ATTEMPTS {
        attempts += 1;
        let basis = sample_subspace_basis(&mut rng, gf.n, ell);
        let mut x_r = rng.next_u64() & mask;
        if x_r == 0 {
            x_r = 1;
        }
        let sols = enumerate_m3_solutions(gf, &basis, x_r);
        if sols.is_empty() && unsat.len() < n_unsat {
            let idx = unsat.len();
            unsat.push(DrawInstance {
                id: format!("{prefix}_u{idx}"),
                n: gf.n,
                ell,
                basis,
                x_r,
                solutions: sols,
                source: format!("seed:{seed}:attempt:{attempts}"),
            });
        } else if !sols.is_empty() && sat.len() < n_sat {
            let idx = sat.len();
            sat.push(DrawInstance {
                id: format!("{prefix}_s{idx}"),
                n: gf.n,
                ell,
                basis,
                x_r,
                solutions: sols,
                source: format!("seed:{seed}:attempt:{attempts}"),
            });
        }
    }
    assert_eq!(unsat.len(), n_unsat, "failed to sample enough UNSAT draws");
    assert_eq!(sat.len(), n_sat, "failed to sample enough SAT draws");
    (unsat, sat)
}

/// Build a support/degree-matched `semi_regular_null` Boolean system by taking the
/// exact monomial support template of a Semaev system (same `N`, `2n`, degree-3 / degree-2
/// split, and term sparsity) and replacing the structured `F_{2^n}` coefficients with
/// independent uniform random `GF(2)` coefficients.
pub fn build_semi_regular_null(template: &[BoolPoly], rng: &mut SplitMix64) -> Vec<BoolPoly> {
    // Pool distinct monomials by equation link (first half deg<=3, second half deg<=2).
    let half = template.len() / 2;
    let mut link1_support: Vec<u64> = Vec::new();
    let mut link2_support: Vec<u64> = Vec::new();
    for (idx, poly) in template.iter().enumerate() {
        if idx < half {
            link1_support.extend_from_slice(&poly.terms);
        } else {
            link2_support.extend_from_slice(&poly.terms);
        }
    }
    link1_support.sort_unstable();
    link1_support.dedup();
    link2_support.sort_unstable();
    link2_support.dedup();

    let mut out = Vec::with_capacity(template.len());
    for (idx, poly) in template.iter().enumerate() {
        let pool = if idx < half {
            &link1_support
        } else {
            &link2_support
        };
        let target_terms = poly.terms.len().max(1);
        let mut picked = Vec::with_capacity(target_terms);
        // Sample uniform subset of exact same term density from the matched support.
        // Always include at least one top-degree monomial from the pool to preserve degree profile.
        let max_deg = poly.degree();
        let top_cands: Vec<u64> = pool
            .iter()
            .copied()
            .filter(|m| m.count_ones() == max_deg)
            .collect();
        if !top_cands.is_empty() {
            let pick = top_cands[rng.gen_range(top_cands.len() as u64) as usize];
            picked.push(pick);
        }
        // Probabilistic inclusion with probability p = target_terms / pool.len()
        let p_num = ((target_terms as u128) * (u32::MAX as u128) / (pool.len().max(1) as u128))
            .min(u32::MAX as u128) as u64;
        for &m in pool {
            if (rng.next_u64() & 0xffff_ffff) < p_num {
                picked.push(m);
            }
        }
        // Random constant term with 50% probability
        if (rng.next_u64() & 1) == 1 {
            picked.push(0);
        }
        let bp = BoolPoly::from_unsorted(picked);
        if bp.is_zero() {
            out.push(BoolPoly { terms: vec![0] });
        } else {
            out.push(bp);
        }
    }
    out
}

/// Standard R1+ variable fixing order for `m = 3`:
/// `[l-1, 2l-1, 3l-1, l-2, 2l-2, 3l-2]`.
pub fn rule_r1_plus(ell: usize) -> Vec<usize> {
    let mut out = Vec::with_capacity(6);
    if ell >= 1 {
        out.push(ell - 1);
        out.push(2 * ell - 1);
        out.push(3 * ell - 1);
    }
    if ell >= 2 {
        out.push(ell - 2);
        out.push(2 * ell - 2);
        out.push(3 * ell - 2);
    }
    out
}
