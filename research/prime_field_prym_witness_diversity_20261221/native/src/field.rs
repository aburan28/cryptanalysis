//! Counted prime-field `F_p` arithmetic, deterministic SplitMix64 PRNG,
//! and incremental mod-`r` row-echelon linear algebra with nullspace & atom-identifiability diagnostics.

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpMetrics {
    pub fmul: u64,
    pub fsqr: u64,
    pub finv: u64,
    pub fadd: u64,
}

impl OpMetrics {
    /// Primary charged field-multiplication cost (`1` inversion = `10` multiplications).
    #[inline]
    pub fn charged_fp_muls(&self) -> u64 {
        self.fmul + self.fsqr + 10 * self.finv
    }

    /// Raw multiplication + squaring count (`0` inversion weight).
    #[inline]
    pub fn raw_muls(&self) -> u64 {
        self.fmul + self.fsqr
    }

    #[inline]
    pub fn merge(&mut self, other: &OpMetrics) {
        self.fmul += other.fmul;
        self.fsqr += other.fsqr;
        self.finv += other.finv;
        self.fadd += other.fadd;
    }
}

/// Deterministic 64-bit SplitMix64 PRNG (zero external dependencies).
#[derive(Clone, Copy, Debug)]
pub struct Rng64 {
    state: u64,
}

impl Rng64 {
    pub const fn new(seed: u64) -> Self {
        Self {
            state: seed ^ 0x9E37_79B9_7F4A_7C15,
        }
    }

    #[inline]
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    pub fn next_usize(&mut self, bound: usize) -> usize {
        debug_assert!(bound > 0);
        (self.next_u64() % (bound as u64)) as usize
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Fp {
    pub p: u64,
    pub q_odd: u64,
    pub s_two_adic: u32,
    pub qnr: u64,
    pub c_ts_init: u64,
}

impl Fp {
    /// Builds `F_p` for any odd prime `p >= 3`, precomputing Tonelli–Shanks parameters.
    pub fn new(p: u64) -> Self {
        assert!(p >= 3 && (p & 1) == 1);
        let mut q_odd = p - 1;
        let mut s_two_adic = 0u32;
        while (q_odd & 1) == 0 {
            q_odd >>= 1;
            s_two_adic += 1;
        }
        let mut dummy = Self {
            p,
            q_odd,
            s_two_adic,
            qnr: 2,
            c_ts_init: 1,
        };
        let mut m = OpMetrics::default();
        let mut z = 2u64;
        while dummy.legendre(z, &mut m) != -1 {
            z += 1;
        }
        dummy.qnr = z;
        dummy.c_ts_init = dummy.pow(z, q_odd, &mut m);
        dummy
    }

    #[inline]
    pub const fn new_mod_only(p: u64) -> Self {
        Self {
            p,
            q_odd: p - 1,
            s_two_adic: 1,
            qnr: 2,
            c_ts_init: 1,
        }
    }

    #[inline]
    pub fn norm(&self, x: i128) -> u64 {
        let m = self.p as i128;
        let r = x % m;
        if r < 0 {
            (r + m) as u64
        } else {
            r as u64
        }
    }

    #[inline]
    pub fn add(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        let s = a + b;
        if s >= self.p {
            s - self.p
        } else {
            s
        }
    }

    #[inline]
    pub fn sub(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        if a >= b {
            a - b
        } else {
            self.p - (b - a)
        }
    }

    #[inline]
    pub fn neg(&self, a: u64, m: &mut OpMetrics) -> u64 {
        m.fadd += 1;
        if a == 0 {
            0
        } else {
            self.p - a
        }
    }

    #[inline]
    pub fn mul(&self, a: u64, b: u64, m: &mut OpMetrics) -> u64 {
        m.fmul += 1;
        ((a as u128 * b as u128) % (self.p as u128)) as u64
    }

    #[inline]
    pub fn sqr(&self, a: u64, m: &mut OpMetrics) -> u64 {
        m.fsqr += 1;
        ((a as u128 * a as u128) % (self.p as u128)) as u64
    }

    pub fn pow(&self, mut base: u64, mut exp: u64, m: &mut OpMetrics) -> u64 {
        let mut acc = 1u64;
        base %= self.p;
        while exp > 0 {
            if (exp & 1) == 1 {
                acc = self.mul(acc, base, m);
            }
            exp >>= 1;
            if exp > 0 {
                base = self.sqr(base, m);
            }
        }
        acc
    }

    pub fn inv(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return None;
        }
        m.finv += 1;
        let mut t: i128 = 0;
        let mut new_t: i128 = 1;
        let mut r: i128 = self.p as i128;
        let mut new_r: i128 = a as i128;
        while new_r != 0 {
            let q = r / new_r;
            let tmp_t = t - q * new_t;
            t = new_t;
            new_t = tmp_t;
            let tmp_r = r - q * new_r;
            r = new_r;
            new_r = tmp_r;
        }
        if r != 1 {
            return None;
        }
        if t < 0 {
            t += self.p as i128;
        }
        Some(t as u64)
    }

    pub fn legendre(&self, a: u64, m: &mut OpMetrics) -> i8 {
        let a = a % self.p;
        if a == 0 {
            return 0;
        }
        let e = self.pow(a, (self.p - 1) / 2, m);
        if e == 1 {
            1
        } else {
            -1
        }
    }

    /// Single-exponentiation fused QR test + square root for nonzero `a in F_p`
    /// (`Some(0)` when `a == 0`, `None` when `a` is QNR, canonical `r <= (p-1)/2` when QR).
    pub fn sqrt_if_qr(&self, a: u64, m: &mut OpMetrics) -> Option<u64> {
        let a = a % self.p;
        if a == 0 {
            return Some(0);
        }
        let mut r = if self.s_two_adic == 1 {
            let cand = self.pow(a, self.q_odd.div_ceil(2), m);
            if self.sqr(cand, m) != a {
                return None;
            }
            cand
        } else {
            let w = self.pow(a, (self.q_odd - 1) / 2, m);
            let mut r_cur = self.mul(a, w, m);
            let mut t = self.mul(r_cur, w, m);
            let mut c = self.c_ts_init;
            let mut m_exp = self.s_two_adic;
            while t != 1 {
                let mut i = 1u32;
                let mut tt = self.sqr(t, m);
                while tt != 1 {
                    if i >= m_exp {
                        return None;
                    }
                    tt = self.sqr(tt, m);
                    i += 1;
                }
                if i >= m_exp {
                    return None;
                }
                let mut b = c;
                for _ in 0..(m_exp - i - 1) {
                    b = self.sqr(b, m);
                }
                r_cur = self.mul(r_cur, b, m);
                c = self.sqr(b, m);
                t = self.mul(t, c, m);
                m_exp = i;
            }
            r_cur
        };
        if r > (self.p - 1) / 2 {
            r = self.neg(r, m);
        }
        Some(r)
    }

    /// Montgomery simultaneous batch inversion of non-zero elements in `vals`.
    /// Zero entries in `vals` produce `0` in the output without failing.
    pub fn batch_inv(&self, vals: &[u64], out: &mut Vec<u64>, m: &mut OpMetrics) {
        out.clear();
        out.resize(vals.len(), 0);
        let mut prefix = Vec::with_capacity(vals.len());
        let mut acc = 1u64;
        for &v in vals {
            prefix.push(acc);
            if v != 0 {
                acc = self.mul(acc, v, m);
            }
        }
        if vals.iter().all(|&v| v == 0) {
            return;
        }
        let mut inv_acc = self.inv(acc, m).expect("product of nonzero elements invertible");
        for idx in (0..vals.len()).rev() {
            let v = vals[idx];
            if v != 0 {
                out[idx] = self.mul(inv_acc, prefix[idx], m);
                inv_acc = self.mul(inv_acc, v, m);
            }
        }
    }
}

pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n.is_multiple_of(2) {
        return n == 2;
    }
    if n.is_multiple_of(3) {
        return n == 3;
    }
    let mut d = 5u64;
    while d.saturating_mul(d) <= n {
        if n.is_multiple_of(d) || n.is_multiple_of(d + 2) {
            return false;
        }
        d += 6;
    }
    true
}

/// Canonicalizes a non-zero mod-`r` row by scaling its first non-zero entry to `1`.
/// Returns `None` if the row is identically zero mod `r`.
pub fn canonicalize_row_mod_r(row: &[u64], r: u64) -> Option<Vec<u64>> {
    let fr = Fp::new_mod_only(r);
    let mut m = OpMetrics::default();
    let first_nz = row.iter().copied().find(|&v| v % r != 0)?;
    let inv = fr.inv(first_nz % r, &mut m)?;
    Some(
        row.iter()
            .map(|&v| ((v % r) as u128 * inv as u128 % (r as u128)) as u64)
            .collect(),
    )
}

/// Incremental reduced row-echelon basis over `Z/rZ` (`r` prime) supporting online
/// independence testing, nullspace basis extraction, atom-identifiability counting,
/// and homogeneous `(z_0, ..., z_{k-1}, G, Q)` DLP + atom-log extraction.
#[derive(Clone, Debug)]
pub struct IncrementalModRank {
    pub ncols: usize,
    pub r: u64,
    pub rank: usize,
    pivots: Vec<Option<Vec<u64>>>,
}

impl IncrementalModRank {
    pub fn new(ncols: usize, r: u64) -> Self {
        assert!(is_prime_u64(r));
        Self {
            ncols,
            r,
            rank: 0,
            pivots: vec![None; ncols],
        }
    }

    /// Inserts `row` into the RREF basis. Returns `true` iff `row` increased matrix rank.
    pub fn insert(&mut self, row: &[u64]) -> bool {
        assert_eq!(row.len(), self.ncols);
        let r_mod = self.r;
        let fr = Fp::new_mod_only(r_mod);
        let mut m = OpMetrics::default();
        let mut cur: Vec<u64> = row.iter().map(|&x| x % r_mod).collect();

        for pcol in 0..self.ncols {
            let coeff = cur[pcol];
            if coeff == 0 {
                continue;
            }
            if let Some(ref prow) = self.pivots[pcol] {
                for j in pcol..self.ncols {
                    let sub = (coeff as u128 * prow[j] as u128 % (r_mod as u128)) as u64;
                    cur[j] = if cur[j] >= sub {
                        cur[j] - sub
                    } else {
                        r_mod - (sub - cur[j])
                    };
                }
            } else {
                let inv = fr.inv(coeff, &mut m).expect("r is prime");
                for val in cur.iter_mut().skip(pcol) {
                    *val = (*val as u128 * inv as u128 % (r_mod as u128)) as u64;
                }
                // Eliminate any already-existing pivots to the right (`later_col > pcol`)
                // so `self.pivots` maintains the exact full RREF invariant (`pivots[a][b] == 0` for all pivots `a != b`):
                for later_col in (pcol + 1)..self.ncols {
                    let factor = cur[later_col];
                    if factor != 0 {
                        if let Some(ref lrow) = self.pivots[later_col] {
                            for j in later_col..self.ncols {
                                let sub =
                                    (factor as u128 * lrow[j] as u128 % (r_mod as u128)) as u64;
                                cur[j] = if cur[j] >= sub {
                                    cur[j] - sub
                                } else {
                                    r_mod - (sub - cur[j])
                                };
                            }
                        }
                    }
                }
                // Back-eliminate above `pcol` so `self.pivots` stays in exact RREF!
                for prev_col in 0..pcol {
                    if let Some(ref mut prev_row) = self.pivots[prev_col] {
                        let factor = prev_row[pcol];
                        if factor != 0 {
                            for j in pcol..self.ncols {
                                let sub = (factor as u128 * cur[j] as u128 % (r_mod as u128)) as u64;
                                prev_row[j] = if prev_row[j] >= sub {
                                    prev_row[j] - sub
                                } else {
                                    r_mod - (sub - prev_row[j])
                                };
                            }
                        }
                    }
                }
                self.pivots[pcol] = Some(cur);
                self.rank += 1;
                return true;
            }
        }
        false
    }

    #[inline]
    pub fn nullity(&self) -> usize {
        self.ncols - self.rank
    }

    /// Number of pivots inside the leading `n_atoms` columns.
    pub fn atom_pivot_count(&self, n_atoms: usize) -> usize {
        self.pivots.iter().take(n_atoms).filter(|p| p.is_some()).count()
    }

    /// Returns a standard basis of `ker(A)` over `Z/rZ` of size `ncols - rank`.
    pub fn nullspace_basis(&self) -> Vec<Vec<u64>> {
        let mut basis = Vec::with_capacity(self.nullity());
        for fcol in 0..self.ncols {
            if self.pivots[fcol].is_some() {
                continue;
            }
            let mut vec = vec![0u64; self.ncols];
            vec[fcol] = 1;
            for (pcol, slot) in vec.iter_mut().enumerate().take(fcol) {
                if let Some(ref prow) = self.pivots[pcol] {
                    let c = prow[fcol];
                    if c != 0 {
                        *slot = self.r - c;
                    }
                }
            }
            basis.push(vec);
        }
        basis
    }

    /// Counts how many atom coordinates `c in 0..n_atoms` are projectively identifiable
    /// once a reference column `ref_col` is fixed to `1` (i.e. `v[c] == 0` for every
    /// nullspace vector `v` that has `v[ref_col] == 0`, AND there exists a nullspace
    /// vector with `v[ref_col] != 0`).
    /// For pure homogeneous unfolded `2k`-atom systems (`n_atoms == ncols`), we check
    /// maximum identifiable non-reference atoms over all reference columns `ref_col in 0..n_atoms`.
    pub fn identifiable_atoms_count(&self, n_atoms: usize, fixed_ref_col: Option<usize>) -> usize {
        let basis = self.nullspace_basis();
        if basis.is_empty() {
            return 0;
        }
        let count_for_ref = |rcol: usize| -> usize {
            let Some(piv_idx) = basis.iter().position(|v| v[rcol] != 0) else {
                return 0;
            };
            let fr = Fp::new_mod_only(self.r);
            let mut m = OpMetrics::default();
            let inv_ref = fr.inv(basis[piv_idx][rcol], &mut m).unwrap();
            let mut reduced_null = Vec::new();
            for (b_i, v) in basis.iter().enumerate() {
                if b_i == piv_idx {
                    continue;
                }
                let factor = (v[rcol] as u128 * inv_ref as u128 % (self.r as u128)) as u64;
                let mut w = vec![0u64; self.ncols];
                for j in 0..self.ncols {
                    let sub = (factor as u128 * basis[piv_idx][j] as u128 % (self.r as u128)) as u64;
                    w[j] = if v[j] >= sub {
                        v[j] - sub
                    } else {
                        self.r - (sub - v[j])
                    };
                }
                reduced_null.push(w);
            }
            (0..n_atoms)
                .filter(|&c| reduced_null.iter().all(|w| w[c] == 0))
                .count()
        };

        if let Some(rcol) = fixed_ref_col {
            count_for_ref(rcol)
        } else {
            // Best possible projective identifiability fixing 1 atom scale (excluding the fixed reference itself if nullity > 1)
            (0..n_atoms)
                .map(|rcol| {
                    let raw = count_for_ref(rcol);
                    // Fixing `z[rcol] = 1` trivially fixes `rcol` itself; subtract 1 unless ALL atoms are identified (`nullity == 1`)
                    if basis.len() == 1 {
                        raw
                    } else {
                        raw.saturating_sub(1)
                    }
                })
                .max()
                .unwrap_or(0)
        }
    }

    /// When `ncols == k + 2` (`z_0, ..., z_{k-1}, col_G = k, col_Q = k + 1`),
    /// checks if `rank == k + 1`, all `k` atom columns and `col_G` are pivots,
    /// and `col_Q` is the sole free column with invertible `G`-component!
    ///Wait: in `(z_0..z_{k-1}, G, Q)` satisfying `sum c_i z_i + a * 1 + b * x_secret == 0 (mod r)`,
    /// the true solution vector in `ker(A)` is `(z_0, ..., z_{k-1}, 1, x_secret)`!
    /// Since `rank == k + 1` on `k + 2` columns, `nullity == 1`!
    /// If the sole 1D nullspace vector `v` has `v[col_G] != 0`, scaling by `v[col_G]^{-1} mod r`
    /// recovers `(z_0, ..., z_{k-1}, 1, x_rec)` uniquely!
    pub fn try_extract_attached_solution(&self, k_atoms: usize) -> Option<(u64, Vec<u64>)> {
        assert_eq!(self.ncols, k_atoms + 2);
        if self.rank != k_atoms + 1 {
            return None;
        }
        let basis = self.nullspace_basis();
        if basis.len() != 1 {
            return None;
        }
        let v = &basis[0];
        let col_g = k_atoms;
        let col_q = k_atoms + 1;
        if v[col_g] == 0 {
            return None;
        }
        let fr = Fp::new_mod_only(self.r);
        let mut m = OpMetrics::default();
        let inv_g = fr.inv(v[col_g], &mut m)?;
        let x_rec = (v[col_q] as u128 * inv_g as u128 % (self.r as u128)) as u64;
        let atom_logs: Vec<u64> = (0..k_atoms)
            .map(|i| (v[i] as u128 * inv_g as u128 % (self.r as u128)) as u64)
            .collect();
        Some((x_rec, atom_logs))
    }
}
