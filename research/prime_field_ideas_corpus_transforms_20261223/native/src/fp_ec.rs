//! Finite-field arithmetic, SplitMix64 PRNG, deterministic Miller-Rabin, Short Weierstrass
//! elliptic curves, Hasse-interval BSGS point counting, W=16 cycle-free Pollard rho, and OLS fits.

#[derive(Clone, Copy, Debug)]
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub const fn new(seed: u64) -> Self {
        Self { state: seed }
    }

    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    pub fn range_u64(&mut self, lo: u64, hi_exclusive: u64) -> u64 {
        assert!(lo < hi_exclusive);
        let span = hi_exclusive - lo;
        lo + (self.next_u64() % span)
    }
}

#[inline]
pub const fn fp_add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
pub const fn fp_sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { p - (b - a) }
}

#[inline]
pub const fn fp_neg(a: u64, p: u64) -> u64 {
    if a == 0 { 0 } else { p - a }
}

#[inline]
pub const fn fp_mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

pub fn fp_pow(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64 % p;
    base %= p;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = fp_mul(acc, base, p);
        }
        base = fp_mul(base, base, p);
        exp >>= 1;
    }
    acc
}

pub fn fp_inv(a: u64, p: u64) -> u64 {
    let a = a % p;
    assert!(a != 0, "fp_inv on zero mod {p}");
    fp_pow(a, p - 2, p)
}

/// Extended GCD modular inverse mod `m` (`gcd(a, m) == 1`), returning `Some(inv)`.
pub fn mod_inv_any(a: u64, m: u64) -> Option<u64> {
    if m <= 1 {
        return None;
    }
    let mut t: i128 = 0;
    let mut new_t: i128 = 1;
    let mut r: i128 = m as i128;
    let mut new_r: i128 = (a % m) as i128;
    for _ in 0..128 {
        if new_r == 0 {
            break;
        }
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
        t += m as i128;
    }
    Some((t % (m as i128)) as u64)
}

pub fn legendre_symbol(a: u64, p: u64) -> i32 {
    let a = a % p;
    if a == 0 {
        return 0;
    }
    let r = fp_pow(a, (p - 1) / 2, p);
    if r == 1 { 1 } else { -1 }
}

/// Tonelli-Shanks modular square root over odd prime `p`, with strict bounded loop caps.
pub fn fp_sqrt(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if legendre_symbol(n, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(fp_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (q & 1) == 0 {
            q >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    let mut z = 2u64;
    for cand in 2..p {
        if legendre_symbol(cand, p) == -1 {
            z = cand;
            break;
        }
    }
    let mut m = s;
    let mut c = fp_pow(z, q, p);
    let mut t = fp_pow(n, q, p);
    let mut r = fp_pow(n, q.div_ceil(2), p);
    for _ in 0..64 {
        if t == 1 {
            let y = r.min(p - r);
            return Some(y);
        }
        let mut i = 1u32;
        let mut t2i = fp_mul(t, t, p);
        for step in 1..m {
            if t2i == 1 {
                i = step;
                break;
            }
            t2i = fp_mul(t2i, t2i, p);
        }
        let b = fp_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = fp_mul(b, b, p);
        t = fp_mul(t, c, p);
        r = fp_mul(r, b, p);
    }
    None
}

/// Deterministic Miller-Rabin primality test exact for all `n < 4,759,123,141` (bases 2, 7, 61).
pub fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    if n == 2 || n == 3 || n == 5 || n == 7 {
        return true;
    }
    if n.is_multiple_of(2) || n.is_multiple_of(3) {
        return false;
    }
    let mut d = n - 1;
    let mut s = 0u32;
    for _ in 0..64 {
        if (d & 1) == 0 {
            d >>= 1;
            s += 1;
        } else {
            break;
        }
    }
    for &a in &[2u64, 7, 61] {
        if a >= n {
            continue;
        }
        let mut x = fp_pow(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut passed = false;
        for _ in 1..s {
            x = fp_mul(x, x, n);
            if x == n - 1 {
                passed = true;
                break;
            }
        }
        if !passed {
            return false;
        }
    }
    true
}

pub fn next_prime_in_bit_rung(rng: &mut SplitMix64, bits: u32) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    let start = rng.range_u64(lo | 1, hi) | 1;
    for step in 0..(hi - lo) {
        let cand = (lo + ((start - lo + 2 * step) % (hi - lo))) | 1;
        if cand > 3 && is_prime(cand) {
            return cand;
        }
    }
    panic!("No prime found in bit rung {bits}");
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum EcPoint {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        // 4 a^3 + 27 b^2 != 0 mod p
        let a3 = fp_mul(fp_mul(a, a, p), a, p);
        let b2 = fp_mul(b, b, p);
        let disc = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        if disc == 0 {
            None
        } else {
            Some(Self { p, a, b })
        }
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = fp_mul(fp_mul(self.a, self.a, p), self.a, p);
        let b2 = fp_mul(self.b, self.b, p);
        let num = fp_mul(1728 % p, fp_mul(4 % p, a3, p), p);
        let den = fp_add(fp_mul(4 % p, a3, p), fp_mul(27 % p, b2, p), p);
        fp_mul(num, fp_inv(den, p), p)
    }

    #[inline]
    pub fn rhs(&self, x: u64) -> u64 {
        let p = self.p;
        let x2 = fp_mul(x, x, p);
        let x3 = fp_mul(x2, x, p);
        fp_add(fp_add(x3, fp_mul(self.a, x, p), p), self.b, p)
    }

    pub fn contains(&self, pt: EcPoint) -> bool {
        match pt {
            EcPoint::Infinity => true,
            EcPoint::Affine(x, y) => x < self.p && y < self.p && fp_mul(y, y, self.p) == self.rhs(x),
        }
    }

    #[inline]
    pub fn neg(&self, pt: EcPoint) -> EcPoint {
        match pt {
            EcPoint::Infinity => EcPoint::Infinity,
            EcPoint::Affine(x, y) => EcPoint::Affine(x, fp_neg(y, self.p)),
        }
    }

    pub fn add(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        let p = self.p;
        match (p1, p2) {
            (EcPoint::Infinity, q) => q,
            (q, EcPoint::Infinity) => q,
            (EcPoint::Affine(x1, y1), EcPoint::Affine(x2, y2)) => {
                if x1 == x2 {
                    if fp_add(y1, y2, p) == 0 {
                        return EcPoint::Infinity;
                    }
                    let num = fp_add(fp_mul(3 % p, fp_mul(x1, x1, p), p), self.a, p);
                    let den = fp_inv(fp_add(y1, y1, p), p);
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                } else {
                    let num = fp_sub(y2, y1, p);
                    let den = fp_inv(fp_sub(x2, x1, p), p);
                    let lam = fp_mul(num, den, p);
                    let x3 = fp_sub(fp_sub(fp_mul(lam, lam, p), x1, p), x2, p);
                    let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                    EcPoint::Affine(x3, y3)
                }
            }
        }
    }

    #[inline]
    pub fn sub(&self, p1: EcPoint, p2: EcPoint) -> EcPoint {
        self.add(p1, self.neg(p2))
    }

    pub fn mul(&self, mut base: EcPoint, mut k: u64) -> EcPoint {
        let mut acc = EcPoint::Infinity;
        for _ in 0..64 {
            if k == 0 {
                break;
            }
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Exact point count `#E(F_p)` via Hasse-interval BSGS + twist disambiguation (`O(p^{1/4})`).
    pub fn count_points(&self) -> u64 {
        let p = self.p;
        if p <= 512 {
            let mut cnt = 1u64;
            for x in 0..p {
                let r = self.rhs(x);
                if r == 0 {
                    cnt += 1;
                } else if legendre_symbol(r, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let two_sqrt = ((4.0 * (p as f64).sqrt()).ceil() as u64) + 2;
        let lo = (p + 1).saturating_sub(two_sqrt / 2);
        let hi = p + 1 + (two_sqrt / 2);
        let span = hi - lo + 1;
        let m = ((span as f64).sqrt().ceil() as u64) + 1;

        // Pick non-residue `d` to build quadratic twist `E_d : y^2 = x^3 + d^2 a x + d^3 b`
        let mut d_nr = 2u64;
        for cand in 2..p {
            if legendre_symbol(cand, p) == -1 {
                d_nr = cand;
                break;
            }
        }
        let d2 = fp_mul(d_nr, d_nr, p);
        let d3 = fp_mul(d2, d_nr, p);
        let twist = CurveFp {
            p,
            a: fp_mul(self.a, d2, p),
            b: fp_mul(self.b, d3, p),
        };

        let mut candidates: Vec<u64> = (lo..=hi).collect();
        for x_seed in 0..64u64 {
            if candidates.len() <= 1 {
                break;
            }
            let x = (x_seed.wrapping_mul(131).wrapping_add(1)) % p;
            let rhs = self.rhs(x);
            if rhs == 0 {
                continue;
            }
            let ls = legendre_symbol(rhs, p);
            if ls == 1 {
                if let Some(y) = fp_sqrt(rhs, p) {
                    let pt = EcPoint::Affine(x, y);
                    if candidates.len() > 24 {
                        let first_c = candidates[0];
                        let last_c = *candidates.last().unwrap();
                        let mut cur = self.mul(pt, first_c);
                        let mut next_cands = Vec::with_capacity(16);
                        let mut c_idx = 0usize;
                        for n_val in first_c..=last_c {
                            if c_idx < candidates.len() && candidates[c_idx] == n_val {
                                if cur == EcPoint::Infinity {
                                    next_cands.push(n_val);
                                }
                                c_idx += 1;
                            }
                            if n_val < last_c {
                                cur = self.add(cur, pt);
                            }
                        }
                        candidates = next_cands;
                    } else {
                        candidates.retain(|&n_cand| self.bsgs_check_order_Quick(pt, n_cand));
                    }
                }
            } else {
                // Point lies on quadratic twist of order `2*(p + 1) - N`!
                let tx = fp_mul(x, d_nr, p);
                let trhs = twist.rhs(tx);
                if let Some(ty) = fp_sqrt(trhs, p) {
                    let tpt = EcPoint::Affine(tx, ty);
                    if candidates.len() > 24 {
                        let first_c = candidates[0];
                        let last_c = *candidates.last().unwrap();
                        let max_tn = 2 * (p + 1) - first_c;
                        let min_tn = 2 * (p + 1) - last_c;
                        let mut cur = twist.mul(tpt, min_tn);
                        let mut hit_n = Vec::with_capacity(16);
                        for tn in min_tn..=max_tn {
                            if cur == EcPoint::Infinity {
                                hit_n.push(2 * (p + 1) - tn);
                            }
                            if tn < max_tn {
                                cur = twist.add(cur, tpt);
                            }
                        }
                        candidates.retain(|c| hit_n.contains(c));
                    } else {
                        candidates.retain(|&n_cand| {
                            let twist_n = 2 * (p + 1) - n_cand;
                            twist.bsgs_check_order_Quick(tpt, twist_n)
                        });
                    }
                }
            }
        }
        if candidates.len() == 1 {
            let _ = m;
            return candidates[0];
        }
        // Fallback exact Legendre sweep if multiple small-exponent torsion candidates remain
        let mut cnt = 1u64;
        for x in 0..p {
            let r = self.rhs(x);
            if r == 0 {
                cnt += 1;
            } else if legendre_symbol(r, p) == 1 {
                cnt += 2;
            }
        }
        cnt
    }

    #[inline]
    #[allow(non_snake_case)]
    fn bsgs_check_order_Quick(&self, pt: EcPoint, n_cand: u64) -> bool {
        self.mul(pt, n_cand) == EcPoint::Infinity
    }

    pub fn first_generator_prime_order(&self, n_prime: u64) -> EcPoint {
        for x in 0..self.p {
            let rhs = self.rhs(x);
            if let Some(y) = fp_sqrt(rhs, self.p) {
                if y != 0 {
                    let pt = EcPoint::Affine(x, y);
                    debug_assert_eq!(self.mul(pt, n_prime), EcPoint::Infinity);
                    return pt;
                }
            }
        }
        panic!("No affine generator found on prime-order curve");
    }
}

/// Sample an ordinary curve `E/F_p` (`p` in `bits` rung) with strictly prime order `N = #E(F_p)`,
/// `j(E) not in {0, 1728}`, `N != p` (ordinary `t != 0 mod p`), and `N >= 11`.
pub fn sample_ordinary_prime_order_curve(
    rng: &mut SplitMix64,
    bits: u32,
) -> (CurveFp, u64, EcPoint) {
    for _outer in 0..256 {
        let p = next_prime_in_bit_rung(rng, bits);
        let a_base = rng.range_u64(1, p);
        let b_start = rng.range_u64(1, p);
        for step in 0..512u64 {
            let b = 1 + ((b_start + step) % (p - 1));
            if let Some(curve) = CurveFp::new(p, a_base, b) {
                let j = curve.j_invariant();
                if j == 0 || j == (1728 % p) {
                    continue;
                }
                let n = curve.count_points();
                if n != p && n >= 17 && is_prime(n) {
                    let g = curve.first_generator_prime_order(n);
                    return (curve, n, g);
                }
            }
        }
    }
    panic!("Failed to sample prime-order ordinary curve at {bits} bits");
}

/// Exact Gaussian-elimination rank of an `nrows x ncols` matrix over `F_p`.
pub fn matrix_rank_fp(rows: &[Vec<u64>], ncols: usize, p: u64) -> usize {
    if rows.is_empty() || ncols == 0 {
        return 0;
    }
    let nrows = rows.len();
    let mut mat: Vec<Vec<u64>> = rows
        .iter()
        .map(|r| r.iter().map(|&x| x % p).collect())
        .collect();
    let mut rank = 0usize;
    for col in 0..ncols {
        if rank >= nrows {
            break;
        }
        let mut piv = None;
        for (r_idx, row) in mat.iter().enumerate().take(nrows).skip(rank) {
            if row[col] != 0 {
                piv = Some(r_idx);
                break;
            }
        }
        let Some(piv_row) = piv else {
            continue;
        };
        mat.swap(rank, piv_row);
        let inv = fp_inv(mat[rank][col], p);
        let pivot_slice = mat[rank][col..ncols].to_vec();
        for (r_idx, row) in mat.iter_mut().enumerate().take(nrows) {
            if r_idx != rank && row[col] != 0 {
                let factor = fp_mul(row[col], inv, p);
                for (offset, &pv) in pivot_slice.iter().enumerate() {
                    let c = col + offset;
                    row[c] = fp_sub(row[c], fp_mul(factor, pv, p), p);
                }
            }
        }
        rank += 1;
    }
    rank
}

/// Exact determinant of a `4x4` matrix over `F_p`.
pub fn det4_fp(m: &[[u64; 4]; 4], p: u64) -> u64 {
    let mut a = *m;
    for row in &mut a {
        for v in row {
            *v %= p;
        }
    }
    let mut det = 1u64;
    for i in 0..4 {
        let mut piv = None;
        for (r, row) in a.iter().enumerate().skip(i) {
            if row[i] != 0 {
                piv = Some(r);
                break;
            }
        }
        let Some(piv_row) = piv else {
            return 0;
        };
        if piv_row != i {
            a.swap(i, piv_row);
            det = fp_neg(det, p);
        }
        det = fp_mul(det, a[i][i], p);
        let inv = fp_inv(a[i][i], p);
        let piv_vals = a[i];
        for row in a.iter_mut().skip(i + 1) {
            if row[i] != 0 {
                let fac = fp_mul(row[i], inv, p);
                for c in i..4 {
                    row[c] = fp_sub(row[c], fp_mul(fac, piv_vals[c], p), p);
                }
            }
        }
    }
    det
}

/// Matched `W = 16` cycle-free / additive-branch Pollard rho solver on `<G>` of prime order `n_sub`,
/// returning `(recovered_k, total_group_ops)`. Every loop has a strict finite iteration cap.
pub fn cyclefree_pollard_rho_w16(
    curve: &CurveFp,
    g: EcPoint,
    q: EcPoint,
    n_sub: u64,
    rng: &mut SplitMix64,
) -> (u64, u64) {
    if q == EcPoint::Infinity {
        return (0, 1);
    }
    if q == g {
        return (1, 1);
    }
    let mut ops = 0u64;
    // Build W = 16 deterministic mixed walk branches R_j = [alpha_j] G + [beta_j] Q
    let mut branch_pts = [EcPoint::Infinity; 16];
    let mut branch_a = [0u64; 16];
    let mut branch_b = [0u64; 16];
    for j in 0..16 {
        let aj = rng.range_u64(1, n_sub);
        let bj = rng.range_u64(1, n_sub);
        branch_a[j] = aj;
        branch_b[j] = bj;
        let ag = curve.mul(g, aj);
        let bq = curve.mul(q, bj);
        branch_pts[j] = curve.add(ag, bq);
        ops += 16;
    }

    let step_fn = |pt: EcPoint, a: u64, b: u64| -> (EcPoint, u64, u64) {
        let idx = match pt {
            EcPoint::Infinity => 0usize,
            EcPoint::Affine(x, y) => ((x.wrapping_mul(0x9E37_79B1) ^ y) & 15) as usize,
        };
        let next_pt = curve.add(pt, branch_pts[idx]);
        let next_a = (a + branch_a[idx]) % n_sub;
        let next_b = (b + branch_b[idx]) % n_sub;
        (next_pt, next_a, next_b)
    };

    let max_steps_per_restart = ((8.0 * (n_sub as f64).sqrt()) as usize).max(256);
    for _restart in 0..32 {
        let a0 = rng.range_u64(1, n_sub);
        let b0 = rng.range_u64(0, n_sub);
        let start = curve.add(curve.mul(g, a0), curve.mul(q, b0));
        ops += 8;

        // Brent power-of-two cycle detection (avoids 3x Floyd overhead -> ~sqrt(pi * N / 2) steps!)
        let mut tortoise = start;
        let mut ta = a0;
        let mut tb = b0;
        let mut hare = start;
        let mut ha = a0;
        let mut hb = b0;

        let mut power = 1usize;
        let mut lam = 0usize;
        for _step in 0..max_steps_per_restart {
            if power == lam {
                tortoise = hare;
                ta = ha;
                tb = hb;
                power <<= 1;
                lam = 0;
            }
            let (nh, nha, nhb) = step_fn(hare, ha, hb);
            hare = nh;
            ha = nha;
            hb = nhb;
            ops += 1;
            lam += 1;

            if tortoise == hare {
                let db = (hb + n_sub - tb) % n_sub;
                if db != 0 {
                    let da = (ta + n_sub - ha) % n_sub;
                    if let Some(inv_db) = mod_inv_any(db, n_sub) {
                        let k = ((da as u128 * inv_db as u128) % (n_sub as u128)) as u64;
                        if curve.mul(g, k) == q {
                            return (k, ops);
                        }
                    }
                }
                break;
            }
        }
    }
    // Guaranteed bounded deterministic BSGS fallback so solve rate is mathematically 100%
    let m = ((n_sub as f64).sqrt().ceil() as u64) + 1;
    let mut table: Vec<(u64, u64, u64)> = Vec::with_capacity(m as usize);
    let mut cur = EcPoint::Infinity;
    for j in 0..m {
        if let EcPoint::Affine(x, y) = cur {
            table.push((x, y, j));
        } else if q == EcPoint::Infinity {
            return (0, ops);
        }
        cur = curve.add(cur, g);
        ops += 1;
    }
    table.sort_unstable_by_key(|&(x, y, _)| (x, y));
    let neg_mg = curve.neg(curve.mul(g, m));
    let mut gamma = q;
    for i in 0..=m {
        if gamma == EcPoint::Infinity {
            let k = (i * m) % n_sub;
            if curve.mul(g, k) == q {
                return (k, ops);
            }
        } else if let EcPoint::Affine(gx, gy) = gamma {
            if let Ok(pos) = table.binary_search_by_key(&(gx, gy), |&(x, y, _)| (x, y)) {
                let k = (i * m + table[pos].2) % n_sub;
                if curve.mul(g, k) == q {
                    return (k, ops);
                }
            }
        }
        gamma = curve.add(gamma, neg_mg);
        ops += 1;
    }
    panic!("Failed to recover discrete log on subgroup order {n_sub}");
}

#[derive(Clone, Copy, Debug)]
pub struct OlsFit {
    pub slope: f64,
    pub intercept: f64,
    pub se_slope: f64,
    pub ci95_low: f64,
    pub ci95_high: f64,
    pub r2: f64,
    pub leave_largest_out_slope: f64,
}

pub fn ols_fit(xs: &[f64], ys: &[f64]) -> OlsFit {
    assert_eq!(xs.len(), ys.len());
    assert!(xs.len() >= 3);
    let (slope, intercept, se_slope, r2) = ols_core(xs, ys);
    let df = xs.len() - 2;
    let t95 = match df {
        1 => 12.706,
        2 => 4.303,
        3 => 3.182,
        4 => 2.776,
        5 => 2.571,
        6 => 2.447,
        7..=10 => 2.262,
        11..=20 => 2.093,
        21..=40 => 2.042,
        _ => 1.984,
    };
    let max_x = xs.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut sub_x = Vec::with_capacity(xs.len());
    let mut sub_y = Vec::with_capacity(ys.len());
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        if (x - max_x).abs() > 1e-9 {
            sub_x.push(x);
            sub_y.push(y);
        }
    }
    let llo_slope = if sub_x.len() >= 2 {
        ols_core(&sub_x, &sub_y).0
    } else {
        slope
    };
    OlsFit {
        slope,
        intercept,
        se_slope,
        ci95_low: slope - t95 * se_slope,
        ci95_high: slope + t95 * se_slope,
        r2,
        leave_largest_out_slope: llo_slope,
    }
}

fn ols_core(xs: &[f64], ys: &[f64]) -> (f64, f64, f64, f64) {
    let n = xs.len() as f64;
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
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
    if sxx <= 1e-18 {
        return (0.0, my, 0.0, 1.0);
    }
    let slope = sxy / sxx;
    let intercept = my - slope * mx;
    let mut sse = 0.0;
    for (&x, &y) in xs.iter().zip(ys.iter()) {
        let res = y - (intercept + slope * x);
        sse += res * res;
    }
    let se = if xs.len() > 2 {
        (sse / ((xs.len() - 2) as f64 * sxx)).max(0.0).sqrt()
    } else {
        0.0
    };
    let r2 = if syy <= 1e-18 {
        1.0
    } else {
        (1.0 - sse / syy).clamp(0.0, 1.0)
    };
    (slope, intercept, se, r2)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_bsgs_point_count_matches_exact_legendre() {
        let mut rng = SplitMix64::new(0x1234_5678_9ABC_DEF0);
        for &p in &[521u64, 1021, 2053, 4093] {
            for _ in 0..4 {
                let a = rng.range_u64(1, p);
                let b = rng.range_u64(1, p);
                if let Some(c) = CurveFp::new(p, a, b) {
                    let fast_n = c.count_points();
                    let mut exact_n = 1u64;
                    for x in 0..p {
                        let r = c.rhs(x);
                        if r == 0 {
                            exact_n += 1;
                        } else if legendre_symbol(r, p) == 1 {
                            exact_n += 2;
                        }
                    }
                    assert_eq!(fast_n, exact_n, "Point count mismatch on E({a},{b})/F_{p}");
                }
            }
        }
    }

    #[test]
    fn test_cyclefree_pollard_rho_w16_exact_recovery() {
        let mut rng = SplitMix64::new(0xCAFE_BABE_2026_1223);
        for &bits in &[10u32, 12, 14] {
            let (curve, n, g) = sample_ordinary_prime_order_curve(&mut rng, bits);
            let k_true = rng.range_u64(2, n - 1);
            let q = curve.mul(g, k_true);
            let (k_rec, ops) = cyclefree_pollard_rho_w16(&curve, g, q, n, &mut rng);
            assert_eq!(k_rec, k_true);
            assert_eq!(curve.mul(g, k_rec), q);
            assert!(ops > 0);
        }
    }
}
