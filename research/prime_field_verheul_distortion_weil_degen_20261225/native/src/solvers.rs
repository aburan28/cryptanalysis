//! Live solvers & verifiers:
//! 1. T_2(F_p) Z[i] index calculus via Cayley parameterization + 2D Lagrange-Gauss reduction.
//! 2. O(1)-RAM W=16 negation-quotient Pollard rho (cycle-free Brent).
//! 3. Exact zero-dep 256-bit secp256k1 arithmetic verifier.

use crate::ec::{CurveFp, PointFp};
use crate::field::{
    gcd_u64, is_prime_u64, mod_add, mod_inv, mod_mul, mod_neg, mod_sub, Fp2, Fp2Ctx, SplitMix64,
};

#[derive(Clone, Debug)]
pub struct T2IcResult {
    pub recovered_k: u64,
    pub trials: u64,
    pub fb_size: usize,
    pub la_ops: u64,
}

fn split_gaussian_prime(q: u64) -> (i64, i64) {
    let lim = (q as f64).sqrt() as u64 + 1;
    for u in 1..=lim {
        let rem = q - u * u;
        let v = (rem as f64).sqrt() as u64;
        if v * v == rem && u > v && v > 0 {
            return (u as i64, v as i64);
        }
    }
    panic!("prime {q} = 1 mod 4 failed sum-of-two-squares");
}

fn gauss_reduce_2d(t: u64, p: u64) -> (i64, i64) {
    let mut u0: i128 = 1;
    let mut u1: i128 = t as i128;
    let mut v0: i128 = 0;
    let mut v1: i128 = p as i128;
    loop {
        let mut nu = u0 * u0 + u1 * u1;
        let nv = v0 * v0 + v1 * v1;
        if nv < nu {
            std::mem::swap(&mut u0, &mut v0);
            std::mem::swap(&mut u1, &mut v1);
            nu = nv;
        }
        let dot = u0 * v0 + u1 * v1;
        // Rounded integer quotient dot / nu
        let q = if dot >= 0 {
            (2 * dot + nu) / (2 * nu)
        } else {
            (2 * dot - nu) / (2 * nu)
        };
        if q == 0 {
            break;
        }
        v0 -= q * u0;
        v1 -= q * u1;
    }
    (u0 as i64, u1 as i64)
}

/// Solve g^k = h in T_2(F_p)[N] subset F_{p^2}^* (p = 4N - 1 = 3 mod 4, i^2 = -1)
/// using Cayley + 2D Gauss reduction + Z[i] factor base + exact Gaussian elimination mod N.
pub fn solve_t2_zi_ic(p: u64, n: u64, g: Fp2, h: Fp2, rng: &mut SplitMix64) -> T2IcResult {
    let ctx = Fp2Ctx::new(p);
    debug_assert_eq!(ctx.nr, p - 1);
    let lnp = (p as f64).ln();
    let b_bound = ((0.75 * (lnp * lnp.ln()).sqrt()).exp() as u64).max(37);
    let mut fb_primes: Vec<(u64, i64, i64)> = Vec::new();
    for q in (5..=b_bound).step_by(4) {
        if is_prime_u64(q) {
            let (u, v) = split_gaussian_prime(q);
            fb_primes.push((q, u, v));
        }
    }
    let fb_len = fb_primes.len();
    let need_rows = fb_len + 4;
    // Rows of [e_0, ..., e_{fb-1}, -beta, alpha] mod n representing sum e_j x_j - beta*k = alpha (mod n)
    let mut rows: Vec<Vec<u64>> = Vec::with_capacity(need_rows);
    let mut trials = 0u64;

    // Precompute small random walk steps in T_2(F_p)[N] so each trial costs 1 Fp2 mul.
    let mut cur_alpha = rng.gen_range(n);
    let mut cur_beta = rng.gen_range(n);
    let mut cur_w = ctx.mul(ctx.pow(g, cur_alpha as u128), ctx.pow(h, cur_beta as u128));
    let mut step_table = Vec::with_capacity(16);
    for _ in 0..16 {
        let da = 1 + rng.gen_range(n - 1);
        let db = 1 + rng.gen_range(n - 1);
        let dw = ctx.mul(ctx.pow(g, da as u128), ctx.pow(h, db as u128));
        step_table.push((da, db, dw));
    }

    let mut attempt_extra = 0usize;
    loop {
        while rows.len() < need_rows + attempt_extra {
            trials += 1;
            let idx = (rng.next_u64() & 15) as usize;
            let (da, db, dw) = step_table[idx];
            cur_alpha = mod_add(cur_alpha, da, n);
            cur_beta = mod_add(cur_beta, db, n);
            cur_w = ctx.mul(cur_w, dw);

            // Cayley parameter t = y / (1 + x) mod p so w = (1 + t*i)/(1 - t*i)
            let denom = mod_add(1, cur_w.c0, p);
            if denom == 0 {
                continue;
            }
            let Some(denom_inv) = mod_inv(denom, p) else {
                continue;
            };
            let t = mod_mul(cur_w.c1, denom_inv, p);
            if t == 0 {
                continue;
            }
            let (mut a, mut b) = gauss_reduce_2d(t, p);
            let ga = gcd_u64(a.unsigned_abs(), b.unsigned_abs()) as i64;
            if ga > 1 {
                a /= ga;
                b /= ga;
            }
            let mut m = (a as i128 * a as i128 + b as i128 * b as i128) as u128;
            if m == 0 {
                continue;
            }
            while m.is_multiple_of(2) {
                m /= 2;
            }
            let mut row = vec![0u64; fb_len + 2];
            let mut m_rem = m;
            for (j, &(q, u, v)) in fb_primes.iter().enumerate() {
                let q128 = q as u128;
                if m_rem.is_multiple_of(q128) {
                    let mut e = 0u64;
                    while m_rem.is_multiple_of(q128) {
                        m_rem /= q128;
                        e += 1;
                    }
                    // Determine whether pi_q = u + v*i or conj(pi_q) = u - v*i divides a + b*i.
                    // (a + b*i) * (u - v*i) = (a*u + b*v) + (b*u - a*v)*i divisible by q iff pi_q | (a + b*i).
                    let re_pos = (a as i128) * (u as i128) + (b as i128) * (v as i128);
                    let im_pos = (b as i128) * (u as i128) - (a as i128) * (v as i128);
                    let qi = q as i128;
                    if re_pos % qi == 0 && im_pos % qi == 0 {
                        row[j] = e % n;
                    } else {
                        row[j] = mod_neg(e % n, n);
                    }
                }
            }
            if m_rem == 1 {
                // Equation: sum_j e_j * x_j - cur_beta * k = cur_alpha (mod n)
                row[fb_len] = mod_neg(cur_beta, n);
                row[fb_len + 1] = cur_alpha;
                rows.push(row);
            }
        }

        // Exact Gaussian elimination mod prime n over cols 0..=fb_len
        if let Some((k_rec, la_ops)) = solve_linear_for_last_var(&rows, fb_len + 1, n) {
            if ctx.pow(g, k_rec as u128) == h {
                return T2IcResult {
                    recovered_k: k_rec,
                    trials,
                    fb_size: fb_len,
                    la_ops,
                };
            }
        }
        attempt_extra += 3;
    }
}

fn solve_linear_for_last_var(rows: &[Vec<u64>], num_vars: usize, n: u64) -> Option<(u64, u64)> {
    let mut mat = rows.to_vec();
    let m = mat.len();
    let mut pivot_row = 0usize;
    let mut pivot_cols = vec![None; num_vars];
    let mut la_ops = 0u64;

    for col in 0..num_vars {
        let mut found = None;
        for (r, row) in mat.iter().enumerate().skip(pivot_row) {
            if row[col] != 0 {
                found = Some(r);
                break;
            }
        }
        let Some(r) = found else {
            continue;
        };
        mat.swap(pivot_row, r);
        let inv = mod_inv(mat[pivot_row][col], n)?;
        for val in mat[pivot_row].iter_mut().skip(col) {
            *val = mod_mul(*val, inv, n);
            la_ops += 1;
        }
        let piv_slice = mat[pivot_row].clone();
        for (i, row) in mat.iter_mut().enumerate() {
            if i == pivot_row || row[col] == 0 {
                continue;
            }
            let factor = row[col];
            for c in col..=num_vars {
                row[c] = mod_sub(row[c], mod_mul(factor, piv_slice[c], n), n);
                la_ops += 1;
            }
        }
        pivot_cols[col] = Some(pivot_row);
        pivot_row += 1;
        if pivot_row == m {
            break;
        }
    }

    // Read off last variable (col = num_vars - 1) if uniquely determined (no free vars in its row)
    let r = pivot_cols[num_vars - 1]?;
    if mat[r].iter().take(num_vars - 1).any(|&v| v != 0) {
        return None;
    }
    Some((mat[r][num_vars], la_ops))
}

// ============================================================================
// Matched O(1)-RAM W = 16 Negation-Quotient Pollard Rho (Brent cycle-free)
// ============================================================================

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub steps: u64,
    pub restarts: u32,
}

#[derive(Clone, Copy)]
struct RhoState {
    pt: PointFp,
    a: u64,
    b: u64,
}

fn canonical_neg_flag(c: &CurveFp, st: RhoState, n: u64) -> (RhoState, bool) {
    match st.pt {
        PointFp::Inf => (st, false),
        PointFp::Affine(x, y) => {
            let ny = mod_neg(y, c.p);
            if ny < y {
                (
                    RhoState {
                        pt: PointFp::Affine(x, ny),
                        a: mod_neg(st.a, n),
                        b: mod_neg(st.b, n),
                    },
                    true,
                )
            } else {
                (st, false)
            }
        }
    }
}

pub fn pollard_rho_w16_neg(
    c: &CurveFp,
    n: u64,
    g: PointFp,
    q: PointFp,
    seed: u64,
) -> RhoResult {
    let mut rng = SplitMix64::new(seed);
    let mut total_steps = 0u64;
    let mut restarts = 0u32;

    loop {
        let mut table: [(PointFp, u64, u64); 16] = [(PointFp::Inf, 0, 0); 16];
        for slot in &mut table {
            let ca = 1 + rng.gen_range(n - 1);
            let cb = 1 + rng.gen_range(n - 1);
            let pt = c.add(c.mul(g, ca), c.mul(q, cb));
            *slot = (pt, ca, cb);
        }

        let hash_idx = |pt: PointFp| -> usize {
            match pt {
                PointFp::Inf => 0usize,
                PointFp::Affine(x, _) => {
                    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) & 15) as usize
                }
            }
        };

        // Pure history-free O(1)-RAM negation-quotient transition with exact 2-cycle escape:
        // If canonicalization flips sign and lands back in the same partition index (which would
        // form a fruitless 2-cycle P <-> -(P + T_i)), advance deterministically to (idx + 1) & 15.
        let step = |st: RhoState| -> RhoState {
            let mut idx = hash_idx(st.pt);
            for _ in 0..16 {
                let (tp, ca, cb) = table[idx];
                let next = RhoState {
                    pt: c.add(st.pt, tp),
                    a: mod_add(st.a, ca, n),
                    b: mod_add(st.b, cb, n),
                };
                let (canon, flipped) = canonical_neg_flag(c, next, n);
                if canon.pt != st.pt && !(flipped && hash_idx(canon.pt) == idx) {
                    return canon;
                }
                idx = (idx + 1) & 15;
            }
            // Fallback doubling if all 16 partitions collide (vanishingly rare)
            canonical_neg_flag(
                c,
                RhoState {
                    pt: c.add(st.pt, st.pt),
                    a: mod_add(st.a, st.a, n),
                    b: mod_add(st.b, st.b, n),
                },
                n,
            )
            .0
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let mut tortoise = canonical_neg_flag(
            c,
            RhoState {
                pt: c.add(c.mul(g, a0), c.mul(q, b0)),
                a: a0,
                b: b0,
            },
            n,
        )
        .0;
        let mut hare = step(tortoise);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_walk = (20.0 * (n as f64).sqrt()).max(2000.0) as u64;
        let mut walk_steps = 0u64;
        let mut collided = false;

        while walk_steps < max_walk {
            if tortoise.pt == hare.pt {
                collided = true;
                break;
            }
            if power == lam {
                tortoise = hare;
                power <<= 1;
                lam = 0;
            }
            hare = step(hare);
            lam += 1;
            walk_steps += 1;
            total_steps += 1;
        }

        if collided {
            let db = mod_sub(tortoise.b, hare.b, n);
            let da = mod_sub(hare.a, tortoise.a, n);
            if let Some(db_inv) = mod_inv(db, n) {
                let k = mod_mul(da, db_inv, n);
                if c.mul(g, k) == q {
                    return RhoResult {
                        recovered_k: k,
                        steps: total_steps,
                        restarts,
                    };
                }
            }
        }
        restarts += 1;
    }
}

// ============================================================================
// Exact Zero-Dependency 256-bit secp256k1 Verification
// ============================================================================

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct U256(pub [u64; 4]); // little-endian limbs

impl U256 {
    pub const ZERO: Self = Self([0, 0, 0, 0]);
    pub const ONE: Self = Self([1, 0, 0, 0]);

    pub fn from_hex(s: &str) -> Self {
        let s = s.trim_start_matches("0x");
        assert_eq!(s.len(), 64);
        let l3 = u64::from_str_radix(&s[0..16], 16).unwrap();
        let l2 = u64::from_str_radix(&s[16..32], 16).unwrap();
        let l1 = u64::from_str_radix(&s[32..48], 16).unwrap();
        let l0 = u64::from_str_radix(&s[48..64], 16).unwrap();
        Self([l0, l1, l2, l3])
    }

    pub fn cmp_u256(&self, other: &Self) -> std::cmp::Ordering {
        for i in (0..4).rev() {
            match self.0[i].cmp(&other.0[i]) {
                std::cmp::Ordering::Equal => continue,
                ord => return ord,
            }
        }
        std::cmp::Ordering::Equal
    }

    pub fn is_zero(&self) -> bool {
        self.0 == [0, 0, 0, 0]
    }

    pub fn bit(&self, idx: usize) -> bool {
        ((self.0[idx / 64] >> (idx % 64)) & 1) == 1
    }

    pub fn add_with_carry(a: Self, b: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut carry = 0u128;
        for (i, slot) in out.iter_mut().enumerate() {
            let s = (a.0[i] as u128) + (b.0[i] as u128) + carry;
            *slot = s as u64;
            carry = s >> 64;
        }
        (Self(out), carry != 0)
    }

    pub fn sub_with_borrow(a: Self, b: Self) -> (Self, bool) {
        let mut out = [0u64; 4];
        let mut borrow = 0i128;
        for (i, slot) in out.iter_mut().enumerate() {
            let d = (a.0[i] as i128) - (b.0[i] as i128) - borrow;
            if d < 0 {
                *slot = (d + (1i128 << 64)) as u64;
                borrow = 1;
            } else {
                *slot = d as u64;
                borrow = 0;
            }
        }
        (Self(out), borrow != 0)
    }

    pub fn add_mod(a: Self, b: Self, m: Self) -> Self {
        let (s, c) = Self::add_with_carry(a, b);
        if c || s.cmp_u256(&m) != std::cmp::Ordering::Less {
            Self::sub_with_borrow(s, m).0
        } else {
            s
        }
    }

    pub fn sub_mod(a: Self, b: Self, m: Self) -> Self {
        let (d, borrow) = Self::sub_with_borrow(a, b);
        if borrow {
            Self::add_with_carry(d, m).0
        } else {
            d
        }
    }

    pub fn mul_mod(a: Self, b: Self, m: Self) -> Self {
        let mut acc = Self::ZERO;
        let mut cur = a;
        for i in 0..256 {
            if b.bit(i) {
                acc = Self::add_mod(acc, cur, m);
            }
            cur = Self::add_mod(cur, cur, m);
        }
        acc
    }

    pub fn pow_mod(mut base: Self, exp: Self, m: Self) -> Self {
        let mut acc = Self::ONE;
        for i in 0..256 {
            if exp.bit(i) {
                acc = Self::mul_mod(acc, base, m);
            }
            base = Self::mul_mod(base, base, m);
        }
        acc
    }

    pub fn inv_mod_prime(a: Self, p: Self) -> Self {
        let (pm2, _) = Self::sub_with_borrow(p, Self([2, 0, 0, 0]));
        Self::pow_mod(a, pm2, p)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point256 {
    Inf,
    Affine(U256, U256),
}

fn secp_add(p1: Point256, p2: Point256, p: U256) -> Point256 {
    match (p1, p2) {
        (Point256::Inf, q) => q,
        (pt, Point256::Inf) => pt,
        (Point256::Affine(x1, y1), Point256::Affine(x2, y2)) => {
            if x1 == x2 {
                if U256::add_mod(y1, y2, p).is_zero() {
                    return Point256::Inf;
                }
                let x1sq = U256::mul_mod(x1, x1, p);
                let num = U256::add_mod(U256::add_mod(x1sq, x1sq, p), x1sq, p);
                let den = U256::add_mod(y1, y1, p);
                let lam = U256::mul_mod(num, U256::inv_mod_prime(den, p), p);
                let x3 = U256::sub_mod(U256::mul_mod(lam, lam, p), U256::add_mod(x1, x1, p), p);
                let y3 = U256::sub_mod(U256::mul_mod(lam, U256::sub_mod(x1, x3, p), p), y1, p);
                Point256::Affine(x3, y3)
            } else {
                let num = U256::sub_mod(y2, y1, p);
                let den = U256::sub_mod(x2, x1, p);
                let lam = U256::mul_mod(num, U256::inv_mod_prime(den, p), p);
                let x3 = U256::sub_mod(U256::sub_mod(U256::mul_mod(lam, lam, p), x1, p), x2, p);
                let y3 = U256::sub_mod(U256::mul_mod(lam, U256::sub_mod(x1, x3, p), p), y1, p);
                Point256::Affine(x3, y3)
            }
        }
    }
}

fn secp_mul(mut pt: Point256, k: U256, p: U256) -> Point256 {
    let mut acc = Point256::Inf;
    for i in 0..256 {
        if k.bit(i) {
            acc = secp_add(acc, pt, p);
        }
        pt = secp_add(pt, pt, p);
    }
    acc
}

#[derive(Clone, Debug)]
pub struct Secp256k1Check {
    pub g_on_curve: bool,
    pub ordinary_trace_nonzero: bool,
    pub p_mod_3_eq_1: bool,
    pub k_not_in_1_to_1000: bool,
    pub beta_poly_zero: bool,
    pub lambda_poly_zero: bool,
    pub phi_g_eq_lambda_g: bool,
    pub verheul_self_pairing_forced_one: bool,
}

pub fn verify_secp256k1() -> Secp256k1Check {
    let p = U256::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEFFFFFC2F");
    let n = U256::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141");
    let gx = U256::from_hex("79BE667EF9DCBBAC55A06295CE870B07029BFCDB2DCE28D959F2815B16F81798");
    let gy = U256::from_hex("483ADA7726A3C4655DA4FBFC0E1108A8FD17B448A68554199C47D08FFB10D4B8");
    let beta = U256::from_hex("7AE96A2B657C07106E64479EAC3434E99CF0497512F58995C1396C28719501EE");
    let lam = U256::from_hex("5363AD4CC05C30E0A5261C028812645A122E22EA20816678DF02967C1B23BD72");

    let lhs = U256::mul_mod(gy, gy, p);
    let rhs = U256::add_mod(
        U256::mul_mod(U256::mul_mod(gx, gx, p), gx, p),
        U256([7, 0, 0, 0]),
        p,
    );
    let g_on_curve = lhs == rhs;

    // p + 1 - n != 0
    let (p_plus_1, _) = U256::add_with_carry(p, U256::ONE);
    let (t, _) = U256::sub_with_borrow(p_plus_1, n);
    let ordinary_trace_nonzero = !t.is_zero();

    // p mod 3: sum of limbs mod 3 (since 2^64 = 1 mod 3)
    let p_mod_3 = p.0.iter().fold(0u64, |acc, &x| (acc + (x % 3)) % 3);
    let p_mod_3_eq_1 = p_mod_3 == 1;

    // Check p^k mod n != 1 for all 1 <= k <= 1000
    let p_mod_n = U256::sub_mod(p, n, n);
    let mut cur = p_mod_n;
    let mut k_not_in_1_to_1000 = true;
    for _ in 1..=1000 {
        if cur == U256::ONE {
            k_not_in_1_to_1000 = false;
            break;
        }
        cur = U256::mul_mod(cur, p_mod_n, n);
    }

    let beta_poly = U256::add_mod(
        U256::add_mod(U256::mul_mod(beta, beta, p), beta, p),
        U256::ONE,
        p,
    );
    let lam_poly = U256::add_mod(
        U256::add_mod(U256::mul_mod(lam, lam, n), lam, n),
        U256::ONE,
        n,
    );
    let beta_poly_zero = beta_poly.is_zero();
    let lambda_poly_zero = lam_poly.is_zero();

    let g = Point256::Affine(gx, gy);
    let phi_g = Point256::Affine(U256::mul_mod(beta, gx, p), gy);
    let lam_g = secp_mul(g, lam, p);
    let phi_g_eq_lambda_g = phi_g == lam_g;

    Secp256k1Check {
        g_on_curve,
        ordinary_trace_nonzero,
        p_mod_3_eq_1,
        k_not_in_1_to_1000,
        beta_poly_zero,
        lambda_poly_zero,
        phi_g_eq_lambda_g,
        verheul_self_pairing_forced_one: ordinary_trace_nonzero && phi_g_eq_lambda_g,
    }
}
