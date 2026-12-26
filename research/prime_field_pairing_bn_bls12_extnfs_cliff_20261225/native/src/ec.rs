//! Exact prime-field short Weierstrass elliptic curves `y^2 = x^3 + a*x + b mod p`,
//! Hasse BSGS point counting, prime-order curve generation, and `W = 16` Montgomery
//! batch-inversion Pollard rho solver.

use std::collections::HashMap;
use std::time::Instant;

use crate::arith::{
    add_mod, inv_mod, is_prime_u64, isqrt_u64, legendre_symbol, mul_mod, neg_mod, sqrt_mod, sub_mod,
};
use crate::prng::SplitMix64;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum PtFp {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct CurveFp {
    pub p: u64,
    pub a: u64,
    pub b: u64,
}

impl CurveFp {
    pub fn new(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        // Discriminant 4 a^3 + 27 b^2 != 0 mod p
        let a3 = mul_mod(mul_mod(a, a, p), a, p);
        let b2 = mul_mod(b, b, p);
        let disc = add_mod(mul_mod(4 % p, a3, p), mul_mod(27 % p, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self { p, a, b })
    }

    pub fn neg(&self, pt: PtFp) -> PtFp {
        match pt {
            PtFp::Inf => PtFp::Inf,
            PtFp::Aff(x, y) => PtFp::Aff(x, neg_mod(y, self.p)),
        }
    }

    pub fn dbl(&self, pt: PtFp) -> PtFp {
        let (x, y) = match pt {
            PtFp::Inf => return PtFp::Inf,
            PtFp::Aff(x, y) => (x, y),
        };
        if y == 0 {
            return PtFp::Inf;
        }
        let x2 = mul_mod(x, x, self.p);
        let num = add_mod(mul_mod(3 % self.p, x2, self.p), self.a, self.p);
        let den = add_mod(y, y, self.p);
        let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
        let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x, self.p), x, self.p);
        let y3 = sub_mod(mul_mod(lam, sub_mod(x, x3, self.p), self.p), y, self.p);
        PtFp::Aff(x3, y3)
    }

    pub fn add(&self, p1: PtFp, p2: PtFp) -> PtFp {
        match (p1, p2) {
            (PtFp::Inf, q) => q,
            (p, PtFp::Inf) => p,
            (PtFp::Aff(x1, y1), PtFp::Aff(x2, y2)) => {
                if x1 == x2 {
                    if y1 == y2 {
                        return self.dbl(p1);
                    } else {
                        return PtFp::Inf;
                    }
                }
                let num = sub_mod(y2, y1, self.p);
                let den = sub_mod(x2, x1, self.p);
                let lam = mul_mod(num, inv_mod(den, self.p).unwrap(), self.p);
                let x3 = sub_mod(sub_mod(mul_mod(lam, lam, self.p), x1, self.p), x2, self.p);
                let y3 = sub_mod(mul_mod(lam, sub_mod(x1, x3, self.p), self.p), y1, self.p);
                PtFp::Aff(x3, y3)
            }
        }
    }

    pub fn mul(&self, mut base: PtFp, mut k: u64) -> PtFp {
        let mut acc = PtFp::Inf;
        while k > 0 {
            if k & 1 == 1 {
                acc = self.add(acc, base);
            }
            base = self.dbl(base);
            k >>= 1;
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> PtFp {
        loop {
            let x = rng.gen_range(0, self.p);
            let x2 = mul_mod(x, x, self.p);
            let rhs = add_mod(
                add_mod(mul_mod(x2, x, self.p), mul_mod(self.a, x, self.p), self.p),
                self.b,
                self.p,
            );
            if let Some(y) = sqrt_mod(rhs, self.p) {
                let y = if rng.next_u64() & 1 == 0 {
                    y
                } else {
                    neg_mod(y, self.p)
                };
                return PtFp::Aff(x, y);
            }
        }
    }

    /// Exact point count `#E(F_p)` via Hasse BSGS (works cleanly for `p <= 2^32`).
    pub fn order_bsgs(&self, rng: &mut SplitMix64) -> u64 {
        let p = self.p;
        if p <= 200 {
            let mut cnt = 1u64;
            for x in 0..p {
                let x2 = mul_mod(x, x, p);
                let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(self.a, x, p), p), self.b, p);
                if rhs == 0 {
                    cnt += 1;
                } else if legendre_symbol(rhs, p) == 1 {
                    cnt += 2;
                }
            }
            return cnt;
        }
        let h_bound = 2 * isqrt_u64(p) + 2;
        let lo = (p + 1).saturating_sub(h_bound);
        let hi = p + 1 + h_bound;

        // Track candidate orders in [lo, hi] using both E and its quadratic twist E^d.
        let mut cands: Vec<u64> = Vec::new();
        let d_qnr = crate::arith::canonical_qnr(p);
        let twist = CurveFp {
            p,
            a: mul_mod(self.a, mul_mod(d_qnr, d_qnr, p), p),
            b: mul_mod(self.b, mul_mod(mul_mod(d_qnr, d_qnr, p), d_qnr, p), p),
        };

        for trial in 0..24 {
            let use_twist = trial % 2 == 1;
            let cur = if use_twist { &twist } else { self };
            let pt = cur.random_point(rng);
            if pt == PtFp::Inf {
                continue;
            }
            let m = isqrt_u64(2 * h_bound) + 2;
            let mut baby: HashMap<PtFp, u64> = HashMap::with_capacity(m as usize + 1);
            let mut step = PtFp::Inf;
            for j in 0..=m {
                baby.entry(step).or_insert(j);
                step = cur.add(step, pt);
            }
            let giant_step = cur.mul(pt, 2 * m);
            let base = cur.mul(pt, p + 1);
            let mut cur_hits = Vec::new();
            let max_i = (h_bound / (2 * m)) + 2;
            // Search s = p + 1 + 2*m*i +/- j in [lo, hi]
            let mut g_pos = base;
            let mut g_neg = base;
            for i in 0..=max_i {
                let offset = 2 * m * i;
                for (sign_i, g_pt) in [(1i64, g_pos), (-1i64, g_neg)] {
                    if i == 0 && sign_i == -1 {
                        continue;
                    }
                    if let Some(&j) = baby.get(&g_pt) {
                        let ord_cur = (p as i64 + 1) + sign_i * (offset as i64) - (j as i64);
                        if ord_cur >= lo as i64 && ord_cur <= hi as i64 {
                            let n_e = if use_twist {
                                2 * (p + 1) - (ord_cur as u64)
                            } else {
                                ord_cur as u64
                            };
                            if n_e >= lo && n_e <= hi {
                                cur_hits.push(n_e);
                            }
                        }
                    }
                    let neg_g = cur.neg(g_pt);
                    if let Some(&j) = baby.get(&neg_g) {
                        let ord_cur = (p as i64 + 1) + sign_i * (offset as i64) + (j as i64);
                        if ord_cur >= lo as i64 && ord_cur <= hi as i64 {
                            let n_e = if use_twist {
                                2 * (p + 1) - (ord_cur as u64)
                            } else {
                                ord_cur as u64
                            };
                            if n_e >= lo && n_e <= hi {
                                cur_hits.push(n_e);
                            }
                        }
                    }
                }
                g_pos = cur.add(g_pos, giant_step);
                g_neg = cur.add(g_neg, cur.neg(giant_step));
            }
            cur_hits.sort_unstable();
            cur_hits.dedup();
            if cands.is_empty() {
                cands = cur_hits;
            } else {
                cands.retain(|c| cur_hits.binary_search(c).is_ok());
            }
            if cands.len() == 1 {
                return cands[0];
            }
        }
        // Fallback: filter remaining candidates with extra random points on E and twist
        for _ in 0..32 {
            let pt = self.random_point(rng);
            cands.retain(|&n| self.mul(pt, n) == PtFp::Inf);
            if cands.len() == 1 {
                return cands[0];
            }
            let pt_t = twist.random_point(rng);
            cands.retain(|&n| twist.mul(pt_t, 2 * (p + 1) - n) == PtFp::Inf);
            if cands.len() == 1 {
                return cands[0];
            }
        }
        assert_eq!(cands.len(), 1, "failed to uniquely identify #E(F_{p})");
        cands[0]
    }
}

/// Generate a random prime in `(2^(bits-1), 2^bits)`.
pub fn random_prime_bits(bits: u32, rng: &mut SplitMix64) -> u64 {
    let lo = 1u64 << (bits - 1);
    let hi = 1u64 << bits;
    loop {
        let cand = rng.gen_range(lo, hi) | 1;
        if cand > 3 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Generate a cold prime-order elliptic curve `(CurveFp, N, G)` with `p` of `bits` bits.
pub fn gen_cold_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> (CurveFp, u64, PtFp) {
    loop {
        let p = random_prime_bits(bits, rng);
        for _ in 0..64 {
            let a = rng.gen_range(1, p);
            let b = rng.gen_range(1, p);
            let Some(curve) = CurveFp::new(p, a, b) else {
                continue;
            };
            let n = curve.order_bsgs(rng);
            if n != p && is_prime_u64(n) {
                let mut g = curve.random_point(rng);
                while g == PtFp::Inf {
                    g = curve.random_point(rng);
                }
                if curve.mul(g, n) == PtFp::Inf {
                    return (curve, n, g);
                }
            }
        }
    }
}

#[derive(Clone, Debug)]
pub struct RhoResult {
    pub verified: bool,
    pub group_ops: u64,
    pub ops30: u64,
    pub wall_us: f64,
    pub walk_ram_bytes: usize,
    pub restarts: u32,
}

/// Cold `W`-walk Montgomery batch-inversion Pollard rho on prime-order `E(F_p)`.
pub fn pollard_rho_w16(
    curve: &CurveFp,
    n: u64,
    g: PtFp,
    q: PtFp,
    walk_width: usize,
    table_size: usize,
    rng: &mut SplitMix64,
) -> RhoResult {
    let t0 = Instant::now();
    let p = curve.p;
    // Build r-adding table of size `table_size` (power of 2).
    let mask = (table_size - 1) as u64;
    let mut tab_a = vec![0u64; table_size];
    let mut tab_b = vec![0u64; table_size];
    let mut tab_pt = vec![PtFp::Inf; table_size];
    for i in 0..table_size {
        loop {
            let a = rng.gen_range(1, n);
            let b = rng.gen_range(1, n);
            let pt = curve.add(curve.mul(g, a), curve.mul(q, b));
            if pt != PtFp::Inf {
                tab_a[i] = a;
                tab_b[i] = b;
                tab_pt[i] = pt;
                break;
            }
        }
    }

    // Distinguished-point bit mask: ~ 2^(b/2 - 4) points => dp_bits ~ max(1, b/4 - 1)
    let bits = 64 - n.leading_zeros();
    let dp_bits = (bits / 4).clamp(1, 8);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut group_ops = 0u64;
    let mut inversions = 0u64;
    let mut field_muls = 0u64;
    let mut restarts = 0u32;

    let mut xs = vec![0u64; walk_width];
    let mut ys = vec![0u64; walk_width];
    let mut as_ = vec![0u64; walk_width];
    let mut bs_ = vec![0u64; walk_width];

    let init_walks = |xs: &mut [u64],
                      ys: &mut [u64],
                      as_: &mut [u64],
                      bs_: &mut [u64],
                      rng: &mut SplitMix64| {
        for w in 0..walk_width {
            loop {
                let a = rng.gen_range(1, n);
                let b = rng.gen_range(1, n);
                if let PtFp::Aff(x, y) = curve.add(curve.mul(g, a), curve.mul(q, b)) {
                    xs[w] = x;
                    ys[w] = y;
                    as_[w] = a;
                    bs_[w] = b;
                    break;
                }
            }
        }
    };

    init_walks(&mut xs, &mut ys, &mut as_, &mut bs_, rng);
    let mut dp_table: HashMap<u64, (u64, u64, u64)> = HashMap::new();

    let mut nums = vec![0u64; walk_width];
    let mut dens = vec![0u64; walk_width];
    let mut idxs = vec![0usize; walk_width];
    let mut pref = vec![0u64; walk_width];
    let mut invs = vec![0u64; walk_width];

    let k_rec = loop {
        // Prepare batch step
        let mut prod = 1u64;
        for w in 0..walk_width {
            let idx = (xs[w] & mask) as usize;
            idxs[w] = idx;
            let PtFp::Aff(rx, ry) = tab_pt[idx] else {
                unreachable!()
            };
            if xs[w] == rx {
                if ys[w] == ry && ys[w] != 0 {
                    let x2 = mul_mod(xs[w], xs[w], p);
                    nums[w] = add_mod(mul_mod(3 % p, x2, p), curve.a, p);
                    dens[w] = add_mod(ys[w], ys[w], p);
                } else {
                    // Hit infinity, re-randomize this walk
                    let a = rng.gen_range(1, n);
                    let b = rng.gen_range(1, n);
                    if let PtFp::Aff(nx, ny) = curve.add(curve.mul(g, a), curve.mul(q, b)) {
                        xs[w] = nx;
                        ys[w] = ny;
                        as_[w] = a;
                        bs_[w] = b;
                    }
                    let idx2 = (xs[w] & mask) as usize;
                    idxs[w] = idx2;
                    let PtFp::Aff(rx2, ry2) = tab_pt[idx2] else {
                        unreachable!()
                    };
                    nums[w] = sub_mod(ry2, ys[w], p);
                    dens[w] = sub_mod(rx2, xs[w], p);
                    if dens[w] == 0 {
                        dens[w] = 1;
                    }
                }
            } else {
                nums[w] = sub_mod(ry, ys[w], p);
                dens[w] = sub_mod(rx, xs[w], p);
            }
            pref[w] = prod;
            prod = mul_mod(prod, dens[w], p);
        }
        // Single batch inversion
        let mut inv_prod = inv_mod(prod, p).unwrap_or(1);
        inversions += 1;
        field_muls += (3 * walk_width) as u64;
        for w in (0..walk_width).rev() {
            invs[w] = mul_mod(inv_prod, pref[w], p);
            inv_prod = mul_mod(inv_prod, dens[w], p);
        }

        let mut solved: Option<u64> = None;
        for w in 0..walk_width {
            let idx = idxs[w];
            let PtFp::Aff(rx, _ry) = tab_pt[idx] else {
                unreachable!()
            };
            let lam = mul_mod(nums[w], invs[w], p);
            let x3 = sub_mod(sub_mod(mul_mod(lam, lam, p), xs[w], p), rx, p);
            let y3 = sub_mod(mul_mod(lam, sub_mod(xs[w], x3, p), p), ys[w], p);
            xs[w] = x3;
            ys[w] = y3;
            as_[w] = add_mod(as_[w], tab_a[idx], n);
            bs_[w] = add_mod(bs_[w], tab_b[idx], n);
            group_ops += 1;
            field_muls += 3;

            if (x3 & dp_mask) == 0 {
                if let Some(&(prev_y, pa, pb)) = dp_table.get(&x3) {
                    let (a2, b2) = if prev_y == y3 {
                        (pa, pb)
                    } else {
                        (neg_mod(pa, n), neg_mod(pb, n))
                    };
                    let db = sub_mod(b2, bs_[w], n);
                    let da = sub_mod(as_[w], a2, n);
                    if db != 0 {
                        if let Some(db_inv) = inv_mod(db, n) {
                            let cand = mul_mod(da, db_inv, n);
                            if curve.mul(g, cand) == q {
                                solved = Some(cand);
                                break;
                            }
                        }
                    } else {
                        // Trivial collision -> restart this walk
                        restarts += 1;
                        let a = rng.gen_range(1, n);
                        let b = rng.gen_range(1, n);
                        if let PtFp::Aff(nx, ny) = curve.add(curve.mul(g, a), curve.mul(q, b)) {
                            xs[w] = nx;
                            ys[w] = ny;
                            as_[w] = a;
                            bs_[w] = b;
                        }
                    }
                } else {
                    dp_table.insert(x3, (y3, as_[w], bs_[w]));
                }
            }
        }
        if let Some(k) = solved {
            break k;
        }
    };

    let verified = curve.mul(g, k_rec) == q;
    let ops30 = field_muls + 30 * inversions;
    let walk_ram_bytes = walk_width * 4 * std::mem::size_of::<u64>();
    RhoResult {
        verified,
        group_ops,
        ops30,
        wall_us: t0.elapsed().as_secs_f64() * 1e6,
        walk_ram_bytes,
        restarts,
    }
}
