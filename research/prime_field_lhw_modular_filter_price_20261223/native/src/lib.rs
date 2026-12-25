#![forbid(unsafe_code)]

//! Zero-dependency Rust library for LHW-MODULAR-FILTER-PRICE-20261223
//! (`LEAD-RHO-lhw-modular-filter-price`, `EXP-LHW-9adf78`, `H-LHW-371a91`, `H-LHW-90bf21`).
//!
//! Provides:
//! - Verified ordinary prime-order Mersenne-61 Short Weierstrass curve arithmetic with
//!   Montgomery batch inversion and unified `ops30` operation accounting.
//! - Panel 1 exact residue-image census `G_M = |rho_M(W(m, w))|` (DP + independent
//!   exhaustive enumeration cross-check), fold bounds, disjoint-split representation-sum
//!   conservation audit, and `EXP-LHW-9adf78` controls.
//! - Panel 2 E2E prime-order `E(F_p)` LHW-ECDLP solvers:
//!   1. `planted_visible_mod_M_rep` (positive control, visible `x mod M`)
//!   2. `group_mod_M_rep_guess` (class `F_M`, unknown `x mod M`, descending-mass & canonical)
//!   3. `coppersmith_split_mitm` (unfiltered randomized Coppersmith split-set BSGS/MITM)
//!   4. `cyclefree_pollard_rho` (reference `W = 16` cycle-free tame-wild Pollard interval walk)

pub const P: u64 = (1u64 << 61) - 1; // 2305843009213693951
pub const CURVE_A: u64 = P - 3; // 2305843009213693948
pub const CURVE_B: u64 = 111;
pub const ORDER_N: u64 = 2_305_843_010_818_082_053;
pub const EXPECTED_J_INV: u64 = 1_616_729_741_622_916_372;
pub const GEN_PX: u64 = 1;
pub const GEN_PY: u64 = 509_478_702_933_351_334;
pub const INV_WEIGHT_OPS30: u64 = 30;
pub const MITM_BATCH_WIDTH: usize = 64;
pub const RHO_BATCH_WIDTH: usize = 16;

/// Deterministic SplitMix64 PRNG (zero external dependencies).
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
        if upper <= 1 {
            return 0;
        }
        let threshold = upper.wrapping_neg() % upper;
        for _ in 0..1024 {
            let r = self.next_u64();
            if r >= threshold {
                return r % upper;
            }
        }
        self.next_u64() % upper
    }
}

/// Shared operation counter for Panel 2 elliptic-curve solvers.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct OpCounter {
    pub group_ops: u64,
    pub fp_mul: u64,
    pub fp_sqr: u64,
    pub fp_inv: u64,
    pub candidate_pairs: u64,
    pub peak_table_entries: u64,
}

impl OpCounter {
    pub fn ops30(&self) -> u64 {
        self.fp_mul + self.fp_sqr + INV_WEIGHT_OPS30 * self.fp_inv
    }

    pub fn record_peak(&mut self, entries: usize) {
        let e = entries as u64;
        if e > self.peak_table_entries {
            self.peak_table_entries = e;
        }
    }
}

// ---------------------------------------------------------------------------
// Mersenne-61 field arithmetic (p = 2^61 - 1)
// ---------------------------------------------------------------------------

#[inline]
pub fn fp_add(a: u64, b: u64) -> u64 {
    let s = a + b;
    if s >= P {
        s - P
    } else {
        s
    }
}

#[inline]
pub fn fp_sub(a: u64, b: u64) -> u64 {
    if a >= b {
        a - b
    } else {
        P - (b - a)
    }
}

#[inline]
pub fn fp_neg(a: u64) -> u64 {
    if a == 0 {
        0
    } else {
        P - a
    }
}

#[inline]
pub fn fp_mul_raw(a: u64, b: u64) -> u64 {
    let prod = u128::from(a) * u128::from(b);
    let lo = (prod as u64) & P;
    let hi = (prod >> 61) as u64;
    let s = lo + hi;
    let r = (s & P) + (s >> 61);
    if r >= P {
        r - P
    } else {
        r
    }
}

#[inline]
pub fn fp_mul(a: u64, b: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fp_mul += 1;
    fp_mul_raw(a, b)
}

#[inline]
pub fn fp_sqr(a: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fp_sqr += 1;
    fp_mul_raw(a, a)
}

pub fn fp_pow_raw(mut base: u64, mut exp: u64) -> u64 {
    let mut acc = 1u64;
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = fp_mul_raw(acc, base);
        }
        base = fp_mul_raw(base, base);
        exp >>= 1;
    }
    acc
}

#[inline]
pub fn fp_inv_raw(a: u64) -> u64 {
    debug_assert!(a != 0);
    fp_pow_raw(a, P - 2)
}

#[inline]
pub fn fp_inv(a: u64, ctr: &mut OpCounter) -> u64 {
    ctr.fp_inv += 1;
    fp_inv_raw(a)
}

/// Montgomery batch inversion: replaces `xs[i]` with `xs[i]^{-1} mod p` for all nonzero entries.
pub fn fp_batch_inv(xs: &mut [u64], ctr: &mut OpCounter) {
    let n = xs.len();
    if n == 0 {
        return;
    }
    let mut active_idx = [0usize; MITM_BATCH_WIDTH];
    let mut prefix = [0u64; MITM_BATCH_WIDTH];
    debug_assert!(n <= MITM_BATCH_WIDTH);
    let mut count = 0usize;
    let mut acc = 1u64;
    for (i, &v) in xs.iter().enumerate() {
        if v != 0 {
            active_idx[count] = i;
            if count == 0 {
                acc = v;
            } else {
                acc = fp_mul(acc, v, ctr);
            }
            prefix[count] = acc;
            count += 1;
        }
    }
    if count == 0 {
        return;
    }
    let mut inv_acc = fp_inv(acc, ctr);
    for k in (1..count).rev() {
        let idx = active_idx[k];
        let val = xs[idx];
        xs[idx] = fp_mul(inv_acc, prefix[k - 1], ctr);
        inv_acc = fp_mul(inv_acc, val, ctr);
    }
    xs[active_idx[0]] = inv_acc;
}

// ---------------------------------------------------------------------------
// Ordinary prime-order Short Weierstrass curve E(F_p): y^2 = x^3 - 3x + 111
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Point {
    pub x: u64,
    pub y: u64,
    pub inf: bool,
}

impl Point {
    pub const INF: Point = Point {
        x: 0,
        y: 0,
        inf: true,
    };

    pub const GEN: Point = Point {
        x: GEN_PX,
        y: GEN_PY,
        inf: false,
    };

    pub fn is_on_curve(self) -> bool {
        if self.inf {
            return true;
        }
        if self.x >= P || self.y >= P {
            return false;
        }
        let lhs = fp_mul_raw(self.y, self.y);
        let x2 = fp_mul_raw(self.x, self.x);
        let x3 = fp_mul_raw(x2, self.x);
        let ax = fp_mul_raw(CURVE_A, self.x);
        let rhs = fp_add(fp_add(x3, ax), CURVE_B);
        lhs == rhs
    }

    pub fn negate(self) -> Point {
        if self.inf {
            Point::INF
        } else {
            Point {
                x: self.x,
                y: fp_neg(self.y),
                inf: false,
            }
        }
    }
}

pub fn ec_double(p: Point, ctr: &mut OpCounter) -> Point {
    ctr.group_ops += 1;
    if p.inf || p.y == 0 {
        return Point::INF;
    }
    let x2 = fp_sqr(p.x, ctr);
    let num = fp_add(fp_add(fp_add(x2, x2), x2), CURVE_A);
    let den = fp_add(p.y, p.y);
    let inv_den = fp_inv(den, ctr);
    let lam = fp_mul(num, inv_den, ctr);
    let lam2 = fp_sqr(lam, ctr);
    let x3 = fp_sub(fp_sub(lam2, p.x), p.x);
    let dx = fp_sub(p.x, x3);
    let y3 = fp_sub(fp_mul(lam, dx, ctr), p.y);
    Point {
        x: x3,
        y: y3,
        inf: false,
    }
}

pub fn ec_add(p: Point, q: Point, ctr: &mut OpCounter) -> Point {
    ctr.group_ops += 1;
    if p.inf {
        return q;
    }
    if q.inf {
        return p;
    }
    if p.x == q.x {
        if p.y == q.y {
            if p.y == 0 {
                return Point::INF;
            }
            let x2 = fp_sqr(p.x, ctr);
            let num = fp_add(fp_add(fp_add(x2, x2), x2), CURVE_A);
            let den = fp_add(p.y, p.y);
            let inv_den = fp_inv(den, ctr);
            let lam = fp_mul(num, inv_den, ctr);
            let lam2 = fp_sqr(lam, ctr);
            let x3 = fp_sub(fp_sub(lam2, p.x), p.x);
            let y3 = fp_sub(fp_mul(lam, fp_sub(p.x, x3), ctr), p.y);
            return Point {
                x: x3,
                y: y3,
                inf: false,
            };
        }
        return Point::INF;
    }
    let num = fp_sub(q.y, p.y);
    let den = fp_sub(q.x, p.x);
    let inv_den = fp_inv(den, ctr);
    let lam = fp_mul(num, inv_den, ctr);
    let lam2 = fp_sqr(lam, ctr);
    let x3 = fp_sub(fp_sub(lam2, p.x), q.x);
    let y3 = fp_sub(fp_mul(lam, fp_sub(p.x, x3), ctr), p.y);
    Point {
        x: x3,
        y: y3,
        inf: false,
    }
}

/// Montgomery-batched affine addition: computes `out[i] = ps[i] + qs[i]` for `len <= MITM_BATCH_WIDTH`.
pub fn ec_batch_add(ps: &[Point], qs: &[Point], out: &mut [Point], ctr: &mut OpCounter) {
    let n = ps.len();
    debug_assert_eq!(n, qs.len());
    debug_assert_eq!(n, out.len());
    debug_assert!(n <= MITM_BATCH_WIDTH);
    if n == 0 {
        return;
    }
    let mut dens = [0u64; MITM_BATCH_WIDTH];
    let mut nums = [0u64; MITM_BATCH_WIDTH];
    let mut kind = [0u8; MITM_BATCH_WIDTH]; // 0 = special, 1 = add, 2 = double

    for i in 0..n {
        ctr.group_ops += 1;
        let p = ps[i];
        let q = qs[i];
        if p.inf {
            out[i] = q;
        } else if q.inf {
            out[i] = p;
        } else if p.x == q.x {
            if p.y == q.y && p.y != 0 {
                let x2 = fp_sqr(p.x, ctr);
                nums[i] = fp_add(fp_add(fp_add(x2, x2), x2), CURVE_A);
                dens[i] = fp_add(p.y, p.y);
                kind[i] = 2;
            } else {
                out[i] = Point::INF;
            }
        } else {
            nums[i] = fp_sub(q.y, p.y);
            dens[i] = fp_sub(q.x, p.x);
            kind[i] = 1;
        }
    }

    fp_batch_inv(&mut dens[..n], ctr);

    for i in 0..n {
        if kind[i] == 0 {
            continue;
        }
        let p = ps[i];
        let q = qs[i];
        let lam = fp_mul(nums[i], dens[i], ctr);
        let lam2 = fp_sqr(lam, ctr);
        let x3 = if kind[i] == 2 {
            fp_sub(fp_sub(lam2, p.x), p.x)
        } else {
            fp_sub(fp_sub(lam2, p.x), q.x)
        };
        let y3 = fp_sub(fp_mul(lam, fp_sub(p.x, x3), ctr), p.y);
        out[i] = Point {
            x: x3,
            y: y3,
            inf: false,
        };
    }
}

/// Independent uncounted scalar multiplication `[k]P` for ground-truth verification.
pub fn scalar_mul_verify(mut k: u64, mut base: Point) -> Point {
    let mut acc = Point::INF;
    let mut dummy = OpCounter::default();
    for _ in 0..64 {
        if k == 0 {
            break;
        }
        if (k & 1) == 1 {
            acc = ec_add(acc, base, &mut dummy);
        }
        base = ec_double(base, &mut dummy);
        k >>= 1;
    }
    acc
}

/// Deterministic Miller–Rabin primality test for 64-bit integers.
pub fn is_prime_u64(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for &p in &[2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n == p {
            return true;
        }
        if n.is_multiple_of(p) {
            return false;
        }
    }
    let mut d = n - 1;
    let mut s = 0u32;
    while (d & 1) == 0 {
        d >>= 1;
        s += 1;
    }
    let bases = [2u64, 325, 9375, 28178, 450775, 9780504, 1_795_265_022];
    for &a in &bases {
        if a.is_multiple_of(n) {
            continue;
        }
        let mut x = mod_pow_u128(a % n, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        let mut composite = true;
        for _ in 1..s {
            x = ((u128::from(x) * u128::from(x)) % u128::from(n)) as u64;
            if x == n - 1 {
                composite = false;
                break;
            }
        }
        if composite {
            return false;
        }
    }
    true
}

fn mod_pow_u128(mut base: u64, mut exp: u64, modulus: u64) -> u64 {
    let mut acc = 1u128;
    let mut b = u128::from(base % modulus);
    let m = u128::from(modulus);
    for _ in 0..64 {
        if exp == 0 {
            break;
        }
        if (exp & 1) == 1 {
            acc = (acc * b) % m;
        }
        b = (b * b) % m;
        exp >>= 1;
    }
    base = acc as u64;
    base
}

/// Compute curve j-invariant `1728 * 4a^3 / (4a^3 + 27b^2) mod p`.
pub fn curve_j_invariant() -> u64 {
    let a2 = fp_mul_raw(CURVE_A, CURVE_A);
    let a3 = fp_mul_raw(a2, CURVE_A);
    let four_a3 = fp_mul_raw(4, a3);
    let b2 = fp_mul_raw(CURVE_B, CURVE_B);
    let twentyseven_b2 = fp_mul_raw(27, b2);
    let delta_part = fp_add(four_a3, twentyseven_b2);
    assert!(delta_part != 0, "singular curve");
    let num = fp_mul_raw(1728, four_a3);
    fp_mul_raw(num, fp_inv_raw(delta_part))
}

/// Assert all invariants of the verified ordinary prime-order Mersenne-61 test curve.
pub fn verify_curve_invariants() {
    assert!(is_prime_u64(P), "field prime p must be prime");
    assert!(is_prime_u64(ORDER_N), "group order n must be prime");
    const { assert!(ORDER_N > (1u64 << 61), "n must exceed 2^61"); }
    assert!(Point::GEN.is_on_curve(), "generator P must lie on curve");
    const { assert!(!Point::GEN.inf, "generator P must be nontrivial"); }
    let j = curve_j_invariant();
    assert_eq!(j, EXPECTED_J_INV, "j-invariant mismatch");
    assert!(j != 0 && j != 1728, "curve must be ordinary");
    assert!(
        scalar_mul_verify(ORDER_N, Point::GEN).inf,
        "[n]P must be point at infinity"
    );
}

// ---------------------------------------------------------------------------
// Open-addressed hash table keyed by exact affine coordinates (x, y)
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct TableSlot {
    x: u64,
    y: u64,
    val: u64,
    used: bool,
}

pub struct PointTable {
    slots: Vec<TableSlot>,
    mask: usize,
    len: usize,
}

impl PointTable {
    pub fn with_capacity(expected: usize) -> Self {
        let cap = (expected.saturating_mul(2).max(16)).next_power_of_two();
        Self {
            slots: vec![
                TableSlot {
                    x: 0,
                    y: 0,
                    val: 0,
                    used: false,
                };
                cap
            ],
            mask: cap - 1,
            len: 0,
        }
    }

    pub fn clear(&mut self) {
        for s in &mut self.slots {
            s.used = false;
        }
        self.len = 0;
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    #[inline]
    fn hash(x: u64, y: u64) -> usize {
        let h = x
            .wrapping_mul(0x9e37_79b9_7f4a_7c15)
            .wrapping_add(y.wrapping_mul(0xbf58_476d_1ce4_e5b9));
        (h ^ (h >> 30)) as usize
    }

    pub fn insert(&mut self, pt: Point, val: u64) {
        if pt.inf {
            return;
        }
        if (self.len + 1) * 2 >= self.slots.len() {
            let new_cap = self.slots.len() * 2;
            let mut next = Self {
                slots: vec![
                    TableSlot {
                        x: 0,
                        y: 0,
                        val: 0,
                        used: false,
                    };
                    new_cap
                ],
                mask: new_cap - 1,
                len: 0,
            };
            for s in &self.slots {
                if s.used {
                    next.insert(
                        Point {
                            x: s.x,
                            y: s.y,
                            inf: false,
                        },
                        s.val,
                    );
                }
            }
            *self = next;
        }
        let mut idx = Self::hash(pt.x, pt.y) & self.mask;
        for _ in 0..self.slots.len() {
            let slot = &mut self.slots[idx];
            if !slot.used {
                slot.x = pt.x;
                slot.y = pt.y;
                slot.val = val;
                slot.used = true;
                self.len += 1;
                return;
            }
            if slot.x == pt.x && slot.y == pt.y {
                return;
            }
            idx = (idx + 1) & self.mask;
        }
    }

    pub fn get(&self, pt: Point) -> Option<u64> {
        if pt.inf || self.len == 0 {
            return None;
        }
        let mut idx = Self::hash(pt.x, pt.y) & self.mask;
        for _ in 0..self.slots.len() {
            let slot = &self.slots[idx];
            if !slot.used {
                return None;
            }
            if slot.x == pt.x && slot.y == pt.y {
                return Some(slot.val);
            }
            idx = (idx + 1) & self.mask;
        }
        None
    }
}

// ---------------------------------------------------------------------------
// Combinatorics & Panel 1 Exact Residue-Image Census
// ---------------------------------------------------------------------------

pub fn binom_u64(n: usize, k: usize) -> u64 {
    if k > n {
        return 0;
    }
    let k = k.min(n - k);
    let mut acc = 1u128;
    for i in 0..k {
        acc = acc * ((n - i) as u128) / ((i + 1) as u128);
    }
    acc as u64
}

pub fn sum_binom_1_to_w(k: usize, w: usize) -> u64 {
    let mut total = 0u64;
    for j in 1..=w.min(k) {
        total += binom_u64(k, j);
    }
    total
}

/// Exact DP over bit positions `[start_bit..end_bit)` computing residue counts modulo `modulus`.
pub fn dp_residue_histogram_range(
    start_bit: usize,
    end_bit: usize,
    w: usize,
    modulus: usize,
) -> Vec<u64> {
    assert!(modulus >= 1);
    let mut dp = vec![vec![0u64; modulus]; w + 1];
    dp[0][0] = 1;
    let mut pow2_mod = 1usize % modulus;
    for _ in 0..start_bit {
        pow2_mod = (pow2_mod * 2) % modulus;
    }
    for pos in start_bit..end_bit {
        let max_k = (pos - start_bit + 1).min(w);
        for k in (1..=max_k).rev() {
            let (left, right) = dp.split_at_mut(k);
            let prev = &left[k - 1];
            let curr = &mut right[0];
            for (r, &cnt) in prev.iter().enumerate() {
                if cnt != 0 {
                    let nr = (r + pow2_mod) % modulus;
                    curr[nr] += cnt;
                }
            }
        }
        pow2_mod = (pow2_mod * 2) % modulus;
    }
    dp.pop().unwrap_or_default()
}

pub fn dp_residue_histogram(m: usize, w: usize, modulus: usize) -> Vec<u64> {
    dp_residue_histogram_range(0, m, w, modulus)
}

/// Independent exhaustive combinatorial enumeration of `W(m, w)`, returning
/// `(residue_histogram, exact_first_moment_sum_x)`.
pub fn exhaustive_residue_histogram(m: usize, w: usize, modulus: usize) -> (Vec<u64>, u128) {
    assert!(w <= m && m <= 60);
    let mut hist = vec![0u64; modulus];
    let mut sum_x = 0u128;
    let m_u64 = modulus as u64;
    if w == 0 {
        hist[0] = 1;
        return (hist, 0);
    }
    let total = binom_u64(m, w);
    let mut x: u64 = (1u64 << w) - 1;
    let limit: u64 = 1u64 << m;
    for _ in 0..total {
        debug_assert!(x < limit && x.count_ones() as usize == w);
        hist[(x % m_u64) as usize] += 1;
        sum_x += u128::from(x);
        // Gosper's hack for next weight-w bitmask.
        let c = x.isolate_lowest_one();
        let r = x + c;
        x = (((r ^ x) >> 2) / c) | r;
    }
    (hist, sum_x)
}

/// Exact first-moment checksum `sum_{x in W(m, w)} x = (2^m - 1) * C(m - 1, w - 1)`.
pub fn expected_first_moment(m: usize, w: usize) -> u128 {
    if w == 0 || m == 0 {
        return 0;
    }
    ((1u128 << m) - 1) * u128::from(binom_u64(m - 1, w - 1))
}

#[derive(Clone, Debug)]
pub struct Panel1Row {
    pub m: usize,
    pub w: usize,
    pub universe_size: u64,
    pub family: &'static str,
    pub k_param: Option<usize>,
    pub modulus: usize,
    pub g_m: usize,
    pub a_m: f64,
    pub avg_bucket_size: f64,
    pub n_max: u64,
    pub d_m: f64,
    pub d_m_over_sqrt_m: f64,
    pub g_m_over_m: f64,
    pub a_m_over_m: f64,
    pub fold_lower_bound: Option<u64>,
    pub mersenne_upper_bound: Option<u64>,
    pub b_baseline: f64,
    pub c_m_worst: f64,
    pub c_m_avg: f64,
    pub r_worst: f64,
    pub r_avg: f64,
    pub disjoint_total_pairs: u64,
    pub disjoint_covered_pairs: u64,
    pub conservation_ratio: f64,
    pub dp_exhaustive_exact_match: bool,
    pub first_moment_exact_match: bool,
}

pub fn analyze_panel1_cell(
    m: usize,
    w: usize,
    family: &'static str,
    k_param: Option<usize>,
    modulus: usize,
) -> Panel1Row {
    let u_size = binom_u64(m, w);
    let dp_hist = dp_residue_histogram(m, w, modulus);
    let (exh_hist, sum_x) = exhaustive_residue_histogram(m, w, modulus);
    let dp_match = dp_hist == exh_hist;
    let moment_match = sum_x == expected_first_moment(m, w);
    let hist_sum: u64 = dp_hist.iter().sum();
    assert_eq!(hist_sum, u_size, "histogram sum mismatch");
    assert!(dp_match, "DP vs exhaustive mismatch at ({m},{w}) mod {modulus}");
    assert!(moment_match, "first-moment mismatch at ({m},{w})");

    let mut pos_counts: Vec<u64> = dp_hist.iter().copied().filter(|&c| c > 0).collect();
    pos_counts.sort_unstable_by(|a, b| b.cmp(a));
    let g_m = pos_counts.len();
    let n_max = pos_counts.first().copied().unwrap_or(0);

    let mut weighted_rank: u128 = 0;
    for (idx, &cnt) in pos_counts.iter().enumerate() {
        weighted_rank += u128::from((idx + 1) as u64) * u128::from(cnt);
    }
    let a_m = (weighted_rank as f64) / (u_size as f64);
    let avg_bucket_size = (u_size as f64) / (g_m as f64);
    let d_m = (modulus as f64) * (n_max as f64) / (u_size as f64);
    let d_m_over_sqrt_m = d_m / (modulus as f64).sqrt();
    let g_m_over_m = (g_m as f64) / (modulus as f64);
    let a_m_over_m = a_m / (modulus as f64);

    let fold_lower_bound = match (family, k_param) {
        ("mersenne" | "fermat", Some(k)) if w <= k && k <= m => {
            let lb = binom_u64(k, w);
            assert!(
                (g_m as u64) >= lb,
                "Theorem 3 fold bound violated at ({m},{w}) M={modulus}: G_M={g_m} < C({k},{w})={lb}"
            );
            Some(lb)
        }
        _ => None,
    };

    let mersenne_upper_bound = match (family, k_param) {
        ("mersenne", Some(k)) if w < k => {
            let ub = sum_binom_1_to_w(k, w);
            assert!(
                (g_m as u64) <= ub,
                "Mersenne popcount upper bound violated at ({m},{w}) M={modulus}: G_M={g_m} > {ub}"
            );
            assert_eq!(dp_hist[0], 0, "zero residue must be unattainable for w < k");
            Some(ub)
        }
        _ => None,
    };

    let kappa_m = 2.0 * (((1u64 << m) as f64) / (modulus as f64)).sqrt();
    let kangaroo_base = 2.0 * ((1u64 << (m / 2)) as f64);
    let b_baseline = kangaroo_base.min(u_size as f64);
    let c_m_worst = (g_m as f64) * kappa_m;
    let c_m_avg = a_m * kappa_m;
    let r_worst = c_m_worst / b_baseline;
    let r_avg = c_m_avg / b_baseline;

    // Disjoint canonical half-split representation-sum conservation audit.
    let w_l = w / 2;
    let w_r = w - w_l;
    let h1 = dp_residue_histogram_range(0, m / 2, w_l, modulus);
    let h2 = dp_residue_histogram_range(m / 2, m, w_r, modulus);
    let l1_size: u64 = h1.iter().sum();
    let l2_size: u64 = h2.iter().sum();
    let total_pairs = l1_size * l2_size;
    let mut covered_pairs = 0u64;
    for (r, &cnt_r) in dp_hist.iter().enumerate() {
        if cnt_r == 0 {
            continue;
        }
        for (a, &c1) in h1.iter().enumerate() {
            if c1 == 0 {
                continue;
            }
            let b = (r + modulus - a) % modulus;
            covered_pairs += c1 * h2[b];
        }
    }
    let conservation_ratio = (covered_pairs as f64) / (total_pairs as f64);
    assert_eq!(
        covered_pairs, total_pairs,
        "disjoint-split conservation must be exact"
    );

    Panel1Row {
        m,
        w,
        universe_size: u_size,
        family,
        k_param,
        modulus,
        g_m,
        a_m,
        avg_bucket_size,
        n_max,
        d_m,
        d_m_over_sqrt_m,
        g_m_over_m,
        a_m_over_m,
        fold_lower_bound,
        mersenne_upper_bound,
        b_baseline,
        c_m_worst,
        c_m_avg,
        r_worst,
        r_avg,
        disjoint_total_pairs: total_pairs,
        disjoint_covered_pairs: covered_pairs,
        conservation_ratio,
        dp_exhaustive_exact_match: dp_match,
        first_moment_exact_match: moment_match,
    }
}

#[derive(Clone, Debug)]
pub struct PlantedControlRow {
    pub m: usize,
    pub w: usize,
    pub pc_size: u64,
    pub g_255: usize,
    pub d_255: f64,
    pub r_worst: f64,
    pub passes_m5: bool,
}

#[derive(Clone, Debug)]
pub struct DecayLadderPoint {
    pub m: usize,
    pub w: usize,
    pub q: f64,
    pub g_255: usize,
    pub d_255: f64,
}

#[derive(Clone, Debug)]
pub struct WCluRow {
    pub m: usize,
    pub w: usize,
    pub size: u64,
    pub g_255: usize,
    pub d_255_over_sqrt_255: f64,
    pub r_worst_vs_kangaroo: f64,
}

#[derive(Clone, Debug)]
pub struct NullControlRow {
    pub m: usize,
    pub w: usize,
    pub modulus: usize,
    pub w_g_m: usize,
    pub null1_mean_g_m: f64,
    pub null1_mean_d_m: f64,
    pub null2_interval_g_m: usize,
    pub null2_interval_d_m: f64,
}

pub fn sample_uniform_lhw(m: usize, w: usize, rng: &mut SplitMix64) -> u64 {
    let mut bits = [0usize; 64];
    for (i, slot) in bits.iter_mut().enumerate().take(m) {
        *slot = i;
    }
    let mut x = 0u64;
    for i in 0..w {
        let j = i + (rng.gen_range((m - i) as u64) as usize);
        bits.swap(i, j);
        x |= 1u64 << bits[i];
    }
    debug_assert_eq!(x.count_ones() as usize, w);
    debug_assert!(x < (1u64 << m));
    x
}

pub fn run_panel1_controls(
    regimes: &[(usize, usize)],
    decay_seed: u64,
    null1_seeds: &[u64],
) -> (
    Vec<PlantedControlRow>,
    Vec<DecayLadderPoint>,
    Vec<WCluRow>,
    Vec<NullControlRow>,
) {
    let m_ctrl = 255usize;
    let sqrt_255 = (m_ctrl as f64).sqrt();

    // 1. Blocking positive control P_c (M5: G_255 = 3, R_worst = 3/sqrt(255) = 0.1879 <= 0.25).
    let mut planted_rows = Vec::with_capacity(regimes.len());
    for &(m, w) in regimes {
        let u_size = binom_u64(m, w);
        let kangaroo = 2u64 << (m / 2);
        let pc_size = u_size.max(kangaroo);
        let n_max = pc_size.div_ceil(3);
        let g_255 = 3usize;
        let d_255 = (m_ctrl as f64) * (n_max as f64) / (pc_size as f64);
        let kappa_255 = 2.0 * (((1u64 << m) as f64) / (m_ctrl as f64)).sqrt();
        let b_pc = (kangaroo as f64).min(pc_size as f64);
        let r_worst = ((g_255 as f64) * kappa_255) / b_pc;
        planted_rows.push(PlantedControlRow {
            m,
            w,
            pc_size,
            g_255,
            d_255,
            r_worst,
            passes_m5: r_worst <= 0.25,
        });
    }

    // 2. Blocking decay ladder q in {0, 0.25, 0.5, 0.75, 1.0} on (24, 4) and (32, 4).
    let mut decay_rows = Vec::new();
    let qs = [0.0f64, 0.25, 0.50, 0.75, 1.0];
    let mut rng = SplitMix64::new(decay_seed);
    for &(m, w) in &[(24usize, 4usize), (32usize, 4usize)] {
        let n_samples = binom_u64(m, w) as usize;
        for &q in &qs {
            let n_unif = ((n_samples as f64) * q).round() as usize;
            let n_planted = n_samples - n_unif;
            let mut hist = [0u64; 255];
            for idx in 0..n_planted {
                let r = [17usize, 18, 19][idx % 3];
                hist[r] += 1;
            }
            for _ in 0..n_unif {
                let x = sample_uniform_lhw(m, w, &mut rng);
                hist[(x % 255) as usize] += 1;
            }
            let g_255 = hist.iter().filter(|&&c| c > 0).count();
            let n_max = *hist.iter().max().unwrap_or(&0);
            let d_255 = (m_ctrl as f64) * (n_max as f64) / (n_samples as f64);
            decay_rows.push(DecayLadderPoint {
                m,
                w,
                q,
                g_255,
                d_255,
            });
        }
    }

    // 3. Non-blocking descriptive positional control W_clu (k0 = 8, S0 = {0, 1, 2}).
    let mut w_clu_rows = Vec::with_capacity(regimes.len());
    for &(m, w) in regimes {
        let allowed: Vec<usize> = (0..m).filter(|&i| i % 8 < 3).collect();
        let mut hist = [0u64; 255];
        let mut count = 0u64;
        if allowed.len() >= w {
            let total = binom_u64(allowed.len(), w);
            let mut mask: u64 = (1u64 << w) - 1;
            for _ in 0..total {
                let mut val = 0u64;
                let mut tmp = mask;
                while tmp != 0 {
                    let b = tmp.trailing_zeros() as usize;
                    val |= 1u64 << allowed[b];
                    tmp &= tmp - 1;
                }
                hist[(val % 255) as usize] += 1;
                count += 1;
                let c = mask.isolate_lowest_one();
                let r = mask + c;
                mask = (((r ^ mask) >> 2) / c) | r;
            }
        }
        let g_255 = hist.iter().filter(|&&c| c > 0).count();
        let n_max = *hist.iter().max().unwrap_or(&0);
        let d_255 = if count > 0 {
            (m_ctrl as f64) * (n_max as f64) / (count as f64)
        } else {
            0.0
        };
        w_clu_rows.push(WCluRow {
            m,
            w,
            size: count,
            g_255,
            d_255_over_sqrt_255: d_255 / sqrt_255,
            r_worst_vs_kangaroo: (g_255 as f64) / sqrt_255,
        });
    }

    // 4. Null controls NULL-1 (random set of size |W|, 5 seeds) and NULL-2 (interval [0, |W|)).
    let mut null_rows = Vec::new();
    for &(m, w) in regimes {
        let u_size = binom_u64(m, w);
        let range_mask = (1u64 << m) - 1;
        for &modulus in &[61usize, 63, 65, 255] {
            let w_hist = dp_residue_histogram(m, w, modulus);
            let w_g_m = w_hist.iter().filter(|&&c| c > 0).count();
            let mut sum_g = 0.0f64;
            let mut sum_d = 0.0f64;
            for &seed in null1_seeds {
                let mut rgen = SplitMix64::new(seed ^ ((m as u64) << 16) ^ (w as u64));
                let mut hist = vec![0u64; modulus];
                for _ in 0..u_size {
                    let x = rgen.next_u64() & range_mask;
                    hist[(x % (modulus as u64)) as usize] += 1;
                }
                let g = hist.iter().filter(|&&c| c > 0).count();
                let nmax = *hist.iter().max().unwrap_or(&0);
                sum_g += g as f64;
                sum_d += (modulus as f64) * (nmax as f64) / (u_size as f64);
            }
            let n_seeds = null1_seeds.len() as f64;
            let null2_g_m = (modulus as u64).min(u_size) as usize;
            let null2_nmax = u_size.div_ceil(modulus as u64);
            let null2_d_m = (modulus as f64) * (null2_nmax as f64) / (u_size as f64);
            null_rows.push(NullControlRow {
                m,
                w,
                modulus,
                w_g_m,
                null1_mean_g_m: sum_g / n_seeds,
                null1_mean_d_m: sum_d / n_seeds,
                null2_interval_g_m: null2_g_m,
                null2_interval_d_m: null2_d_m,
            });
        }
    }

    (planted_rows, decay_rows, w_clu_rows, null_rows)
}

// ---------------------------------------------------------------------------
// Panel 2 — E2E Prime-Order E(F_p) LHW-ECDLP Solvers
// ---------------------------------------------------------------------------

/// Compute `[2^i]P` (`m - 1` doublings) and `Q - [2^i]P` (`m` additions, batched) for a cold target.
fn prepare_basis_and_q_shifts(
    m: usize,
    q: Point,
    ctr: &mut OpCounter,
) -> (Vec<Point>, Vec<Point>, Vec<Point>) {
    let mut b_pow = vec![Point::INF; m];
    b_pow[0] = Point::GEN;
    for i in 1..m {
        b_pow[i] = ec_double(b_pow[i - 1], ctr);
    }
    let neg_b: Vec<Point> = b_pow.iter().map(|pt| pt.negate()).collect();
    let mut q_minus_b = vec![Point::INF; m];
    let q_arr = vec![q; m];
    ec_batch_add(&q_arr, &neg_b, &mut q_minus_b, ctr);
    (b_pow, neg_b, q_minus_b)
}

/// Pre-bucketed integer list of weight-2 or weight-3 scalars mod `M`.
/// Stores compact bit-index tuples `(i, j)` or `(i, j, k)` alongside scalar `u`.
#[derive(Clone, Debug)]
pub struct BucketedList {
    pub weight: usize,
    pub total_len: usize,
    pub buckets: Vec<Vec<(u64, u8, u8, u8)>>,
}

impl BucketedList {
    pub fn build_full(m: usize, w_part: usize, modulus: usize) -> Self {
        assert!(w_part == 2 || w_part == 3);
        let mut buckets = vec![Vec::new(); modulus];
        let m_u64 = modulus as u64;
        let mut total_len = 0usize;
        if w_part == 2 {
            for i in 0..m {
                let bi = 1u64 << i;
                for j in (i + 1)..m {
                    let u = bi | (1u64 << j);
                    buckets[(u % m_u64) as usize].push((u, i as u8, j as u8, 255));
                    total_len += 1;
                }
            }
        } else {
            for i in 0..m {
                let bi = 1u64 << i;
                for j in (i + 1)..m {
                    let bij = bi | (1u64 << j);
                    for k in (j + 1)..m {
                        let u = bij | (1u64 << k);
                        buckets[(u % m_u64) as usize].push((u, i as u8, j as u8, k as u8));
                        total_len += 1;
                    }
                }
            }
        }
        Self {
            weight: w_part,
            total_len,
            buckets,
        }
    }
}

/// Evaluate `[u]P` for every entry in a weight-2 bucket using `W = 64` Montgomery batches
/// and insert into `table`.
fn eval_l1_bucket_into_table(
    entries: &[(u64, u8, u8, u8)],
    b_pow: &[Point],
    table: &mut PointTable,
    ctr: &mut OpCounter,
) {
    table.clear();
    let mut ps = [Point::INF; MITM_BATCH_WIDTH];
    let mut qs = [Point::INF; MITM_BATCH_WIDTH];
    let mut out = [Point::INF; MITM_BATCH_WIDTH];
    let mut idx = 0usize;
    while idx < entries.len() {
        let chunk = (entries.len() - idx).min(MITM_BATCH_WIDTH);
        for t in 0..chunk {
            let (_, i, j, _) = entries[idx + t];
            ps[t] = b_pow[i as usize];
            qs[t] = b_pow[j as usize];
        }
        ec_batch_add(&ps[..chunk], &qs[..chunk], &mut out[..chunk], ctr);
        for t in 0..chunk {
            table.insert(out[t], entries[idx + t].0);
        }
        idx += chunk;
    }
    ctr.record_peak(table.len());
}

struct FilterCtx<'a> {
    m: usize,
    w: usize,
    modulus: usize,
    b_pow: &'a [Point],
    neg_b: &'a [Point],
    q_minus_b: &'a [Point],
}

/// Probe `Q - [v]P` for every entry in a weight-2 or weight-3 bucket against `table`.
/// Returns `Some(u + v)` upon verified valid weight-`w` match (`u & v == 0`).
fn probe_l2_bucket(
    entries: &[(u64, u8, u8, u8)],
    weight: usize,
    ctx: &FilterCtx<'_>,
    table: &PointTable,
    ctr: &mut OpCounter,
) -> Option<u64> {
    if entries.is_empty() || table.is_empty() {
        return None;
    }
    let mut ps = [Point::INF; MITM_BATCH_WIDTH];
    let mut qs = [Point::INF; MITM_BATCH_WIDTH];
    let mut tmp = [Point::INF; MITM_BATCH_WIDTH];
    let mut out = [Point::INF; MITM_BATCH_WIDTH];
    let mut idx = 0usize;
    let limit = 1u64 << ctx.m;
    while idx < entries.len() {
        let chunk = (entries.len() - idx).min(MITM_BATCH_WIDTH);
        for t in 0..chunk {
            let (_, i, j, _) = entries[idx + t];
            ps[t] = ctx.q_minus_b[i as usize];
            qs[t] = ctx.neg_b[j as usize];
        }
        if weight == 2 {
            ec_batch_add(&ps[..chunk], &qs[..chunk], &mut out[..chunk], ctr);
        } else {
            ec_batch_add(&ps[..chunk], &qs[..chunk], &mut tmp[..chunk], ctr);
            for t in 0..chunk {
                let (_, _, _, k) = entries[idx + t];
                qs[t] = ctx.neg_b[k as usize];
            }
            ec_batch_add(&tmp[..chunk], &qs[..chunk], &mut out[..chunk], ctr);
        }
        for t in 0..chunk {
            let v = entries[idx + t].0;
            ctr.candidate_pairs += table.len() as u64;
            if let Some(u) = table.get(out[t]) {
                if (u & v) == 0 {
                    let cand = u | v;
                    if cand < limit && (cand.count_ones() as usize) == ctx.w {
                        return Some(cand);
                    }
                }
            }
        }
        idx += chunk;
    }
    None
}

/// Core shared `F_M` modular representation filter subroutine for a single target residue `r mod M`.
/// Identical code path for both Arm 1 (`planted_visible_mod_M_rep`) and Arm 2 (`group_mod_M_rep_guess`).
fn run_rep_filter_for_residue(
    r: usize,
    ctx: &FilterCtx<'_>,
    l1: &BucketedList,
    l2: &BucketedList,
    symmetric_lists: bool,
    table: &mut PointTable,
    ctr: &mut OpCounter,
) -> Option<u64> {
    for a in 0..ctx.modulus {
        let b = (r + ctx.modulus - a) % ctx.modulus;
        if symmetric_lists && a > b {
            continue;
        }
        let b1 = &l1.buckets[a];
        let b2 = &l2.buckets[b];
        if b1.is_empty() || b2.is_empty() {
            continue;
        }
        eval_l1_bucket_into_table(b1, ctx.b_pow, table, ctr);
        if let Some(x) = probe_l2_bucket(b2, l2.weight, ctx, table, ctr) {
            return Some(x);
        }
    }
    None
}

#[derive(Clone, Debug)]
pub struct SolveResult {
    pub x_recovered: u64,
    pub verified: bool,
    pub guesses_used: u64,
    pub ops: OpCounter,
}

/// Arm 1 (`planted_visible_mod_M_rep`): Positive control where `r = x mod M` is visible.
pub fn solve_planted_visible_mod_m(
    m: usize,
    w: usize,
    modulus: usize,
    q: Point,
    visible_r: usize,
    l1: &BucketedList,
    l2: &BucketedList,
) -> SolveResult {
    let mut ctr = OpCounter::default();
    let (b_pow, neg_b, q_minus_b) = prepare_basis_and_q_shifts(m, q, &mut ctr);
    let max_b = l1.buckets.iter().map(Vec::len).max().unwrap_or(16);
    let mut table = PointTable::with_capacity(max_b);
    let symmetric = l1.weight == l2.weight;
    let ctx = FilterCtx {
        m,
        w,
        modulus,
        b_pow: &b_pow,
        neg_b: &neg_b,
        q_minus_b: &q_minus_b,
    };
    let found = run_rep_filter_for_residue(
        visible_r,
        &ctx,
        l1,
        l2,
        symmetric,
        &mut table,
        &mut ctr,
    );
    let x_rec = found.expect("visible-residue representation filter must find planted target");
    let verified = x_rec < (1u64 << m)
        && (x_rec.count_ones() as usize) == w
        && scalar_mul_verify(x_rec, Point::GEN) == q;
    SolveResult {
        x_recovered: x_rec,
        verified,
        guesses_used: 1,
        ops: ctr,
    }
}

/// Arm 2 (`group_mod_M_rep_guess`): Prime-order `E(F_p)` class-`F_M` filter with unknown `x mod M`,
/// iterating over the exact reachable residue image `ordered_residues` (either descending-mass or canonical).
pub fn solve_group_mod_m_guess(
    m: usize,
    w: usize,
    modulus: usize,
    q: Point,
    ordered_residues: &[usize],
    l1: &BucketedList,
    l2: &BucketedList,
) -> SolveResult {
    let mut ctr = OpCounter::default();
    let (b_pow, neg_b, q_minus_b) = prepare_basis_and_q_shifts(m, q, &mut ctr);
    let max_b = l1.buckets.iter().map(Vec::len).max().unwrap_or(16);
    let mut table = PointTable::with_capacity(max_b);
    let symmetric = l1.weight == l2.weight;
    let ctx = FilterCtx {
        m,
        w,
        modulus,
        b_pow: &b_pow,
        neg_b: &neg_b,
        q_minus_b: &q_minus_b,
    };
    for (idx, &r) in ordered_residues.iter().enumerate() {
        let guesses = (idx + 1) as u64;
        if let Some(x_rec) =
            run_rep_filter_for_residue(r, &ctx, l1, l2, symmetric, &mut table, &mut ctr)
        {
            let verified = x_rec < (1u64 << m)
                && (x_rec.count_ones() as usize) == w
                && scalar_mul_verify(x_rec, Point::GEN) == q;
            return SolveResult {
                x_recovered: x_rec,
                verified,
                guesses_used: guesses,
                ops: ctr,
            };
        }
    }
    panic!("group_mod_m_guess failed to recover target in rho_M(W)");
}

/// Arm 3 (`coppersmith_split_mitm`): Unfiltered randomized Coppersmith split-set BSGS/MITM.
pub fn solve_coppersmith_split_mitm(
    m: usize,
    w: usize,
    q: Point,
    split_seed: u64,
) -> SolveResult {
    let mut ctr = OpCounter::default();
    let (b_pow, neg_b, q_minus_b) = prepare_basis_and_q_shifts(m, q, &mut ctr);
    let w_l = w / 2;
    let w_r = w - w_l;
    assert_eq!(w_l, 2);
    assert!(w_r == 2 || w_r == 3);
    let half = m / 2;
    let l1_cap = binom_u64(half, w_l) as usize;
    let mut table = PointTable::with_capacity(l1_cap);
    let mut rng = SplitMix64::new(split_seed);
    let mut bits: Vec<usize> = (0..m).collect();

    let mut l1_entries: Vec<(u64, u8, u8, u8)> = Vec::with_capacity(l1_cap);
    let mut l2_entries: Vec<(u64, u8, u8, u8)> =
        Vec::with_capacity(binom_u64(m - half, w_r) as usize);

    for trial in 0..256u64 {
        if trial > 0 {
            for i in (1..m).rev() {
                let j = rng.gen_range((i + 1) as u64) as usize;
                bits.swap(i, j);
            }
        }
        let left = &bits[..half];
        let right = &bits[half..];

        l1_entries.clear();
        for (a, &bi) in left.iter().enumerate() {
            for &bj in &left[(a + 1)..] {
                l1_entries.push(((1u64 << bi) | (1u64 << bj), bi as u8, bj as u8, 255));
            }
        }
        eval_l1_bucket_into_table(&l1_entries, &b_pow, &mut table, &mut ctr);

        l2_entries.clear();
        if w_r == 2 {
            for (a, &bi) in right.iter().enumerate() {
                for &bj in &right[(a + 1)..] {
                    l2_entries.push(((1u64 << bi) | (1u64 << bj), bi as u8, bj as u8, 255));
                }
            }
        } else {
            for (a, &bi) in right.iter().enumerate() {
                for (b_off, &bj) in right[(a + 1)..].iter().enumerate() {
                    let b_idx = a + 1 + b_off;
                    for &bk in &right[(b_idx + 1)..] {
                        l2_entries.push((
                            (1u64 << bi) | (1u64 << bj) | (1u64 << bk),
                            bi as u8,
                            bj as u8,
                            bk as u8,
                        ));
                    }
                }
            }
        }

        let ctx = FilterCtx {
            m,
            w,
            modulus: 1,
            b_pow: &b_pow,
            neg_b: &neg_b,
            q_minus_b: &q_minus_b,
        };
        if let Some(x_rec) = probe_l2_bucket(&l2_entries, w_r, &ctx, &table, &mut ctr) {
            let verified = x_rec < (1u64 << m)
                && (x_rec.count_ones() as usize) == w
                && scalar_mul_verify(x_rec, Point::GEN) == q;
            return SolveResult {
                x_recovered: x_rec,
                verified,
                guesses_used: trial + 1,
                ops: ctr,
            };
        }
    }
    panic!("coppersmith_split_mitm exceeded 256 split trials");
}

/// Evaluate `[k]P` from precomputed `[2^i]P` basis (charging every addition to `ctr`).
fn scalar_mul_from_basis(k: u64, b_pow: &[Point], ctr: &mut OpCounter) -> Point {
    let mut acc = Point::INF;
    let mut tmp = k;
    while tmp != 0 {
        let bit = tmp.trailing_zeros() as usize;
        if bit < b_pow.len() {
            if acc.inf {
                acc = b_pow[bit];
            } else {
                acc = ec_add(acc, b_pow[bit], ctr);
            }
        }
        tmp &= tmp - 1;
    }
    acc
}

/// Arm 4 (`cyclefree_pollard_rho`): Reference `W = 16` batched cycle-free tame-wild Pollard
/// interval jump walk on `[0, 2^m)` with distinguished points and strictly bounded retries.
pub fn solve_cyclefree_pollard_rho(
    m: usize,
    w: usize,
    q: Point,
    rho_seed: u64,
) -> SolveResult {
    let mut ctr = OpCounter::default();
    let basis_bits = m + 4;
    let mut b_pow = vec![Point::INF; basis_bits];
    b_pow[0] = Point::GEN;
    for i in 1..basis_bits {
        b_pow[i] = ec_double(b_pow[i - 1], &mut ctr);
    }

    let n_int = 1u64 << m;
    let sqrt_n = 1u64 << (m / 2);
    // Optimal van Oorschot–Wiener mean jump size for W = 16 (8 tame + 8 wild):
    // mu* = (W / 4) * sqrt(N) / 2 = 2 * sqrt(N) (empirically balances travel and collision).
    let mean_jump = (2 * sqrt_n).max(16);
    let dp_bits = (m / 2).saturating_sub(5).clamp(2, 11);
    let dp_mask = (1u64 << dp_bits) - 1;

    let mut rng = SplitMix64::new(rho_seed);
    let mut jumps = [0u64; 32];
    let mut jump_pts = [Point::INF; 32];
    for j in 0..32 {
        let lo = (mean_jump / 4).max(1);
        let span = (mean_jump * 7 / 4).max(4);
        let d = (lo + rng.gen_range(span)) | 1;
        jumps[j] = d;
        jump_pts[j] = scalar_mul_from_basis(d, &b_pow, &mut ctr);
    }

    let mut dp_table = PointTable::with_capacity(256);
    let max_rounds_per_attempt = ((12 * sqrt_n) / (RHO_BATCH_WIDTH as u64)).max(256);

    for attempt in 0..8u64 {
        dp_table.clear();
        let mut pts = [Point::INF; RHO_BATCH_WIDTH];
        let mut dists = [0u64; RHO_BATCH_WIDTH];
        let mut is_tame = [false; RHO_BATCH_WIDTH];
        let mut next_pts = [Point::INF; RHO_BATCH_WIDTH];
        let mut step_pts = [Point::INF; RHO_BATCH_WIDTH];

        let half_w = RHO_BATCH_WIDTH / 2;
        let spread = (mean_jump / 8).max(3);
        for t in 0..half_w {
            let start = (n_int / 2)
                .wrapping_add((t as u64) * spread)
                .wrapping_add(attempt * 997);
            is_tame[t] = true;
            dists[t] = start;
            pts[t] = scalar_mul_from_basis(start, &b_pow, &mut ctr);
        }
        for k in 0..half_w {
            let lane = half_w + k;
            let off = ((k as u64) * spread + 1).wrapping_add(attempt * 1009);
            is_tame[lane] = false;
            dists[lane] = off;
            let off_pt = scalar_mul_from_basis(off, &b_pow, &mut ctr);
            pts[lane] = ec_add(q, off_pt, &mut ctr);
        }

        let mut restart_counter = 1u64;
        for _round in 0..max_rounds_per_attempt {
            for lane in 0..RHO_BATCH_WIDTH {
                let h = (pts[lane].x ^ (pts[lane].x >> 17)) as usize;
                let j_idx = h & 31;
                step_pts[lane] = jump_pts[j_idx];
                dists[lane] = dists[lane].wrapping_add(jumps[j_idx]);
            }
            ec_batch_add(&pts, &step_pts, &mut next_pts, &mut ctr);
            pts = next_pts;

            for lane in 0..RHO_BATCH_WIDTH {
                let pt = pts[lane];
                if pt.inf || (pt.x & dp_mask) != 0 {
                    continue;
                }
                // Pack (is_tame << 63) | dist into table value (dists << 2^60).
                let encoded = (u64::from(is_tame[lane]) << 63) | (dists[lane] & ((1u64 << 63) - 1));
                if let Some(prev) = dp_table.get(pt) {
                    let prev_tame = (prev >> 63) != 0;
                    let prev_dist = prev & ((1u64 << 63) - 1);
                    if prev_tame != is_tame[lane] {
                        let (tame_d, wild_d) = if is_tame[lane] {
                            (dists[lane], prev_dist)
                        } else {
                            (prev_dist, dists[lane])
                        };
                        if tame_d >= wild_d {
                            let cand = tame_d - wild_d;
                            if cand < n_int
                                && (cand.count_ones() as usize) == w
                                && scalar_mul_verify(cand, Point::GEN) == q
                            {
                                ctr.record_peak(dp_table.len());
                                return SolveResult {
                                    x_recovered: cand,
                                    verified: true,
                                    guesses_used: attempt + 1,
                                    ops: ctr,
                                };
                            }
                        }
                    } else {
                        // Same-herd merge: re-seed this lane cleanly so walk stays cycle-free.
                        restart_counter += 1;
                        let shift = (restart_counter * 131 + (lane as u64) * 17) * spread;
                        if is_tame[lane] {
                            let start = (n_int / 2).wrapping_add(shift);
                            dists[lane] = start;
                            pts[lane] = scalar_mul_from_basis(start, &b_pow, &mut ctr);
                        } else {
                            let off = shift + 1;
                            dists[lane] = off;
                            let off_pt = scalar_mul_from_basis(off, &b_pow, &mut ctr);
                            pts[lane] = ec_add(q, off_pt, &mut ctr);
                        }
                    }
                } else {
                    dp_table.insert(pt, encoded);
                    ctr.record_peak(dp_table.len());
                }
            }
        }
    }

    panic!("cyclefree_pollard_rho exceeded bounded attempts");
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_curve_invariants_and_batch_add_parity() {
        verify_curve_invariants();
        let mut ctr1 = OpCounter::default();
        let mut ctr2 = OpCounter::default();
        let mut ps = Vec::new();
        let mut qs = Vec::new();
        let mut rng = SplitMix64::new(42);
        for _ in 0..32 {
            let a = 1 + rng.gen_range(100_000);
            let b = 1 + rng.gen_range(100_000);
            ps.push(scalar_mul_verify(a, Point::GEN));
            qs.push(scalar_mul_verify(b, Point::GEN));
        }
        // Include edge cases: P == Q, P == -Q, INF.
        ps[0] = qs[0];
        ps[1] = qs[1].negate();
        ps[2] = Point::INF;
        qs[3] = Point::INF;

        let mut batch_out = vec![Point::INF; ps.len()];
        ec_batch_add(&ps, &qs, &mut batch_out, &mut ctr1);
        for i in 0..ps.len() {
            let single = ec_add(ps[i], qs[i], &mut ctr2);
            assert_eq!(batch_out[i], single, "batch add mismatch at index {i}");
            assert!(batch_out[i].is_on_curve());
        }
        assert_eq!(ctr1.fp_inv, 1, "batch add should use exactly 1 inversion");
    }

    #[test]
    fn test_panel1_exact_dp_exhaustive_and_mersenne_folding() {
        // Test (16, 4) across Mersenne 255, Fermat 257, prime 61.
        let r255 = analyze_panel1_cell(16, 4, "mersenne", Some(8), 255);
        assert!(r255.dp_exhaustive_exact_match);
        assert!(r255.first_moment_exact_match);
        assert!(r255.g_m >= 70 && r255.g_m <= 162);
        assert_eq!(r255.disjoint_covered_pairs, r255.disjoint_total_pairs);

        let r257 = analyze_panel1_cell(16, 4, "fermat", Some(8), 257);
        assert!(r257.g_m >= 70);
        assert_eq!(r257.disjoint_covered_pairs, r257.disjoint_total_pairs);

        let r61 = analyze_panel1_cell(16, 4, "prime", None, 61);
        assert_eq!(r61.g_m, 61);
        assert_eq!(r61.disjoint_covered_pairs, r61.disjoint_total_pairs);
    }

    #[test]
    fn test_h_lhw_90bf21_worked_cells() {
        // Worked cells from H-LHW-90bf21: (32, 6) and (24, 3).
        assert_eq!(binom_u64(32, 6), 906_192);
        assert_eq!(2u64 << 16, 131_072);
        let interval8 = (1u64 << 32) / 255 + 1;
        assert_eq!(interval8, 16_843_010);
        let isqrt8 = (interval8 as f64).sqrt().floor() as u64;
        assert_eq!(isqrt8, 4_104);
        assert_eq!(interval8 - isqrt8 * isqrt8, 194);
        assert_eq!(binom_u64(8, 6) * 2 * isqrt8, 229_824);

        assert_eq!(binom_u64(24, 3), 2_024);
        assert_eq!(2u64 << 12, 8_192);
        let interval6 = (1u64 << 24) / 63 + 1;
        assert_eq!(interval6, 266_306);
        let isqrt6 = (interval6 as f64).sqrt().floor() as u64;
        assert_eq!(isqrt6, 516);
        assert_eq!(interval6 - isqrt6 * isqrt6, 50);
        assert_eq!(binom_u64(6, 3) * 2 * isqrt6, 20_640);
    }

    #[test]
    fn test_all_four_panel2_solvers_exact_recovery() {
        verify_curve_invariants();
        let mut rng = SplitMix64::new(987_654_321);
        for &(m, w) in &[(20usize, 4usize), (24usize, 5usize)] {
            let x = sample_uniform_lhw(m, w, &mut rng);
            let q = scalar_mul_verify(x, Point::GEN);
            let modulus = 63usize;
            let l1 = BucketedList::build_full(m, w / 2, modulus);
            let l2 = BucketedList::build_full(m, w - w / 2, modulus);
            let hist = dp_residue_histogram(m, w, modulus);
            let mut order: Vec<(usize, u64)> = hist
                .iter()
                .enumerate()
                .filter(|&(_, &c)| c > 0)
                .map(|(r, &c)| (r, c))
                .collect();
            order.sort_unstable_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
            let desc: Vec<usize> = order.iter().map(|&(r, _)| r).collect();

            let r1 = solve_planted_visible_mod_m(m, w, modulus, q, (x % (modulus as u64)) as usize, &l1, &l2);
            assert!(r1.verified && r1.x_recovered == x);

            let r2 = solve_group_mod_m_guess(m, w, modulus, q, &desc, &l1, &l2);
            assert!(r2.verified && r2.x_recovered == x);
            assert!(r2.ops.ops30() >= r1.ops.ops30());

            let r3 = solve_coppersmith_split_mitm(m, w, q, 12345);
            assert!(r3.verified && r3.x_recovered == x);

            let r4 = solve_cyclefree_pollard_rho(m, w, q, 67890);
            assert!(r4.verified && r4.x_recovered == x);
        }
    }
}
